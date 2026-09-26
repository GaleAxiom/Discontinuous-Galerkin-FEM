/**
 * @file sst_coupled_residual.cpp
 * @brief Standalone six-state SST residual operator.
 */

#include "dgfem/turbulence/sst_coupled_residual.hpp"

#include "dgfem/core/space.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"
#include "dgfem/weak_forms/sipg_adjoint.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>

namespace dgfem {
namespace {

constexpr int kSSTVariables = SSTStateLayout::N_VARIABLES;

void require_positive(double value, const char* name) {
    if (!is_finite_strict(value) || value <= 0.0) {
        throw std::invalid_argument(std::string("SST coupled residual requires positive ") + name);
    }
}

DynVec interpolate(const DView2& coefficients, const DView2& phi, int q) {
    const int n_basis = static_cast<int>(coefficients.extent(0));
    const int n_vars = static_cast<int>(coefficients.extent(1));
    DynVec state(n_vars);
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < n_vars; ++v) {
            state[v] += phi(q, i) * coefficients(i, v);
        }
    }
    return state;
}

GradUDyn gradient(const DView2& coefficients, const DView2& dphi_dx, int q) {
    const int n_basis = static_cast<int>(coefficients.extent(0));
    const int n_vars = static_cast<int>(coefficients.extent(1));
    GradUDyn result(n_vars, Vec2{0.0, 0.0});
    for (int i = 0; i < n_basis; ++i) {
        const Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
        for (int v = 0; v < n_vars; ++v) {
            result[v] += coefficients(i, v) * grad_phi;
        }
    }
    return result;
}

void zero_view(DView2& view, int n_basis, int n_vars, const char* label) {
    view = DView2(label, n_basis, n_vars);
    Kokkos::deep_copy(view, 0.0);
}

/** Mean-flow primitive gradients from conserved gradients at a given (frozen) mean state. Only
 *  gradient[0..3] are read, so a four-component jump gradient is accepted. */
struct MeanGradients {
    Vec2 velocity{0.0, 0.0};
    Vec2 grad_u{0.0, 0.0};
    Vec2 grad_v{0.0, 0.0};
    Vec2 grad_temperature{0.0, 0.0};
};

MeanGradients mean_gradients(const DynVec& state, const GradUDyn& gradient, double gamma) {
    const double rho = state[SSTStateLayout::DENSITY];
    const double u = state[SSTStateLayout::MOMENTUM_X] / rho;
    const double v = state[SSTStateLayout::MOMENTUM_Y] / rho;
    const double pressure =
        (gamma - 1.0) * (state[SSTStateLayout::MEAN_TOTAL_ENERGY] - 0.5 * rho * (u * u + v * v));
    const Vec2 grad_rho = gradient[SSTStateLayout::DENSITY];
    MeanGradients result;
    result.velocity = {u, v};
    result.grad_u = (1.0 / rho) * (gradient[SSTStateLayout::MOMENTUM_X] - u * grad_rho);
    result.grad_v = (1.0 / rho) * (gradient[SSTStateLayout::MOMENTUM_Y] - v * grad_rho);
    const Vec2 grad_p = (gamma - 1.0) * (gradient[SSTStateLayout::MEAN_TOTAL_ENERGY] -
                                         0.5 * (u * u + v * v) * grad_rho -
                                         rho * (u * result.grad_u + v * result.grad_v));
    result.grad_temperature = (1.0 / (rho * rho)) * (rho * grad_p - pressure * grad_rho);
    return result;
}

DynVec first_four(const DynVec& state) {
    return DynVec{state[0], state[1], state[2], state[3]};
}

void add_first_four(DView2& destination, const DView2& contribution) {
    for (int i = 0; i < static_cast<int>(destination.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            destination(i, v) += contribution(i, v);
        }
    }
}

}  // namespace

struct SSTCoupledResidualOperator::PointData {
    double density = 0.0;
    double k = 0.0;
    double omega = 0.0;
    Vec2 velocity{0.0, 0.0};
    Vec2 grad_u{0.0, 0.0};
    Vec2 grad_v{0.0, 0.0};
    Vec2 grad_temperature{0.0, 0.0};
    double pressure = 0.0;
    Vec2 grad_k{0.0, 0.0};
    Vec2 grad_omega{0.0, 0.0};
    SSTFrozenMeanEvaluation evaluation;
};

struct SSTCoupledResidualOperator::TurbulentFlux {
    DynVec F = DynVec(4);
    DynVec G = DynVec(4);
    double penalty_scale_momentum = 0.0;
    double penalty_scale_energy = 0.0;
    [[nodiscard]] double penalty_scale(int variable) const {
        return variable == 3 ? penalty_scale_energy : penalty_scale_momentum;
    }
};

SSTCoupledResidualOperator::SSTCoupledResidualOperator(
    double gamma, double molecular_viscosity, double prandtl, double turbulent_prandtl,
    double penalty_prefactor, WallDistanceField wall_distance,
    SSTBoundaryProvider boundary_provider, double turbulent_flux_scale, double wall_distance_floor)
    : gamma_(gamma), molecular_viscosity_(molecular_viscosity), prandtl_(prandtl),
      turbulent_prandtl_(turbulent_prandtl), penalty_prefactor_(penalty_prefactor),
      turbulent_flux_scale_(turbulent_flux_scale), wall_distance_(std::move(wall_distance)),
      boundary_provider_(std::move(boundary_provider)), wall_distance_floor_(wall_distance_floor),
      laminar_form_(gamma, molecular_viscosity, prandtl, penalty_prefactor) {
    require_positive(gamma_ - 1.0, "gamma-1");
    require_positive(molecular_viscosity_, "molecular viscosity");
    require_positive(prandtl_, "Prandtl number");
    require_positive(turbulent_prandtl_, "turbulent Prandtl number");
    require_positive(penalty_prefactor_, "penalty prefactor");
    if (!is_finite_strict(turbulent_flux_scale_) || turbulent_flux_scale_ < 0.0) {
        throw std::invalid_argument("SST turbulent flux scale must be finite and non-negative");
    }
    if (!wall_distance_) {
        throw std::invalid_argument(
            "SST coupled residual requires an explicit wall-distance field (for example "
            "make_wall_distance_field(mesh)); a missing field must not default to a constant");
    }
    if (!is_finite_strict(wall_distance_floor_) || wall_distance_floor_ <= 0.0) {
        throw std::invalid_argument("SST wall-distance floor must be finite and positive");
    }
}

void SSTCoupledResidualOperator::validate_state_shape(const DView2& state) {
    if (state.extent(1) != kSSTVariables) {
        throw std::invalid_argument("SST coupled residual state must have six variables");
    }
}

double SSTCoupledResidualOperator::floored_wall_distance(const Vec2& x) const {
    const double raw = wall_distance_(x);
    if (!is_finite_strict(raw) || raw < 0.0) {
        throw std::invalid_argument(
            "SST wall-distance field must return finite, non-negative values");
    }
    if (raw < wall_distance_floor_) {
        wall_distance_floor_activations_->fetch_add(1, std::memory_order_relaxed);
        return wall_distance_floor_;
    }
    return raw;
}

SSTCoupledResidualOperator::PointData
SSTCoupledResidualOperator::evaluate_point(const DynVec& state, const GradUDyn& gradient,
                                           const Vec2& x) const {
    if (state.size() != kSSTVariables || gradient.size() != kSSTVariables) {
        throw std::invalid_argument(
            "SST coupled point data requires a six-state and six gradients");
    }
    const SSTConservativeState conserved = SSTStateLayout::unpack(state);
    SSTStateLayout::validate(conserved, gamma_);

    const double rho = conserved.density;
    const double k = SSTStateLayout::turbulent_kinetic_energy(conserved);
    const double omega = SSTStateLayout::specific_dissipation_rate(conserved);
    const Vec2 grad_rho = gradient[SSTStateLayout::DENSITY];
    const MeanGradients mean = mean_gradients(state, gradient, gamma_);
    const double u = mean.velocity[0];
    const double v = mean.velocity[1];
    const Vec2 grad_u = mean.grad_u;
    const Vec2 grad_v = mean.grad_v;
    const Vec2 grad_temperature = mean.grad_temperature;
    const double pressure = SSTStateLayout::pressure(conserved, gamma_);
    Vec2 grad_k = gradient[SSTStateLayout::DENSITY_K] - k * grad_rho;
    Vec2 grad_omega = gradient[SSTStateLayout::DENSITY_OMEGA] - omega * grad_rho;
    grad_k /= rho;
    grad_omega /= rho;
    const double strain_rate =
        std::sqrt(std::max(0.0, grad_u[0] * grad_u[0] + grad_v[1] * grad_v[1] +
                                    0.5 * (grad_u[1] + grad_v[0]) * (grad_u[1] + grad_v[0])));
    const double vorticity = std::abs(grad_v[0] - grad_u[1]);
    const double wall_distance = floored_wall_distance(x);
    SSTFrozenMeanState model_state;
    model_state.density = rho;
    model_state.turbulent_kinetic_energy = k;
    model_state.specific_dissipation_rate = omega;
    model_state.molecular_viscosity = molecular_viscosity_;
    model_state.wall_distance = wall_distance;
    model_state.strain_rate = strain_rate;
    model_state.vorticity = vorticity;
    model_state.velocity_divergence = grad_u[0] + grad_v[1];  // W3a: exact SST production
    model_state.grad_turbulent_kinetic_energy = grad_k;
    model_state.grad_specific_dissipation_rate = grad_omega;

    PointData result;
    result.density = rho;
    result.k = k;
    result.omega = omega;
    result.velocity = {u, v};
    result.grad_u = grad_u;
    result.grad_v = grad_v;
    result.grad_temperature = grad_temperature;
    result.pressure = pressure;
    result.grad_k = grad_k;
    result.grad_omega = grad_omega;
    result.evaluation = model_.evaluate(model_state);
    return result;
}

SSTCoupledResidualOperator::TurbulentFlux
SSTCoupledResidualOperator::turbulent_flux(const PointData& point) const {
    return turbulent_flux(point, point.velocity, point.grad_u, point.grad_v, point.grad_temperature,
                          /*include_heat_flux=*/true);
}

SSTCoupledResidualOperator::TurbulentFlux SSTCoupledResidualOperator::turbulent_flux(
    const PointData& point, const Vec2& velocity, const Vec2& grad_u, const Vec2& grad_v,
    const Vec2& grad_temperature, bool include_heat_flux) const {
    // mu_t (and the penalty scales below) are frozen at the evaluation point; the stress and
    // heat flux are linear in (grad_u, grad_v, grad_T), so with the gradients of a jump J (x) n
    // this returns G_t(U)(J (x) n) for the SIPG adjoint term.
    const double mu_t = turbulent_flux_scale_ * point.evaluation.coefficients.turbulent_viscosity;
    const double lambda_t = -2.0 * mu_t / 3.0;
    const double divergence = grad_u[0] + grad_v[1];
    const double tau_xx = 2.0 * mu_t * grad_u[0] + lambda_t * divergence;
    const double tau_yy = 2.0 * mu_t * grad_v[1] + lambda_t * divergence;
    const double tau_xy = mu_t * (grad_u[1] + grad_v[0]);
    const double conductivity = mu_t * gamma_ / (turbulent_prandtl_ * (gamma_ - 1.0));
    const Vec2 heat_flux =
        include_heat_flux ? Vec2(-conductivity * grad_temperature) : Vec2{0.0, 0.0};

    TurbulentFlux flux;
    flux.F[1] = tau_xx;
    flux.F[2] = tau_xy;
    flux.F[3] = velocity[0] * tau_xx + velocity[1] * tau_xy - heat_flux[0];
    flux.G[1] = tau_xy;
    flux.G[2] = tau_yy;
    flux.G[3] = velocity[0] * tau_xy + velocity[1] * tau_yy - heat_flux[1];
    // Interior-penalty scales, one per penalised conserved variable, each equal to the
    // diffusivity of that equation's turbulent flux with respect to the variable it penalises
    // (so the penalty matches the flux it stabilises and coercivity is kept with the unchanged
    // prefactor sigma0 (p+1)^2/h):
    //  * density: no turbulent flux -> no penalty (variable 0 is never touched here);
    //  * momentum: tau_t = mu_t (grad u + grad u^T - 2/3 div u I) with u = (rho u)/rho, so at
    //    frozen rho d tau_t . n / d[rho u] has eigenvalues mu_t/rho (tangential) and
    //    4/3 mu_t/rho (normal) -> scale 4/3 mu_t/rho;
    //  * energy: q_t = -kappa_t grad T with T = p/rho (R = 1) and
    //    p = (gamma-1)(rho E - |rho u|^2/(2 rho)), so at frozen rho, rho u,
    //    dT/d(rho E) = (gamma-1)/rho and kappa_t grad T = kappa_t (gamma-1)/rho grad(rho E)
    //    = gamma mu_t/(Pr_t rho) grad(rho E) -> scale kappa_t (gamma-1)/rho.
    // The former common scale max(mu_t, kappa_t) = kappa_t = gamma mu_t/(Pr_t (gamma-1)) was
    // 1/(gamma-1) = 2.5x the energy scale and ~2.9x the momentum scale; it set the explicit
    // limit (dt_crit ~ 0.2 x the viscous estimate, see examples/verification/
    // sst_stability_study and plans/sst_model_specification.md "Interior penalty scaling").
    flux.penalty_scale_momentum = 4.0 / 3.0 * mu_t / point.density;
    flux.penalty_scale_energy = conductivity * (gamma_ - 1.0) / point.density;
    return flux;
}

DView2 SSTCoupledResidualOperator::extract_mean(const DView2& state) const {
    validate_state_shape(state);
    DView2 mean("sst_mean_state", state.extent(0), 4);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    return mean;
}

DynVec
SSTCoupledResidualOperator::mean_ghost(const DynVec& state, const Vec2& normal, const Vec2& x,
                                       const std::shared_ptr<BoundaryConditionEuler>& bc) const {
    if (!bc) {
        throw std::invalid_argument(
            "SST boundary residual requires a mean Euler boundary condition");
    }
    const SSTConservativeState conserved = SSTStateLayout::unpack(state);
    const Vec4 mean{conserved.density, conserved.momentum_x, conserved.momentum_y,
                    conserved.mean_total_energy};
    const Vec4 primitive = conserved_to_primitive(mean, gamma_);
    Vec4 ghost{};

    switch (bc->get_type()) {
    case BCTypeEuler::FAR_FIELD: {
        // PRIMITIVE {rho, u, v, p} (see conditions.hpp).
        const DynVec value = bc->evaluate(x);
        ghost = primitive_to_conserved(Vec4{value[0], value[1], value[2], value[3]}, gamma_);
        break;
    }
    case BCTypeEuler::SLIP_WALL: {
        const double un = primitive[1] * normal[0] + primitive[2] * normal[1];
        const Vec2 velocity{primitive[1], primitive[2]};
        const Vec2 reflected = velocity - 2.0 * un * normal;
        ghost = primitive_to_conserved(Vec4{primitive[0], reflected[0], reflected[1], primitive[3]},
                                       gamma_);
        break;
    }
    case BCTypeEuler::NO_SLIP_WALL: {
        const DynVec value = bc->evaluate(x);
        const double u_ghost = 2.0 * value[1] - primitive[1];
        const double v_ghost = 2.0 * value[2] - primitive[2];
        ghost = primitive_to_conserved(Vec4{primitive[0], u_ghost, v_ghost, primitive[3]}, gamma_);
        break;
    }
    case BCTypeEuler::OUTFLOW: {
        const DynVec value = bc->evaluate(x);
        ghost = primitive_to_conserved(Vec4{primitive[0], primitive[1], primitive[2], value[3]},
                                       gamma_);
        break;
    }
    case BCTypeEuler::PERIODIC:
        throw std::runtime_error(
            "PERIODIC BC encountered in SST boundary residual; periodic faces are interior faces");
    default:
        throw std::runtime_error("Unsupported mean boundary condition for SST residual");
    }
    return DynVec{ghost[0], ghost[1], ghost[2], ghost[3]};
}

SSTTurbulenceBoundaryData SSTCoupledResidualOperator::boundary_data(int elem_id,
                                                                    int face_id) const {
    if (!boundary_provider_) {
        throw std::invalid_argument(
            "SST coupled residual requires a turbulence boundary-data provider");
    }
    SSTTurbulenceBoundaryData data = boundary_provider_(elem_id, face_id);
    data.validate();
    return data;
}

DView2 SSTCoupledResidualOperator::volume_residual(int elem_id, const DView2& state,
                                                   const ElementData& elem_data,
                                                   std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    const int n_basis = static_cast<int>(state.extent(0));
    DView2 residual;
    zero_view(residual, n_basis, kSSTVariables, "sst_coupled_volume_residual");
    const DView2 mean = extract_mean(state);
    add_first_four(residual, laminar_form_.volume_residual(elem_id, mean, elem_data, dg_space));
    add_first_four(residual,
                   laminar_form_.viscous_volume_residual(elem_id, mean, elem_data, dg_space));

    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(elem_data.quad_points_vol, q);
        const DynVec state_q = interpolate(state, phi, q);
        const GradUDyn gradient_q = gradient(state, elem_data.dphi_dx_vol, q);
        const PointData point = evaluate_point(state_q, gradient_q, x);
        const TurbulentFlux turbulent = turbulent_flux(point);
        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            const Vec2 grad_test = row2(elem_data.dphi_dx_vol, q * n_basis + i);
            const double test = phi(q, i);
            for (int v = 1; v < 4; ++v) {
                residual(i, v) -=
                    weight * (grad_test[0] * turbulent.F[v] + grad_test[1] * turbulent.G[v]);
            }
            residual(i, SSTStateLayout::DENSITY_K) +=
                weight * (state_q[SSTStateLayout::DENSITY_K] * dot(point.velocity, grad_test) -
                          point.evaluation.coefficients.diffusion_k * dot(point.grad_k, grad_test) +
                          point.evaluation.sources.source_k() * test);
            residual(i, SSTStateLayout::DENSITY_OMEGA) +=
                weight *
                (state_q[SSTStateLayout::DENSITY_OMEGA] * dot(point.velocity, grad_test) -
                 point.evaluation.coefficients.diffusion_omega * dot(point.grad_omega, grad_test) +
                 point.evaluation.sources.source_omega() * test);
        }
    }
    return residual;
}

std::tuple<DView2, DView2> SSTCoupledResidualOperator::interior_face_residual(
    int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    validate_state_shape(state_L);
    validate_state_shape(state_R);
    const int n_basis = static_cast<int>(state_L.extent(0));
    DView2 residual_L;
    DView2 residual_R;
    zero_view(residual_L, n_basis, kSSTVariables, "sst_coupled_face_residual_L");
    zero_view(residual_R, n_basis, kSSTVariables, "sst_coupled_face_residual_R");
    const DView2 mean_L = extract_mean(state_L);
    const DView2 mean_R = extract_mean(state_R);
    auto inviscid = laminar_form_.interior_face_residual(
        elem_L, elem_R, mean_L, mean_R, face_data_L, face_data_R, dg_space, permutation);
    add_first_four(residual_L, std::get<0>(inviscid));
    add_first_four(residual_R, std::get<1>(inviscid));
    auto viscous = laminar_form_.viscous_interior_face_residual(
        elem_L, elem_R, mean_L, mean_R, face_data_L, face_data_R, dg_space, permutation);
    add_first_four(residual_L, std::get<0>(viscous));
    add_first_four(residual_R, std::get<1>(viscous));

    const Vec2 normal = to_vec2(face_data_L.normal);
    const double face_length = scalar_of(face_data_L.length);
    const double h_L = std::max(scalar_of(face_data_L.h_perp), kMeshSizeFloor);
    const double h_R = std::max(scalar_of(face_data_R.h_perp), kMeshSizeFloor);
    const DView1& weights = dg_space->get_face_quad()->weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const int p = dg_space->get_order();
    const double theta = laminar_form_.get_symmetry_parameter();

    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const int q_R = permutation.extent(0) > 0 ? permutation(q) : q;
        const DynVec U_L = interpolate(state_L, phi_L, q);
        const DynVec U_R = interpolate(state_R, phi_R, q_R);
        const PointData point_L = evaluate_point(
            U_L, gradient(state_L, face_data_L.dphi_dx_face, q), row2(face_data_L.quad_points, q));
        const PointData point_R =
            evaluate_point(U_R, gradient(state_R, face_data_R.dphi_dx_face, q_R),
                           row2(face_data_R.quad_points, q_R));
        const TurbulentFlux turbulent_L = turbulent_flux(point_L);
        const TurbulentFlux turbulent_R = turbulent_flux(point_R);
        const double un_L = dot(point_L.velocity, normal);
        const double un_R = dot(point_R.velocity, normal);
        const double wave_speed = std::max(std::abs(un_L), std::abs(un_R));
        const double flux_k =
            0.5 * (U_L[SSTStateLayout::DENSITY_K] * un_L + U_R[SSTStateLayout::DENSITY_K] * un_R) -
            0.5 * wave_speed * (U_R[SSTStateLayout::DENSITY_K] - U_L[SSTStateLayout::DENSITY_K]);
        const double flux_omega =
            0.5 * (U_L[SSTStateLayout::DENSITY_OMEGA] * un_L +
                   U_R[SSTStateLayout::DENSITY_OMEGA] * un_R) -
            0.5 * wave_speed *
                (U_R[SSTStateLayout::DENSITY_OMEGA] - U_L[SSTStateLayout::DENSITY_OMEGA]);
        const double penalty_k = penalty_prefactor_ * (p + 1) * (p + 1) *
                                 std::max(point_L.evaluation.coefficients.diffusion_k / h_L,
                                          point_R.evaluation.coefficients.diffusion_k / h_R);
        const double penalty_omega =
            penalty_prefactor_ * (p + 1) * (p + 1) *
            std::max(point_L.evaluation.coefficients.diffusion_omega / h_L,
                     point_R.evaluation.coefficients.diffusion_omega / h_R);
        const double weight = weights[q] * face_length * 0.5;
        const double jump_k = point_R.k - point_L.k;
        const double jump_omega = point_R.omega - point_L.omega;
        const double avg_flux_k =
            0.5 * (point_L.evaluation.coefficients.diffusion_k * dot(point_L.grad_k, normal) +
                   point_R.evaluation.coefficients.diffusion_k * dot(point_R.grad_k, normal));
        const double avg_flux_omega =
            0.5 *
            (point_L.evaluation.coefficients.diffusion_omega * dot(point_L.grad_omega, normal) +
             point_R.evaluation.coefficients.diffusion_omega * dot(point_R.grad_omega, normal));
        const DynVec turbulent_flux_average = 0.5 * ((turbulent_L.F + turbulent_R.F) * normal[0] +
                                                     (turbulent_L.G + turbulent_R.G) * normal[1]);
        DynVec turbulent_penalty(4);
        for (int v = 1; v < 4; ++v) {
            turbulent_penalty[v] =
                penalty_prefactor_ * (p + 1) * (p + 1) *
                std::max(turbulent_L.penalty_scale(v) / h_L, turbulent_R.penalty_scale(v) / h_R);
        }

        for (int i = 0; i < n_basis; ++i) {
            const double v_L = phi_L(q, i);
            const double v_R = phi_R(q_R, i);
            const Vec2 grad_test_L = row2(face_data_L.dphi_dx_face, q * n_basis + i);
            const Vec2 grad_test_R = row2(face_data_R.dphi_dx_face, q_R * n_basis + i);
            const double test_flux_k_L =
                point_L.evaluation.coefficients.diffusion_k * dot(grad_test_L, normal);
            const double test_flux_k_R =
                point_R.evaluation.coefficients.diffusion_k * dot(grad_test_R, normal);
            const double test_flux_omega_L =
                point_L.evaluation.coefficients.diffusion_omega * dot(grad_test_L, normal);
            const double test_flux_omega_R =
                point_R.evaluation.coefficients.diffusion_omega * dot(grad_test_R, normal);

            for (int v = 1; v < 4; ++v) {
                residual_L(i, v) +=
                    weight * v_L *
                    (turbulent_flux_average[v] + turbulent_penalty[v] * (U_R[v] - U_L[v]));
                residual_R(i, v) -=
                    weight * v_R *
                    (turbulent_flux_average[v] + turbulent_penalty[v] * (U_R[v] - U_L[v]));
            }

            residual_L(i, SSTStateLayout::DENSITY_K) -= weight * v_L * flux_k;
            residual_R(i, SSTStateLayout::DENSITY_K) += weight * v_R * flux_k;
            residual_L(i, SSTStateLayout::DENSITY_OMEGA) -= weight * v_L * flux_omega;
            residual_R(i, SSTStateLayout::DENSITY_OMEGA) += weight * v_R * flux_omega;

            residual_L(i, SSTStateLayout::DENSITY_K) +=
                weight * (v_L * avg_flux_k - 0.5 * test_flux_k_L * jump_k -
                          penalty_k * v_L * (point_L.k - point_R.k));
            residual_R(i, SSTStateLayout::DENSITY_K) +=
                weight * (-v_R * avg_flux_k - 0.5 * test_flux_k_R * jump_k +
                          penalty_k * v_R * (point_L.k - point_R.k));
            residual_L(i, SSTStateLayout::DENSITY_OMEGA) +=
                weight * (v_L * avg_flux_omega - 0.5 * test_flux_omega_L * jump_omega -
                          penalty_omega * v_L * (point_L.omega - point_R.omega));
            residual_R(i, SSTStateLayout::DENSITY_OMEGA) +=
                weight * (-v_R * avg_flux_omega - 0.5 * test_flux_omega_R * jump_omega +
                          penalty_omega * v_R * (point_L.omega - point_R.omega));
        }

        // SIPG adjoint-consistency term of the turbulent stress and heat flux (same form as the
        // laminar one, sipg_adjoint.hpp): G_t(U_s)(J (x) n) with J = U_L - U_R (mean flow), mu_t
        // frozen at each side's trace, averaged over the two sides.
        if (theta != 0.0) {
            const GradUDyn jump_n = jump_gradient(first_four(U_L) - first_four(U_R), normal);
            const MeanGradients jump_L = mean_gradients(U_L, jump_n, gamma_);
            const MeanGradients jump_R = mean_gradients(U_R, jump_n, gamma_);
            const TurbulentFlux GJ_L =
                turbulent_flux(point_L, point_L.velocity, jump_L.grad_u, jump_L.grad_v,
                               jump_L.grad_temperature, /*include_heat_flux=*/true);
            const TurbulentFlux GJ_R =
                turbulent_flux(point_R, point_R.velocity, jump_R.grad_u, jump_R.grad_v,
                               jump_R.grad_temperature, /*include_heat_flux=*/true);
            add_adjoint_consistency_term(residual_L, face_data_L.dphi_dx_face, q, n_basis,
                                         0.5 * theta * weight, GJ_L.F, GJ_L.G, 1, 4);
            add_adjoint_consistency_term(residual_R, face_data_R.dphi_dx_face, q_R, n_basis,
                                         0.5 * theta * weight, GJ_R.F, GJ_R.G, 1, 4);
        }
    }
    return {residual_L, residual_R};
}

DView2 SSTCoupledResidualOperator::boundary_face_residual(
    int elem_id, int face_id, const DView2& state, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> mean_boundary,
    std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    if (!mean_boundary) {
        throw std::invalid_argument(
            "SST boundary residual requires a mean Euler boundary condition");
    }
    const SSTTurbulenceBoundaryData turbulence_boundary = boundary_data(elem_id, face_id);
    const int n_basis = static_cast<int>(state.extent(0));
    DView2 residual;
    zero_view(residual, n_basis, kSSTVariables, "sst_coupled_boundary_residual");
    const DView2 mean = extract_mean(state);
    add_first_four(residual, laminar_form_.boundary_face_residual(elem_id, mean, face_data,
                                                                  mean_boundary, dg_space));
    add_first_four(residual, laminar_form_.viscous_boundary_face_residual(elem_id, mean, face_data,
                                                                          mean_boundary, dg_space));

    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = scalar_of(face_data.length);
    const double h = std::max(scalar_of(face_data.h_perp), kMeshSizeFloor);
    const int p = dg_space->get_order();
    const double theta = laminar_form_.get_symmetry_parameter();
    const DView1& weights = dg_space->get_face_quad()->weights;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(face_data.quad_points, q);
        const DynVec U_L = interpolate(state, face_data.phi, q);
        const GradUDyn gradient_L = gradient(state, face_data.dphi_dx_face, q);
        const PointData point = evaluate_point(U_L, gradient_L, x);
        // Turbulent stress/heat flux boundary terms use the laminar viscous boundary state U_b
        // (wall velocity and interior density at a no-slip wall, T_wall at an isothermal one,
        // the prescribed state at a far field, the interior trace at slip walls and outflows),
        // with mu_t frozen at the interior trace:
        //  * consistency flux: at a no-slip wall F_t(U_b, grad U_h) -- wall velocity and, at an
        //    adiabatic wall, no turbulent heat flux (S3); the interior flux elsewhere;
        //  * penalty toward U_b (no energy penalty at an adiabatic wall);
        //  * SIPG adjoint term G_t(U_b)^T grad v : (U_L - U_b) (x) n.
        // This matches NavierStokesWeakFormulation::viscous_boundary_face_residual term by term.
        const NavierStokesWeakFormulation::ViscousBoundaryState boundary =
            laminar_form_.viscous_boundary_state(first_four(U_L), x, mean_boundary);
        const DynVec& U_b = boundary.state;
        TurbulentFlux turbulent = turbulent_flux(point);
        if (boundary.no_slip_wall) {
            const MeanGradients wall = mean_gradients(U_b, gradient_L, gamma_);
            const TurbulentFlux wall_flux =
                turbulent_flux(point, wall.velocity, wall.grad_u, wall.grad_v,
                               wall.grad_temperature, boundary.heat_flux);
            turbulent.F = wall_flux.F;
            turbulent.G = wall_flux.G;
        }
        const DynVec mean_R = mean_ghost(U_L, normal, x, mean_boundary);
        const Vec4 primitive_R =
            conserved_to_primitive(Vec4{mean_R[0], mean_R[1], mean_R[2], mean_R[3]}, gamma_);
        const double un_L = dot(point.velocity, normal);
        const double un_R = primitive_R[1] * normal[0] + primitive_R[2] * normal[1];
        const double wave_speed = std::max(std::abs(un_L), std::abs(un_R));
        // Advective ghost: prescribed inflow data where the mean flow enters (beta.n < 0), the
        // interior trace otherwise (extrapolated outflow, spec "Boundary data contract"). The
        // diffusive data below are a separate datum and are never used as an advective ghost.
        // A slip wall reflects the normal velocity (un_R = -un_L), so its mean normal velocity
        // vanishes only to rounding; a relative tolerance keeps such faces non-inflow.
        constexpr double kInflowTolerance = 1.0e-10;
        const bool inflow =
            0.5 * (un_L + un_R) < -kInflowTolerance * std::max(std::abs(un_L), std::abs(un_R));
        const double k_R = inflow ? turbulence_boundary.evaluate_k_inflow(x) : point.k;
        const double omega_R = inflow ? turbulence_boundary.evaluate_omega_inflow(x) : point.omega;
        const double q_k = mean_R[0] * k_R;
        const double q_omega = mean_R[0] * omega_R;
        const double flux_k = 0.5 * (U_L[SSTStateLayout::DENSITY_K] * un_L + q_k * un_R) -
                              0.5 * wave_speed * (q_k - U_L[SSTStateLayout::DENSITY_K]);
        const double flux_omega =
            0.5 * (U_L[SSTStateLayout::DENSITY_OMEGA] * un_L + q_omega * un_R) -
            0.5 * wave_speed * (q_omega - U_L[SSTStateLayout::DENSITY_OMEGA]);
        const double penalty_k =
            penalty_prefactor_ * (p + 1) * (p + 1) * point.evaluation.coefficients.diffusion_k / h;
        const double penalty_omega = penalty_prefactor_ * (p + 1) * (p + 1) *
                                     point.evaluation.coefficients.diffusion_omega / h;
        DynVec turbulent_penalty(4);
        for (int v = 1; v < 4; ++v) {
            turbulent_penalty[v] =
                penalty_prefactor_ * (p + 1) * (p + 1) * turbulent.penalty_scale(v) / h;
        }
        if (!boundary.heat_flux) {
            turbulent_penalty[3] = 0.0;
        }
        const double weight = weights[q] * face_length * 0.5;
        if (theta != 0.0) {
            const GradUDyn jump_n = jump_gradient(first_four(U_L) - U_b, normal);
            const MeanGradients jump = mean_gradients(U_b, jump_n, gamma_);
            const TurbulentFlux GJ = turbulent_flux(point, jump.velocity, jump.grad_u, jump.grad_v,
                                                    jump.grad_temperature, boundary.heat_flux);
            add_adjoint_consistency_term(residual, face_data.dphi_dx_face, q, n_basis,
                                         theta * weight, GJ.F, GJ.G, 1, 4);
        }
        // Dirichlet value, or Neumann/Robin flux datum g (zero allowed).
        const double k_value = turbulence_boundary.evaluate_k_diffusion_data(x);
        const double omega_value = turbulence_boundary.evaluate_omega_diffusion_data(x);

        for (int i = 0; i < n_basis; ++i) {
            const double v = face_data.phi(q, i);
            const Vec2 grad_test = row2(face_data.dphi_dx_face, q * n_basis + i);
            const double test_flux_k =
                point.evaluation.coefficients.diffusion_k * dot(grad_test, normal);
            const double test_flux_omega =
                point.evaluation.coefficients.diffusion_omega * dot(grad_test, normal);
            for (int variable = 1; variable < 4; ++variable) {
                const double physical_flux =
                    turbulent.F[variable] * normal[0] + turbulent.G[variable] * normal[1];
                residual(i, variable) +=
                    weight * v *
                    (physical_flux + turbulent_penalty[variable] * (U_b[variable] - U_L[variable]));
            }
            residual(i, SSTStateLayout::DENSITY_K) -= weight * v * flux_k;
            residual(i, SSTStateLayout::DENSITY_OMEGA) -= weight * v * flux_omega;

            if (turbulence_boundary.k_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
                residual(i, SSTStateLayout::DENSITY_K) +=
                    weight *
                    (v * point.evaluation.coefficients.diffusion_k * dot(point.grad_k, normal) +
                     test_flux_k * (point.k - k_value) - penalty_k * v * (point.k - k_value));
            } else if (turbulence_boundary.k_diffusion_type ==
                       ScalarDiffusionBoundaryType::NEUMANN) {
                residual(i, SSTStateLayout::DENSITY_K) += weight * k_value * v;
            } else {
                residual(i, SSTStateLayout::DENSITY_K) +=
                    weight * (-turbulence_boundary.k_robin_alpha * v * point.k + k_value * v);
            }

            if (turbulence_boundary.omega_diffusion_type ==
                ScalarDiffusionBoundaryType::DIRICHLET) {
                residual(i, SSTStateLayout::DENSITY_OMEGA) +=
                    weight * (v * point.evaluation.coefficients.diffusion_omega *
                                  dot(point.grad_omega, normal) +
                              test_flux_omega * (point.omega - omega_value) -
                              penalty_omega * v * (point.omega - omega_value));
            } else if (turbulence_boundary.omega_diffusion_type ==
                       ScalarDiffusionBoundaryType::NEUMANN) {
                residual(i, SSTStateLayout::DENSITY_OMEGA) += weight * omega_value * v;
            } else {
                residual(i, SSTStateLayout::DENSITY_OMEGA) +=
                    weight *
                    (-turbulence_boundary.omega_robin_alpha * v * point.omega + omega_value * v);
            }
        }
    }
    return residual;
}

DynVec SSTCoupledResidualOperator::source_jacobian_diag(int /*elem_id*/, const DView2& state,
                                                        const ElementData& elem_data,
                                                        std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    if (!dg_space) {
        throw std::invalid_argument("SST source Jacobian requires a DG space");
    }
    DynVec jacobian(kSSTVariables);
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q));
        // Only the pointwise destruction derivatives with frozen blending are represented:
        // d(-beta* rho k omega)/d(rho k) = -beta* omega (the k equation uses the unblended
        // beta*), and d(-beta rho omega^2)/d(rho omega) = -2 beta omega with the blended beta.
        jacobian[SSTStateLayout::DENSITY_K] = std::min(
            jacobian[SSTStateLayout::DENSITY_K], -SSTFrozenMeanModel::beta_star() * point.omega);
        jacobian[SSTStateLayout::DENSITY_OMEGA] =
            std::min(jacobian[SSTStateLayout::DENSITY_OMEGA],
                     -2.0 * point.evaluation.coefficients.beta * point.omega);
    }
    return jacobian;
}

double SSTCoupledResidualOperator::local_stability_rate(int /*elem_id*/, const DView2& state,
                                                        const ElementData& elem_data,
                                                        std::shared_ptr<DGSpace> dg_space,
                                                        double h_elem) const {
    validate_state_shape(state);
    if (!dg_space) {
        throw std::invalid_argument("SST stability rate requires a DG space");
    }
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(phi.extent(0));
    const int p = dg_space->get_order();
    double max_wave_speed = 0.0;
    double max_nu = 0.0;
    double max_source_rate = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q));
        const double rho = point.density;
        const double sound_speed = std::sqrt(gamma_ * point.pressure / rho);
        max_wave_speed = std::max(max_wave_speed, norm(point.velocity) + sound_speed);

        const auto& coefficients = point.evaluation.coefficients;
        const double mu = molecular_viscosity_;
        // The mean-flow turbulent stress/heat flux carry turbulent_flux_scale; the k/omega
        // diffusivities always use the full mu_t (as in the residual).
        const double mu_t = turbulent_flux_scale_ * coefficients.turbulent_viscosity;
        const double nu_momentum = (4.0 / 3.0) * (mu + mu_t) / rho;
        const double nu_energy = gamma_ * (mu / prandtl_ + mu_t / turbulent_prandtl_) / rho;
        const double nu_k = coefficients.diffusion_k / rho;
        const double nu_omega = coefficients.diffusion_omega / rho;
        max_nu = std::max({max_nu, nu_momentum, nu_energy, nu_k, nu_omega});

        // Destruction Jacobian magnitudes (source_jacobian_diag): beta* omega, 2 beta omega.
        max_source_rate = std::max({max_source_rate, SSTFrozenMeanModel::beta_star() * point.omega,
                                    2.0 * coefficients.beta * point.omega});
    }
    const double h = std::max(h_elem, kMeshSizeFloor);
    const double p1 = p + 1.0;
    // Advective part: EulerWeakFormulation's (2p+1)(|u|+c)/h. Viscous part: the laminar
    // NavierStokesWeakFormulation form max(sigma0,1)(p+1)^4 nu/h^2 times the spatial dimension
    // (2): in 2D the discrete diffusion eigenvalues add over both directions, and the
    // sst_stability_study measurements (examples/verification) put the SSPRK3 viscous limit at
    // ~0.5x the 1D-form estimate with the diffusivity-consistent penalty.
    constexpr double kSpatialDimension = 2.0;
    const double advective_rate = (2.0 * p + 1.0) * max_wave_speed / h;
    const double viscous_rate = kSpatialDimension * std::max(penalty_prefactor_, 1.0) * p1 * p1 *
                                p1 * p1 * max_nu / (h * h);
    return advective_rate + viscous_rate + max_source_rate;
}

}  // namespace dgfem
