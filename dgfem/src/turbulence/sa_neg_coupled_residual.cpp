/**
 * @file sa_neg_coupled_residual.cpp
 * @brief Five-state coupled SA-neg residual operator. The mean-flow parts are a copy-adaptation
 *        of sst_coupled_residual.cpp (kept in sync by hand; SST files are not modified).
 */

#include "dgfem/turbulence/sa_neg_coupled_residual.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/weak_forms/body_force_source.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"
#include "dgfem/weak_forms/sipg_adjoint.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>

namespace dgfem {
namespace {

constexpr int kSAVariables = SANegStateLayout::N_VARIABLES;
constexpr int kNuT = SANegStateLayout::DENSITY_NU_TILDE;
/// Lifted conserved columns: rho, rho u, rho v, rho nu_tilde (state columns 0, 1, 2, 4).
constexpr std::array<int, 4> kLiftedColumns{0, 1, 2, kNuT};
constexpr int kLiftColumns = 8;

void require_positive(double value, const char* name) {
    if (!is_finite_strict(value) || value <= 0.0) {
        throw std::invalid_argument(std::string("SA-neg coupled residual requires positive ") +
                                    name);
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

const GradUDyn& gradient(const DView2& coefficients, const DView2& dphi_dx, int q, int slot = 0) {
    static thread_local std::array<GradUDyn, 2> buffers;
    GradUDyn& result = buffers[slot];
    const int n_basis = static_cast<int>(coefficients.extent(0));
    const int n_vars = static_cast<int>(coefficients.extent(1));
    result.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
    for (int i = 0; i < n_basis; ++i) {
        const Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
        for (int v = 0; v < n_vars; ++v) {
            result[v] += coefficients(i, v) * grad_phi;
        }
    }
    return result;
}

const GradUDyn& jump_gradient_scratch(const DynVec& jump, const Vec2& normal) {
    static thread_local GradUDyn buffer;
    buffer.assign(static_cast<size_t>(jump.size()), Vec2{0.0, 0.0});
    for (int v = 0; v < jump.size(); ++v) {
        buffer[v] = jump[v] * normal;
    }
    return buffer;
}

/// Zero a preallocated buffer in place (no allocation; safe inside parallel bodies).
void zero_in_place(const DView2& view) {
    for (int i = 0; i < static_cast<int>(view.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(view.extent(1)); ++j) {
            view(i, j) = 0.0;
        }
    }
}

struct MeanGradients {
    Vec2 velocity{0.0, 0.0};
    Vec2 grad_u{0.0, 0.0};
    Vec2 grad_v{0.0, 0.0};
    Vec2 grad_temperature{0.0, 0.0};
};

/** As in sst_coupled_residual.cpp: only state/gradient[0..3] are read. */
MeanGradients mean_gradients(const DynVec& state, const GradUDyn& gradient, double gamma) {
    const double rho = state[0];
    const double u = state[1] / rho;
    const double v = state[2] / rho;
    const double pressure = (gamma - 1.0) * (state[3] - 0.5 * rho * (u * u + v * v));
    const Vec2 grad_rho = gradient[0];
    MeanGradients result;
    result.velocity = {u, v};
    result.grad_u = (1.0 / rho) * (gradient[1] - u * grad_rho);
    result.grad_v = (1.0 / rho) * (gradient[2] - v * grad_rho);
    const Vec2 grad_p = (gamma - 1.0) * (gradient[3] - 0.5 * (u * u + v * v) * grad_rho -
                                         rho * (u * result.grad_u + v * result.grad_v));
    result.grad_temperature = (1.0 / (rho * rho)) * (rho * grad_p - pressure * grad_rho);
    return result;
}

DynVec first_four(const DynVec& state) {
    return DynVec{state[0], state[1], state[2], state[3]};
}

void add_first_four(const DView2& destination, const DView2& contribution) {
    for (int i = 0; i < static_cast<int>(destination.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            destination(i, v) += contribution(i, v);
        }
    }
}

}  // namespace

// ---------------------------------------------------------------------------------------------
// Boundary data
// ---------------------------------------------------------------------------------------------

void SANegTurbulenceBoundaryData::validate() const {
    if (!value) {
        throw std::invalid_argument("SA-neg boundary data requires a nu_tilde value/flux callback");
    }
    if (diffusion_type == ScalarDiffusionBoundaryType::ROBIN && !is_finite_strict(robin_alpha)) {
        throw std::invalid_argument("SA-neg Robin alpha must be finite");
    }
}

double SANegTurbulenceBoundaryData::evaluate_diffusion_data(const Vec2& x) const {
    const double datum = value(x);
    if (!is_finite_strict(datum)) {
        throw std::invalid_argument("SA-neg boundary nu_tilde datum must be finite");
    }
    return datum;
}

double SANegTurbulenceBoundaryData::evaluate_inflow(const Vec2& x) const {
    double datum = 0.0;
    if (advective_inflow) {
        datum = advective_inflow(x);
    } else if (diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
        datum = value(x);
    } else {
        throw std::invalid_argument(
            "SA-neg boundary reached by inflow has no advective nu_tilde inflow data");
    }
    if (!is_finite_strict(datum)) {
        throw std::invalid_argument("SA-neg inflow nu_tilde must be finite");
    }
    return datum;
}

SANegTurbulenceBoundaryData SANegTurbulenceBoundaryData::wall() {
    SANegTurbulenceBoundaryData data;
    data.diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    data.value = [](const Vec2&) { return 0.0; };
    return data;
}

SANegTurbulenceBoundaryData SANegTurbulenceBoundaryData::farfield(double nu_tilde_inf) {
    SANegTurbulenceBoundaryData data;
    data.diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    data.value = [nu_tilde_inf](const Vec2&) { return nu_tilde_inf; };
    data.advective_inflow = data.value;
    return data;
}

SANegTurbulenceBoundaryData SANegTurbulenceBoundaryData::zero_flux(double nu_tilde_backflow) {
    SANegTurbulenceBoundaryData data;
    data.diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
    data.value = [](const Vec2&) { return 0.0; };
    data.advective_inflow = [nu_tilde_backflow](const Vec2&) { return nu_tilde_backflow; };
    return data;
}

// ---------------------------------------------------------------------------------------------
// Operator
// ---------------------------------------------------------------------------------------------

struct SANegCoupledResidualOperator::PointData {
    double density = 0.0;
    double nu_tilde = 0.0;
    Vec2 velocity{0.0, 0.0};
    Vec2 grad_u{0.0, 0.0};  ///< broken (stress, heat flux)
    Vec2 grad_v{0.0, 0.0};
    Vec2 grad_temperature{0.0, 0.0};
    double pressure = 0.0;
    Vec2 grad_nu_tilde{0.0, 0.0};  ///< broken (SIPG diffusion)
    /// QCR2000 normalized rotation O_xy from the point's MODEL (lifted) velocity gradient; frozen
    /// in turbulent_flux so that the stress stays linear in the passed (possibly jump) gradient.
    double qcr_o_xy = 0.0;
    SANegPointOutput model;
};

struct SANegCoupledResidualOperator::TurbulentFlux {
    DynVec F = DynVec(4);
    DynVec G = DynVec(4);
};

SANegCoupledResidualOperator::SANegCoupledResidualOperator(
    double gamma, double molecular_viscosity, double prandtl, double turbulent_prandtl,
    double penalty_prefactor, WallDistanceField wall_distance,
    SANegBoundaryProvider boundary_provider, double turbulent_flux_scale,
    double wall_distance_floor, SANegModel model)
    : gamma_(gamma), molecular_viscosity_(molecular_viscosity), prandtl_(prandtl),
      turbulent_prandtl_(turbulent_prandtl), penalty_prefactor_(penalty_prefactor),
      turbulent_flux_scale_(turbulent_flux_scale), wall_distance_(std::move(wall_distance)),
      boundary_provider_(std::move(boundary_provider)), wall_distance_floor_(wall_distance_floor),
      model_(std::move(model)),
      laminar_form_(gamma, molecular_viscosity, prandtl, penalty_prefactor) {
    require_positive(gamma_ - 1.0, "gamma-1");
    require_positive(molecular_viscosity_, "molecular viscosity");
    require_positive(prandtl_, "Prandtl number");
    require_positive(turbulent_prandtl_, "turbulent Prandtl number");
    require_positive(penalty_prefactor_, "penalty prefactor");
    if (!is_finite_strict(turbulent_flux_scale_) || turbulent_flux_scale_ < 0.0) {
        throw std::invalid_argument("SA-neg turbulent flux scale must be finite and non-negative");
    }
    if (!wall_distance_) {
        throw std::invalid_argument(
            "SA-neg coupled residual requires an explicit wall-distance field");
    }
    require_positive(wall_distance_floor_, "wall-distance floor");
}

void SANegCoupledResidualOperator::set_body_force_x(double body_force_x) {
    if (!is_finite_strict(body_force_x)) {
        throw std::invalid_argument("SA-neg body_force_x must be finite");
    }
    body_force_x_ = body_force_x;
}

void SANegCoupledResidualOperator::validate_state_shape(const DView2& state) {
    if (state.extent(1) != kSAVariables) {
        throw std::invalid_argument("SA-neg coupled residual state must have five variables");
    }
}

double SANegCoupledResidualOperator::floored_wall_distance(const Vec2& x) const {
    const double raw = wall_distance_(x);
    if (!is_finite_strict(raw) || raw < 0.0) {
        throw std::invalid_argument(
            "SA-neg wall-distance field must return finite, non-negative values");
    }
    if (raw < wall_distance_floor_) {
        wall_distance_floor_activations_->fetch_add(1, std::memory_order_relaxed);
        return wall_distance_floor_;
    }
    return raw;
}

SANegCoupledResidualOperator::PointData
SANegCoupledResidualOperator::evaluate_point(const DynVec& state, const GradUDyn& gradient,
                                             const Vec2& x,
                                             const ModelGradients* model_gradients) const {
    if (state.size() != kSAVariables || gradient.size() != kSAVariables) {
        throw std::invalid_argument("SA-neg point data requires a five-state and five gradients");
    }
    const double rho = state[SANegStateLayout::DENSITY];
    if (!is_finite_strict(rho) || rho <= 0.0) {
        throw std::invalid_argument("SA-neg coupled residual requires positive finite density");
    }
    const MeanGradients mean = mean_gradients(state, gradient, gamma_);
    const double pressure = (gamma_ - 1.0) * (state[SANegStateLayout::TOTAL_ENERGY] -
                                              0.5 * rho * dot(mean.velocity, mean.velocity));
    if (!is_finite_strict(pressure) || pressure <= 0.0) {
        throw std::invalid_argument("SA-neg coupled residual requires positive finite pressure");
    }
    const double nu_tilde = state[kNuT] / rho;  // no clipping (SA-neg)
    const Vec2 grad_rho = gradient[SANegStateLayout::DENSITY];
    const Vec2 grad_nu_tilde = (1.0 / rho) * (gradient[kNuT] - nu_tilde * grad_rho);

    // Model gradients: lifted at volume points if given, else broken.
    const Vec2 model_grad_u = model_gradients != nullptr ? model_gradients->grad_u : mean.grad_u;
    const Vec2 model_grad_v = model_gradients != nullptr ? model_gradients->grad_v : mean.grad_v;
    const Vec2 model_grad_rho = model_gradients != nullptr ? model_gradients->grad_rho : grad_rho;
    const Vec2 model_grad_nu =
        model_gradients != nullptr ? model_gradients->grad_nu_tilde : grad_nu_tilde;

    SANegPointInput input;
    input.rho = rho;
    input.nu_tilde = nu_tilde;
    input.mu = molecular_viscosity_;
    input.vorticity = std::abs(model_grad_v[0] - model_grad_u[1]);
    input.wall_distance = floored_wall_distance(x);
    input.grad_nu_tilde = {model_grad_nu[0], model_grad_nu[1]};
    input.grad_rho = {model_grad_rho[0], model_grad_rho[1]};
    const SANegVariants& variants = model_.variants();
    if (variants.compressibility_correction) {
        // SA-comp inputs (TMR "SA-comp"): du_i/dx_j du_i/dx_j from the model gradients, a^2.
        input.velocity_gradient_sq =
            dot(model_grad_u, model_grad_u) + dot(model_grad_v, model_grad_v);
        input.sound_speed_sq = gamma_ * pressure / rho;
    }

    PointData result;
    result.density = rho;
    result.nu_tilde = nu_tilde;
    result.velocity = mean.velocity;
    result.grad_u = mean.grad_u;
    result.grad_v = mean.grad_v;
    result.grad_temperature = mean.grad_temperature;
    result.pressure = pressure;
    result.grad_nu_tilde = grad_nu_tilde;
    if (variants.qcr2000) {
        result.qcr_o_xy = sa_qcr2000_rotation({model_grad_u[0], model_grad_u[1]},
                                              {model_grad_v[0], model_grad_v[1]});
    }
    result.model = model_.evaluate(input);
    return result;
}

SANegCoupledResidualOperator::TurbulentFlux
SANegCoupledResidualOperator::turbulent_flux(const PointData& point) const {
    return turbulent_flux(point, point.velocity, point.grad_u, point.grad_v, point.grad_temperature,
                          /*include_heat_flux=*/true);
}

SANegCoupledResidualOperator::TurbulentFlux SANegCoupledResidualOperator::turbulent_flux(
    const PointData& point, const Vec2& velocity, const Vec2& grad_u, const Vec2& grad_v,
    const Vec2& grad_temperature, bool include_heat_flux) const {
    // Copy of SSTCoupledResidualOperator::turbulent_flux: mu_t frozen at the point, linear in
    // the gradients (so jump gradients give G_t(U)(J (x) n)). kappa_t = cp mu_t / Pr_t.
    const double mu_t = turbulent_flux_scale_ * point.model.mu_t;
    const double lambda_t = -2.0 * mu_t / 3.0;
    const double divergence = grad_u[0] + grad_v[1];
    double tau_xx = 2.0 * mu_t * grad_u[0] + lambda_t * divergence;
    double tau_yy = 2.0 * mu_t * grad_v[1] + lambda_t * divergence;
    double tau_xy = mu_t * (grad_u[1] + grad_v[0]);
    if (model_.variants().qcr2000) {
        // TMR "SA-QCR2000" on the mu_t stress only; O frozen at the point (linear in grad).
        const SAStress2 qcr = sa_qcr2000_correct(SAStress2{tau_xx, tau_xy, tau_yy}, point.qcr_o_xy,
                                                 model_.constants().ccr1);
        tau_xx = qcr.xx;
        tau_xy = qcr.xy;
        tau_yy = qcr.yy;
    }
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
    return flux;
}

DView2 SANegCoupledResidualOperator::extract_mean(const DView2& state, int slot) const {
    validate_state_shape(state);
    DView2& mean = mean_scratch_.local()[slot];
    if (mean.extent(0) != state.extent(0) || mean.extent(1) != 4) {
        mean = DView2("sa_neg_mean_state", state.extent(0), 4);
    }
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    return mean;
}

DynVec
SANegCoupledResidualOperator::mean_ghost(const DynVec& state, const Vec2& normal, const Vec2& x,
                                         const std::shared_ptr<BoundaryConditionEuler>& bc) const {
    // Copy of SSTCoupledResidualOperator::mean_ghost.
    if (!bc) {
        throw std::invalid_argument(
            "SA-neg boundary residual requires a mean Euler boundary condition");
    }
    const Vec4 mean{state[0], state[1], state[2], state[3]};
    const Vec4 primitive = conserved_to_primitive(mean, gamma_);
    Vec4 ghost{};
    switch (bc->get_type()) {
    case BCTypeEuler::FAR_FIELD: {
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
    case BCTypeEuler::SUBSONIC_INFLOW_TOTAL:
        // Total-condition inflow (conditions.hpp); `normal` is the outward unit normal.
        ghost =
            primitive_to_conserved(subsonic_inflow_total_primitive(
                                       primitive, normal, bc->get_subsonic_inflow_total(), gamma_),
                                   gamma_);
        break;
    case BCTypeEuler::FAR_FIELD_RIEMANN: {
        // Characteristic far field (conditions.hpp); `normal` is the outward unit normal.
        const DynVec value = bc->evaluate(x);
        ghost = primitive_to_conserved(
            far_field_riemann_primitive(primitive, normal,
                                        Vec4{value[0], value[1], value[2], value[3]}, gamma_),
            gamma_);
        break;
    }
    case BCTypeEuler::PERIODIC:
        throw std::runtime_error("PERIODIC BC encountered in SA-neg boundary residual; periodic "
                                 "faces are interior faces");
    default:
        throw std::runtime_error("Unsupported mean boundary condition for SA-neg residual");
    }
    return DynVec{ghost[0], ghost[1], ghost[2], ghost[3]};
}

SANegTurbulenceBoundaryData SANegCoupledResidualOperator::boundary_data(int elem_id,
                                                                        int face_id) const {
    if (!boundary_provider_) {
        throw std::invalid_argument(
            "SA-neg coupled residual requires a turbulence boundary-data provider");
    }
    SANegTurbulenceBoundaryData data = boundary_provider_(elem_id, face_id);
    data.validate();
    return data;
}

// ---------------------------------------------------------------------------------------------
// BR2 liftings (copy-adaptation of SSTCoupledResidualOperator::prepare_residual)
// ---------------------------------------------------------------------------------------------

// ---------------------------------------------------------------------------------------------
// Artificial viscosity (Persson & Peraire 2006)
// ---------------------------------------------------------------------------------------------

void SANegCoupledResidualOperator::set_artificial_viscosity(
    const SANegArtificialViscosity& options) {
    if (!is_finite_strict(options.scale) || options.scale < 0.0) {
        throw std::invalid_argument("SA-neg AV scale must be finite and non-negative");
    }
    if (!is_finite_strict(options.s0_offset)) {
        throw std::invalid_argument("SA-neg AV s0_offset must be finite");
    }
    require_positive(options.kappa, "AV kappa");
    if (options.sensor_variable != 0 && options.sensor_variable != 1) {
        throw std::invalid_argument("SA-neg AV sensor_variable must be 0 (rho) or 1 (rho u)");
    }
    av_ = options;
    av_epsilon_.clear();
}

double SANegCoupledResidualOperator::element_av(int elem_id) const {
    if (av_.scale <= 0.0) {
        return 0.0;
    }
    if (elem_id < 0 || elem_id >= static_cast<int>(av_epsilon_.size())) {
        throw std::logic_error("SA-neg artificial viscosity: call prepare_residual first");
    }
    return av_epsilon_[elem_id];
}

void SANegCoupledResidualOperator::prepare_artificial_viscosity(const std::vector<DView2>& state,
                                                                const DGMesh& mesh) const {
    const int n_elem = mesh.get_n_elements();
    av_epsilon_.assign(static_cast<size_t>(n_elem), 0.0);
    const auto space = mesh.get_dg_space();
    const int p = space->get_order();
    if (p < 1) {
        return;
    }
    const int n_basis = space->get_basis()->get_n_basis();
    // Highest-degree modes: Dubiner (triangle, j outer, i <= p-j) -> i + j = p; tensor Legendre
    // (quad, idx = j (p+1) + i) -> max(i, j) = p. The basis is identified by its size.
    std::vector<char> top_mode(static_cast<size_t>(n_basis), 0);
    if (n_basis == (p + 1) * (p + 1)) {
        for (int j = 0; j <= p; ++j) {
            for (int i = 0; i <= p; ++i) {
                top_mode[static_cast<size_t>(j * (p + 1) + i)] = std::max(i, j) == p ? 1 : 0;
            }
        }
    } else if (n_basis == (p + 1) * (p + 2) / 2) {
        int idx = 0;
        for (int j = 0; j <= p; ++j) {
            for (int i = 0; i <= p - j; ++i) {
                top_mode[static_cast<size_t>(idx++)] = (i + j == p) ? 1 : 0;
            }
        }
    } else {
        throw std::invalid_argument("SA-neg AV: unrecognised modal basis size");
    }
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int n_quad = static_cast<int>(weights.extent(0));
    const int sensor = av_.sensor_variable;
    const double s0 = -(av_.s0_offset + 4.0 * std::log10(static_cast<double>(p)));
    const double kappa = av_.kappa;
    constexpr double kPi = 3.14159265358979323846;
    for (int e = 0; e < n_elem; ++e) {
        const auto& elem = mesh.get_element_data(e);
        const DView2& U = state[e];
        double high = 0.0;
        double total = 0.0;
        double area = 0.0;
        std::array<double, 4> mean{};
        for (int q = 0; q < n_quad; ++q) {
            const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
            double u = 0.0;
            double u_high = 0.0;
            std::array<double, 4> value{};
            for (int i = 0; i < n_basis; ++i) {
                const double term = phi(q, i) * U(i, sensor);
                u += term;
                if (top_mode[static_cast<size_t>(i)] != 0) {
                    u_high += term;
                }
                for (int v = 0; v < 4; ++v) {
                    value[v] += phi(q, i) * U(i, v);
                }
            }
            high += w * u_high * u_high;
            total += w * u * u;
            area += w;
            for (int v = 0; v < 4; ++v) {
                mean[v] += w * value[v];
            }
        }
        const double s = std::log10((high + 1.0e-30) / (total + 1.0e-30));
        double ramp = 0.0;
        if (s > s0 + kappa) {
            ramp = 1.0;
        } else if (s >= s0 - kappa) {
            ramp = 0.5 * (1.0 + std::sin(kPi * (s - s0) / (2.0 * kappa)));
        }
        if (ramp <= 0.0 || area <= 0.0) {
            continue;
        }
        const double rho = mean[0] / area;
        const double u = mean[1] / (area * rho);
        const double v = mean[2] / (area * rho);
        const double pressure = (gamma_ - 1.0) * (mean[3] / area - 0.5 * rho * (u * u + v * v));
        const double sound = std::sqrt(gamma_ * std::max(pressure, 0.0) / rho);
        const double lambda = std::sqrt(u * u + v * v) + sound;
        const double h = std::sqrt(area);
        av_epsilon_[static_cast<size_t>(e)] = av_.scale * (h / p) * lambda * ramp;
    }
}

void SANegCoupledResidualOperator::prepare_residual(const std::vector<DView2>& state,
                                                    const DGMesh& mesh) const {
    if (av_.scale > 0.0) {
        if (static_cast<int>(state.size()) != mesh.get_n_elements()) {
            throw std::invalid_argument("SA-neg prepare_residual: state element count mismatch");
        }
        prepare_artificial_viscosity(state, mesh);
    } else {
        av_epsilon_.clear();
    }
    if (!use_lifted_gradients_) {
        lift_.clear();
        return;
    }
    const auto space = mesh.get_dg_space();
    const int n_elem = mesh.get_n_elements();
    const int n_basis = space->get_basis()->get_n_basis();
    if (static_cast<int>(state.size()) != n_elem) {
        throw std::invalid_argument("SA-neg prepare_residual: state element count mismatch");
    }
    if (static_cast<int>(mass_inverse_.size()) != n_elem) {
        mass_inverse_.assign(n_elem, DView2());
        const DView1& weights = space->get_volume_quad()->weights;
        const DView2& phi = space->get_volume_basis_values();
        for (int e = 0; e < n_elem; ++e) {
            const auto& elem = mesh.get_element_data(e);
            std::vector<double> a(static_cast<size_t>(n_basis * n_basis), 0.0);
            for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
                const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
                for (int i = 0; i < n_basis; ++i) {
                    for (int j = 0; j < n_basis; ++j) {
                        a[i * n_basis + j] += w * phi(q, i) * phi(q, j);
                    }
                }
            }
            std::vector<double> inv(static_cast<size_t>(n_basis * n_basis), 0.0);
            for (int i = 0; i < n_basis; ++i) {
                inv[i * n_basis + i] = 1.0;
            }
            for (int c = 0; c < n_basis; ++c) {
                const double pivot = a[c * n_basis + c];
                for (int k = 0; k < n_basis; ++k) {
                    a[c * n_basis + k] /= pivot;
                    inv[c * n_basis + k] /= pivot;
                }
                for (int r = 0; r < n_basis; ++r) {
                    if (r == c) {
                        continue;
                    }
                    const double factor = a[r * n_basis + c];
                    for (int k = 0; k < n_basis; ++k) {
                        a[r * n_basis + k] -= factor * a[c * n_basis + k];
                        inv[r * n_basis + k] -= factor * inv[c * n_basis + k];
                    }
                }
            }
            DView2 m("sa_neg_lift_mass_inverse", n_basis, n_basis);
            for (int i = 0; i < n_basis; ++i) {
                for (int j = 0; j < n_basis; ++j) {
                    m(i, j) = inv[i * n_basis + j];
                }
            }
            mass_inverse_[e] = m;
        }
    }

    // b_i = -sum_f int_f (w_K - w_hat) phi_i n_K for w in {rho, rho u, rho v, rho nu_tilde};
    // w_hat = trace average on interior/periodic faces. On boundary faces: the laminar viscous
    // boundary state U_Gamma for rho, rho u, rho v; for rho nu_tilde, rho_Gamma nu_tilde_b on
    // DIRICHLET nu_tilde faces and the interior trace (no jump) on flux faces.
    std::vector<DView2> rhs(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        rhs[e] = DView2("sa_neg_lift_rhs", n_basis, kLiftColumns);
        Kokkos::deep_copy(rhs[e], 0.0);
    }
    const DView1& face_weights = space->get_face_quad()->weights;
    // Traces {rho, rho u, rho v, rho E, rho nu_tilde}.
    const auto trace_at = [](const DView2& coefficients, const DView2& phi, int q) {
        const int nb = static_cast<int>(coefficients.extent(0));
        std::array<double, 5> value{};
        for (int i = 0; i < nb; ++i) {
            for (int c = 0; c < 5; ++c) {
                value[c] += phi(q, i) * coefficients(i, c);
            }
        }
        return value;
    };
    const auto add_face = [&](int elem, const FaceData& fd, int q, int column, double jump_to_hat,
                              double weight) {
        const Vec2 normal = to_vec2(fd.normal);
        for (int i = 0; i < n_basis; ++i) {
            const double value = -weight * jump_to_hat * fd.phi(q, i);
            rhs[elem](i, column) += value * normal[0];
            rhs[elem](i, column + 1) += value * normal[1];
        }
    };
    for (const auto& face : mesh.get_interior_faces()) {
        const FaceData& fL = mesh.get_element_face_data(face.elem_L, face.face_L);
        const FaceData& fR = mesh.get_element_face_data(face.elem_R, face.face_R);
        const double length = scalar_of(fL.length);
        for (int q = 0; q < static_cast<int>(face_weights.extent(0)); ++q) {
            const int q_R = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
            const auto tL = trace_at(state[face.elem_L], fL.phi, q);
            const auto tR = trace_at(state[face.elem_R], fR.phi, q_R);
            const double weight = face_weights[q] * length * 0.5;
            for (int c = 0; c < 4; ++c) {
                const int col = kLiftedColumns[c];
                add_face(face.elem_L, fL, q, 2 * c, 0.5 * (tL[col] - tR[col]), weight);
                add_face(face.elem_R, fR, q_R, 2 * c, 0.5 * (tR[col] - tL[col]), weight);
            }
        }
    }
    for (const auto& [elem_id, face_id] : mesh.get_boundary_faces()) {
        const FaceData& fd = mesh.get_element_face_data(elem_id, face_id);
        const double length = scalar_of(fd.length);
        const SANegTurbulenceBoundaryData data = boundary_data(elem_id, face_id);
        const bool dirichlet = data.diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET;
        const auto mean_boundary = mesh.get_boundary_condition_euler(elem_id, face_id);
        for (int q = 0; q < static_cast<int>(face_weights.extent(0)); ++q) {
            const Vec2 x = row2(fd.quad_points, q);
            const auto t = trace_at(state[elem_id], fd.phi, q);
            const double weight = face_weights[q] * length * 0.5;
            const NavierStokesWeakFormulation::ViscousBoundaryState boundary =
                laminar_form_.viscous_boundary_state(DynVec{t[0], t[1], t[2], t[3]}, x,
                                                     mean_boundary, to_vec2(fd.normal));
            for (int c = 0; c < 3; ++c) {
                add_face(elem_id, fd, q, 2 * c, t[c] - boundary.state[c], weight);
            }
            if (dirichlet) {
                const double hat = boundary.state[0] * data.evaluate_diffusion_data(x);
                add_face(elem_id, fd, q, 6, t[kNuT] - hat, weight);
            }
        }
    }
    lift_.assign(n_elem, LiftCache{});
    for (int e = 0; e < n_elem; ++e) {
        LiftCache cache;
        cache.lift = DView2("sa_neg_lift", n_basis, kLiftColumns);
        cache.snapshot = DView2("sa_neg_lift_snapshot", n_basis, kSAVariables);
        for (int i = 0; i < n_basis; ++i) {
            for (int column = 0; column < kLiftColumns; ++column) {
                double value = 0.0;
                for (int j = 0; j < n_basis; ++j) {
                    value += mass_inverse_[e](i, j) * rhs[e](j, column);
                }
                cache.lift(i, column) = value;
            }
            for (int v = 0; v < kSAVariables; ++v) {
                cache.snapshot(i, v) = state[e](i, v);
            }
        }
        lift_[e] = cache;
    }
}

const SANegCoupledResidualOperator::LiftCache*
SANegCoupledResidualOperator::prepared_lift(int elem_id, const DView2& state,
                                            const char* caller) const {
    if (!use_lifted_gradients_) {
        return nullptr;
    }
    const int n_basis = static_cast<int>(state.extent(0));
    if (elem_id < 0 || elem_id >= static_cast<int>(lift_.size()) ||
        lift_[elem_id].snapshot.extent(0) != static_cast<size_t>(n_basis)) {
        throw std::logic_error(std::string("SA-neg lifted gradient: call prepare_residual(state, "
                                           "mesh) before ") +
                               caller);
    }
    const DView2& snapshot = lift_[elem_id].snapshot;
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < kSAVariables; ++v) {
            if (snapshot(i, v) != state(i, v)) {
                throw std::logic_error(
                    std::string("SA-neg lifted gradient: prepare_residual was called with another "
                                "state than ") +
                    caller + " receives");
            }
        }
    }
    return &lift_[elem_id];
}

SANegCoupledResidualOperator::ModelGradients
SANegCoupledResidualOperator::model_gradients_at(const LiftCache* cache, const DView2& state,
                                                 const DView2& phi, const DView2& dphi_dx,
                                                 int q) const {
    const int n_basis = static_cast<int>(state.extent(0));
    const bool lifted = cache != nullptr && cache->lift.extent(0) > 0;
    // G(w) = grad_h w + r(w) for w = rho, rho u, rho v, rho nu_tilde.
    std::array<double, 4> value{};
    std::array<Vec2, 4> grad{};
    for (int i = 0; i < n_basis; ++i) {
        const Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
        for (int c = 0; c < 4; ++c) {
            const int col = kLiftedColumns[c];
            value[c] += phi(q, i) * state(i, col);
            grad[c] += state(i, col) * grad_phi;
            if (lifted) {
                grad[c] += phi(q, i) * Vec2{cache->lift(i, 2 * c), cache->lift(i, 2 * c + 1)};
            }
        }
    }
    const double rho = value[0];
    ModelGradients result;
    result.grad_rho = grad[0];
    result.grad_u = (1.0 / rho) * (grad[1] - (value[1] / rho) * grad[0]);
    result.grad_v = (1.0 / rho) * (grad[2] - (value[2] / rho) * grad[0]);
    result.grad_nu_tilde = (1.0 / rho) * (grad[3] - (value[3] / rho) * grad[0]);
    return result;
}

// ---------------------------------------------------------------------------------------------
// Residual
// ---------------------------------------------------------------------------------------------

void SANegCoupledResidualOperator::reserve_thread_scratch(int n_basis, int n_vol_quad) const {
    mean_scratch_.for_each_slot([&](std::array<DView2, 2>& slots) {
        for (DView2& mean : slots) {
            reserve_view(mean, n_basis, 4);
        }
    });
    laminar_form_.reserve_thread_scratch(n_basis, 4, n_vol_quad);
}

DView2 SANegCoupledResidualOperator::volume_residual(int elem_id, const DView2& state,
                                                     const ElementData& elem_data,
                                                     std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    DView2 residual("sa_neg_coupled_volume_residual", state.extent(0), kSAVariables);
    volume_residual_into(elem_id, state, elem_data, dg_space, residual);
    return residual;
}

void SANegCoupledResidualOperator::volume_residual_into(int elem_id, const DView2& state,
                                                        const ElementData& elem_data,
                                                        const std::shared_ptr<DGSpace>& dg_space,
                                                        const DView2& residual) const {
    validate_state_shape(state);
    const int n_basis = static_cast<int>(state.extent(0));
    zero_in_place(residual);
    const DView2 mean = extract_mean(state);
    add_first_four(residual, laminar_form_.volume_residual(elem_id, mean, elem_data, dg_space));
    add_first_four(residual,
                   laminar_form_.viscous_volume_residual(elem_id, mean, elem_data, dg_space));
    if (body_force_x_ != 0.0) {
        DView2 residual_handle = residual;  // shallow handle: the helper takes a mutable ref
        add_constant_body_force_source(residual_handle, state, dg_space, elem_data, body_force_x_);
    }

    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const LiftCache* cache = prepared_lift(elem_id, state, "volume_residual");
    const double eps = element_av(elem_id);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(elem_data.quad_points_vol, q);
        const DynVec state_q = interpolate(state, phi, q);
        const GradUDyn& gradient_q = gradient(state, elem_data.dphi_dx_vol, q);
        const ModelGradients model_gradients =
            model_gradients_at(cache, state, phi, elem_data.dphi_dx_vol, q);
        const PointData point = evaluate_point(state_q, gradient_q, x, &model_gradients);
        const TurbulentFlux turbulent = turbulent_flux(point);
        const double D = point.model.diffusion_coefficient;
        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            const Vec2 grad_test = row2(elem_data.dphi_dx_vol, q * n_basis + i);
            const double test = phi(q, i);
            if (eps > 0.0) {
                for (int v = 0; v < kSAVariables; ++v) {
                    residual(i, v) -= weight * eps * dot(gradient_q[v], grad_test);
                }
            }
            for (int v = 1; v < 4; ++v) {
                residual(i, v) -=
                    weight * (grad_test[0] * turbulent.F[v] + grad_test[1] * turbulent.G[v]);
            }
            residual(i, kNuT) +=
                weight * (state_q[kNuT] * dot(point.velocity, grad_test) -
                          D * dot(point.grad_nu_tilde, grad_test) + point.model.source * test);
        }
    }
}

std::tuple<DView2, DView2> SANegCoupledResidualOperator::interior_face_residual(
    int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    validate_state_shape(state_L);
    DView2 residual_L("sa_neg_coupled_face_residual_L", state_L.extent(0), kSAVariables);
    DView2 residual_R("sa_neg_coupled_face_residual_R", state_L.extent(0), kSAVariables);
    interior_face_residual_into(elem_L, elem_R, state_L, state_R, face_data_L, face_data_R,
                                dg_space, permutation, residual_L, residual_R);
    return {residual_L, residual_R};
}

void SANegCoupledResidualOperator::interior_face_residual_into(
    int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R,
    const std::shared_ptr<DGSpace>& dg_space, const IView1& permutation, const DView2& residual_L,
    const DView2& residual_R) const {
    validate_state_shape(state_L);
    validate_state_shape(state_R);
    const int n_basis = static_cast<int>(state_L.extent(0));
    zero_in_place(residual_L);
    zero_in_place(residual_R);
    const DView2 mean_L = extract_mean(state_L);
    const DView2 mean_R = extract_mean(state_R, 1);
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
    const double h_mean =
        std::max(NavierStokesWeakFormulation::penalty_length_scale(face_data_L, face_data_R),
                 kMeshSizeFloor);
    const DView1& weights = dg_space->get_face_quad()->weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const int p = dg_space->get_order();
    const double theta = laminar_form_.get_symmetry_parameter();
    // Artificial viscosity: SIPG with eps_f = (eps_L + eps_R)/2 in the penalty.
    const double eps_L = element_av(elem_L);
    const double eps_R = element_av(elem_R);
    const bool av_active = eps_L > 0.0 || eps_R > 0.0;
    const double penalty_av =
        penalty_prefactor_ * (p + 1) * (p + 1) * 0.5 * (eps_L + eps_R) / std::min(h_L, h_R);

    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const int q_R = permutation.extent(0) > 0 ? permutation(q) : q;
        const DynVec U_L = interpolate(state_L, phi_L, q);
        const DynVec U_R = interpolate(state_R, phi_R, q_R);
        const PointData point_L = evaluate_point(
            U_L, gradient(state_L, face_data_L.dphi_dx_face, q), row2(face_data_L.quad_points, q));
        const PointData point_R =
            evaluate_point(U_R, gradient(state_R, face_data_R.dphi_dx_face, q_R, 1),
                           row2(face_data_R.quad_points, q_R));
        const TurbulentFlux turbulent_L = turbulent_flux(point_L);
        const TurbulentFlux turbulent_R = turbulent_flux(point_R);
        // Advection: continuity mass flux x upwinded nu_tilde (free-stream preserving).
        const double mass_flux =
            laminar_form_.rusanov_flux(first_four(U_L), first_four(U_R), normal)[0];
        const double flux_nu = mass_flux * (mass_flux >= 0.0 ? point_L.nu_tilde : point_R.nu_tilde);
        // SIPG diffusion of nu_tilde: penalty with the face-average D and min(h_perp).
        const double D_L = point_L.model.diffusion_coefficient;
        const double D_R = point_R.model.diffusion_coefficient;
        const double penalty_nu = penalty_prefactor_ * (p + 1) * (p + 1) *
                                  std::max(0.5 * (D_L + D_R), 0.0) / std::min(h_L, h_R);
        const double weight = weights[q] * face_length * 0.5;
        const double jump_nu = point_R.nu_tilde - point_L.nu_tilde;
        const double avg_flux_nu = 0.5 * (D_L * dot(point_L.grad_nu_tilde, normal) +
                                          D_R * dot(point_R.grad_nu_tilde, normal));
        const DynVec turbulent_flux_average = 0.5 * ((turbulent_L.F + turbulent_R.F) * normal[0] +
                                                     (turbulent_L.G + turbulent_R.G) * normal[1]);
        const GradUDyn& jump_n = jump_gradient_scratch(first_four(U_L) - first_four(U_R), normal);
        const MeanGradients jump_L = mean_gradients(U_L, jump_n, gamma_);
        const MeanGradients jump_R = mean_gradients(U_R, jump_n, gamma_);
        const TurbulentFlux GJ_L =
            turbulent_flux(point_L, point_L.velocity, jump_L.grad_u, jump_L.grad_v,
                           jump_L.grad_temperature, /*include_heat_flux=*/true);
        const TurbulentFlux GJ_R =
            turbulent_flux(point_R, point_R.velocity, jump_R.grad_u, jump_R.grad_v,
                           jump_R.grad_temperature, /*include_heat_flux=*/true);
        const double penalty_factor = penalty_prefactor_ * (p + 1) * (p + 1) / h_mean;
        const DynVec turbulent_penalty = (-0.5 * penalty_factor) * ((GJ_L.F + GJ_R.F) * normal[0] +
                                                                    (GJ_L.G + GJ_R.G) * normal[1]);

        for (int i = 0; i < n_basis; ++i) {
            const double v_L = phi_L(q, i);
            const double v_R = phi_R(q_R, i);
            const Vec2 grad_test_L = row2(face_data_L.dphi_dx_face, q * n_basis + i);
            const Vec2 grad_test_R = row2(face_data_R.dphi_dx_face, q_R * n_basis + i);
            const double test_flux_L = D_L * dot(grad_test_L, normal);
            const double test_flux_R = D_R * dot(grad_test_R, normal);
            for (int v = 1; v < 4; ++v) {
                residual_L(i, v) +=
                    weight * v_L * (turbulent_flux_average[v] + turbulent_penalty[v]);
                residual_R(i, v) -=
                    weight * v_R * (turbulent_flux_average[v] + turbulent_penalty[v]);
            }
            residual_L(i, kNuT) -= weight * v_L * flux_nu;
            residual_R(i, kNuT) += weight * v_R * flux_nu;
            residual_L(i, kNuT) += weight * (v_L * avg_flux_nu - 0.5 * test_flux_L * jump_nu -
                                             penalty_nu * v_L * (-jump_nu));
            residual_R(i, kNuT) += weight * (-v_R * avg_flux_nu - 0.5 * test_flux_R * jump_nu +
                                             penalty_nu * v_R * (-jump_nu));
        }
        if (av_active) {
            const GradUDyn& grad_L = gradient(state_L, face_data_L.dphi_dx_face, q);
            const GradUDyn& grad_R = gradient(state_R, face_data_R.dphi_dx_face, q_R, 1);
            for (int v = 0; v < kSAVariables; ++v) {
                const double jump = U_R[v] - U_L[v];
                const double avg_flux =
                    0.5 * (eps_L * dot(grad_L[v], normal) + eps_R * dot(grad_R[v], normal));
                for (int i = 0; i < n_basis; ++i) {
                    const double v_L = phi_L(q, i);
                    const double v_R = phi_R(q_R, i);
                    const double test_flux_L =
                        eps_L * dot(row2(face_data_L.dphi_dx_face, q * n_basis + i), normal);
                    const double test_flux_R =
                        eps_R * dot(row2(face_data_R.dphi_dx_face, q_R * n_basis + i), normal);
                    residual_L(i, v) +=
                        weight * (v_L * avg_flux - 0.5 * theta * test_flux_L * jump +
                                  penalty_av * v_L * jump);
                    residual_R(i, v) +=
                        weight * (-v_R * avg_flux - 0.5 * theta * test_flux_R * jump -
                                  penalty_av * v_R * jump);
                }
            }
        }
        if (theta != 0.0) {
            add_adjoint_consistency_term(residual_L, face_data_L.dphi_dx_face, q, n_basis,
                                         0.5 * theta * weight, GJ_L.F, GJ_L.G, 1, 4);
            add_adjoint_consistency_term(residual_R, face_data_R.dphi_dx_face, q_R, n_basis,
                                         0.5 * theta * weight, GJ_R.F, GJ_R.G, 1, 4);
        }
    }
}

DView2 SANegCoupledResidualOperator::boundary_face_residual(
    int elem_id, int face_id, const DView2& state, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> mean_boundary,
    std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    DView2 residual("sa_neg_coupled_boundary_residual", state.extent(0), kSAVariables);
    boundary_face_residual_into(elem_id, face_id, state, face_data, mean_boundary, dg_space,
                                residual);
    return residual;
}

void SANegCoupledResidualOperator::boundary_face_residual_into(
    int elem_id, int face_id, const DView2& state, const FaceData& face_data,
    const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
    const std::shared_ptr<DGSpace>& dg_space, const DView2& residual) const {
    validate_state_shape(state);
    if (!mean_boundary) {
        throw std::invalid_argument(
            "SA-neg boundary residual requires a mean Euler boundary condition");
    }
    const SANegTurbulenceBoundaryData turbulence_boundary = boundary_data(elem_id, face_id);
    const int n_basis = static_cast<int>(state.extent(0));
    zero_in_place(residual);
    const DView2 mean = extract_mean(state);
    add_first_four(residual, laminar_form_.boundary_face_residual(elem_id, mean, face_data,
                                                                  mean_boundary, dg_space));
    add_first_four(residual, laminar_form_.viscous_boundary_face_residual(elem_id, mean, face_data,
                                                                          mean_boundary, dg_space));

    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = scalar_of(face_data.length);
    const double h = std::max(scalar_of(face_data.h_perp), kMeshSizeFloor);
    const double h_mean =
        std::max(NavierStokesWeakFormulation::penalty_length_scale(face_data), kMeshSizeFloor);
    const int p = dg_space->get_order();
    const double theta = laminar_form_.get_symmetry_parameter();
    const DView1& weights = dg_space->get_face_quad()->weights;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(face_data.quad_points, q);
        const DynVec U_L = interpolate(state, face_data.phi, q);
        const GradUDyn& gradient_L = gradient(state, face_data.dphi_dx_face, q);
        const PointData point = evaluate_point(U_L, gradient_L, x);
        // Mean-flow turbulent terms: identical to SSTCoupledResidualOperator (laminar viscous
        // boundary state U_b, mu_t frozen at the interior trace; no turbulent heat flux at an
        // adiabatic wall).
        const NavierStokesWeakFormulation::ViscousBoundaryState boundary =
            laminar_form_.viscous_boundary_state(first_four(U_L), x, mean_boundary, normal);
        const DynVec& U_b = boundary.state;
        const MeanGradients boundary_gradients = mean_gradients(U_b, gradient_L, gamma_);
        const TurbulentFlux turbulent = turbulent_flux(
            point, boundary_gradients.velocity, boundary_gradients.grad_u,
            boundary_gradients.grad_v, boundary_gradients.grad_temperature, boundary.heat_flux);
        const DynVec mean_R = mean_ghost(U_L, normal, x, mean_boundary);
        // Upwind the scalar advective flux consistently with the continuity equation's numerical
        // mass flux (Rusanov continuity flux). On a symmetry/slip wall the exact continuity mass
        // flux is zero, so keep the interior trace to avoid roundoff-sign flips on oblique walls.
        const double mass_flux = laminar_form_.rusanov_flux(first_four(U_L), mean_R, normal)[0];
        const bool interior_upwind =
            mass_flux >= 0.0 || mean_boundary->get_type() == BCTypeEuler::SLIP_WALL;
        const double flux_nu =
            mass_flux * (interior_upwind ? point.nu_tilde : turbulence_boundary.evaluate_inflow(x));
        const double D = point.model.diffusion_coefficient;
        const double penalty_nu = penalty_prefactor_ * (p + 1) * (p + 1) * std::max(D, 0.0) / h;
        const GradUDyn& jump_n = jump_gradient_scratch(first_four(U_L) - U_b, normal);
        const MeanGradients jump = mean_gradients(U_b, jump_n, gamma_);
        const TurbulentFlux GJ = turbulent_flux(point, jump.velocity, jump.grad_u, jump.grad_v,
                                                jump.grad_temperature, boundary.heat_flux);
        const DynVec turbulent_penalty = (-penalty_prefactor_ * (p + 1) * (p + 1) / h_mean) *
                                         (GJ.F * normal[0] + GJ.G * normal[1]);
        const double weight = weights[q] * face_length * 0.5;
        if (theta != 0.0) {
            add_adjoint_consistency_term(residual, face_data.dphi_dx_face, q, n_basis,
                                         theta * weight, GJ.F, GJ.G, 1, 4);
        }
        const double datum = turbulence_boundary.evaluate_diffusion_data(x);

        std::array<double, 4> turb_flux_n{};
        for (int variable = 1; variable < 4; ++variable) {
            turb_flux_n[variable] = turbulent.F[variable] * normal[0] +
                                    turbulent.G[variable] * normal[1] + turbulent_penalty[variable];
        }
        if (mean_boundary->get_type() == BCTypeEuler::SLIP_WALL) {
            // Symmetry / free-slip: zero tangential turbulent shear and zero turbulent energy flux.
            const double normal_traction = turb_flux_n[1] * normal[0] + turb_flux_n[2] * normal[1];
            turb_flux_n[1] = normal_traction * normal[0];
            turb_flux_n[2] = normal_traction * normal[1];
            turb_flux_n[3] = 0.0;
        }

        for (int i = 0; i < n_basis; ++i) {
            const double v = face_data.phi(q, i);
            const Vec2 grad_test = row2(face_data.dphi_dx_face, q * n_basis + i);
            const double test_flux = D * dot(grad_test, normal);
            for (int variable = 1; variable < 4; ++variable) {
                residual(i, variable) += weight * v * turb_flux_n[variable];
            }
            residual(i, kNuT) -= weight * v * flux_nu;
            switch (turbulence_boundary.diffusion_type) {
            case ScalarDiffusionBoundaryType::DIRICHLET:
                residual(i, kNuT) += weight * (v * D * dot(point.grad_nu_tilde, normal) +
                                               test_flux * (point.nu_tilde - datum) -
                                               penalty_nu * v * (point.nu_tilde - datum));
                break;
            case ScalarDiffusionBoundaryType::NEUMANN:
                residual(i, kNuT) += weight * datum * v;
                break;
            case ScalarDiffusionBoundaryType::ROBIN:
                residual(i, kNuT) +=
                    weight * (-turbulence_boundary.robin_alpha * v * point.nu_tilde + datum * v);
                break;
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Diagnostics, point-implicit diagonal, stability rate
// ---------------------------------------------------------------------------------------------

SANegCoupledResidualOperator::PointDiagnostics SANegCoupledResidualOperator::point_diagnostics(
    int elem_id, const DView2& state, const ElementData& elem_data,
    const std::shared_ptr<DGSpace>& dg_space, int q) const {
    validate_state_shape(state);
    const DView2& phi = dg_space->get_volume_basis_values();
    const LiftCache* cache = prepared_lift(elem_id, state, "point_diagnostics");
    const ModelGradients model_gradients =
        model_gradients_at(cache, state, phi, elem_data.dphi_dx_vol, q);
    const PointData point =
        evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                       row2(elem_data.quad_points_vol, q), &model_gradients);
    const double mu_t = turbulent_flux_scale_ * point.model.mu_t;
    PointDiagnostics data;
    data.density = point.density;
    data.velocity_x = point.velocity[0];
    data.velocity_y = point.velocity[1];
    data.nu_tilde = point.nu_tilde;
    data.turbulent_viscosity = mu_t;
    data.chi = point.model.chi;
    data.du_dy = point.grad_u[1];
    data.total_shear_xy = (molecular_viscosity_ + mu_t) * (point.grad_u[1] + point.grad_v[0]);
    data.production = point.model.production;
    data.destruction = point.model.destruction;
    return data;
}

SANegCoupledResidualOperator::WallMomentumFluxDiagnostic
SANegCoupledResidualOperator::compute_wall_momentum_flux_diagnostic(
    int elem_id, const DView2& state, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> mean_boundary,
    std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    if (!mean_boundary || mean_boundary->get_type() != BCTypeEuler::NO_SLIP_WALL) {
        return {};
    }
    const DView2 mean = extract_mean(state);
    const auto [laminar_consistency, laminar_penalty] =
        laminar_form_.compute_wall_momentum_flux_diagnostic(elem_id, mean, face_data, mean_boundary,
                                                            dg_space);
    const auto convective = laminar_form_.compute_wall_convective_momentum_flux_diagnostic(
        mean, face_data, mean_boundary, dg_space);
    const int p = dg_space->get_order();
    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = scalar_of(face_data.length);
    const double h_mean =
        std::max(NavierStokesWeakFormulation::penalty_length_scale(face_data), kMeshSizeFloor);
    const DView1& weights = dg_space->get_face_quad()->weights;
    double turbulent_consistency = 0.0;
    double turbulent_penalty = 0.0;
    double sum_weight = 0.0;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(face_data.quad_points, q);
        const DynVec state_q = interpolate(state, face_data.phi, q);
        const GradUDyn& gradient_q = gradient(state, face_data.dphi_dx_face, q);
        const PointData point = evaluate_point(state_q, gradient_q, x);
        const NavierStokesWeakFormulation::ViscousBoundaryState boundary =
            laminar_form_.viscous_boundary_state(first_four(state_q), x, mean_boundary, normal);
        const MeanGradients boundary_gradients = mean_gradients(boundary.state, gradient_q, gamma_);
        const TurbulentFlux physical = turbulent_flux(
            point, boundary_gradients.velocity, boundary_gradients.grad_u,
            boundary_gradients.grad_v, boundary_gradients.grad_temperature, boundary.heat_flux);
        const GradUDyn& jump_n =
            jump_gradient_scratch(first_four(state_q) - boundary.state, normal);
        const MeanGradients jump = mean_gradients(boundary.state, jump_n, gamma_);
        const TurbulentFlux GJ = turbulent_flux(point, jump.velocity, jump.grad_u, jump.grad_v,
                                                jump.grad_temperature, boundary.heat_flux);
        const DynVec penalty = (-penalty_prefactor_ * (p + 1) * (p + 1) / h_mean) *
                               (GJ.F * normal[0] + GJ.G * normal[1]);
        const double weight = weights[q] * face_length * 0.5;
        turbulent_consistency += weight * (physical.F[1] * normal[0] + physical.G[1] * normal[1]);
        turbulent_penalty += weight * penalty[1];
        sum_weight += weight;
    }
    if (sum_weight <= 0.0) {
        return {laminar_consistency, laminar_penalty,    0.0, 0.0,
                convective.shear,    convective.pressure};
    }
    return {laminar_consistency,
            laminar_penalty,
            turbulent_consistency / sum_weight,
            turbulent_penalty / sum_weight,
            convective.shear,
            convective.pressure};
}

DynVec SANegCoupledResidualOperator::source_jacobian_diag(int elem_id, const DView2& state,
                                                          const ElementData& elem_data,
                                                          std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    if (!dg_space) {
        throw std::invalid_argument("SA-neg source Jacobian requires a DG space");
    }
    DynVec jacobian(kSAVariables);
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const LiftCache* cache = prepared_lift(elem_id, state, "source_jacobian_diag");
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const ModelGradients model_gradients =
            model_gradients_at(cache, state, phi, elem_data.dphi_dx_vol, q);
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q), &model_gradients);
        // Destruction ~ (rho nu_tilde)^2 / (rho d^2): d/d(rho nu_tilde) ~ -2 destruction/(rho nu).
        const double rho_nu = point.density * point.nu_tilde;
        if (std::abs(rho_nu) > 1.0e-300) {
            const double rate = -2.0 * std::abs(point.model.destruction) / std::abs(rho_nu);
            jacobian[kNuT] = std::min(jacobian[kNuT], rate);
        }
    }
    return jacobian;
}

double SANegCoupledResidualOperator::local_stability_rate(int elem_id, const DView2& state,
                                                          const ElementData& elem_data,
                                                          std::shared_ptr<DGSpace> dg_space,
                                                          double h_elem) const {
    validate_state_shape(state);
    if (!dg_space) {
        throw std::invalid_argument("SA-neg stability rate requires a DG space");
    }
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(phi.extent(0));
    const int p = dg_space->get_order();
    double max_wave_speed = 0.0;
    double max_nu = 0.0;
    double max_source_rate = 0.0;
    const LiftCache* cache = prepared_lift(elem_id, state, "local_stability_rate");
    // AV acts on the conserved variables directly: its diffusivity is eps itself.
    max_nu = std::max(max_nu, element_av(elem_id));
    for (int q = 0; q < n_quad; ++q) {
        const ModelGradients model_gradients =
            model_gradients_at(cache, state, phi, elem_data.dphi_dx_vol, q);
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q), &model_gradients);
        const double rho = point.density;
        const double sound_speed = std::sqrt(gamma_ * point.pressure / rho);
        max_wave_speed = std::max(max_wave_speed, norm(point.velocity) + sound_speed);
        const double mu = molecular_viscosity_;
        const double mu_t = turbulent_flux_scale_ * point.model.mu_t;
        const double nu_momentum = (4.0 / 3.0) * (mu + mu_t) / rho;
        const double nu_energy = gamma_ * (mu / prandtl_ + mu_t / turbulent_prandtl_) / rho;
        const double nu_sa = std::abs(point.model.diffusion_coefficient) / rho;
        max_nu = std::max({max_nu, nu_momentum, nu_energy, nu_sa});
        const double rho_nu = rho * point.nu_tilde;
        if (std::abs(rho_nu) > 1.0e-300) {
            max_source_rate = std::max(max_source_rate,
                                       2.0 * std::abs(point.model.destruction) / std::abs(rho_nu));
        }
    }
    const double h = std::max(h_elem, kMeshSizeFloor);
    const double p1 = p + 1.0;
    constexpr double kSpatialDimension = 2.0;
    const double advective_rate = (2.0 * p + 1.0) * max_wave_speed / h;
    const double viscous_rate = kSpatialDimension * std::max(penalty_prefactor_, 1.0) * p1 * p1 *
                                p1 * p1 * max_nu / (h * h);
    return advective_rate + viscous_rate + max_source_rate;
}

}  // namespace dgfem
