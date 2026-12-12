/**
 * @file sa_neg_coupled_residual.cpp
 * @brief Five-state coupled SA-neg residual operator. The mean-flow parts are a copy-adaptation
 *        of sst_coupled_residual.cpp (kept in sync by hand; SST files are not modified).
 */

#include "dgfem/turbulence/sa_neg_coupled_residual.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/element_adjacency.hpp"
#include "dgfem/solver/first_error.hpp"
#include "dgfem/weak_forms/body_force_source.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"
#include "dgfem/weak_forms/sipg_adjoint.hpp"

#include <cmath>
#include <cstring>

#include <algorithm>
#include <limits>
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

constexpr std::uint8_t kSALiftBitRho = 1u << 0;
constexpr std::uint8_t kSALiftBitRhoU = 1u << 1;
constexpr std::uint8_t kSALiftBitRhoV = 1u << 2;
constexpr std::uint8_t kSALiftBitNuT = 1u << 3;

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

void interpolate_and_gradient(const DView2& coefficients, const DView2& phi, const DView2& dphi_dx,
                              int q, DynVec& state_out, GradUDyn& grad_out) {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const int n_basis = static_cast<int>(coefficients.extent(0));
    const int n_vars = static_cast<int>(coefficients.extent(1));
    if (n_vars == kSAVariables && coefficients.span_is_contiguous() && phi.span_is_contiguous() &&
        dphi_dx.span_is_contiguous()) {
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0;
        double gx0 = 0.0, gx1 = 0.0, gx2 = 0.0, gx3 = 0.0, gx4 = 0.0;
        double gy0 = 0.0, gy1 = 0.0, gy2 = 0.0, gy3 = 0.0, gy4 = 0.0;
        const double* __restrict__ c_ptr = coefficients.data();
        const double* __restrict__ phi_q = phi.data() + static_cast<size_t>(q) * n_basis;
        const double* __restrict__ dp_q = dphi_dx.data() + static_cast<size_t>(q) * n_basis * 2;
        for (int i = 0; i < n_basis; ++i) {
            const double p = phi_q[i];
            const double gx = dp_q[2 * i];
            const double gy = dp_q[2 * i + 1];
            const double* __restrict__ ci = c_ptr + i * kSAVariables;
            const double c0 = ci[0], c1 = ci[1], c2 = ci[2], c3 = ci[3], c4 = ci[4];
            s0 += p * c0;
            s1 += p * c1;
            s2 += p * c2;
            s3 += p * c3;
            s4 += p * c4;
            gx0 += c0 * gx;
            gy0 += c0 * gy;
            gx1 += c1 * gx;
            gy1 += c1 * gy;
            gx2 += c2 * gx;
            gy2 += c2 * gy;
            gx3 += c3 * gx;
            gy3 += c3 * gy;
            gx4 += c4 * gx;
            gy4 += c4 * gy;
        }
        if (state_out.size() != kSAVariables) {
            state_out = DynVec(kSAVariables);
        }
        state_out[0] = s0;
        state_out[1] = s1;
        state_out[2] = s2;
        state_out[3] = s3;
        state_out[4] = s4;
        grad_out.resize(kSAVariables);
        Vec2* __restrict__ go = grad_out.data();
        go[0] = {gx0, gy0};
        go[1] = {gx1, gy1};
        go[2] = {gx2, gy2};
        go[3] = {gx3, gy3};
        go[4] = {gx4, gy4};
        return;
    }
    state_out = DynVec(n_vars);
    grad_out.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
    for (int i = 0; i < n_basis; ++i) {
        const double phi_qi = phi(q, i);
        const Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
        for (int v = 0; v < n_vars; ++v) {
            const double u_iv = coefficients(i, v);
            state_out[v] += phi_qi * u_iv;
            grad_out[v] += u_iv * grad_phi;
        }
    }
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
    double F[4] = {};
    double G[4] = {};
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
    ++settings_generation_;
}

void SANegCoupledResidualOperator::validate_state_shape(const DView2& state) {
    if (state.extent(1) != kSAVariables) {
        throw std::invalid_argument("SA-neg coupled residual state must have five variables");
    }
}

std::size_t
SANegCoupledResidualOperator::PointKeyHash::operator()(const PointKey& key) const noexcept {
    const std::uint64_t h = key[0] * 0x9E3779B97F4A7C15ULL ^
                            (key[1] + 0x632BE59BD9B4E019ULL + (key[0] << 6) + (key[0] >> 2));
    return static_cast<std::size_t>(h ^ (h >> 29));
}

SANegCoupledResidualOperator::PointKey SANegCoupledResidualOperator::point_key(const Vec2& x) {
    PointKey key{};
    std::memcpy(&key[0], &x[0], sizeof(double));
    std::memcpy(&key[1], &x[1], sizeof(double));
    return key;
}

void SANegCoupledResidualOperator::cache_wall_distances(const DGMesh& mesh) const {
    // SERIAL: cache raw wall distances in flat (elem, q) and (elem, face, q) arrays for O(1)
    // lookup in the hot residual loops, plus the coordinate hash table for standalone calls.
    if (wall_distance_generation_ == mesh.generation() || !wall_distance_) {
        return;
    }
    wall_distance_cache_.clear();
    const auto lookup_or_eval = [&](const Vec2& x) {
        const PointKey key = point_key(x);
        const auto it = wall_distance_cache_.find(key);
        if (it != wall_distance_cache_.end()) {
            return it->second;
        }
        const double d = wall_distance_(x);
        wall_distance_cache_.emplace(key, d);
        return d;
    };
    const auto space = mesh.get_dg_space();
    const int n_elem = mesh.get_n_elements();
    const int n_vq = static_cast<int>(space->get_volume_quad()->weights.extent(0));
    const int n_fq = static_cast<int>(space->get_face_quad()->weights.extent(0));
    int max_faces = 0;
    for (const auto& face : mesh.get_interior_faces()) {
        max_faces = std::max(max_faces, std::max(face.face_L, face.face_R) + 1);
    }
    for (const auto& [e, f] : mesh.get_boundary_faces()) {
        (void)e;
        max_faces = std::max(max_faces, f + 1);
    }
    n_elem_cached_ = n_elem;
    n_vol_quad_cached_ = n_vq;
    n_face_quad_cached_ = n_fq;
    max_faces_cached_ = max_faces;
    vol_elem_ptrs_.assign(static_cast<size_t>(n_elem), nullptr);
    vol_wall_dist_.assign(static_cast<size_t>(n_elem) * n_vq, 0.0);
    face_data_ptrs_.assign(static_cast<size_t>(n_elem) * max_faces, nullptr);
    face_wall_dist_.assign(static_cast<size_t>(n_elem) * max_faces * n_fq, 0.0);

    for (int e = 0; e < n_elem; ++e) {
        const auto& elem = mesh.get_element_data(e);
        vol_elem_ptrs_[static_cast<size_t>(e)] = &elem;
        for (int q = 0; q < n_vq; ++q) {
            vol_wall_dist_[static_cast<size_t>(e) * n_vq + q] =
                lookup_or_eval(row2(elem.quad_points_vol, q));
        }
    }
    const auto add_face = [&](int e, int f) {
        const FaceData& fd = mesh.get_element_face_data(e, f);
        const size_t slot = static_cast<size_t>(e) * max_faces + f;
        face_data_ptrs_[slot] = &fd;
        for (int q = 0; q < n_fq; ++q) {
            face_wall_dist_[slot * n_fq + q] = lookup_or_eval(row2(fd.quad_points, q));
        }
    };
    for (const auto& face : mesh.get_interior_faces()) {
        add_face(face.elem_L, face.face_L);
        add_face(face.elem_R, face.face_R);
    }
    for (const auto& [e, f] : mesh.get_boundary_faces()) {
        add_face(e, f);
    }
    wall_distance_generation_ = mesh.generation();
}

const double*
SANegCoupledResidualOperator::find_cached_face_wall_dist(int elem_id,
                                                         const FaceData& face_data) const noexcept {
    if (elem_id < 0 || elem_id >= n_elem_cached_ || max_faces_cached_ <= 0) {
        return nullptr;
    }
    const size_t base = static_cast<size_t>(elem_id) * max_faces_cached_;
    for (int f = 0; f < max_faces_cached_; ++f) {
        if (face_data_ptrs_[base + f] == &face_data) {
            return face_wall_dist_.data() + (base + f) * n_face_quad_cached_;
        }
    }
    return nullptr;
}

double SANegCoupledResidualOperator::floored_wall_distance_from_raw(double raw) const {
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

double SANegCoupledResidualOperator::floored_wall_distance(const Vec2& x) const {
    double raw = 0.0;
    const auto cached = wall_distance_cache_.find(point_key(x));
    if (cached != wall_distance_cache_.end()) {
        raw = cached->second;
    } else {
        raw = wall_distance_(x);
    }
    return floored_wall_distance_from_raw(raw);
}

SANegCoupledResidualOperator::PointData
SANegCoupledResidualOperator::evaluate_point(const DynVec& state, const GradUDyn& gradient,
                                             const Vec2& x, const ModelGradients* model_gradients,
                                             const double* precomputed_raw_wall_dist) const {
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
    input.wall_distance = precomputed_raw_wall_dist != nullptr
                              ? floored_wall_distance_from_raw(*precomputed_raw_wall_dist)
                              : floored_wall_distance(x);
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

SANegCoupledResidualOperator::PointData
SANegCoupledResidualOperator::evaluate_face_point(const DynVec& state,
                                                  const GradUDyn& gradient) const {
    if (state.size() != kSAVariables || gradient.size() != kSAVariables) {
        throw std::invalid_argument(
            "SA-neg coupled point data requires a five-state and five gradients");
    }
    for (int v = 0; v < kSAVariables; ++v) {
        if (!is_finite_strict(state[v])) {
            throw NonPhysicalStateError("SA-neg state contains a non-finite value");
        }
    }
    const double rho = state[0];
    if (!(rho > 0.0)) {
        throw NonPhysicalStateError("SA-neg density must be positive");
    }
    const MeanGradients mean = mean_gradients(state, gradient, gamma_);
    const double pressure =
        (gamma_ - 1.0) *
        (state[3] -
         0.5 * rho * (mean.velocity[0] * mean.velocity[0] + mean.velocity[1] * mean.velocity[1]));
    if (!is_finite_strict(pressure) || !(pressure > 0.0)) {
        throw NonPhysicalStateError("SA-neg pressure must be positive");
    }
    const double nu_tilde = state[kNuT] / rho;
    const Vec2 grad_rho = gradient[0];
    const Vec2 grad_nu_tilde = (gradient[kNuT] - nu_tilde * grad_rho) * (1.0 / rho);

    const SANegFaceCoefficients fc =
        model_.evaluate_face_coefficients(rho, nu_tilde, molecular_viscosity_);

    PointData result;
    result.density = rho;
    result.nu_tilde = nu_tilde;
    result.velocity = mean.velocity;
    result.grad_u = mean.grad_u;
    result.grad_v = mean.grad_v;
    result.grad_temperature = mean.grad_temperature;
    result.pressure = pressure;
    result.grad_nu_tilde = grad_nu_tilde;
    if (model_.variants().qcr2000) {
        result.qcr_o_xy =
            sa_qcr2000_rotation({mean.grad_u[0], mean.grad_u[1]}, {mean.grad_v[0], mean.grad_v[1]});
    }
    result.model.chi = fc.chi;
    result.model.mu_t = fc.mu_t;
    result.model.diffusion_coefficient = fc.diffusion_coefficient;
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
    ++settings_generation_;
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

void SANegCoupledResidualOperator::compute_av_for_elements(const std::vector<DView2>& state,
                                                           const DGMesh& mesh,
                                                           const std::vector<int>& elements) const {
    const auto space = mesh.get_dg_space();
    const int p = space->get_order();
    if (p < 1) {
        for (int e : elements) {
            av_epsilon_[static_cast<size_t>(e)] = 0.0;
        }
        return;
    }
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int n_quad = static_cast<int>(weights.extent(0));
    const int sensor = av_.sensor_variable;
    const double s0 = -(av_.s0_offset + 4.0 * std::log10(static_cast<double>(p)));
    const double kappa = av_.kappa;
    constexpr double kPi = 3.14159265358979323846;
    Kokkos::parallel_for("sa_neg_av", elements.size(), [&](const std::size_t idx) {
        const int e = elements[idx];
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
                const double phi_qi = phi(q, i);
                const double term = phi_qi * U(i, sensor);
                u += term;
                if (av_top_mode_[static_cast<size_t>(i)] != 0) {
                    u_high += term;
                }
                for (int v = 0; v < 4; ++v) {
                    value[v] += phi_qi * U(i, v);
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
            av_epsilon_[static_cast<size_t>(e)] = 0.0;
            return;
        }
        const double rho = mean[0] / area;
        const double u = mean[1] / (area * rho);
        const double v = mean[2] / (area * rho);
        const double pressure = (gamma_ - 1.0) * (mean[3] / area - 0.5 * rho * (u * u + v * v));
        const double sound = std::sqrt(gamma_ * std::max(pressure, 0.0) / rho);
        const double lambda = std::sqrt(u * u + v * v) + sound;
        const double h = std::sqrt(area);
        av_epsilon_[static_cast<size_t>(e)] = av_.scale * (h / p) * lambda * ramp;
    });
}

void SANegCoupledResidualOperator::prepare_artificial_viscosity(const std::vector<DView2>& state,
                                                                const DGMesh& mesh) const {
    const int n_elem = mesh.get_n_elements();
    av_epsilon_.assign(static_cast<size_t>(n_elem), 0.0);
    const auto space = mesh.get_dg_space();
    const int p = space->get_order();
    if (p < 1) {
        av_top_mode_.clear();
        av_generation_ = mesh.generation();
        av_settings_generation_ = settings_generation_;
        return;
    }
    const int n_basis = space->get_basis()->get_n_basis();
    // Highest-degree modes: Dubiner (triangle, j outer, i <= p-j) -> i + j = p; tensor Legendre
    // (quad, idx = j (p+1) + i) -> max(i, j) = p. The basis is identified by its size.
    av_top_mode_.assign(static_cast<size_t>(n_basis), 0);
    if (n_basis == (p + 1) * (p + 1)) {
        for (int j = 0; j <= p; ++j) {
            for (int i = 0; i <= p; ++i) {
                av_top_mode_[static_cast<size_t>(j * (p + 1) + i)] = std::max(i, j) == p ? 1 : 0;
            }
        }
    } else if (n_basis == (p + 1) * (p + 2) / 2) {
        int idx = 0;
        for (int j = 0; j <= p; ++j) {
            for (int i = 0; i <= p - j; ++i) {
                av_top_mode_[static_cast<size_t>(idx++)] = (i + j == p) ? 1 : 0;
            }
        }
    } else {
        throw std::invalid_argument("SA-neg AV: unrecognised modal basis size");
    }
    if (static_cast<int>(all_elements_.size()) != n_elem) {
        all_elements_.resize(static_cast<size_t>(n_elem));
        for (int e = 0; e < n_elem; ++e) {
            all_elements_[static_cast<size_t>(e)] = e;
        }
    }
    compute_av_for_elements(state, mesh, all_elements_);
    av_generation_ = mesh.generation();
    av_settings_generation_ = settings_generation_;
}

void SANegCoupledResidualOperator::build_element_face_lists(const DGMesh& mesh) const {
    const int n_elem = mesh.get_n_elements();
    if (face_lists_generation_ == mesh.generation() &&
        static_cast<int>(element_interior_faces_.size()) == n_elem) {
        return;
    }
    element_interior_faces_.assign(static_cast<size_t>(n_elem), {});
    element_boundary_faces_.assign(static_cast<size_t>(n_elem), {});
    elem_has_coupled_vel_bface_.assign(static_cast<size_t>(n_elem), 0);
    elem_has_noslip_bface_.assign(static_cast<size_t>(n_elem), 0);
    elem_has_dirichlet_bface_.assign(static_cast<size_t>(n_elem), 0);
    const auto& interior = mesh.get_interior_faces();
    for (int f = 0; f < static_cast<int>(interior.size()); ++f) {
        element_interior_faces_[interior[f].elem_L].push_back(f);
        if (interior[f].elem_R != interior[f].elem_L) {
            element_interior_faces_[interior[f].elem_R].push_back(f);
        }
    }
    const auto& boundary = mesh.get_boundary_faces();
    for (int b = 0; b < static_cast<int>(boundary.size()); ++b) {
        const int e = boundary[b].first;
        const int f = boundary[b].second;
        element_boundary_faces_[e].push_back(b);
        const auto bc = mesh.get_boundary_condition_euler(e, f);
        if (bc) {
            const BCTypeEuler t = bc->get_type();
            if (t == BCTypeEuler::SUBSONIC_INFLOW_TOTAL || t == BCTypeEuler::FAR_FIELD_RIEMANN) {
                elem_has_coupled_vel_bface_[static_cast<size_t>(e)] = 1;
            } else if (t == BCTypeEuler::NO_SLIP_WALL) {
                elem_has_noslip_bface_[static_cast<size_t>(e)] = 1;
            }
        }
        const SANegTurbulenceBoundaryData data = boundary_data(e, f);
        if (data.diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
            elem_has_dirichlet_bface_[static_cast<size_t>(e)] = 1;
        }
    }
    face_lists_generation_ = mesh.generation();
}

void SANegCoupledResidualOperator::add_interior_face_lift_rhs(const std::vector<DView2>& state,
                                                              const DGMesh& mesh, int f, bool do_L,
                                                              bool do_R) const {
    const auto& face = mesh.get_interior_faces()[static_cast<size_t>(f)];
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& face_weights = space->get_face_quad()->weights;
    const FaceData& fL = mesh.get_element_face_data(face.elem_L, face.face_L);
    const FaceData& fR = mesh.get_element_face_data(face.elem_R, face.face_R);
    const double length = scalar_of(fL.length);
    const Vec2 normal_L = to_vec2(fL.normal);
    const Vec2 normal_R = to_vec2(fR.normal);
    const int n_fq = static_cast<int>(face_weights.extent(0));
    for (int q = 0; q < n_fq; ++q) {
        const int q_R = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
        std::array<double, 4> tL{};
        std::array<double, 4> tR{};
        for (int i = 0; i < n_basis; ++i) {
            const double pL = fL.phi(q, i);
            const double pR = fR.phi(q_R, i);
            for (int c = 0; c < 4; ++c) {
                const int col = kLiftedColumns[c];
                tL[c] += pL * state[face.elem_L](i, col);
                tR[c] += pR * state[face.elem_R](i, col);
            }
        }
        const double weight = face_weights[q] * length * 0.5;
        if (do_L) {
            DView2& dst = lift_rhs_[face.elem_L];
            for (int c = 0; c < 4; ++c) {
                const double jump = 0.5 * (tL[c] - tR[c]);
                for (int i = 0; i < n_basis; ++i) {
                    const double value = -weight * jump * fL.phi(q, i);
                    dst(i, 2 * c) += value * normal_L[0];
                    dst(i, 2 * c + 1) += value * normal_L[1];
                }
            }
        }
        if (do_R) {
            DView2& dst = lift_rhs_[face.elem_R];
            for (int c = 0; c < 4; ++c) {
                const double jump = 0.5 * (tR[c] - tL[c]);
                for (int i = 0; i < n_basis; ++i) {
                    const double value = -weight * jump * fR.phi(q_R, i);
                    dst(i, 2 * c) += value * normal_R[0];
                    dst(i, 2 * c + 1) += value * normal_R[1];
                }
            }
        }
    }
}

void SANegCoupledResidualOperator::add_boundary_face_lift_rhs(const std::vector<DView2>& state,
                                                              const DGMesh& mesh, int b,
                                                              std::uint8_t lift_bits) const {
    if (lift_bits == 0) {
        return;
    }
    const auto [elem_id, face_id] = mesh.get_boundary_faces()[static_cast<size_t>(b)];
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& face_weights = space->get_face_quad()->weights;
    const FaceData& fd = mesh.get_element_face_data(elem_id, face_id);
    const double length = scalar_of(fd.length);
    const Vec2 normal = to_vec2(fd.normal);
    const SANegTurbulenceBoundaryData data = boundary_data(elem_id, face_id);
    const bool dirichlet = data.diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET;
    const bool do_rho = (lift_bits & kSALiftBitRho) != 0;
    const bool do_u = (lift_bits & kSALiftBitRhoU) != 0;
    const bool do_v = (lift_bits & kSALiftBitRhoV) != 0;
    const bool do_nut = dirichlet && (lift_bits & kSALiftBitNuT) != 0;
    if (!do_rho && !do_u && !do_v && !do_nut) {
        return;
    }
    const auto mean_boundary = mesh.get_boundary_condition_euler(elem_id, face_id);
    DView2& dst = lift_rhs_[elem_id];
    const int n_fq = static_cast<int>(face_weights.extent(0));
    for (int q = 0; q < n_fq; ++q) {
        const Vec2 x = row2(fd.quad_points, q);
        std::array<double, 5> t{};
        for (int i = 0; i < n_basis; ++i) {
            const double p = fd.phi(q, i);
            for (int c = 0; c < 5; ++c) {
                t[c] += p * state[elem_id](i, c);
            }
        }
        const double weight = face_weights[q] * length * 0.5;
        const NavierStokesWeakFormulation::ViscousBoundaryState boundary =
            laminar_form_.viscous_boundary_state(DynVec{t[0], t[1], t[2], t[3]}, x, mean_boundary,
                                                 normal);
        for (int c = 0; c < 3; ++c) {
            if ((lift_bits & static_cast<std::uint8_t>(1u << c)) == 0) {
                continue;
            }
            const double jump = t[c] - boundary.state[c];
            for (int i = 0; i < n_basis; ++i) {
                const double value = -weight * jump * fd.phi(q, i);
                dst(i, 2 * c) += value * normal[0];
                dst(i, 2 * c + 1) += value * normal[1];
            }
        }
        if (do_nut) {
            const double hat = boundary.state[0] * data.evaluate_diffusion_data(x);
            const double jump = t[kNuT] - hat;
            for (int i = 0; i < n_basis; ++i) {
                const double value = -weight * jump * fd.phi(q, i);
                dst(i, 6) += value * normal[0];
                dst(i, 7) += value * normal[1];
            }
        }
    }
}

void SANegCoupledResidualOperator::accumulate_lift_rhs(const std::vector<DView2>& state,
                                                       const DGMesh& mesh,
                                                       const std::vector<int>& elements) const {
    const auto& interior = mesh.get_interior_faces();
    FirstError error;
    Kokkos::parallel_for("sa_neg_lift_rhs", elements.size(), [&](const std::size_t k) {
        const int e = elements[k];
        try {
            zero_in_place(lift_rhs_[e]);
            for (const int f : element_interior_faces_[e]) {
                add_interior_face_lift_rhs(state, mesh, f, interior[f].elem_L == e,
                                           interior[f].elem_R == e);
            }
            for (const int b : element_boundary_faces_[e]) {
                add_boundary_face_lift_rhs(state, mesh, b);
            }
        } catch (...) {
            error.capture(static_cast<std::size_t>(e));
        }
    });
    error.rethrow();
}

void SANegCoupledResidualOperator::solve_element_lift(int elem_id, const DView2& state) const {
    LiftCache& cache = lift_[elem_id];
    const DView2& minv = mass_inverse_[elem_id];
    const DView2& b = lift_rhs_[elem_id];
    const int n_basis = static_cast<int>(state.extent(0));
    for (int i = 0; i < n_basis; ++i) {
        for (int column = 0; column < kLiftColumns; ++column) {
            double value = 0.0;
            for (int j = 0; j < n_basis; ++j) {
                value += minv(i, j) * b(j, column);
            }
            cache.lift(i, column) = value;
        }
        for (int v = 0; v < kSAVariables; ++v) {
            cache.snapshot(i, v) = state(i, v);
        }
    }
}

void SANegCoupledResidualOperator::prepare_residual(const std::vector<DView2>& state,
                                                    const DGMesh& mesh) const {
    cache_wall_distances(mesh);
    const int n_elem = mesh.get_n_elements();
    if (av_.scale > 0.0) {
        if (static_cast<int>(state.size()) != n_elem) {
            throw std::invalid_argument("SA-neg prepare_residual: state element count mismatch");
        }
        prepare_artificial_viscosity(state, mesh);
    } else {
        av_epsilon_.clear();
        av_generation_ = mesh.generation();
        av_settings_generation_ = settings_generation_;
    }
    if (!use_lifted_gradients_) {
        lift_.clear();
        lift_generation_ = mesh.generation();
        lift_settings_generation_ = settings_generation_;
        return;
    }
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    if (static_cast<int>(state.size()) != n_elem) {
        throw std::invalid_argument("SA-neg prepare_residual: state element count mismatch");
    }
    if (mass_inverse_generation_ != mesh.generation() ||
        static_cast<int>(mass_inverse_.size()) != n_elem) {
        mass_inverse_.assign(static_cast<size_t>(n_elem), DView2());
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
        mass_inverse_generation_ = mesh.generation();
    }

    // SERIAL: size reusable lift RHS & lift buffers outside any Kokkos::parallel_for.
    lift_rhs_.resize(static_cast<size_t>(n_elem));
    lift_.resize(static_cast<size_t>(n_elem));
    for (int e = 0; e < n_elem; ++e) {
        reserve_view(lift_rhs_[e], n_basis, kLiftColumns);
        reserve_view(lift_[e].lift, n_basis, kLiftColumns);
        reserve_view(lift_[e].snapshot, n_basis, kSAVariables);
    }

    if (Kokkos::DefaultHostExecutionSpace().concurrency() > 1) {
        build_element_face_lists(mesh);
        if (static_cast<int>(all_elements_.size()) != n_elem) {
            all_elements_.resize(static_cast<size_t>(n_elem));
            for (int e = 0; e < n_elem; ++e) {
                all_elements_[static_cast<size_t>(e)] = e;
            }
        }
        accumulate_lift_rhs(state, mesh, all_elements_);
    } else {
        for (int e = 0; e < n_elem; ++e) {
            zero_in_place(lift_rhs_[e]);
        }
        const int n_if = static_cast<int>(mesh.get_interior_faces().size());
        for (int f = 0; f < n_if; ++f) {
            add_interior_face_lift_rhs(state, mesh, f, true, true);
        }
        const int n_bf = static_cast<int>(mesh.get_boundary_faces().size());
        for (int b = 0; b < n_bf; ++b) {
            add_boundary_face_lift_rhs(state, mesh, b);
        }
    }

    Kokkos::parallel_for("sa_neg_prepare_lift", n_elem,
                         [&](const int e) { solve_element_lift(e, state[e]); });
    // Snapshot full base lift so variable-selective probes can restore inactive columns cleanly.
    base_lift_.resize(static_cast<size_t>(n_elem));
    for (int e = 0; e < n_elem; ++e) {
        reserve_view(base_lift_[static_cast<size_t>(e)].lift, n_basis, kLiftColumns);
    }
    Kokkos::parallel_for("sa_neg_snapshot_base_lift", n_elem, [&](const int e) {
        const DView2& src = lift_[static_cast<size_t>(e)].lift;
        const DView2& dst = base_lift_[static_cast<size_t>(e)].lift;
        for (int i = 0; i < n_basis; ++i) {
            for (int c = 0; c < kLiftColumns; ++c) {
                dst(i, c) = src(i, c);
            }
        }
    });
    // Snapshot base interior-face trace jumps once per full prepare_residual so fused FD probes
    // only recompute jumps on changed interior faces (~40% of faces) and read base jumps on the
    // rest (100% bitwise identical).
    prepare_selective_lift_buffers(mesh);
    const int n_if_base = static_cast<int>(mesh.get_interior_faces().size());
    const int n_fq_base = lift_face_n_fq_;
    const size_t base_jumps_needed =
        static_cast<size_t>(n_if_base) * static_cast<size_t>(n_fq_base) * 4;
    if (base_lift_face_jumps_.size() < base_jumps_needed) {
        base_lift_face_jumps_.assign(base_jumps_needed, 0.0);
    }
    if (n_if_base > 0) {
        FirstError jump_error;
        Kokkos::parallel_for("sa_neg_snapshot_base_lift_jumps", n_if_base, [&](const int f) {
            try {
                compute_interior_face_lift_jump_into(state, mesh, f, 0x0Fu,
                                                     base_lift_face_jumps_.data() +
                                                         static_cast<size_t>(f) *
                                                             static_cast<size_t>(n_fq_base) * 4);
            } catch (...) {
                jump_error.capture(static_cast<std::size_t>(f));
            }
        });
        jump_error.rethrow();
    }
    lift_generation_ = mesh.generation();
    lift_settings_generation_ = settings_generation_;
}

bool SANegCoupledResidualOperator::can_prepare_local(const std::vector<DView2>& state,
                                                     const DGMesh& mesh) const noexcept {
    const int n_elem = mesh.get_n_elements();
    if (wall_distance_generation_ != mesh.generation() ||
        static_cast<int>(state.size()) != n_elem) {
        return false;
    }
    if (av_.scale > 0.0 &&
        (av_generation_ != mesh.generation() || av_settings_generation_ != settings_generation_ ||
         static_cast<int>(av_epsilon_.size()) != n_elem)) {
        return false;
    }
    if (!use_lifted_gradients_) {
        return true;
    }
    const int n_if = static_cast<int>(mesh.get_interior_faces().size());
    const size_t base_jumps_needed =
        static_cast<size_t>(n_if) * static_cast<size_t>(lift_face_n_fq_) * 4;
    return lift_generation_ == mesh.generation() &&
           lift_settings_generation_ == settings_generation_ &&
           static_cast<int>(lift_.size()) == n_elem &&
           static_cast<int>(base_lift_.size()) == n_elem &&
           static_cast<int>(lift_rhs_.size()) == n_elem &&
           static_cast<int>(mass_inverse_.size()) == n_elem &&
           base_lift_face_jumps_.size() >= base_jumps_needed &&
           (n_elem == 0 || lift_[0].lift.extent(0) > 0);
}

std::uint8_t
SANegCoupledResidualOperator::active_lift_bits_for_var(std::uint8_t var_mask,
                                                       bool coupled_vel_bface, bool noslip_bface,
                                                       bool dirichlet_bface) const noexcept {
    if (!use_lifted_gradients_) {
        return 0;
    }
    const bool d0 = (var_mask & (1u << 0)) != 0;
    const bool d1 = (var_mask & (1u << 1)) != 0;
    const bool d2 = (var_mask & (1u << 2)) != 0;
    const bool d3 = (var_mask & (1u << 3)) != 0;
    const bool d4 = (var_mask & (1u << 4)) != 0;
    std::uint8_t bits = 0;
    if (d0) {
        bits |= kSALiftBitRho;
        if (noslip_bface) {
            bits |= kSALiftBitRhoU | kSALiftBitRhoV;
        }
        if (dirichlet_bface) {
            bits |= kSALiftBitNuT;
        }
    }
    if (d1) {
        bits |= kSALiftBitRhoU;
    }
    if (d2) {
        bits |= kSALiftBitRhoV;
    }
    if (d4) {
        bits |= kSALiftBitNuT;
    }
    if (coupled_vel_bface && (d0 || d1 || d2 || d3)) {
        bits |= 0x0Fu;
    }
    return bits;
}

const std::vector<char>&
SANegCoupledResidualOperator::elem_has_coupled_vel_bface(const DGMesh& mesh) const {
    build_element_face_lists(mesh);
    return elem_has_coupled_vel_bface_;
}

const std::vector<char>&
SANegCoupledResidualOperator::elem_has_noslip_bface(const DGMesh& mesh) const {
    build_element_face_lists(mesh);
    return elem_has_noslip_bface_;
}

const std::vector<char>&
SANegCoupledResidualOperator::elem_has_dirichlet_bface(const DGMesh& mesh) const {
    build_element_face_lists(mesh);
    return elem_has_dirichlet_bface_;
}

void SANegCoupledResidualOperator::prepare_selective_lift_buffers(const DGMesh& mesh) const {
    build_element_face_lists(mesh);
    const int n_if = static_cast<int>(mesh.get_interior_faces().size());
    const int n_fq = static_cast<int>(mesh.get_dg_space()->get_face_quad()->weights.extent(0));
    lift_face_n_fq_ = n_fq;
    const size_t needed = static_cast<size_t>(n_if) * static_cast<size_t>(n_fq) * 4;
    if (lift_face_jumps_.size() < needed) {
        lift_face_jumps_.assign(needed, 0.0);
    }
}

void SANegCoupledResidualOperator::compute_interior_face_lift_jump(const std::vector<DView2>& state,
                                                                   const DGMesh& mesh,
                                                                   int face_index,
                                                                   std::uint8_t lift_bits) const {
    if (lift_bits == 0) {
        return;
    }
    const int n_fq = lift_face_n_fq_;
    double* dst_face =
        lift_face_jumps_.data() + static_cast<size_t>(face_index) * static_cast<size_t>(n_fq) * 4;
    compute_interior_face_lift_jump_into(state, mesh, face_index, lift_bits, dst_face);
}

void SANegCoupledResidualOperator::compute_interior_face_lift_jump_into(
    const std::vector<DView2>& state, const DGMesh& mesh, int face_index, std::uint8_t lift_bits,
    double* dst_face) const {
    if (lift_bits == 0) {
        return;
    }
    const auto& face = mesh.get_interior_faces()[static_cast<size_t>(face_index)];
    const FaceData& fL = mesh.get_element_face_data(face.elem_L, face.face_L);
    const FaceData& fR = mesh.get_element_face_data(face.elem_R, face.face_R);
    const DView2& sL = state[static_cast<size_t>(face.elem_L)];
    const DView2& sR = state[static_cast<size_t>(face.elem_R)];
    const int n_basis = static_cast<int>(sL.extent(0));
    const int n_fq = lift_face_n_fq_;
    for (int q = 0; q < n_fq; ++q) {
        const int q_R = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
        double* jq = dst_face + static_cast<size_t>(q) * 4;
        for (int c = 0; c < 4; ++c) {
            if ((lift_bits & static_cast<std::uint8_t>(1u << c)) == 0) {
                continue;
            }
            const int col = kLiftedColumns[c];
            double tL = 0.0;
            double tR = 0.0;
            for (int i = 0; i < n_basis; ++i) {
                tL += fL.phi(q, i) * sL(i, col);
                tR += fR.phi(q_R, i) * sR(i, col);
            }
            jq[c] = 0.5 * (tL - tR);
        }
    }
}

void SANegCoupledResidualOperator::gather_and_solve_element_lift_selective(
    const std::vector<DView2>& state, const DGMesh& mesh, int e, std::uint8_t var_mask,
    const int* iface_changed_slot, const double* probe_face_jumps, bool use_base_jumps) const {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const size_t ue = static_cast<size_t>(e);
    const DView2& state_e = state[ue];
    const int n_basis = static_cast<int>(state_e.extent(0));
    const LiftCache& cache = lift_[ue];
    const LiftCache& base = base_lift_[ue];
    const std::uint8_t elem_bits = active_lift_bits_for_var(
        var_mask, elem_has_coupled_vel_bface_[ue] != 0, elem_has_noslip_bface_[ue] != 0,
        elem_has_dirichlet_bface_[ue] != 0);

    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < kSAVariables; ++v) {
            cache.snapshot(i, v) = state_e(i, v);
        }
    }
    for (int c = 0; c < 4; ++c) {
        if ((elem_bits & static_cast<std::uint8_t>(1u << c)) == 0) {
            for (int i = 0; i < n_basis; ++i) {
                cache.lift(i, 2 * c) = base.lift(i, 2 * c);
                cache.lift(i, 2 * c + 1) = base.lift(i, 2 * c + 1);
            }
        }
    }
    if (elem_bits == 0) {
        return;
    }

    int active_slots[4];
    int n_active = 0;
    for (int s = 0; s < 4; ++s) {
        if ((elem_bits & static_cast<std::uint8_t>(1u << s)) != 0) {
            active_slots[n_active++] = s;
        }
    }
    const auto& interior = mesh.get_interior_faces();
    const DView1& face_weights = mesh.get_dg_space()->get_face_quad()->weights;
    const int n_fq = lift_face_n_fq_;
    const DView2& m_inv = mass_inverse_[ue];
    auto face_jump_ptr = [&](int f) -> const double* {
        if (iface_changed_slot != nullptr && probe_face_jumps != nullptr) {
            const int s_f = iface_changed_slot[f];
            if (s_f >= 0) {
                return probe_face_jumps + static_cast<size_t>(s_f) * static_cast<size_t>(n_fq) * 4;
            }
            return base_lift_face_jumps_.data() +
                   static_cast<size_t>(f) * static_cast<size_t>(n_fq) * 4;
        }
        if (use_base_jumps) {
            return base_lift_face_jumps_.data() +
                   static_cast<size_t>(f) * static_cast<size_t>(n_fq) * 4;
        }
        return lift_face_jumps_.data() + static_cast<size_t>(f) * static_cast<size_t>(n_fq) * 4;
    };

    // Fast stack-allocated path for interior elements (no boundary faces, n_basis <= 64).
    if (element_boundary_faces_[ue].empty() && n_basis <= 64 && m_inv.span_is_contiguous() &&
        cache.lift.span_is_contiguous()) {
        double rhs_loc[64 * 8];
        const int n_cols = 2 * n_active;
        std::fill(rhs_loc, rhs_loc + static_cast<size_t>(n_basis) * n_cols, 0.0);
        for (const int f : element_interior_faces_[ue]) {
            const auto& face = interior[static_cast<size_t>(f)];
            const FaceData& fL = mesh.get_element_face_data(face.elem_L, face.face_L);
            const double length = scalar_of(fL.length);
            const double* __restrict__ face_j = face_jump_ptr(f);
            auto accum_side = [&](const DView2& phi_f, const Vec2& normal, double sign_j,
                                  bool permute) {
                const double nx = normal[0];
                const double ny = normal[1];
                for (int q = 0; q < n_fq; ++q) {
                    const int q_loc = permute ? face.permutation(q) : q;
                    const double weight = face_weights[q] * length * 0.5;
                    const double* __restrict__ jq = face_j + static_cast<size_t>(q) * 4;
                    const double* __restrict__ phi_q =
                        phi_f.data() + static_cast<size_t>(q_loc) * n_basis;
                    if (n_active == 1) {
                        const double wj = -weight * (sign_j * jq[active_slots[0]]);
                        for (int i = 0; i < n_basis; ++i) {
                            const double v0 = wj * phi_q[i];
                            rhs_loc[2 * i + 0] += v0 * nx;
                            rhs_loc[2 * i + 1] += v0 * ny;
                        }
                    } else if (n_active == 4) {
                        const double wj0 = -weight * (sign_j * jq[0]);
                        const double wj1 = -weight * (sign_j * jq[1]);
                        const double wj2 = -weight * (sign_j * jq[2]);
                        const double wj3 = -weight * (sign_j * jq[3]);
                        for (int i = 0; i < n_basis; ++i) {
                            const double p = phi_q[i];
                            const double v0 = wj0 * p;
                            const double v1 = wj1 * p;
                            const double v2 = wj2 * p;
                            const double v3 = wj3 * p;
                            double* __restrict__ ri = rhs_loc + 8 * i;
                            ri[0] += v0 * nx;
                            ri[1] += v0 * ny;
                            ri[2] += v1 * nx;
                            ri[3] += v1 * ny;
                            ri[4] += v2 * nx;
                            ri[5] += v2 * ny;
                            ri[6] += v3 * nx;
                            ri[7] += v3 * ny;
                        }
                    } else {
                        for (int i = 0; i < n_basis; ++i) {
                            const double p = phi_q[i];
                            double* __restrict__ ri = rhs_loc + i * n_cols;
                            for (int a = 0; a < n_active; ++a) {
                                const double val = -weight * (sign_j * jq[active_slots[a]]) * p;
                                ri[2 * a] += val * nx;
                                ri[2 * a + 1] += val * ny;
                            }
                        }
                    }
                }
            };
            if (face.elem_L == e) {
                accum_side(fL.phi, to_vec2(fL.normal), 1.0, false);
            }
            if (face.elem_R == e) {
                const FaceData& fR = mesh.get_element_face_data(face.elem_R, face.face_R);
                accum_side(fR.phi, to_vec2(fR.normal), -1.0, face.permutation.extent(0) > 0);
            }
        }
        const double* __restrict__ mi_base = m_inv.data();
        double* __restrict__ lift_ptr = cache.lift.data();
        if (n_active == 1) {
            const int col = 2 * active_slots[0];
            for (int i = 0; i < n_basis; ++i) {
                const double* __restrict__ mi = mi_base + static_cast<size_t>(i) * n_basis;
                double vx = 0.0, vy = 0.0;
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#endif
                for (int j = 0; j < n_basis; ++j) {
                    const double mij = mi[j];
                    vx += mij * rhs_loc[2 * j + 0];
                    vy += mij * rhs_loc[2 * j + 1];
                }
                lift_ptr[i * kLiftColumns + col + 0] = vx;
                lift_ptr[i * kLiftColumns + col + 1] = vy;
            }
        } else if (n_active == 4) {
            for (int i = 0; i < n_basis; ++i) {
                const double* __restrict__ mi = mi_base + static_cast<size_t>(i) * n_basis;
                double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
                double a4 = 0.0, a5 = 0.0, a6 = 0.0, a7 = 0.0;
                for (int j = 0; j < n_basis; ++j) {
                    const double mij = mi[j];
                    const double* __restrict__ rj = rhs_loc + 8 * j;
                    a0 += mij * rj[0];
                    a1 += mij * rj[1];
                    a2 += mij * rj[2];
                    a3 += mij * rj[3];
                    a4 += mij * rj[4];
                    a5 += mij * rj[5];
                    a6 += mij * rj[6];
                    a7 += mij * rj[7];
                }
                double* __restrict__ di = lift_ptr + i * kLiftColumns;
                di[0] = a0;
                di[1] = a1;
                di[2] = a2;
                di[3] = a3;
                di[4] = a4;
                di[5] = a5;
                di[6] = a6;
                di[7] = a7;
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double* __restrict__ mi = mi_base + static_cast<size_t>(i) * n_basis;
                double acc[8] = {};
                for (int j = 0; j < n_basis; ++j) {
                    const double mij = mi[j];
                    const double* __restrict__ rj = rhs_loc + j * n_cols;
                    for (int c = 0; c < n_cols; ++c) {
                        acc[c] += mij * rj[c];
                    }
                }
                for (int a = 0; a < n_active; ++a) {
                    const int col = 2 * active_slots[a];
                    lift_ptr[i * kLiftColumns + col + 0] = acc[2 * a];
                    lift_ptr[i * kLiftColumns + col + 1] = acc[2 * a + 1];
                }
            }
        }
        return;
    }

    const DView2& rhs = lift_rhs_[ue];
    for (int i = 0; i < n_basis; ++i) {
        for (int a = 0; a < n_active; ++a) {
            const int col = 2 * active_slots[a];
            rhs(i, col) = 0.0;
            rhs(i, col + 1) = 0.0;
        }
    }
    for (const int f : element_interior_faces_[ue]) {
        const auto& face = interior[static_cast<size_t>(f)];
        const FaceData& fL = mesh.get_element_face_data(face.elem_L, face.face_L);
        const double length = scalar_of(fL.length);
        const double* face_j = face_jump_ptr(f);
        if (face.elem_L == e) {
            const Vec2 normal_L = to_vec2(fL.normal);
            for (int q = 0; q < n_fq; ++q) {
                const double weight = face_weights[q] * length * 0.5;
                const double* jq = face_j + static_cast<size_t>(q) * 4;
                for (int i = 0; i < n_basis; ++i) {
                    const double phi_qi = fL.phi(q, i);
                    for (int a = 0; a < n_active; ++a) {
                        const int s = active_slots[a];
                        const double value = -weight * jq[s] * phi_qi;
                        rhs(i, 2 * s) += value * normal_L[0];
                        rhs(i, 2 * s + 1) += value * normal_L[1];
                    }
                }
            }
        }
        if (face.elem_R == e) {
            const FaceData& fR = mesh.get_element_face_data(face.elem_R, face.face_R);
            const Vec2 normal_R = to_vec2(fR.normal);
            for (int q = 0; q < n_fq; ++q) {
                const int q_R = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
                const double weight = face_weights[q] * length * 0.5;
                const double* jq = face_j + static_cast<size_t>(q) * 4;
                for (int i = 0; i < n_basis; ++i) {
                    const double phi_qi = fR.phi(q_R, i);
                    for (int a = 0; a < n_active; ++a) {
                        const int s = active_slots[a];
                        const double value = -weight * (-jq[s]) * phi_qi;
                        rhs(i, 2 * s) += value * normal_R[0];
                        rhs(i, 2 * s + 1) += value * normal_R[1];
                    }
                }
            }
        }
    }
    for (const int b : element_boundary_faces_[ue]) {
        add_boundary_face_lift_rhs(state, mesh, b, elem_bits);
    }
    for (int i = 0; i < n_basis; ++i) {
        for (int a = 0; a < n_active; ++a) {
            const int col = 2 * active_slots[a];
            double vx = 0.0;
            double vy = 0.0;
            for (int j = 0; j < n_basis; ++j) {
                const double mij = m_inv(i, j);
                vx += mij * rhs(j, col);
                vy += mij * rhs(j, col + 1);
            }
            cache.lift(i, col) = vx;
            cache.lift(i, col + 1) = vy;
        }
    }
}

bool SANegCoupledResidualOperator::prepare_residual_local_selective(
    const std::vector<DView2>& state, const DGMesh& mesh, const std::vector<int>& elements,
    std::uint8_t var_mask) const {
    if (!can_prepare_local(state, mesh)) {
        return false;
    }
    if (av_.scale > 0.0) {
        compute_av_for_elements(state, mesh, elements);
    }
    if (!use_lifted_gradients_) {
        return true;
    }
    prepare_selective_lift_buffers(mesh);
    const size_t n_if = mesh.get_interior_faces().size();
    std::vector<std::uint8_t> face_bits(n_if, 0);
    std::vector<int> faces;
    for (int e : elements) {
        const size_t ue = static_cast<size_t>(e);
        const std::uint8_t eb = active_lift_bits_for_var(
            var_mask, elem_has_coupled_vel_bface_[ue] != 0, elem_has_noslip_bface_[ue] != 0,
            elem_has_dirichlet_bface_[ue] != 0);
        if (eb == 0) {
            continue;
        }
        for (int f : element_interior_faces_[ue]) {
            if (face_bits[static_cast<size_t>(f)] == 0) {
                faces.push_back(f);
            }
            face_bits[static_cast<size_t>(f)] |= eb;
        }
    }
    FirstError error;
    Kokkos::parallel_for("sa_neg_lift_face_jumps_sel", faces.size(), [&](const std::size_t k) {
        const int f = faces[k];
        try {
            compute_interior_face_lift_jump(state, mesh, f, face_bits[static_cast<size_t>(f)]);
        } catch (...) {
            error.capture(static_cast<std::size_t>(f));
        }
    });
    error.rethrow();
    Kokkos::parallel_for("sa_neg_lift_solve_sel", elements.size(), [&](const std::size_t k) {
        const int e = elements[k];
        try {
            gather_and_solve_element_lift_selective(state, mesh, e, var_mask);
        } catch (...) {
            error.capture(static_cast<std::size_t>(e));
        }
    });
    error.rethrow();
    return true;
}

bool SANegCoupledResidualOperator::prepare_residual_local(const std::vector<DView2>& state,
                                                          const DGMesh& mesh,
                                                          const std::vector<int>& elements) const {
    const int n_elem = mesh.get_n_elements();
    if (wall_distance_generation_ != mesh.generation() ||
        static_cast<int>(state.size()) != n_elem) {
        return false;
    }
    if (av_.scale > 0.0) {
        if (av_generation_ != mesh.generation() ||
            av_settings_generation_ != settings_generation_ ||
            static_cast<int>(av_epsilon_.size()) != n_elem) {
            return false;
        }
        compute_av_for_elements(state, mesh, elements);
    }
    if (!use_lifted_gradients_) {
        return true;
    }
    if (lift_generation_ != mesh.generation() ||
        lift_settings_generation_ != settings_generation_ ||
        static_cast<int>(lift_.size()) != n_elem || static_cast<int>(lift_rhs_.size()) != n_elem ||
        static_cast<int>(mass_inverse_.size()) != n_elem ||
        (n_elem > 0 && lift_[0].lift.extent(0) == 0)) {
        return false;
    }
    build_element_face_lists(mesh);
    local_mark_.assign(static_cast<size_t>(n_elem), 0);
    for (int e : elements) {
        local_mark_[static_cast<size_t>(e)] = 1;
    }
    if (Kokkos::DefaultHostExecutionSpace().concurrency() > 1) {
        accumulate_lift_rhs(state, mesh, elements);
    } else {
        for (int e : elements) {
            zero_in_place(lift_rhs_[e]);
        }
        local_faces_.clear();
        for (int e : elements) {
            for (int f : element_interior_faces_[e]) {
                local_faces_.push_back(f);
            }
        }
        std::sort(local_faces_.begin(), local_faces_.end());
        local_faces_.erase(std::unique(local_faces_.begin(), local_faces_.end()),
                           local_faces_.end());
        const auto& interior = mesh.get_interior_faces();
        for (int f : local_faces_) {
            add_interior_face_lift_rhs(state, mesh, f, local_mark_[interior[f].elem_L] != 0,
                                       local_mark_[interior[f].elem_R] != 0);
        }
        local_faces_.clear();
        for (int e : elements) {
            for (int b : element_boundary_faces_[e]) {
                local_faces_.push_back(b);
            }
        }
        std::sort(local_faces_.begin(), local_faces_.end());
        for (int b : local_faces_) {
            add_boundary_face_lift_rhs(state, mesh, b);
        }
    }
    const int n_list = static_cast<int>(elements.size());
    Kokkos::parallel_for("sa_neg_prepare_lift_local", n_list, [&](const int k) {
        const int e = elements[static_cast<size_t>(k)];
        solve_element_lift(e, state[e]);
    });
    return true;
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
    volume_residual_pass_into(elem_id, state, elem_data, dg_space, residual, AssemblyPass::ALL,
                              /*init_zero=*/true);
}

void SANegCoupledResidualOperator::volume_residual_pass_into(
    int elem_id, const DView2& state, const ElementData& elem_data,
    const std::shared_ptr<DGSpace>& dg_space, const DView2& residual, AssemblyPass pass,
    bool init_zero) const {
    validate_state_shape(state);
    const int n_basis = static_cast<int>(state.extent(0));
    if (init_zero) {
        zero_in_place(residual);
    }
    if (pass != AssemblyPass::TURBULENT_ONLY) {
        laminar_form_.add_laminar_volume_residual_into(elem_id, state, elem_data, dg_space,
                                                       residual);
        if (body_force_x_ != 0.0) {
            DView2 residual_handle = residual;  // shallow handle: the helper takes a mutable ref
            add_constant_body_force_source(residual_handle, state, dg_space, elem_data,
                                           body_force_x_);
        }
    }
    if (pass == AssemblyPass::LAMINAR_ONLY) {
        return;
    }

    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const LiftCache* cache = prepared_lift(elem_id, state, "volume_residual");
    const bool lifted = cache != nullptr && cache->lift.extent(0) > 0;
    const double eps = element_av(elem_id);
    const double* vol_wd =
        (elem_id >= 0 && elem_id < n_elem_cached_ &&
         vol_elem_ptrs_[static_cast<size_t>(elem_id)] == &elem_data)
            ? (vol_wall_dist_.data() + static_cast<size_t>(elem_id) * n_vol_quad_cached_)
            : nullptr;
    GradUDyn gradient_q(kSAVariables);
    DynVec state_q(kSAVariables);
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const bool contiguous_fast = state.span_is_contiguous() && phi.span_is_contiguous() &&
                                 elem_data.dphi_dx_vol.span_is_contiguous() &&
                                 residual.span_is_contiguous() &&
                                 (!lifted || cache->lift.span_is_contiguous());
    const double* __restrict__ state_ptr = state.data();
    const double* __restrict__ phi_base = phi.data();
    const double* __restrict__ dphi_base = elem_data.dphi_dx_vol.data();
    const double* __restrict__ lift_ptr = lifted ? cache->lift.data() : nullptr;
    double* __restrict__ res_ptr = residual.data();
    const int n_vq = static_cast<int>(weights.extent(0));
    for (int q = 0; q < n_vq; ++q) {
        const Vec2 x = row2(elem_data.quad_points_vol, q);
        const double* __restrict__ phi_q = phi_base + static_cast<size_t>(q) * n_basis;
        const double* __restrict__ dp_q = dphi_base + static_cast<size_t>(q) * n_basis * 2;
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0;
        double gx0 = 0.0, gx1 = 0.0, gx2 = 0.0, gx3 = 0.0, gx4 = 0.0;
        double gy0 = 0.0, gy1 = 0.0, gy2 = 0.0, gy3 = 0.0, gy4 = 0.0;
        double lg0x = 0.0, lg0y = 0.0, lg1x = 0.0, lg1y = 0.0;
        double lg2x = 0.0, lg2y = 0.0, lg3x = 0.0, lg3y = 0.0;
        if (contiguous_fast) {
            for (int i = 0; i < n_basis; ++i) {
                const double p = phi_q[i];
                const double gx = dp_q[2 * i];
                const double gy = dp_q[2 * i + 1];
                const double* __restrict__ si = state_ptr + i * kSAVariables;
                const double c0 = si[0], c1 = si[1], c2 = si[2], c3 = si[3], c4 = si[4];
                s0 += p * c0;
                s1 += p * c1;
                s2 += p * c2;
                s3 += p * c3;
                s4 += p * c4;
                gx0 += c0 * gx;
                gy0 += c0 * gy;
                gx1 += c1 * gx;
                gy1 += c1 * gy;
                gx2 += c2 * gx;
                gy2 += c2 * gy;
                gx3 += c3 * gx;
                gy3 += c3 * gy;
                gx4 += c4 * gx;
                gy4 += c4 * gy;
                if (lift_ptr != nullptr) {
                    const double* __restrict__ li = lift_ptr + i * kLiftColumns;
                    lg0x = (lg0x + c0 * gx) + p * li[0];
                    lg0y = (lg0y + c0 * gy) + p * li[1];
                    lg1x = (lg1x + c1 * gx) + p * li[2];
                    lg1y = (lg1y + c1 * gy) + p * li[3];
                    lg2x = (lg2x + c2 * gx) + p * li[4];
                    lg2y = (lg2y + c2 * gy) + p * li[5];
                    lg3x = (lg3x + c4 * gx) + p * li[6];
                    lg3y = (lg3y + c4 * gy) + p * li[7];
                }
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double p = phi(q, i);
                const Vec2 grad_phi = row2(elem_data.dphi_dx_vol, q * n_basis + i);
                const double gx = grad_phi[0];
                const double gy = grad_phi[1];
                const double c0 = state(i, 0), c1 = state(i, 1), c2 = state(i, 2);
                const double c3 = state(i, 3), c4 = state(i, 4);
                s0 += p * c0;
                s1 += p * c1;
                s2 += p * c2;
                s3 += p * c3;
                s4 += p * c4;
                gx0 += c0 * gx;
                gy0 += c0 * gy;
                gx1 += c1 * gx;
                gy1 += c1 * gy;
                gx2 += c2 * gx;
                gy2 += c2 * gy;
                gx3 += c3 * gx;
                gy3 += c3 * gy;
                gx4 += c4 * gx;
                gy4 += c4 * gy;
                if (lifted) {
                    lg0x = (lg0x + c0 * gx) + p * cache->lift(i, 0);
                    lg0y = (lg0y + c0 * gy) + p * cache->lift(i, 1);
                    lg1x = (lg1x + c1 * gx) + p * cache->lift(i, 2);
                    lg1y = (lg1y + c1 * gy) + p * cache->lift(i, 3);
                    lg2x = (lg2x + c2 * gx) + p * cache->lift(i, 4);
                    lg2y = (lg2y + c2 * gy) + p * cache->lift(i, 5);
                    lg3x = (lg3x + c4 * gx) + p * cache->lift(i, 6);
                    lg3y = (lg3y + c4 * gy) + p * cache->lift(i, 7);
                }
            }
        }
        state_q[0] = s0;
        state_q[1] = s1;
        state_q[2] = s2;
        state_q[3] = s3;
        state_q[4] = s4;
        Vec2* __restrict__ gs_ptr = gradient_q.data();
        gs_ptr[0] = {gx0, gy0};
        gs_ptr[1] = {gx1, gy1};
        gs_ptr[2] = {gx2, gy2};
        gs_ptr[3] = {gx3, gy3};
        gs_ptr[4] = {gx4, gy4};
        ModelGradients model_gradients;
        if (lifted) {
            const Vec2 lg0{lg0x, lg0y};
            const Vec2 lg1{lg1x, lg1y};
            const Vec2 lg2{lg2x, lg2y};
            const Vec2 lg3{lg3x, lg3y};
            const double rho_q = s0;
            model_gradients.grad_rho = lg0;
            model_gradients.grad_u = (1.0 / rho_q) * (lg1 - (s1 / rho_q) * lg0);
            model_gradients.grad_v = (1.0 / rho_q) * (lg2 - (s2 / rho_q) * lg0);
            model_gradients.grad_nu_tilde = (1.0 / rho_q) * (lg3 - (s4 / rho_q) * lg0);
        }
        const double* wd_ptr = (vol_wd != nullptr && q < n_vol_quad_cached_) ? &vol_wd[q] : nullptr;
        const PointData point =
            evaluate_point(state_q, gradient_q, x, lifted ? &model_gradients : nullptr, wd_ptr);
        const TurbulentFlux turbulent = turbulent_flux(point);
        const double D = point.model.diffusion_coefficient;
        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        const double tF1 = turbulent.F[1], tG1 = turbulent.G[1];
        const double tF2 = turbulent.F[2], tG2 = turbulent.G[2];
        const double tF3 = turbulent.F[3], tG3 = turbulent.G[3];
        const double vx = point.velocity[0], vy = point.velocity[1];
        const double gnx = point.grad_nu_tilde[0], gny = point.grad_nu_tilde[1];
        const double src_nu = point.model.source;
        if (contiguous_fast && eps == 0.0) {
            for (int i = 0; i < n_basis; ++i) {
                const double gx = dp_q[2 * i];
                const double gy = dp_q[2 * i + 1];
                const double test = phi_q[i];
                double* __restrict__ ri = res_ptr + i * kSAVariables;
                ri[1] -= weight * (gx * tF1 + gy * tG1);
                ri[2] -= weight * (gx * tF2 + gy * tG2);
                ri[3] -= weight * (gx * tF3 + gy * tG3);
                ri[kNuT] +=
                    weight * (s4 * (vx * gx + vy * gy) - D * (gnx * gx + gny * gy) + src_nu * test);
            }
        } else {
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
                              D * dot(point.grad_nu_tilde, grad_test) + src_nu * test);
            }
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
    interior_face_residual_pass_into(elem_L, elem_R, state_L, state_R, face_data_L, face_data_R,
                                     dg_space, permutation, residual_L, residual_R,
                                     AssemblyPass::ALL, /*init_zero=*/true);
}

void SANegCoupledResidualOperator::interior_face_residual_pass_into(
    int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R,
    const std::shared_ptr<DGSpace>& dg_space, const IView1& permutation, const DView2& residual_L,
    const DView2& residual_R, AssemblyPass pass, bool init_zero) const {
    validate_state_shape(state_L);
    validate_state_shape(state_R);
    const int n_basis = static_cast<int>(state_L.extent(0));
    if (init_zero) {
        zero_in_place(residual_L);
        zero_in_place(residual_R);
    }
    if (pass != AssemblyPass::TURBULENT_ONLY) {
        laminar_form_.add_laminar_interior_face_residual_into(elem_L, elem_R, state_L, state_R,
                                                              face_data_L, face_data_R, dg_space,
                                                              permutation, residual_L, residual_R);
    }
    if (pass == AssemblyPass::LAMINAR_ONLY) {
        return;
    }

    const Vec2 normal = to_vec2(face_data_L.normal);
    const double nx = normal[0];
    const double ny = normal[1];
    const double face_length = scalar_of(face_data_L.length);
    const double h_L = std::max(scalar_of(face_data_L.h_perp), kMeshSizeFloor);
    const double h_R = std::max(scalar_of(face_data_R.h_perp), kMeshSizeFloor);
    const double h_mean =
        std::max(NavierStokesWeakFormulation::penalty_length_scale(face_data_L, face_data_R),
                 kMeshSizeFloor);
    const DView1& weights = dg_space->get_face_quad()->weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const DView2& dphi_L = face_data_L.dphi_dx_face;
    const DView2& dphi_R = face_data_R.dphi_dx_face;
    const int p = dg_space->get_order();
    const double theta = laminar_form_.get_symmetry_parameter();
    const double penalty_factor = penalty_prefactor_ * (p + 1) * (p + 1) / h_mean;
    const double gm1 = gamma_ - 1.0;
    const double cond_prefactor = gamma_ / (turbulent_prandtl_ * gm1);
    const bool use_qcr = model_.variants().qcr2000;
    const double ccr1 = model_.constants().ccr1;
    // Artificial viscosity: SIPG with eps_f = (eps_L + eps_R)/2 in the penalty.
    const double eps_L = element_av(elem_L);
    const double eps_R = element_av(elem_R);
    const bool av_active = eps_L > 0.0 || eps_R > 0.0;
    const double penalty_av =
        penalty_prefactor_ * (p + 1) * (p + 1) * 0.5 * (eps_L + eps_R) / std::min(h_L, h_R);

    GradUDyn grad_L(kSAVariables);
    GradUDyn grad_R(kSAVariables);
    DynVec U_L(kSAVariables);
    DynVec U_R(kSAVariables);
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const bool fast = residual_L.span_is_contiguous() && residual_R.span_is_contiguous() &&
                      phi_L.span_is_contiguous() && phi_R.span_is_contiguous() &&
                      dphi_L.span_is_contiguous() && dphi_R.span_is_contiguous();
    double* __restrict__ rL_ptr = residual_L.data();
    double* __restrict__ rR_ptr = residual_R.data();
    const double* __restrict__ phiL_ptr = phi_L.data();
    const double* __restrict__ phiR_ptr = phi_R.data();
    const double* __restrict__ dpL_ptr = dphi_L.data();
    const double* __restrict__ dpR_ptr = dphi_R.data();
    const bool has_perm = permutation.extent(0) > 0;
    const bool has_theta = (theta != 0.0);

    auto turb_jump_flux = [&](const PointData& pt, const double J[4], double GJx[4],
                              double GJy[4]) noexcept {
        const double mu_t = turbulent_flux_scale_ * pt.model.mu_t;
        const double lambda_t = -2.0 * mu_t / 3.0;
        const double rho = pt.density;
        const double rho_inv = 1.0 / rho;
        const double u = pt.velocity[0];
        const double v = pt.velocity[1];
        const double ju = (J[1] - u * J[0]) * rho_inv;
        const double jv = (J[2] - v * J[0]) * rho_inv;
        const double jdiv = ju * nx + jv * ny;
        double tau_xx = 2.0 * mu_t * (ju * nx) + lambda_t * jdiv;
        double tau_yy = 2.0 * mu_t * (jv * ny) + lambda_t * jdiv;
        double tau_xy = mu_t * (ju * ny + jv * nx);
        if (use_qcr) {
            const SAStress2 qcr =
                sa_qcr2000_correct(SAStress2{tau_xx, tau_xy, tau_yy}, pt.qcr_o_xy, ccr1);
            tau_xx = qcr.xx;
            tau_xy = qcr.xy;
            tau_yy = qcr.yy;
        }
        const double k2 = u * u + v * v;
        const double jp = gm1 * (J[3] - 0.5 * k2 * J[0] - rho * (u * ju + v * jv));
        const double jT = (rho * jp - pt.pressure * J[0]) * (rho_inv * rho_inv);
        const double cond = mu_t * cond_prefactor;
        const double qx = -cond * (jT * nx);
        const double qy = -cond * (jT * ny);
        GJx[1] = tau_xx;
        GJx[2] = tau_xy;
        GJx[3] = u * tau_xx + v * tau_xy - qx;
        GJy[1] = tau_xy;
        GJy[2] = tau_yy;
        GJy[3] = u * tau_xy + v * tau_yy - qy;
    };

    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const int q_R = has_perm ? permutation(q) : q;
        interpolate_and_gradient(state_L, phi_L, dphi_L, q, U_L, grad_L);
        interpolate_and_gradient(state_R, phi_R, dphi_R, q_R, U_R, grad_R);
        const PointData point_L = evaluate_face_point(U_L, grad_L);
        const PointData point_R = evaluate_face_point(U_R, grad_R);
        const TurbulentFlux turbulent_L = turbulent_flux(point_L);
        const TurbulentFlux turbulent_R = turbulent_flux(point_R);
        const double c_L = std::sqrt(gamma_ * point_L.pressure / point_L.density);
        const double c_R = std::sqrt(gamma_ * point_R.pressure / point_R.density);
        const double un_L = point_L.velocity[0] * nx + point_L.velocity[1] * ny;
        const double un_R = point_R.velocity[0] * nx + point_R.velocity[1] * ny;
        const double s_max = std::max(std::abs(un_L) + c_L, std::abs(un_R) + c_R);
        const double fn_L = U_L[1] * nx + U_L[2] * ny;
        const double fn_R = U_R[1] * nx + U_R[2] * ny;
        const double mass_flux = 0.5 * (fn_L + fn_R) - 0.5 * s_max * (U_R[0] - U_L[0]);
        const double flux_nu = mass_flux * (mass_flux >= 0.0 ? point_L.nu_tilde : point_R.nu_tilde);
        const double D_L = point_L.model.diffusion_coefficient;
        const double D_R = point_R.model.diffusion_coefficient;
        const double penalty_nu = penalty_prefactor_ * (p + 1) * (p + 1) *
                                  std::max(0.5 * (D_L + D_R), 0.0) / std::min(h_L, h_R);
        const double weight = weights[q] * face_length * 0.5;
        const double jump_nu = point_R.nu_tilde - point_L.nu_tilde;
        const double avg_flux_nu =
            0.5 * (D_L * (point_L.grad_nu_tilde[0] * nx + point_L.grad_nu_tilde[1] * ny) +
                   D_R * (point_R.grad_nu_tilde[0] * nx + point_R.grad_nu_tilde[1] * ny));

        const double J[4] = {U_L[0] - U_R[0], U_L[1] - U_R[1], U_L[2] - U_R[2], U_L[3] - U_R[3]};
        double GJLx[4], GJLy[4], GJRx[4], GJRy[4];
        turb_jump_flux(point_L, J, GJLx, GJLy);
        turb_jump_flux(point_R, J, GJRx, GJRy);

        const double pen_s = -0.5 * penalty_factor;
        const double tnet1 = 0.5 * ((turbulent_L.F[1] + turbulent_R.F[1]) * nx +
                                    (turbulent_L.G[1] + turbulent_R.G[1]) * ny) +
                             pen_s * ((GJLx[1] + GJRx[1]) * nx + (GJLy[1] + GJRy[1]) * ny);
        const double tnet2 = 0.5 * ((turbulent_L.F[2] + turbulent_R.F[2]) * nx +
                                    (turbulent_L.G[2] + turbulent_R.G[2]) * ny) +
                             pen_s * ((GJLx[2] + GJRx[2]) * nx + (GJLy[2] + GJRy[2]) * ny);
        const double tnet3 = 0.5 * ((turbulent_L.F[3] + turbulent_R.F[3]) * nx +
                                    (turbulent_L.G[3] + turbulent_R.G[3]) * ny) +
                             pen_s * ((GJLx[3] + GJRx[3]) * nx + (GJLy[3] + GJRy[3]) * ny);

        const double fnu_net = avg_flux_nu - flux_nu + penalty_nu * jump_nu;
        const double adj = 0.5 * theta * weight;
        const double dL_half_jn = 0.5 * D_L * jump_nu;
        const double dR_half_jn = 0.5 * D_R * jump_nu;

        if (fast) {
            const double* __restrict__ pL_q = phiL_ptr + static_cast<size_t>(q) * n_basis;
            const double* __restrict__ pR_q = phiR_ptr + static_cast<size_t>(q_R) * n_basis;
            const double* __restrict__ gL_q = dpL_ptr + static_cast<size_t>(q) * n_basis * 2;
            const double* __restrict__ gR_q = dpR_ptr + static_cast<size_t>(q_R) * n_basis * 2;
            for (int i = 0; i < n_basis; ++i) {
                const double wvL = weight * pL_q[i];
                const double wvR = weight * pR_q[i];
                const double gLx = gL_q[2 * i];
                const double gLy = gL_q[2 * i + 1];
                const double gRx = gR_q[2 * i];
                const double gRy = gR_q[2 * i + 1];
                const double gnL = gLx * nx + gLy * ny;
                const double gnR = gRx * nx + gRy * ny;
                double* __restrict__ rL = rL_ptr + static_cast<size_t>(i) * kSAVariables;
                double* __restrict__ rR = rR_ptr + static_cast<size_t>(i) * kSAVariables;
                if (has_theta) {
                    rL[1] += wvL * tnet1 + adj * (gLx * GJLx[1] + gLy * GJLy[1]);
                    rL[2] += wvL * tnet2 + adj * (gLx * GJLx[2] + gLy * GJLy[2]);
                    rL[3] += wvL * tnet3 + adj * (gLx * GJLx[3] + gLy * GJLy[3]);
                    rR[1] += -wvR * tnet1 + adj * (gRx * GJRx[1] + gRy * GJRy[1]);
                    rR[2] += -wvR * tnet2 + adj * (gRx * GJRx[2] + gRy * GJRy[2]);
                    rR[3] += -wvR * tnet3 + adj * (gRx * GJRx[3] + gRy * GJRy[3]);
                } else {
                    rL[1] += wvL * tnet1;
                    rL[2] += wvL * tnet2;
                    rL[3] += wvL * tnet3;
                    rR[1] -= wvR * tnet1;
                    rR[2] -= wvR * tnet2;
                    rR[3] -= wvR * tnet3;
                }
                rL[kNuT] += wvL * fnu_net - weight * dL_half_jn * gnL;
                rR[kNuT] += -wvR * fnu_net - weight * dR_half_jn * gnR;
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double wvL = weight * phi_L(q, i);
                const double wvR = weight * phi_R(q_R, i);
                const Vec2 grad_test_L = row2(dphi_L, q * n_basis + i);
                const Vec2 grad_test_R = row2(dphi_R, q_R * n_basis + i);
                const double gnL = grad_test_L[0] * nx + grad_test_L[1] * ny;
                const double gnR = grad_test_R[0] * nx + grad_test_R[1] * ny;
                residual_L(i, 1) += wvL * tnet1;
                residual_L(i, 2) += wvL * tnet2;
                residual_L(i, 3) += wvL * tnet3;
                residual_R(i, 1) -= wvR * tnet1;
                residual_R(i, 2) -= wvR * tnet2;
                residual_R(i, 3) -= wvR * tnet3;
                if (has_theta) {
                    residual_L(i, 1) += adj * (grad_test_L[0] * GJLx[1] + grad_test_L[1] * GJLy[1]);
                    residual_L(i, 2) += adj * (grad_test_L[0] * GJLx[2] + grad_test_L[1] * GJLy[2]);
                    residual_L(i, 3) += adj * (grad_test_L[0] * GJLx[3] + grad_test_L[1] * GJLy[3]);
                    residual_R(i, 1) += adj * (grad_test_R[0] * GJRx[1] + grad_test_R[1] * GJRy[1]);
                    residual_R(i, 2) += adj * (grad_test_R[0] * GJRx[2] + grad_test_R[1] * GJRy[2]);
                    residual_R(i, 3) += adj * (grad_test_R[0] * GJRx[3] + grad_test_R[1] * GJRy[3]);
                }
                residual_L(i, kNuT) += wvL * fnu_net - weight * dL_half_jn * gnL;
                residual_R(i, kNuT) += -wvR * fnu_net - weight * dR_half_jn * gnR;
            }
        }
        if (av_active) {
            for (int v = 0; v < kSAVariables; ++v) {
                const double jump = U_R[v] - U_L[v];
                const double avg_flux =
                    0.5 * (eps_L * dot(grad_L[v], normal) + eps_R * dot(grad_R[v], normal));
                for (int i = 0; i < n_basis; ++i) {
                    const double v_L = phi_L(q, i);
                    const double v_R = phi_R(q_R, i);
                    const double test_flux_L = eps_L * dot(row2(dphi_L, q * n_basis + i), normal);
                    const double test_flux_R = eps_R * dot(row2(dphi_R, q_R * n_basis + i), normal);
                    residual_L(i, v) +=
                        weight * (v_L * avg_flux - 0.5 * theta * test_flux_L * jump +
                                  penalty_av * v_L * jump);
                    residual_R(i, v) +=
                        weight * (-v_R * avg_flux - 0.5 * theta * test_flux_R * jump -
                                  penalty_av * v_R * jump);
                }
            }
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
    boundary_face_residual_pass_into(elem_id, face_id, state, face_data, mean_boundary, dg_space,
                                     residual, AssemblyPass::ALL, /*init_zero=*/true);
}

void SANegCoupledResidualOperator::boundary_face_residual_pass_into(
    int elem_id, int face_id, const DView2& state, const FaceData& face_data,
    const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
    const std::shared_ptr<DGSpace>& dg_space, const DView2& residual, AssemblyPass pass,
    bool init_zero) const {
    validate_state_shape(state);
    if (!mean_boundary) {
        throw std::invalid_argument(
            "SA-neg boundary residual requires a mean Euler boundary condition");
    }
    const int n_basis = static_cast<int>(state.extent(0));
    if (init_zero) {
        zero_in_place(residual);
    }
    if (pass != AssemblyPass::TURBULENT_ONLY) {
        laminar_form_.add_laminar_boundary_face_residual_into(elem_id, state, face_data,
                                                              mean_boundary, dg_space, residual);
    }
    if (pass == AssemblyPass::LAMINAR_ONLY) {
        return;
    }
    const SANegTurbulenceBoundaryData turbulence_boundary = boundary_data(elem_id, face_id);

    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = scalar_of(face_data.length);
    const double h = std::max(scalar_of(face_data.h_perp), kMeshSizeFloor);
    const double h_mean =
        std::max(NavierStokesWeakFormulation::penalty_length_scale(face_data), kMeshSizeFloor);
    const int p = dg_space->get_order();
    const double theta = laminar_form_.get_symmetry_parameter();
    const DView1& weights = dg_space->get_face_quad()->weights;
    GradUDyn gradient_L(kSAVariables);
    DynVec U_L(kSAVariables);
    const double pen_scale = -penalty_prefactor_ * (p + 1) * (p + 1) / h_mean;
    const bool has_theta = (theta != 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(face_data.quad_points, q);
        interpolate_and_gradient(state, face_data.phi, face_data.dphi_dx_face, q, U_L, gradient_L);
        const PointData point = evaluate_face_point(U_L, gradient_L);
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
        const double weight = weights[q] * face_length * 0.5;
        const double datum = turbulence_boundary.evaluate_diffusion_data(x);

        std::array<double, 4> turb_flux_n{};
        for (int variable = 1; variable < 4; ++variable) {
            const double pen_v =
                pen_scale * (GJ.F[variable] * normal[0] + GJ.G[variable] * normal[1]);
            turb_flux_n[variable] =
                turbulent.F[variable] * normal[0] + turbulent.G[variable] * normal[1] + pen_v;
        }
        if (mean_boundary->get_type() == BCTypeEuler::SLIP_WALL) {
            const double normal_traction = turb_flux_n[1] * normal[0] + turb_flux_n[2] * normal[1];
            turb_flux_n[1] = normal_traction * normal[0];
            turb_flux_n[2] = normal_traction * normal[1];
            turb_flux_n[3] = 0.0;
        }

        const double adj = theta * weight;
        for (int i = 0; i < n_basis; ++i) {
            const double v = face_data.phi(q, i);
            const Vec2 grad_test = row2(face_data.dphi_dx_face, q * n_basis + i);
            const double test_flux = D * dot(grad_test, normal);
            for (int variable = 1; variable < 4; ++variable) {
                residual(i, variable) += weight * v * turb_flux_n[variable];
                if (has_theta) {
                    residual(i, variable) +=
                        adj * (grad_test[0] * GJ.F[variable] + grad_test[1] * GJ.G[variable]);
                }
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
    const double* wd_ptr =
        (elem_id >= 0 && elem_id < n_elem_cached_ &&
         vol_elem_ptrs_[static_cast<size_t>(elem_id)] == &elem_data && q < n_vol_quad_cached_)
            ? &vol_wall_dist_[static_cast<size_t>(elem_id) * n_vol_quad_cached_ + q]
            : nullptr;
    const PointData point =
        evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                       row2(elem_data.quad_points_vol, q), &model_gradients, wd_ptr);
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
    const double* face_wd = find_cached_face_wall_dist(elem_id, face_data);
    GradUDyn gradient_q(kSAVariables);
    DynVec state_q(kSAVariables);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(face_data.quad_points, q);
        interpolate_and_gradient(state, face_data.phi, face_data.dphi_dx_face, q, state_q,
                                 gradient_q);
        const double* wd_ptr =
            (face_wd != nullptr && q < n_face_quad_cached_) ? &face_wd[q] : nullptr;
        const PointData point = evaluate_point(state_q, gradient_q, x, nullptr, wd_ptr);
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
        const double pen_scale = -penalty_prefactor_ * (p + 1) * (p + 1) / h_mean;
        const double penalty1 = pen_scale * (GJ.F[1] * normal[0] + GJ.G[1] * normal[1]);
        const double weight = weights[q] * face_length * 0.5;
        turbulent_consistency += weight * (physical.F[1] * normal[0] + physical.G[1] * normal[1]);
        turbulent_penalty += weight * penalty1;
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
    const double* vol_wd =
        (elem_id >= 0 && elem_id < n_elem_cached_ &&
         vol_elem_ptrs_[static_cast<size_t>(elem_id)] == &elem_data)
            ? (vol_wall_dist_.data() + static_cast<size_t>(elem_id) * n_vol_quad_cached_)
            : nullptr;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const ModelGradients model_gradients =
            model_gradients_at(cache, state, phi, elem_data.dphi_dx_vol, q);
        const double* wd_ptr = (vol_wd != nullptr && q < n_vol_quad_cached_) ? &vol_wd[q] : nullptr;
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q), &model_gradients, wd_ptr);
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
    const double* vol_wd =
        (elem_id >= 0 && elem_id < n_elem_cached_ &&
         vol_elem_ptrs_[static_cast<size_t>(elem_id)] == &elem_data)
            ? (vol_wall_dist_.data() + static_cast<size_t>(elem_id) * n_vol_quad_cached_)
            : nullptr;
    for (int q = 0; q < n_quad; ++q) {
        const ModelGradients model_gradients =
            model_gradients_at(cache, state, phi, elem_data.dphi_dx_vol, q);
        const double* wd_ptr = (vol_wd != nullptr && q < n_vol_quad_cached_) ? &vol_wd[q] : nullptr;
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q), &model_gradients, wd_ptr);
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

// ---------------------------------------------------------------------------------------------
// SANegCoupledSolver
// ---------------------------------------------------------------------------------------------

namespace {

inline void apply_mass_inverse_element(const DView2& minv, const DView2& res, const DView2& out,
                                       int n_basis, int n_vars) {
    if (n_vars == kSAVariables) {
        for (int i = 0; i < n_basis; ++i) {
            double acc[kSAVariables] = {0.0, 0.0, 0.0, 0.0, 0.0};
            for (int j = 0; j < n_basis; ++j) {
                const double mij = minv(i, j);
                for (int v = 0; v < kSAVariables; ++v) {
                    acc[v] += mij * res(j, v);
                }
            }
            for (int v = 0; v < kSAVariables; ++v) {
                out(i, v) = acc[v];
            }
        }
    } else {
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                double acc = 0.0;
                for (int j = 0; j < n_basis; ++j) {
                    acc += minv(i, j) * res(j, v);
                }
                out(i, v) = acc;
            }
        }
    }
}

inline void apply_mass_inverse_element_flat(const DView2& minv, const DView2& res, double* out,
                                            int n_basis, int n_vars) {
    if (n_vars == kSAVariables) {
        for (int i = 0; i < n_basis; ++i) {
            double acc[kSAVariables] = {0.0, 0.0, 0.0, 0.0, 0.0};
            for (int j = 0; j < n_basis; ++j) {
                const double mij = minv(i, j);
                for (int v = 0; v < kSAVariables; ++v) {
                    acc[v] += mij * res(j, v);
                }
            }
            for (int v = 0; v < kSAVariables; ++v) {
                out[i * kSAVariables + v] = acc[v];
            }
        }
    } else {
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                double acc = 0.0;
                for (int j = 0; j < n_basis; ++j) {
                    acc += minv(i, j) * res(j, v);
                }
                out[i * n_vars + v] = acc;
            }
        }
    }
}

std::shared_ptr<DGMesh>
require_sa_solver_inputs(const std::shared_ptr<DGMesh>& mesh,
                         const std::shared_ptr<SANegCoupledResidualOperator>& op) {
    if (!mesh || !mesh->get_dg_space() || !op) {
        throw std::invalid_argument(
            "SANegCoupledSolver requires an initialized DGMesh and residual operator");
    }
    return mesh;
}

}  // namespace

SANegCoupledSolver::SANegCoupledSolver(std::shared_ptr<DGMesh> mesh,
                                       std::shared_ptr<SANegCoupledResidualOperator> op)
    : mesh_(require_sa_solver_inputs(mesh, op)), op_(std::move(op)), assembler_(mesh_, op_),
      mass_inverse_blocks_(assembler_.assemble_mass_inverse_blocks()),
      adjacency_(build_face_adjacency(*mesh_)) {
    const int n_elem = mesh_->get_n_elements();
    element_h_.resize(static_cast<size_t>(n_elem), 0.0);
    for (int e = 0; e < n_elem; ++e) {
        const DView2 vertices = mesh_->get_element_vertices(e);
        const int n_vertices = static_cast<int>(vertices.extent(0));
        double h_elem = std::numeric_limits<double>::max();
        for (int i = 0; i < n_vertices; ++i) {
            for (int j = i + 1; j < n_vertices; ++j) {
                h_elem = std::min(h_elem, norm(row2(vertices, i) - row2(vertices, j)));
            }
        }
        element_h_[static_cast<size_t>(e)] = h_elem;
    }
}

void SANegCoupledSolver::update_base_from_residual_buf(const State& state, int n_basis,
                                                       int n_vars) const {
    const size_t n_elem = localized_res_buf_.size();
    const size_t stride = static_cast<size_t>(n_basis) * n_vars;
    if (base_rhs_.size() != n_elem) {
        base_rhs_.resize(n_elem);
    }
    if (base_state_.size() != n_elem) {
        base_state_.resize(n_elem);
    }
    if (probe_state_.size() != n_elem) {
        probe_state_.resize(n_elem);
    }
    for (size_t e = 0; e < n_elem; ++e) {
        if (static_cast<int>(base_rhs_[e].extent(0)) != n_basis ||
            static_cast<int>(base_rhs_[e].extent(1)) != n_vars) {
            base_rhs_[e] =
                DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "sa_neg_base_rhs"), n_basis,
                       n_vars);
        }
        if (static_cast<int>(base_state_[e].extent(0)) != n_basis ||
            static_cast<int>(base_state_[e].extent(1)) != n_vars) {
            base_state_[e] =
                DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "sa_neg_base_state"),
                       n_basis, n_vars);
        }
        if (static_cast<int>(probe_state_[e].extent(0)) != n_basis ||
            static_cast<int>(probe_state_[e].extent(1)) != n_vars) {
            probe_state_[e] =
                DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "sa_neg_probe_state"),
                       n_basis, n_vars);
        }
    }
    base_rhs_flat_.resize(n_elem * stride);
    Kokkos::parallel_for(
        "sa_neg_rhs_base_mass_inv",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, static_cast<int>(n_elem)),
        [&](const int e) {
            const size_t ue = static_cast<size_t>(e);
            const DView2& src_s = state[ue];
            const DView2& bs = base_state_[ue];
            const DView2& ps = probe_state_[ue];
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    const double val = src_s(i, v);
                    bs(i, v) = val;
                    ps(i, v) = val;
                }
            }
            const DView2& minv = mass_inverse_blocks_[ue];
            const DView2& res = localized_res_buf_[ue];
            const DView2& out = base_rhs_[ue];
            double* out_flat = base_rhs_flat_.data() + ue * stride;
            apply_mass_inverse_element(minv, res, out, n_basis, n_vars);
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    out_flat[i * n_vars + v] = out(i, v);
                }
            }
        });
    base_valid_ = true;
    base_lam_valid_ = false;
    base_mesh_generation_ = mesh_->generation();
    base_settings_generation_ = op_->settings_generation();
}

void SANegCoupledSolver::ensure_base_laminar_cache(int n_basis, int n_vars) const {
    if (base_lam_valid_) {
        return;
    }
    const int n_elem = mesh_->get_n_elements();
    const auto dg_space = mesh_->get_dg_space();
    const int n_vq = static_cast<int>(dg_space->get_volume_quad()->weights.extent(0));
    const auto& interior_faces = mesh_->get_interior_faces();
    const auto& boundary_faces = mesh_->get_boundary_faces();
    const size_t n_if = interior_faces.size();
    const size_t n_bf = boundary_faces.size();
    const int n_local = n_basis * n_vars;

    auto size_flat_views = [&](std::vector<double>& flat, State& views, size_t count) {
        const size_t needed = count * static_cast<size_t>(n_local);
        const double* old_ptr = flat.data();
        if (flat.size() < needed) {
            flat.resize(needed);
        }
        const bool ptr_changed = (flat.data() != old_ptr);
        if (ptr_changed || views.size() < count ||
            (count > 0 && (static_cast<int>(views[0].extent(0)) != n_basis ||
                           static_cast<int>(views[0].extent(1)) != n_vars))) {
            views.resize(count);
            for (size_t idx = 0; idx < count; ++idx) {
                views[idx] = DView2(flat.data() + idx * static_cast<size_t>(n_local),
                                    static_cast<size_t>(n_basis), static_cast<size_t>(n_vars));
            }
        }
    };
    op_->reserve_thread_scratch(n_basis, n_vq);
    size_flat_views(base_lam_vol_flat_, base_lam_vol_views_, static_cast<size_t>(n_elem));
    size_flat_views(base_lam_fL_flat_, base_lam_fL_views_, n_if);
    size_flat_views(base_lam_fR_flat_, base_lam_fR_views_, n_if);
    size_flat_views(base_lam_bf_flat_, base_lam_bf_views_, n_bf);

    const SANegCoupledResidualOperator& op = *op_;
    const int team_size = std::max(
        1, std::min(static_cast<int>(Kokkos::DefaultHostExecutionSpace().concurrency()), 64));
    using TeamPolicy = Kokkos::TeamPolicy<Kokkos::DefaultHostExecutionSpace>;
    using MemberType = typename TeamPolicy::member_type;
    FirstError error;
    Kokkos::parallel_for(
        "sa_neg_base_laminar_cache", TeamPolicy(1, team_size), [&](const MemberType& team) {
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, n_elem), [&](const int e) {
                try {
                    op.volume_residual_pass_into(
                        e, base_state_[static_cast<size_t>(e)], mesh_->get_element_data(e),
                        dg_space, base_lam_vol_views_[static_cast<size_t>(e)],
                        SANegCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY,
                        /*init_zero=*/true);
                } catch (...) {
                    error.capture(static_cast<std::size_t>(e));
                }
            });
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, n_if), [&](const std::size_t uf) {
                const auto& face = interior_faces[uf];
                try {
                    op.interior_face_residual_pass_into(
                        face.elem_L, face.elem_R, base_state_[face.elem_L],
                        base_state_[face.elem_R],
                        mesh_->get_element_face_data(face.elem_L, face.face_L),
                        mesh_->get_element_face_data(face.elem_R, face.face_R), dg_space,
                        face.permutation, base_lam_fL_views_[uf], base_lam_fR_views_[uf],
                        SANegCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY,
                        /*init_zero=*/true);
                } catch (...) {
                    error.capture(uf);
                }
            });
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, n_bf), [&](const std::size_t ub) {
                const int elem_id = boundary_faces[ub].first;
                const int face_id = boundary_faces[ub].second;
                try {
                    op.boundary_face_residual_pass_into(
                        elem_id, face_id, base_state_[elem_id],
                        mesh_->get_element_face_data(elem_id, face_id),
                        mesh_->get_boundary_condition_euler(elem_id, face_id), dg_space,
                        base_lam_bf_views_[ub],
                        SANegCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY,
                        /*init_zero=*/true);
                } catch (...) {
                    error.capture(ub);
                }
            });
        });
    error.rethrow();
    base_lam_valid_ = true;
}

SANegCoupledSolver::State SANegCoupledSolver::compute_rhs(const State& state) const {
    assembler_.invalidate_base();
    (void)assembler_.assemble_localized_into(state, localized_res_buf_, localized_affected_,
                                             /*copy_unchanged=*/false);
    const size_t n_elem = state.size();
    const int n_basis = n_elem > 0 ? static_cast<int>(state[0].extent(0)) : 0;
    const int n_vars = n_elem > 0 ? static_cast<int>(state[0].extent(1)) : 0;
    update_base_from_residual_buf(state, n_basis, n_vars);

    State result(n_elem);
    for (size_t e = 0; e < n_elem; ++e) {
        result[e] =
            DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "sa_neg_rhs"), n_basis, n_vars);
    }
    Kokkos::parallel_for(
        "sa_neg_rhs_copy",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, static_cast<int>(n_elem)),
        [&](const int e) {
            const size_t ue = static_cast<size_t>(e);
            const DView2& src = base_rhs_[ue];
            const DView2& dst = result[ue];
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    dst(i, v) = src(i, v);
                }
            }
        });
    return result;
}

SANegCoupledSolver::State SANegCoupledSolver::compute_rhs_localized(const State& state) const {
    const size_t n_elem = state.size();
    const int n_basis = n_elem > 0 ? static_cast<int>(state[0].extent(0)) : 0;
    const int n_vars = n_elem > 0 ? static_cast<int>(state[0].extent(1)) : 0;
    if (!base_valid_ || base_mesh_generation_ != mesh_->generation() ||
        base_settings_generation_ != op_->settings_generation()) {
        assembler_.invalidate_base();
    }
    const bool local_hit = assembler_.assemble_localized_into(
        state, localized_res_buf_, localized_affected_, /*copy_unchanged=*/false);
    if (!local_hit) {
        update_base_from_residual_buf(state, n_basis, n_vars);
    }
    // Always return fresh owned Views so caller mutations never alias base_rhs_.
    State result(n_elem);
    for (size_t e = 0; e < n_elem; ++e) {
        result[e] = DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "sa_neg_rhs_local"),
                           n_basis, n_vars);
    }
    if (!local_hit) {
        Kokkos::parallel_for(
            "sa_neg_rhs_local_full_copy",
            Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, static_cast<int>(n_elem)),
            [&](const int e) {
                const size_t ue = static_cast<size_t>(e);
                const DView2& src = base_rhs_[ue];
                const DView2& dst = result[ue];
                for (int i = 0; i < n_basis; ++i) {
                    for (int v = 0; v < n_vars; ++v) {
                        dst(i, v) = src(i, v);
                    }
                }
            });
        return result;
    }
    localized_affected_mark_.assign(n_elem, 0);
    for (int e : localized_affected_) {
        localized_affected_mark_[static_cast<size_t>(e)] = 1;
    }
    Kokkos::parallel_for(
        "sa_neg_rhs_local_mass_inv",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, static_cast<int>(n_elem)),
        [&](const int e) {
            const size_t ue = static_cast<size_t>(e);
            const DView2& out = result[ue];
            if (localized_affected_mark_[ue] == 0) {
                const DView2& base = base_rhs_[ue];
                for (int i = 0; i < n_basis; ++i) {
                    for (int v = 0; v < n_vars; ++v) {
                        out(i, v) = base(i, v);
                    }
                }
                return;
            }
            apply_mass_inverse_element(mass_inverse_blocks_[ue], localized_res_buf_[ue], out,
                                       n_basis, n_vars);
        });
    return result;
}

std::vector<double> SANegCoupledSolver::compute_rhs_localized_flat(const State& state) const {
    const size_t n_elem = state.size();
    const int n_basis = n_elem > 0 ? static_cast<int>(state[0].extent(0)) : 0;
    const int n_vars = n_elem > 0 ? static_cast<int>(state[0].extent(1)) : 0;
    if (!base_valid_ || base_mesh_generation_ != mesh_->generation() ||
        base_settings_generation_ != op_->settings_generation()) {
        assembler_.invalidate_base();
    }
    const bool local_hit = assembler_.assemble_localized_into(
        state, localized_res_buf_, localized_affected_, /*copy_unchanged=*/false);
    if (!local_hit) {
        update_base_from_residual_buf(state, n_basis, n_vars);
        return base_rhs_flat_;
    }
    std::vector<double> out_flat = base_rhs_flat_;
    const size_t stride = static_cast<size_t>(n_basis) * n_vars;
    Kokkos::parallel_for(
        "sa_neg_rhs_local_flat_mass_inv",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, localized_affected_.size()),
        [&](const size_t k) {
            const size_t ue = static_cast<size_t>(localized_affected_[k]);
            apply_mass_inverse_element_flat(mass_inverse_blocks_[ue], localized_res_buf_[ue],
                                            out_flat.data() + ue * stride, n_basis, n_vars);
        });
    return out_flat;
}

bool SANegCoupledSolver::probe_color_jacobian(const ColorProbeTopology& topo, int basis_idx,
                                              int var_idx, const State& u_state, bool verify_base,
                                              const std::vector<double>& eps_of_elem,
                                              const std::vector<double>& F0,
                                              ElementBlockJacobian& jacobian) const {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    // Fall back cleanly when artificial viscosity is active (rare) or state shape is unexpected.
    if (op_->artificial_viscosity().scale > 0.0) {
        return false;
    }
    const int n_elem = mesh_->get_n_elements();
    const auto dg_space = mesh_->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = kSAVariables;
    if (static_cast<int>(u_state.size()) != n_elem || n_elem == 0) {
        return false;
    }
    const std::uint64_t mesh_gen = mesh_->generation();
    const std::uint64_t settings_gen = op_->settings_generation();

    // Ensure the cached base matches u_state (verified once per Jacobian refresh for rejected-step
    // safety; zero cost on subsequent probes of the same refresh).
    bool need_reprime = !base_valid_ || base_mesh_generation_ != mesh_gen ||
                        base_settings_generation_ != settings_gen || !assembler_.has_valid_base() ||
                        static_cast<int>(base_state_.size()) != n_elem ||
                        static_cast<int>(probe_state_.size()) != n_elem;
    if (!need_reprime && verify_base) {
        for (int e = 0; e < n_elem && !need_reprime; ++e) {
            const DView2& a = u_state[static_cast<size_t>(e)];
            const DView2& b = base_state_[static_cast<size_t>(e)];
            if (a.extent(0) != b.extent(0) || a.extent(1) != b.extent(1)) {
                need_reprime = true;
                break;
            }
            if (a.span_is_contiguous() && b.span_is_contiguous()) {
                if (std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) != 0) {
                    need_reprime = true;
                }
            } else {
                for (int i = 0; i < n_basis && !need_reprime; ++i) {
                    for (int v = 0; v < n_vars; ++v) {
                        const double av = a(i, v);
                        const double bv = b(i, v);
                        if (std::memcmp(&av, &bv, sizeof(double)) != 0) {
                            need_reprime = true;
                            break;
                        }
                    }
                }
            }
        }
    }
    if (need_reprime) {
        (void)compute_rhs(u_state);
    }
    if (!assembler_.has_valid_base() || !op_->can_prepare_local(probe_state_, *mesh_)) {
        return false;
    }

    const int n_local = n_basis * n_vars;
    const int n_vq = static_cast<int>(dg_space->get_volume_quad()->weights.extent(0));
    const auto& interior_faces = mesh_->get_interior_faces();
    const auto& boundary_faces = mesh_->get_boundary_faces();
    const size_t n_if = interior_faces.size();
    const size_t n_bf = boundary_faces.size();
    const auto& elem_ifaces = assembler_.element_interior_faces();
    const auto& elem_bfaces = assembler_.element_boundary_faces();

    // Precompute and cache per-color face topology once per mesh/coloring.
    std::uint64_t ghash = 14695981039346656037ULL;
    for (int e : topo.group) {
        ghash ^= static_cast<std::uint64_t>(e) + 0x9e3779b97f4a7c15ULL;
        ghash *= 1099511628211ULL;
    }
    if (color_face_cache_generation_ != mesh_gen) {
        color_face_cache_.clear();
        color_face_cache_generation_ = mesh_gen;
    }
    if (static_cast<size_t>(topo.color_id) >= color_face_cache_.size()) {
        color_face_cache_.resize(static_cast<size_t>(topo.color_id) + 1);
    }
    ColorFaceTopology& ccache = color_face_cache_[static_cast<size_t>(topo.color_id)];
    if (ccache.group_size != topo.group.size() || ccache.group_hash != ghash) {
        ccache.group_size = topo.group.size();
        ccache.group_hash = ghash;
        ccache.iface_changed_slot.assign(n_if, -1);
        ccache.bface_changed_slot.assign(n_bf, -1);
        ccache.changed_ifaces.clear();
        ccache.changed_bfaces.clear();
        for (int e : topo.group) {
            for (int f : elem_ifaces[static_cast<size_t>(e)]) {
                if (ccache.iface_changed_slot[static_cast<size_t>(f)] < 0) {
                    ccache.iface_changed_slot[static_cast<size_t>(f)] = 0;
                    ccache.changed_ifaces.push_back(f);
                }
            }
            for (int b : elem_bfaces[static_cast<size_t>(e)]) {
                if (ccache.bface_changed_slot[static_cast<size_t>(b)] < 0) {
                    ccache.bface_changed_slot[static_cast<size_t>(b)] = 0;
                    ccache.changed_bfaces.push_back(b);
                }
            }
        }
        std::sort(ccache.changed_ifaces.begin(), ccache.changed_ifaces.end());
        std::sort(ccache.changed_bfaces.begin(), ccache.changed_bfaces.end());
        for (size_t k = 0; k < ccache.changed_ifaces.size(); ++k) {
            ccache.iface_changed_slot[static_cast<size_t>(ccache.changed_ifaces[k])] =
                static_cast<int>(k);
        }
        for (size_t k = 0; k < ccache.changed_bfaces.size(); ++k) {
            ccache.bface_changed_slot[static_cast<size_t>(ccache.changed_bfaces[k])] =
                static_cast<int>(k);
        }

        const auto& coupled_vel = op_->elem_has_coupled_vel_bface(*mesh_);
        const auto& noslip_bf = op_->elem_has_noslip_bface(*mesh_);
        const auto& dir_bf = op_->elem_has_dirichlet_bface(*mesh_);
        ccache.changed_iface_flags.resize(ccache.changed_ifaces.size());
        for (size_t k = 0; k < ccache.changed_ifaces.size(); ++k) {
            const auto& face = interior_faces[static_cast<size_t>(ccache.changed_ifaces[k])];
            const size_t eL = static_cast<size_t>(face.elem_L);
            const size_t eR = static_cast<size_t>(face.elem_R);
            const std::uint8_t fl = ((coupled_vel[eL] != 0 || coupled_vel[eR] != 0) ? 1u : 0u) |
                                    ((noslip_bf[eL] != 0 || noslip_bf[eR] != 0) ? 2u : 0u) |
                                    ((dir_bf[eL] != 0 || dir_bf[eR] != 0) ? 4u : 0u);
            ccache.changed_iface_flags[k] = fl;
        }
        std::vector<int> elem_group_slot(static_cast<size_t>(n_elem), -1);
        for (size_t g = 0; g < topo.group.size(); ++g) {
            elem_group_slot[static_cast<size_t>(topo.group[g])] = static_cast<int>(g);
        }
        ccache.affected_group_slot.resize(topo.affected.size());
        for (size_t k = 0; k < topo.affected.size(); ++k) {
            ccache.affected_group_slot[k] = elem_group_slot[static_cast<size_t>(topo.affected[k])];
        }
    }

    // SERIAL: size compact contiguous flat buffers + pre-sliced unmanaged views outside TeamPolicy.
    auto size_flat_views = [&](std::vector<double>& flat, State& views, size_t count) {
        const size_t needed = count * static_cast<size_t>(n_local);
        const double* old_ptr = flat.data();
        if (flat.size() < needed) {
            flat.resize(needed);
        }
        const bool ptr_changed = (flat.data() != old_ptr);
        if (ptr_changed || views.size() < count ||
            (count > 0 && (static_cast<int>(views[0].extent(0)) != n_basis ||
                           static_cast<int>(views[0].extent(1)) != n_vars))) {
            views.resize(count);
            for (size_t idx = 0; idx < count; ++idx) {
                views[idx] = DView2(flat.data() + idx * static_cast<size_t>(n_local),
                                    static_cast<size_t>(n_basis), static_cast<size_t>(n_vars));
            }
        }
    };
    const std::uint8_t var_mask = static_cast<std::uint8_t>(1u << var_idx);
    const SANegCoupledResidualOperator& op = *op_;
    const bool any_lift = op.use_lifted_gradients();
    const std::uint8_t base_lift_bits = op.active_lift_bits_for_var(var_mask, false, false, false);
    const bool do_laminar = var_idx < 4;
    // When base_lift_bits == 0 (v == 3 rho*E, or non-lifted gradients), NO interior-face lift jump
    // changes -> non-group elements have bit-identical state and lifts, so volume & lift run ONLY
    // on topo.group!
    const bool vol_group_only = (base_lift_bits == 0);
    if (!do_laminar || !vol_group_only) {
        // Needed on v == 4 (skip all laminar terms) and on v == 0,1,2 non-group elements (skip 80%
        // of laminar volume terms). Computed lazily once per Jacobian refresh.
        ensure_base_laminar_cache(n_basis, n_vars);
    }
    const size_t n_grp = topo.group.size();
    const size_t n_aff = topo.affected.size();
    const size_t n_chg_if = ccache.changed_ifaces.size();
    const size_t n_chg_bf = ccache.changed_bfaces.size();
    const int n_fq = static_cast<int>(dg_space->get_face_quad()->weights.extent(0));
    op_->reserve_thread_scratch(n_basis, n_vq);
    if (any_lift) {
        op_->prepare_selective_lift_buffers(*mesh_);
        if (base_lift_bits != 0) {
            const size_t jump_needed = n_chg_if * static_cast<size_t>(n_fq) * 4;
            if (probe_lift_face_jumps_.size() < jump_needed) {
                probe_lift_face_jumps_.resize(jump_needed);
            }
        }
    }
    size_flat_views(probe_vol_flat_, probe_vol_views_, vol_group_only ? n_grp : n_aff);
    size_flat_views(probe_face_L_flat_, probe_face_L_views_, n_chg_if);
    size_flat_views(probe_face_R_flat_, probe_face_R_views_, n_chg_if);
    size_flat_views(probe_bface_flat_, probe_bface_views_, n_chg_bf);

    // Perturb only topo.group in place and guarantee restoration on scope exit.
    for (int e : topo.group) {
        probe_state_[static_cast<size_t>(e)](basis_idx, var_idx) =
            base_state_[static_cast<size_t>(e)](basis_idx, var_idx) +
            eps_of_elem[static_cast<size_t>(e)];
    }
    struct RestoreGuard {
        const std::vector<int>& group;
        const State& base;
        State& probe;
        int i;
        int v;
        ~RestoreGuard() {
            for (int e : group) {
                probe[static_cast<size_t>(e)](i, v) = base[static_cast<size_t>(e)](i, v);
            }
        }
    } restore_guard{topo.group, base_state_, probe_state_, basis_idx, var_idx};

    const auto& base_vol = assembler_.base_volume();
    const auto& base_fL = assembler_.base_face_L();
    const auto& base_fR = assembler_.base_face_R();
    const auto& base_bf = assembler_.base_bface();
    const int local_col = basis_idx * n_vars + var_idx;

    const double* __restrict__ lam_vol_base = base_lam_vol_flat_.data();
    const double* __restrict__ lam_fL_base = base_lam_fL_flat_.data();
    const double* __restrict__ lam_fR_base = base_lam_fR_flat_.data();
    const double* __restrict__ lam_bf_base = base_lam_bf_flat_.data();
    double* __restrict__ pv_base = probe_vol_flat_.data();
    double* __restrict__ pfL_base = probe_face_L_flat_.data();
    double* __restrict__ pfR_base = probe_face_R_flat_.data();
    double* __restrict__ pbf_base = probe_bface_flat_.data();
    const int* __restrict__ if_slot = ccache.iface_changed_slot.data();
    const int* __restrict__ bf_slot = ccache.bface_changed_slot.data();
    const int* __restrict__ aff_grp = ccache.affected_group_slot.data();
    double* __restrict__ probe_jumps = probe_lift_face_jumps_.data();

    const int team_size = std::max(
        1, std::min(static_cast<int>(Kokkos::DefaultHostExecutionSpace().concurrency()), 64));
    using TeamPolicy = Kokkos::TeamPolicy<Kokkos::DefaultHostExecutionSpace>;
    using MemberType = typename TeamPolicy::member_type;
    FirstError error;
    std::atomic<bool> failed{false};

    Kokkos::parallel_for(
        "sa_neg_fused_color_probe", TeamPolicy(1, team_size), [&](const MemberType& team) {
            // Stage 1: Variable-selective, face-centric, topologically pruned BR2 lift.
            if (any_lift) {
                if (base_lift_bits != 0) {
                    Kokkos::parallel_for(
                        Kokkos::TeamThreadRange(team, n_chg_if), [&](const std::size_t k) {
                            const int f = ccache.changed_ifaces[k];
                            const std::uint8_t fl = ccache.changed_iface_flags[k];
                            const std::uint8_t bits = op.active_lift_bits_for_var(
                                var_mask, (fl & 1u) != 0, (fl & 2u) != 0, (fl & 4u) != 0);
                            try {
                                op.compute_interior_face_lift_jump_into(
                                    probe_state_, *mesh_, f, bits,
                                    probe_jumps + k * static_cast<size_t>(n_fq) * 4);
                            } catch (...) {
                                failed.store(true, std::memory_order_relaxed);
                                error.capture(static_cast<std::size_t>(f));
                            }
                        });
                    team.team_barrier();
                    if (!failed.load(std::memory_order_relaxed)) {
                        Kokkos::parallel_for(
                            Kokkos::TeamThreadRange(team, n_aff), [&](const std::size_t k) {
                                const int e = topo.affected[k];
                                try {
                                    op.gather_and_solve_element_lift_selective(
                                        probe_state_, *mesh_, e, var_mask, if_slot, probe_jumps,
                                        /*use_base_jumps=*/true);
                                } catch (...) {
                                    failed.store(true, std::memory_order_relaxed);
                                    error.capture(static_cast<std::size_t>(e));
                                }
                            });
                    }
                } else {
                    Kokkos::parallel_for(
                        Kokkos::TeamThreadRange(team, n_grp), [&](const std::size_t g) {
                            const int e = topo.group[g];
                            try {
                                op.gather_and_solve_element_lift_selective(
                                    probe_state_, *mesh_, e, var_mask, nullptr, nullptr,
                                    /*use_base_jumps=*/true);
                            } catch (...) {
                                failed.store(true, std::memory_order_relaxed);
                                error.capture(static_cast<std::size_t>(e));
                            }
                        });
                }
                team.team_barrier();
            }

            if (failed.load(std::memory_order_relaxed)) {
                return;
            }

            // Stage 2: Volume + interior face + boundary face residuals (topologically pruned:
            // laminar volume ALWAYS runs on topo.group only; on vol_group_only, full volume runs
            // on topo.group only and non-group elements read assembler_.base_volume()[e]).
            const auto face_pass = do_laminar
                                       ? SANegCoupledResidualOperator::AssemblyPass::ALL
                                       : SANegCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY;
            if (vol_group_only) {
                Kokkos::parallel_for(
                    Kokkos::TeamThreadRange(team, n_grp), [&](const std::size_t g) {
                        const int e = topo.group[g];
                        const size_t ue = static_cast<size_t>(e);
                        try {
                            if (!do_laminar) {
                                std::memcpy(pv_base + g * static_cast<size_t>(n_local),
                                            lam_vol_base + ue * static_cast<size_t>(n_local),
                                            static_cast<size_t>(n_local) * sizeof(double));
                            }
                            op.volume_residual_pass_into(e, probe_state_[ue],
                                                         mesh_->get_element_data(e), dg_space,
                                                         probe_vol_views_[g], face_pass,
                                                         /*init_zero=*/do_laminar);
                        } catch (...) {
                            failed.store(true, std::memory_order_relaxed);
                            error.capture(ue);
                        }
                    });
            } else {
                Kokkos::parallel_for(
                    Kokkos::TeamThreadRange(team, n_aff), [&](const std::size_t k) {
                        const int e = topo.affected[k];
                        const size_t ue = static_cast<size_t>(e);
                        const bool eval_lam = do_laminar && (aff_grp[k] >= 0);
                        try {
                            if (!eval_lam) {
                                std::memcpy(pv_base + k * static_cast<size_t>(n_local),
                                            lam_vol_base + ue * static_cast<size_t>(n_local),
                                            static_cast<size_t>(n_local) * sizeof(double));
                            }
                            op.volume_residual_pass_into(
                                e, probe_state_[ue], mesh_->get_element_data(e), dg_space,
                                probe_vol_views_[k],
                                eval_lam
                                    ? SANegCoupledResidualOperator::AssemblyPass::ALL
                                    : SANegCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY,
                                /*init_zero=*/eval_lam);
                        } catch (...) {
                            failed.store(true, std::memory_order_relaxed);
                            error.capture(ue);
                        }
                    });
            }

            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, n_chg_if), [&](const std::size_t k) {
                const int f = ccache.changed_ifaces[k];
                const size_t uf = static_cast<size_t>(f);
                const auto& face = interior_faces[uf];
                try {
                    if (!do_laminar) {
                        std::memcpy(pfL_base + k * static_cast<size_t>(n_local),
                                    lam_fL_base + uf * static_cast<size_t>(n_local),
                                    static_cast<size_t>(n_local) * sizeof(double));
                        std::memcpy(pfR_base + k * static_cast<size_t>(n_local),
                                    lam_fR_base + uf * static_cast<size_t>(n_local),
                                    static_cast<size_t>(n_local) * sizeof(double));
                    }
                    op.interior_face_residual_pass_into(
                        face.elem_L, face.elem_R, probe_state_[face.elem_L],
                        probe_state_[face.elem_R],
                        mesh_->get_element_face_data(face.elem_L, face.face_L),
                        mesh_->get_element_face_data(face.elem_R, face.face_R), dg_space,
                        face.permutation, probe_face_L_views_[k], probe_face_R_views_[k], face_pass,
                        /*init_zero=*/do_laminar);
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                    error.capture(uf);
                }
            });

            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, n_chg_bf), [&](const std::size_t k) {
                const int b = ccache.changed_bfaces[k];
                const size_t ub = static_cast<size_t>(b);
                const int elem_id = boundary_faces[ub].first;
                const int face_id = boundary_faces[ub].second;
                try {
                    if (!do_laminar) {
                        std::memcpy(pbf_base + k * static_cast<size_t>(n_local),
                                    lam_bf_base + ub * static_cast<size_t>(n_local),
                                    static_cast<size_t>(n_local) * sizeof(double));
                    }
                    op.boundary_face_residual_pass_into(
                        elem_id, face_id, probe_state_[elem_id],
                        mesh_->get_element_face_data(elem_id, face_id),
                        mesh_->get_boundary_condition_euler(elem_id, face_id), dg_space,
                        probe_bface_views_[k], face_pass, /*init_zero=*/do_laminar);
                } catch (...) {
                    failed.store(true, std::memory_order_relaxed);
                    error.capture(ub);
                }
            });

            team.team_barrier();
            if (failed.load(std::memory_order_relaxed)) {
                return;
            }

            // Stage 3: Fused gather (exact ascending face order, contiguous raw pointers) + M^{-1}
            // + direct Jacobian column write.
            Kokkos::parallel_for(Kokkos::TeamThreadRange(team, n_aff), [&](const std::size_t k) {
                const int slot = topo.jacobian_slot[k];
                if (slot < 0) {
                    return;
                }
                const int e = topo.affected[k];
                const size_t ue = static_cast<size_t>(e);
                const int gslot = aff_grp[k];
                const double eps = eps_of_elem[static_cast<size_t>(topo.responsible[k])];
                const double* __restrict__ f0_e = F0.data() + ue * static_cast<size_t>(n_local);
                const DView2& minv = mass_inverse_blocks_[ue];
                double* __restrict__ jac_blk = jacobian.block_data(e, slot);

                double stack_rt[64 * 5];
                std::vector<double> heap_rt;
                double* __restrict__ rt = stack_rt;
                if (n_basis > 64) {
                    heap_rt.resize(static_cast<size_t>(n_local));
                    rt = heap_rt.data();
                }

                const double* __restrict__ pv =
                    vol_group_only ? (gslot >= 0 ? (pv_base + static_cast<size_t>(gslot) * n_local)
                                                 : base_vol[ue].data())
                                   : (pv_base + k * static_cast<size_t>(n_local));
                for (int m = 0; m < n_local; ++m) {
                    rt[m] = pv[m];
                }
                for (const int f : elem_ifaces[ue]) {
                    const size_t uf = static_cast<size_t>(f);
                    const int s_f = if_slot[uf];
                    if (interior_faces[uf].elem_L == e) {
                        const double* __restrict__ src =
                            s_f >= 0 ? (pfL_base + static_cast<size_t>(s_f) * n_local)
                                     : base_fL[uf].data();
                        for (int m = 0; m < n_local; ++m) {
                            rt[m] += src[m];
                        }
                    }
                    if (interior_faces[uf].elem_R == e) {
                        const double* __restrict__ src =
                            s_f >= 0 ? (pfR_base + static_cast<size_t>(s_f) * n_local)
                                     : base_fR[uf].data();
                        for (int m = 0; m < n_local; ++m) {
                            rt[m] += src[m];
                        }
                    }
                }
                for (const int b : elem_bfaces[ue]) {
                    const size_t ub = static_cast<size_t>(b);
                    const int s_b = bf_slot[ub];
                    const double* __restrict__ src =
                        s_b >= 0 ? (pbf_base + static_cast<size_t>(s_b) * n_local)
                                 : base_bf[ub].data();
                    for (int m = 0; m < n_local; ++m) {
                        rt[m] += src[m];
                    }
                }

                const double* __restrict__ minv_ptr = minv.data();
                for (int i = 0; i < n_basis; ++i) {
                    const double* __restrict__ mi = minv_ptr + static_cast<size_t>(i) * n_basis;
                    double acc0 = 0.0, acc1 = 0.0, acc2 = 0.0, acc3 = 0.0, acc4 = 0.0;
                    for (int j = 0; j < n_basis; ++j) {
                        const double mij = mi[j];
                        const double* __restrict__ rj = rt + j * kSAVariables;
                        acc0 += mij * rj[0];
                        acc1 += mij * rj[1];
                        acc2 += mij * rj[2];
                        acc3 += mij * rj[3];
                        acc4 += mij * rj[4];
                    }
                    const int r0 = i * kSAVariables;
                    jac_blk[static_cast<size_t>(r0 + 0) * n_local + local_col] =
                        (acc0 - f0_e[r0 + 0]) / eps;
                    jac_blk[static_cast<size_t>(r0 + 1) * n_local + local_col] =
                        (acc1 - f0_e[r0 + 1]) / eps;
                    jac_blk[static_cast<size_t>(r0 + 2) * n_local + local_col] =
                        (acc2 - f0_e[r0 + 2]) / eps;
                    jac_blk[static_cast<size_t>(r0 + 3) * n_local + local_col] =
                        (acc3 - f0_e[r0 + 3]) / eps;
                    jac_blk[static_cast<size_t>(r0 + 4) * n_local + local_col] =
                        (acc4 - f0_e[r0 + 4]) / eps;
                }
            });
        });
    error.rethrow();

    assembler_.record_localized_evaluation();
    return true;
}

std::vector<double> SANegCoupledSolver::stability_rates(const State& state) const {
    op_->prepare_residual(state, *mesh_);
    const auto space = mesh_->get_dg_space();
    const int n_elem = mesh_->get_n_elements();
    std::vector<double> rates(static_cast<size_t>(n_elem));
    FirstError error;
    Kokkos::parallel_for("sa_neg_stability_rates",
                         Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, n_elem),
                         [&](const int e) {
                             try {
                                 rates[static_cast<size_t>(e)] = op_->local_stability_rate(
                                     e, state[static_cast<size_t>(e)], mesh_->get_element_data(e),
                                     space, element_h_[static_cast<size_t>(e)]);
                             } catch (...) {
                                 error.capture(static_cast<std::size_t>(e));
                             }
                         });
    error.rethrow();
    return rates;
}

}  // namespace dgfem
