/**
 * @file sst_coupled_residual.cpp
 * @brief Standalone six-state SST residual operator.
 */

#include "dgfem/turbulence/sst_coupled_residual.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/first_error.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"
#include "dgfem/weak_forms/body_force_source.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"
#include "dgfem/weak_forms/sipg_adjoint.hpp"

#include <cmath>
#include <cstring>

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

/** Fused state + gradient interpolation at quad point q into thread-local GradUDyn scratch. */
void interpolate_and_gradient(const DView2& coefficients, const DView2& phi, const DView2& dphi_dx,
                              int q, DynVec& state_out, GradUDyn& grad_out) {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const int n_basis = static_cast<int>(coefficients.extent(0));
    const int n_vars = static_cast<int>(coefficients.extent(1));
    if (n_vars == 6 && coefficients.span_is_contiguous() && phi.span_is_contiguous() &&
        dphi_dx.span_is_contiguous()) {
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0, s5 = 0.0;
        double gx0 = 0.0, gx1 = 0.0, gx2 = 0.0, gx3 = 0.0, gx4 = 0.0, gx5 = 0.0;
        double gy0 = 0.0, gy1 = 0.0, gy2 = 0.0, gy3 = 0.0, gy4 = 0.0, gy5 = 0.0;
        const double* __restrict__ c_ptr = coefficients.data();
        const double* __restrict__ phi_q = phi.data() + static_cast<size_t>(q) * n_basis;
        const double* __restrict__ dp_q = dphi_dx.data() + static_cast<size_t>(q) * n_basis * 2;
        for (int i = 0; i < n_basis; ++i) {
            const double p = phi_q[i];
            const double gx = dp_q[2 * i];
            const double gy = dp_q[2 * i + 1];
            const double* __restrict__ ci = c_ptr + i * 6;
            const double c0 = ci[0], c1 = ci[1], c2 = ci[2];
            const double c3 = ci[3], c4 = ci[4], c5 = ci[5];
            s0 += p * c0;
            s1 += p * c1;
            s2 += p * c2;
            s3 += p * c3;
            s4 += p * c4;
            s5 += p * c5;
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
            gx5 += c5 * gx;
            gy5 += c5 * gy;
        }
        if (state_out.size() != 6) {
            state_out = DynVec(6);
        }
        state_out[0] = s0;
        state_out[1] = s1;
        state_out[2] = s2;
        state_out[3] = s3;
        state_out[4] = s4;
        state_out[5] = s5;
        grad_out.resize(6);
        Vec2* __restrict__ go = grad_out.data();
        go[0] = {gx0, gy0};
        go[1] = {gx1, gy1};
        go[2] = {gx2, gy2};
        go[3] = {gx3, gy3};
        go[4] = {gx4, gy4};
        go[5] = {gx5, gy5};
        return;
    }
    state_out = DynVec(n_vars);
    grad_out.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
    for (int i = 0; i < n_basis; ++i) {
        const double phi_qi = phi(q, i);
        const Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
        for (int v = 0; v < n_vars; ++v) {
            const double c = coefficients(i, v);
            state_out[v] += phi_qi * c;
            grad_out[v] += c * grad_phi;
        }
    }
}

/** Gradient at quadrature point q, written into a reusable per-slot buffer (no allocation after
 *  the first call; same zero-then-accumulate arithmetic as a fresh vector). The returned
 *  reference is valid until the next call with the same slot. */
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

/** jump_gradient into a reusable buffer (same values as sipg_adjoint.hpp's jump_gradient). */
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

void add_first_four(const DView2& destination, const DView2& contribution) {
    for (int i = 0; i < static_cast<int>(destination.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            destination(i, v) += contribution(i, v);
        }
    }
}

/// Monotone C^1 smoothstep s(k / delta) = 3t^2 - 2t^3 in [0, 1] (zero derivative at both
/// endpoints, no overshoot): zeroes omega cross-diffusion source in k <= 0 pockets while exact
/// (= 1) for k >= delta.
double smoothstep_unit(double k, double delta) noexcept {
    if (k <= 0.0) {
        return 0.0;
    }
    if (delta > 0.0 && k < delta) {
        const double t = k / delta;
        return t * t * (3.0 - 2.0 * t);
    }
    return 1.0;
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
    /// Physical omega (unclipped) and its gradient.
    Vec2 grad_omega{0.0, 0.0};
    /// Transported column-5 scalar (omega or log_omega), its broken gradient, and its volume
    /// source in residual units of column 5 (sources are used at volume points only).
    double phi5 = 0.0;
    Vec2 grad_phi5{0.0, 0.0};
    double source_phi5 = 0.0;
    /// omega used by the closure (= omega unless the log-path realizability limiter is active).
    double omega_r = 0.0;
    bool realizability_clipped = false;
    /// d log_omega_r / d log_omega (1 or 0 for the exact limiter, smooth weight otherwise).
    double d_log_omega_r = 1.0;
    SSTFrozenMeanEvaluation evaluation;
};

struct SSTCoupledResidualOperator::TurbulentFlux {
    double F[4] = {};
    double G[4] = {};
};

SSTCoupledResidualOperator::SSTCoupledResidualOperator(
    double gamma, double molecular_viscosity, double prandtl, double turbulent_prandtl,
    double penalty_prefactor, WallDistanceField wall_distance,
    SSTBoundaryProvider boundary_provider, double turbulent_flux_scale, double wall_distance_floor,
    SSTOmegaVariable omega_variable, double omega_ref, double body_force_x)
    : gamma_(gamma), molecular_viscosity_(molecular_viscosity), prandtl_(prandtl),
      turbulent_prandtl_(turbulent_prandtl), penalty_prefactor_(penalty_prefactor),
      turbulent_flux_scale_(turbulent_flux_scale), wall_distance_(std::move(wall_distance)),
      boundary_provider_(std::move(boundary_provider)), wall_distance_floor_(wall_distance_floor),
      omega_variable_(omega_variable), omega_ref_(omega_ref), body_force_x_(body_force_x),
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
    require_positive(omega_ref_, "omega_ref");
    if (!is_finite_strict(body_force_x_)) {
        throw std::invalid_argument("SST body force must be finite");
    }
}

SSTModelVelocityGradient parse_sst_model_velocity_gradient(const std::string& text) {
    if (text == "lifted") {
        return SSTModelVelocityGradient::LIFTED;
    }
    if (text == "broken") {
        return SSTModelVelocityGradient::BROKEN;
    }
    throw std::invalid_argument("sst.model_velocity_gradient must be lifted|broken, got '" + text +
                                "'");
}

std::string to_string(SSTModelVelocityGradient mode) {
    return mode == SSTModelVelocityGradient::LIFTED ? "lifted" : "broken";
}

SSTCrossDiffusionGradient parse_sst_cross_diffusion_gradient(const std::string& text) {
    if (text == "broken") {
        return SSTCrossDiffusionGradient::BROKEN;
    }
    if (text == "lifted") {
        return SSTCrossDiffusionGradient::LIFTED;
    }
    if (text == "lifted_consistent") {
        return SSTCrossDiffusionGradient::LIFTED_CONSISTENT;
    }
    throw std::invalid_argument(
        "sst.cross_diffusion_gradient must be broken|lifted|lifted_consistent, got '" + text + "'");
}

std::string to_string(SSTCrossDiffusionGradient mode) {
    switch (mode) {
    case SSTCrossDiffusionGradient::LIFTED:
        return "lifted";
    case SSTCrossDiffusionGradient::LIFTED_CONSISTENT:
        return "lifted_consistent";
    default:
        return "broken";
    }
}

double SSTCoupledResidualOperator::transported_omega(double omega) const {
    if (omega_variable_ == SSTOmegaVariable::RHO_LOG_OMEGA) {
        return std::log(omega / omega_ref_);
    }
    return omega;
}

void SSTCoupledResidualOperator::validate_state_shape(const DView2& state) {
    if (state.extent(1) != kSSTVariables) {
        throw std::invalid_argument("SST coupled residual state must have six variables");
    }
}

std::size_t
SSTCoupledResidualOperator::PointKeyHash::operator()(const PointKey& key) const noexcept {
    const std::uint64_t h = key[0] * 0x9E3779B97F4A7C15ULL ^
                            (key[1] + 0x632BE59BD9B4E019ULL + (key[0] << 6) + (key[0] >> 2));
    return static_cast<std::size_t>(h ^ (h >> 29));
}

SSTCoupledResidualOperator::PointKey SSTCoupledResidualOperator::point_key(const Vec2& x) {
    PointKey key{};
    std::memcpy(&key[0], &x[0], sizeof(double));
    std::memcpy(&key[1], &x[1], sizeof(double));
    return key;
}

void SSTCoupledResidualOperator::cache_wall_distances(const DGMesh& mesh) const {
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
SSTCoupledResidualOperator::find_cached_face_wall_dist(int elem_id,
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

double SSTCoupledResidualOperator::floored_wall_distance_from_raw(double raw,
                                                                  bool record_diagnostics) const {
    if (!is_finite_strict(raw) || raw < 0.0) {
        throw std::invalid_argument(
            "SST wall-distance field must return finite, non-negative values");
    }
    if (raw < wall_distance_floor_) {
        if (record_diagnostics) {
            wall_distance_floor_activations_->fetch_add(1, std::memory_order_relaxed);
        }
        return wall_distance_floor_;
    }
    return raw;
}

double SSTCoupledResidualOperator::floored_wall_distance(const Vec2& x,
                                                         bool record_diagnostics) const {
    double raw = 0.0;
    const auto cached = wall_distance_cache_.find(point_key(x));
    if (cached != wall_distance_cache_.end()) {
        raw = cached->second;
    } else {
        raw = wall_distance_(x);
    }
    return floored_wall_distance_from_raw(raw, record_diagnostics);
}

SSTCoupledResidualOperator::PointData SSTCoupledResidualOperator::evaluate_point(
    const DynVec& state, const GradUDyn& gradient, const Vec2& x, const Vec2* lifted_grad_phi5,
    const std::array<Vec2, 2>* model_grad_uv, const std::array<Vec2, 2>* cd_grads,
    const double* precomputed_raw_wall_dist, bool record_diagnostics) const {
    if (state.size() != kSSTVariables || gradient.size() != kSSTVariables) {
        throw std::invalid_argument(
            "SST coupled point data requires a six-state and six gradients");
    }
    const SSTConservativeState conserved = SSTStateLayout::unpack(state);
    SSTStateLayout::validate(conserved, omega_variable_, omega_ref_, gamma_);

    const double rho = conserved.density;
    const double k = SSTStateLayout::turbulent_kinetic_energy(conserved);
    const double phi5 = conserved.density_specific_dissipation_rate / rho;
    const Vec2 grad_rho = gradient[SSTStateLayout::DENSITY];
    const MeanGradients mean = mean_gradients(state, gradient, gamma_);
    const Vec2 grad_u = mean.grad_u;
    const Vec2 grad_v = mean.grad_v;
    const double pressure = SSTStateLayout::pressure(conserved, gamma_);
    Vec2 grad_k = gradient[SSTStateLayout::DENSITY_K] - k * grad_rho;
    Vec2 grad_phi5 = gradient[SSTStateLayout::DENSITY_OMEGA] - phi5 * grad_rho;
    grad_k /= rho;
    grad_phi5 /= rho;
    // model_grad_uv (lifted, or the DIAGNOSTIC ONLY override; null = broken) replaces grad u,
    // grad v in the model state (strain, vorticity, divergence and everything derived from them:
    // realizability, F2/mu_t limiter, production limiter); result.grad_u/grad_v (stress, heat
    // flux) stay broken.
    const Vec2 model_grad_u = model_grad_uv != nullptr ? (*model_grad_uv)[0] : grad_u;
    const Vec2 model_grad_v = model_grad_uv != nullptr ? (*model_grad_uv)[1] : grad_v;
    const double vorticity = std::abs(model_grad_v[0] - model_grad_u[1]);
    const double wall_distance =
        precomputed_raw_wall_dist != nullptr
            ? floored_wall_distance_from_raw(*precomputed_raw_wall_dist, record_diagnostics)
            : floored_wall_distance(x, record_diagnostics);

    PointData result;
    result.density = rho;
    result.k = k;
    result.velocity = mean.velocity;
    result.grad_u = grad_u;
    result.grad_v = grad_v;
    result.grad_temperature = mean.grad_temperature;
    result.pressure = pressure;
    result.grad_k = grad_k;
    result.phi5 = phi5;
    result.grad_phi5 = grad_phi5;

    if (omega_variable_ == SSTOmegaVariable::RHO_LOG_OMEGA) {
        SSTLogOmegaState model_state;
        model_state.density = rho;
        model_state.turbulent_kinetic_energy = k;
        model_state.log_omega = phi5;
        model_state.omega_ref = omega_ref_;
        model_state.molecular_viscosity = molecular_viscosity_;
        model_state.wall_distance = wall_distance;
        model_state.strain_xx = model_grad_u[0];
        model_state.strain_yy = model_grad_v[1];
        model_state.strain_xy = 0.5 * (model_grad_u[1] + model_grad_v[0]);
        model_state.vorticity = vorticity;
        model_state.grad_turbulent_kinetic_energy = grad_k;
        model_state.grad_log_omega = grad_phi5;
        if (cd_grads != nullptr) {
            // W47 (Bassi, Crivellini, Rebay & Savini 2005, Comput. Fluids 34: corrected
            // gradients in the source terms): CD_kw, hence arg1/F1 and the cross-diffusion
            // source, from the lifted grad k and grad log_omega. In evaluate_log_omega these two
            // gradients enter only CD_kw and the Gamma_omega |grad lw|^2 term; the caller then
            // passes lifted_grad_phi5 (the BR2 or the broken gradient, per the log-omega
            // gradient source) so that term is recomputed below.
            model_state.grad_turbulent_kinetic_energy = (*cd_grads)[0];
            model_state.grad_log_omega = (*cd_grads)[1];
        }
        const SSTLogOmegaEvaluation log_evaluation =
            model_.evaluate_log_omega(model_state, record_diagnostics);
        result.evaluation = log_evaluation.closure;
        result.omega = log_evaluation.omega;
        result.grad_omega = log_evaluation.omega * grad_phi5;
        result.omega_r = log_evaluation.omega_r;
        result.realizability_clipped = log_evaluation.realizability_clipped;
        result.d_log_omega_r = log_evaluation.d_log_omega_r_d_log_omega;
        // SA_NEG_STYLE + LIFTED_CONSISTENT: CD_kw in arg1 uses the un-zeroed lifted grad k
        // (matching floored smooth_k_cd and avoiding a t^-12 F1 cliff at BL-edge crossings).
        // For the omega cross-diffusion source, positive cross-diffusion (grad k . grad ln w >= 0)
        // is stabilizing and stays unscaled across k = 0 (eliminating the O(1/k_delta) step jump
        // at BL-edge k = 0 crossings where grad k . grad ln w > 0 is large), while negative
        // cross-diffusion is gated by the monotone C^1 smoothstep s(k / k_delta) so k <= 0
        // undershoot pockets cannot inject destabilizing negative source that drives omega -> 0.
        // For k >= k_delta, s = 1 and the exact Menter SST-Vm equation is recovered.
        const auto& sources = log_evaluation.sources;
        const double cd_source_scale =
            (cd_grads != nullptr && uses_consistent_cross_diffusion() &&
             model_.negative_k() == SSTNegativeK::SA_NEG_STYLE && sources.cross_diffusion < 0.0)
                ? smoothstep_unit(k, model_.k_delta())
                : 1.0;
        result.evaluation.sources.cross_diffusion_omega *= cd_source_scale;
        const double cd_source = sources.cross_diffusion * cd_source_scale;
        const double grad_source = lifted_grad_phi5 != nullptr
                                       ? result.evaluation.coefficients.diffusion_omega *
                                             dot(*lifted_grad_phi5, *lifted_grad_phi5)
                                       : sources.gradient;
        result.source_phi5 = sources.production - sources.destruction + cd_source + grad_source;
        return result;
    }

    const double strain_rate = std::sqrt(std::max(
        0.0, model_grad_u[0] * model_grad_u[0] + model_grad_v[1] * model_grad_v[1] +
                 0.5 * (model_grad_u[1] + model_grad_v[0]) * (model_grad_u[1] + model_grad_v[0])));
    SSTFrozenMeanState model_state;
    model_state.density = rho;
    model_state.turbulent_kinetic_energy = k;
    model_state.specific_dissipation_rate = phi5;
    model_state.molecular_viscosity = molecular_viscosity_;
    model_state.wall_distance = wall_distance;
    model_state.strain_rate = strain_rate;
    model_state.vorticity = vorticity;
    model_state.velocity_divergence =
        model_grad_u[0] + model_grad_v[1];  // W3a: exact SST production
    // W47: CD_kw (only consumer of these two gradients in evaluate()) from the lifted gradients.
    model_state.grad_turbulent_kinetic_energy = cd_grads != nullptr ? (*cd_grads)[0] : grad_k;
    model_state.grad_specific_dissipation_rate = cd_grads != nullptr ? (*cd_grads)[1] : grad_phi5;
    result.evaluation = model_.evaluate(model_state, record_diagnostics);
    if (cd_grads != nullptr && uses_consistent_cross_diffusion() &&
        model_.negative_k() == SSTNegativeK::SA_NEG_STYLE &&
        result.evaluation.sources.cross_diffusion_omega < 0.0) {
        result.evaluation.sources.cross_diffusion_omega *= smoothstep_unit(k, model_.k_delta());
    }
    result.omega = phi5;
    result.grad_omega = grad_phi5;
    result.omega_r = phi5;
    result.source_phi5 = result.evaluation.sources.source_omega();
    return result;
}

SSTCoupledResidualOperator::PointData SSTCoupledResidualOperator::evaluate_face_point(
    const DynVec& state, const GradUDyn& gradient, const Vec2& x,
    const double* precomputed_raw_wall_dist, bool record_diagnostics) const {
    if (state.size() != kSSTVariables || gradient.size() != kSSTVariables) {
        throw std::invalid_argument(
            "SST coupled point data requires a six-state and six gradients");
    }
    const SSTConservativeState conserved = SSTStateLayout::unpack(state);
    SSTStateLayout::validate(conserved, omega_variable_, omega_ref_, gamma_);

    const double rho = conserved.density;
    const double k = SSTStateLayout::turbulent_kinetic_energy(conserved);
    const double phi5 = conserved.density_specific_dissipation_rate / rho;
    const Vec2 grad_rho = gradient[SSTStateLayout::DENSITY];
    const MeanGradients mean = mean_gradients(state, gradient, gamma_);
    const Vec2 grad_u = mean.grad_u;
    const Vec2 grad_v = mean.grad_v;
    const double pressure = SSTStateLayout::pressure(conserved, gamma_);
    Vec2 grad_k = gradient[SSTStateLayout::DENSITY_K] - k * grad_rho;
    Vec2 grad_phi5 = gradient[SSTStateLayout::DENSITY_OMEGA] - phi5 * grad_rho;
    grad_k /= rho;
    grad_phi5 /= rho;
    const double vorticity = std::abs(grad_v[0] - grad_u[1]);
    const double wall_distance =
        precomputed_raw_wall_dist != nullptr
            ? floored_wall_distance_from_raw(*precomputed_raw_wall_dist, record_diagnostics)
            : floored_wall_distance(x, record_diagnostics);

    PointData result;
    result.density = rho;
    result.k = k;
    result.velocity = mean.velocity;
    result.grad_u = grad_u;
    result.grad_v = grad_v;
    result.grad_temperature = mean.grad_temperature;
    result.pressure = pressure;
    result.grad_k = grad_k;
    result.phi5 = phi5;
    result.grad_phi5 = grad_phi5;

    const SSTFaceCoefficients fc =
        (omega_variable_ == SSTOmegaVariable::RHO_LOG_OMEGA)
            ? model_.evaluate_face_coefficients_log_omega(
                  rho, k, phi5, omega_ref_, molecular_viscosity_, wall_distance, grad_u[0],
                  grad_v[1], 0.5 * (grad_u[1] + grad_v[0]), vorticity, grad_k, grad_phi5)
            : model_.evaluate_face_coefficients(rho, k, phi5, molecular_viscosity_, wall_distance,
                                                vorticity, grad_k, grad_phi5);
    result.omega = fc.omega;
    result.omega_r = fc.omega_r;
    result.evaluation.coefficients.turbulent_viscosity = fc.turbulent_viscosity;
    result.evaluation.coefficients.diffusion_k = fc.diffusion_k;
    result.evaluation.coefficients.diffusion_omega = fc.diffusion_omega;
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
    // mu_t is frozen at the evaluation point; the stress and heat flux are linear in
    // (grad_u, grad_v, grad_T), so with the gradients of a jump J (x) n this returns
    // G_t(U)(J (x) n) for the SIPG adjoint and penalty terms.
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
    return flux;
}

DView2 SSTCoupledResidualOperator::extract_mean(const DView2& state, int slot) const {
    validate_state_shape(state);
    DView2& mean = mean_scratch_.local()[slot];
    if (mean.extent(0) != state.extent(0) || mean.extent(1) != 4) {
        mean = DView2("sst_mean_state", state.extent(0), 4);
    }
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

SSTCoupledResidualOperator::ChannelPointData SSTCoupledResidualOperator::channel_point_data(
    const DynVec& state, const GradUDyn& gradient, const Vec2& x,
    const std::array<Vec2, 2>* model_grad_uv, const std::array<Vec2, 2>* cd_grads) const {
    const PointData point = evaluate_point(state, gradient, x, nullptr, model_grad_uv, cd_grads);
    const double mu_t = turbulent_flux_scale_ * point.evaluation.coefficients.turbulent_viscosity;
    // tau_xy = (mu + mu_t)(du/dy + dv/dx): the shear stress of the residual's laminar and
    // turbulent SIPG volume terms (broken gradient). dv/dx = 0 in a 1D channel.
    const double shear_rate = point.grad_u[1] + point.grad_v[0];
    ChannelPointData data{point.density,
                          point.velocity[0],
                          point.k,
                          point.omega,
                          mu_t,
                          point.grad_u[1],
                          (molecular_viscosity_ + mu_t) * shear_rate};
    data.switch_mask = point.evaluation.switch_mask;
    if (point.realizability_clipped) {
        data.switch_mask |= 128u;
    }
    data.mu_t_limiter_ratio = point.evaluation.mu_t_limiter_ratio;
    data.production_limiter_ratio = point.evaluation.production_limiter_ratio;
    data.F1 = point.evaluation.coefficients.F1;
    data.cross_diffusion_kw = point.evaluation.cross_diffusion_kw;
    return data;
}

SSTCoupledResidualOperator::ChannelPointData SSTCoupledResidualOperator::channel_point_data(
    int elem_id, const DView2& state, const ElementData& elem_data,
    const std::shared_ptr<DGSpace>& dg_space, int q) const {
    validate_state_shape(state);
    const DView2& phi = dg_space->get_volume_basis_values();
    const LiftCache* cache = prepared_lift(elem_id, state, "channel_point_data");
    const std::array<Vec2, 2> model_grad_uv =
        model_velocity_gradient_at(cache, state, phi, elem_data.dphi_dx_vol, q);
    std::array<Vec2, 2> cd_grads{};
    if (uses_lifted_cross_diffusion()) {
        cd_grads = cross_diffusion_gradients_at(*cache, state, phi, elem_data.dphi_dx_vol, q);
    }
    return channel_point_data(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                              row2(elem_data.quad_points_vol, q), &model_grad_uv,
                              uses_lifted_cross_diffusion() ? &cd_grads : nullptr);
}

SSTCoupledResidualOperator::WallMomentumFluxDiagnostic
SSTCoupledResidualOperator::compute_wall_momentum_flux_diagnostic(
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

bool SSTCoupledResidualOperator::uses_lifted_gradient() const noexcept {
    return omega_variable_ == SSTOmegaVariable::RHO_LOG_OMEGA &&
           gradient_source_ == SSTLogOmegaGradientSource::BR2_LIFTED;
}

namespace {
// prepare_residual's lift right-hand-side columns: 0-1 log_omega (log path BR2 only; Dirichlet
// omega faces), 2-7 rho, rho u, rho v (LIFTED), 8-11 k and phi5 for CD_kw (cross-diffusion
// LIFTED, W47).
constexpr int kLogColumn = 0;
constexpr int kVelocityColumn = 2;
constexpr int kCdColumn = 8;
constexpr int kLiftColumns = 12;

constexpr std::uint8_t kLiftBitLog = 1u << 0;
constexpr std::uint8_t kLiftBitVelRho = 1u << 1;
constexpr std::uint8_t kLiftBitVelRhoU = 1u << 2;
constexpr std::uint8_t kLiftBitVelRhoV = 1u << 3;
constexpr std::uint8_t kLiftBitCdK = 1u << 4;
constexpr std::uint8_t kLiftBitCdPhi5 = 1u << 5;

// Traces {rho, rho u, rho v, rho E, rho lw}.
std::array<double, 5> lift_trace_at(const DView2& coefficients, const DView2& phi, int q) {
    const int nb = static_cast<int>(coefficients.extent(0));
    std::array<double, 5> value{};
    for (int i = 0; i < nb; ++i) {
        for (int c = 0; c < 4; ++c) {
            value[c] += phi(q, i) * coefficients(i, c);
        }
        value[4] += phi(q, i) * coefficients(i, SSTStateLayout::DENSITY_LOG_OMEGA);
    }
    return value;
}

// Trace of rho k (cross-diffusion LIFTED only).
double lift_trace_rho_k(const DView2& coefficients, const DView2& phi, int q) {
    double value = 0.0;
    for (int i = 0; i < static_cast<int>(coefficients.extent(0)); ++i) {
        value += phi(q, i) * coefficients(i, SSTStateLayout::DENSITY_K);
    }
    return value;
}

void lift_add_face(const DView2& rhs, const FaceData& fd, int q, int column, double jump_to_hat,
                   double weight) {
    const int n_basis = static_cast<int>(rhs.extent(0));
    const Vec2 normal = to_vec2(fd.normal);
    for (int i = 0; i < n_basis; ++i) {
        const double value = -weight * jump_to_hat * fd.phi(q, i);
        rhs(i, column) += value * normal[0];
        rhs(i, column + 1) += value * normal[1];
    }
}
}  // namespace

// Right-hand sides b_i = -sum_f int_f (w_K - w_hat) phi_i n_K (one column per (w, d)), with
// w_hat the trace average on interior (and periodic) faces and the boundary datum on boundary
// faces. The viscous boundary state U_Gamma on every boundary face is the interior trace -- no
// jump -- at slip walls and outflows and for a missing BC; the boundary value of k and phi5 is
// the one its SIPG diffusion flux uses: the Dirichlet datum on Dirichlet faces, the interior
// trace -- no jump -- on Neumann/Robin faces, e.g. the zero-gradient symmetry plane.
// One face's contribution, added to the selected sides only. Out of line so the full and the
// local prepare_residual run the same machine code (bitwise-identical lifts under -ffast-math).
[[gnu::noinline]] void
SSTCoupledResidualOperator::add_interior_face_lift_rhs(const std::vector<DView2>& state,
                                                       const DGMesh& mesh, int face_index,
                                                       bool add_L, bool add_R) const {
    const bool lift_log_omega = uses_lifted_gradient();
    const bool lift_velocity = uses_lifted_velocity_gradient();
    const bool lift_cd = uses_lifted_cross_diffusion();
    std::vector<DView2>& rhs = lift_rhs_;
    const DView1& face_weights = mesh.get_dg_space()->get_face_quad()->weights;
    const auto& face = mesh.get_interior_faces()[static_cast<size_t>(face_index)];
    const FaceData& fL = mesh.get_element_face_data(face.elem_L, face.face_L);
    const FaceData& fR = mesh.get_element_face_data(face.elem_R, face.face_R);
    const double length = scalar_of(fL.length);
    for (int q = 0; q < static_cast<int>(face_weights.extent(0)); ++q) {
        const int q_R = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
        const auto tL = lift_trace_at(state[face.elem_L], fL.phi, q);
        const auto tR = lift_trace_at(state[face.elem_R], fR.phi, q_R);
        const double weight = face_weights[q] * length * 0.5;
        if (lift_log_omega) {
            const double lw_L = tL[4] / tL[0];
            const double lw_R = tR[4] / tR[0];
            if (add_L) {
                lift_add_face(rhs[face.elem_L], fL, q, kLogColumn, 0.5 * (lw_L - lw_R), weight);
            }
            if (add_R) {
                lift_add_face(rhs[face.elem_R], fR, q_R, kLogColumn, 0.5 * (lw_R - lw_L), weight);
            }
        }
        if (lift_velocity) {
            for (int c = 0; c < 3; ++c) {
                if (add_L) {
                    lift_add_face(rhs[face.elem_L], fL, q, kVelocityColumn + 2 * c,
                                  0.5 * (tL[c] - tR[c]), weight);
                }
                if (add_R) {
                    lift_add_face(rhs[face.elem_R], fR, q_R, kVelocityColumn + 2 * c,
                                  0.5 * (tR[c] - tL[c]), weight);
                }
            }
        }
        if (lift_cd) {
            const double k_L = lift_trace_rho_k(state[face.elem_L], fL.phi, q) / tL[0];
            const double k_R = lift_trace_rho_k(state[face.elem_R], fR.phi, q_R) / tR[0];
            const double phi5_L = tL[4] / tL[0];
            const double phi5_R = tR[4] / tR[0];
            if (add_L) {
                lift_add_face(rhs[face.elem_L], fL, q, kCdColumn, 0.5 * (k_L - k_R), weight);
            }
            if (add_R) {
                lift_add_face(rhs[face.elem_R], fR, q_R, kCdColumn, 0.5 * (k_R - k_L), weight);
            }
            if (add_L) {
                lift_add_face(rhs[face.elem_L], fL, q, kCdColumn + 2, 0.5 * (phi5_L - phi5_R),
                              weight);
            }
            if (add_R) {
                lift_add_face(rhs[face.elem_R], fR, q_R, kCdColumn + 2, 0.5 * (phi5_R - phi5_L),
                              weight);
            }
        }
    }
}

[[gnu::noinline]] void
SSTCoupledResidualOperator::add_boundary_face_lift_rhs(const std::vector<DView2>& state,
                                                       const DGMesh& mesh, int boundary_index,
                                                       std::uint8_t lift_bits) const {
    const bool lift_log_omega = uses_lifted_gradient() && (lift_bits & kLiftBitLog) != 0;
    const bool do_vel_rho = uses_lifted_velocity_gradient() && (lift_bits & kLiftBitVelRho) != 0;
    const bool do_vel_u = uses_lifted_velocity_gradient() && (lift_bits & kLiftBitVelRhoU) != 0;
    const bool do_vel_v = uses_lifted_velocity_gradient() && (lift_bits & kLiftBitVelRhoV) != 0;
    const bool lift_velocity = do_vel_rho || do_vel_u || do_vel_v;
    const bool do_cd_k = uses_lifted_cross_diffusion() && (lift_bits & kLiftBitCdK) != 0;
    const bool do_cd_phi5 = uses_lifted_cross_diffusion() && (lift_bits & kLiftBitCdPhi5) != 0;
    if (!lift_log_omega && !lift_velocity && !do_cd_k && !do_cd_phi5) {
        return;
    }
    const DView1& face_weights = mesh.get_dg_space()->get_face_quad()->weights;
    const auto& [elem_id, face_id] = mesh.get_boundary_faces()[static_cast<size_t>(boundary_index)];
    const DView2& rhs = lift_rhs_[static_cast<size_t>(elem_id)];
    const FaceData& fd = mesh.get_element_face_data(elem_id, face_id);
    const double length = scalar_of(fd.length);
    const SSTTurbulenceBoundaryData data = (lift_log_omega || do_cd_k || do_cd_phi5)
                                               ? boundary_data(elem_id, face_id)
                                               : SSTTurbulenceBoundaryData{};
    const bool log_dirichlet =
        lift_log_omega && data.omega_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET;
    const bool cd_k_dirichlet =
        do_cd_k && data.k_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET;
    const bool cd_phi5_dirichlet =
        do_cd_phi5 && data.omega_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET;
    if (!log_dirichlet && !cd_k_dirichlet && !cd_phi5_dirichlet && !lift_velocity) {
        return;
    }
    const auto mean_boundary =
        lift_velocity ? mesh.get_boundary_condition_euler(elem_id, face_id) : nullptr;
    for (int q = 0; q < static_cast<int>(face_weights.extent(0)); ++q) {
        const Vec2 x = row2(fd.quad_points, q);
        const auto t = lift_trace_at(state[elem_id], fd.phi, q);
        const double weight = face_weights[q] * length * 0.5;
        if (log_dirichlet) {
            // Dirichlet omega datum; flux data: the trace is the interior one, no lifting.
            const double lw_b = transported_omega(data.evaluate_omega(x));
            lift_add_face(rhs, fd, q, kLogColumn, t[4] / t[0] - lw_b, weight);
        }
        if (cd_k_dirichlet) {
            // The k datum of the SIPG k flux (k = 0 at walls, k_inf at Dirichlet far field).
            lift_add_face(rhs, fd, q, kCdColumn,
                          lift_trace_rho_k(state[elem_id], fd.phi, q) / t[0] - data.evaluate_k(x),
                          weight);
        }
        if (cd_phi5_dirichlet) {
            const double phi5_b = transported_omega(data.evaluate_omega(x));
            lift_add_face(rhs, fd, q, kCdColumn + 2, t[4] / t[0] - phi5_b, weight);
        }
        if (lift_velocity) {
            const NavierStokesWeakFormulation::ViscousBoundaryState boundary =
                laminar_form_.viscous_boundary_state(DynVec{t[0], t[1], t[2], t[3]}, x,
                                                     mean_boundary, to_vec2(fd.normal));
            if (do_vel_rho) {
                lift_add_face(rhs, fd, q, kVelocityColumn, t[0] - boundary.state[0], weight);
            }
            if (do_vel_u) {
                lift_add_face(rhs, fd, q, kVelocityColumn + 2, t[1] - boundary.state[1], weight);
            }
            if (do_vel_v) {
                lift_add_face(rhs, fd, q, kVelocityColumn + 4, t[2] - boundary.state[2], weight);
            }
        }
    }
}

// Lift solve L_e = M_e^{-1} b_e of one element and its state snapshot (no allocation; every
// entry overwritten). Out of line: shared by the full and the local prepare_residual.
[[gnu::noinline]] void SSTCoupledResidualOperator::solve_element_lift(int e,
                                                                      const DView2& state_e) const {
    const bool lift_log_omega = uses_lifted_gradient();
    const bool lift_velocity = uses_lifted_velocity_gradient();
    const bool lift_cd = uses_lifted_cross_diffusion();
    const int n_basis = static_cast<int>(state_e.extent(0));
    const LiftCache& cache = lift_[static_cast<size_t>(e)];
    const DView2& rhs = lift_rhs_[static_cast<size_t>(e)];
    const DView2& m_inv = mass_inverse_[static_cast<size_t>(e)];
    for (int i = 0; i < n_basis; ++i) {
        for (int column = 0; column < kLiftColumns; ++column) {
            if ((column < kVelocityColumn && !lift_log_omega) ||
                (column >= kVelocityColumn && column < kCdColumn && !lift_velocity) ||
                (column >= kCdColumn && !lift_cd)) {
                continue;
            }
            double value = 0.0;
            for (int j = 0; j < n_basis; ++j) {
                value += m_inv(i, j) * rhs(j, column);
            }
            if (column < kVelocityColumn) {
                cache.lift(i, column - kLogColumn) = value;
            } else if (column < kCdColumn) {
                cache.velocity_lift(i, column - kVelocityColumn) = value;
            } else {
                cache.cd_lift(i, column - kCdColumn) = value;
            }
        }
        for (int v = 0; v < kSSTVariables; ++v) {
            cache.snapshot(i, v) = state_e(i, v);
        }
    }
}

void SSTCoupledResidualOperator::prepare_residual(const std::vector<DView2>& state,
                                                  const DGMesh& mesh) const {
    if (assembly_pass_ == AssemblyPass::LAMINAR_ONLY) {
        return;
    }
    const bool lift_log_omega = uses_lifted_gradient();
    const bool lift_velocity = uses_lifted_velocity_gradient();
    const bool lift_cd = uses_lifted_cross_diffusion();
    cache_wall_distances(mesh);  // SERIAL, once per mesh
    if (!lift_log_omega && !lift_velocity && !lift_cd) {
        lift_.clear();
        return;
    }
    const auto space = mesh.get_dg_space();
    const int n_elem = mesh.get_n_elements();
    const int n_basis = space->get_basis()->get_n_basis();
    if (static_cast<int>(state.size()) != n_elem) {
        throw std::invalid_argument("SST prepare_residual: state element count mismatch");
    }
    // Element mass inverses (the mesh is fixed; rebuilt when the element count changes).
    if (static_cast<int>(mass_inverse_.size()) != n_elem ||
        mass_inverse_generation_ != mesh.generation()) {
        mass_inverse_generation_ = mesh.generation();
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
            // Gauss-Jordan inverse of the SPD element mass matrix.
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
            DView2 m("sst_lift_mass_inverse", n_basis, n_basis);
            for (int i = 0; i < n_basis; ++i) {
                for (int j = 0; j < n_basis; ++j) {
                    m(i, j) = inv[i * n_basis + j];
                }
            }
            mass_inverse_[e] = m;
        }
    }

    // SERIAL: reuse the right-hand-side buffers across calls (one View per element; allocating
    // them on every residual evaluation was a measurable serial cost of the FD Jacobian).
    std::vector<DView2>& rhs = lift_rhs_;
    rhs.resize(static_cast<size_t>(n_elem));
    for (int e = 0; e < n_elem; ++e) {
        reserve_view(rhs[e], n_basis, kLiftColumns);
    }
    if (Kokkos::DefaultHostExecutionSpace().concurrency() > 1) {
        // Threaded: every element pulls its own faces (see accumulate_lift_rhs).
        build_element_face_lists(mesh);
        all_elements_.resize(static_cast<size_t>(n_elem));
        for (int e = 0; e < n_elem; ++e) {
            all_elements_[e] = e;
        }
        accumulate_lift_rhs(state, mesh, all_elements_);
    } else {
        for (int e = 0; e < n_elem; ++e) {
            zero_in_place(rhs[e]);
        }
        const int n_interior = static_cast<int>(mesh.get_interior_faces().size());
        for (int f = 0; f < n_interior; ++f) {
            add_interior_face_lift_rhs(state, mesh, f, true, true);
        }
        const int n_boundary = static_cast<int>(mesh.get_boundary_faces().size());
        for (int b = 0; b < n_boundary; ++b) {
            add_boundary_face_lift_rhs(state, mesh, b);
        }
    }
    // SERIAL: size (or reuse) the per-element caches; unused lifts are reset to empty Views.
    lift_.resize(static_cast<size_t>(n_elem));
    for (int e = 0; e < n_elem; ++e) {
        LiftCache& cache = lift_[e];
        if (lift_log_omega) {
            reserve_view(cache.lift, n_basis, 2);
        } else {
            cache.lift = DView2();
        }
        if (lift_velocity) {
            reserve_view(cache.velocity_lift, n_basis, 6);
        } else {
            cache.velocity_lift = DView2();
        }
        if (lift_cd) {
            reserve_view(cache.cd_lift, n_basis, 4);
        } else {
            cache.cd_lift = DView2();
        }
        reserve_view(cache.snapshot, n_basis, kSSTVariables);
    }
    // Per-element lift solve: independent per element, no allocation -> parallel.
    Kokkos::parallel_for("sst_prepare_lift", n_elem,
                         [&](const int e) { solve_element_lift(e, state[e]); });
    if (lift_cd && uses_consistent_cross_diffusion()) {
        apply_cd_neumann_correction(state, mesh, nullptr);
    }
    // Snapshot the complete post-Neumann-corrected lift into base_lift_ so variable-selective
    // local probes can restore unchanged columns cleanly with zero cross-probe pollution.
    base_lift_.resize(static_cast<size_t>(n_elem));
    for (int e = 0; e < n_elem; ++e) {
        LiftCache& base = base_lift_[static_cast<size_t>(e)];
        if (lift_log_omega) {
            reserve_view(base.lift, n_basis, 2);
        } else {
            base.lift = DView2();
        }
        if (lift_velocity) {
            reserve_view(base.velocity_lift, n_basis, 6);
        } else {
            base.velocity_lift = DView2();
        }
        if (lift_cd) {
            reserve_view(base.cd_lift, n_basis, 4);
        } else {
            base.cd_lift = DView2();
        }
        base.snapshot = DView2();
    }
    Kokkos::parallel_for("sst_copy_base_lift", n_elem, [&](const int e) {
        const LiftCache& src = lift_[static_cast<size_t>(e)];
        const LiftCache& dst = base_lift_[static_cast<size_t>(e)];
        if (lift_log_omega) {
            for (int i = 0; i < n_basis; ++i) {
                dst.lift(i, 0) = src.lift(i, 0);
                dst.lift(i, 1) = src.lift(i, 1);
            }
        }
        if (lift_velocity) {
            for (int i = 0; i < n_basis; ++i) {
                for (int c = 0; c < 6; ++c) {
                    dst.velocity_lift(i, c) = src.velocity_lift(i, c);
                }
            }
        }
        if (lift_cd) {
            for (int i = 0; i < n_basis; ++i) {
                for (int c = 0; c < 4; ++c) {
                    dst.cd_lift(i, c) = src.cd_lift(i, c);
                }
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
        static_cast<size_t>(n_if_base) * static_cast<size_t>(n_fq_base) * 6;
    if (base_lift_face_jumps_.size() < base_jumps_needed) {
        base_lift_face_jumps_.assign(base_jumps_needed, 0.0);
    }
    const std::uint8_t all_lift_bits = active_lift_bits_for_var(0x3Fu, true, true);
    if (all_lift_bits != 0 && n_if_base > 0) {
        FirstError jump_error;
        Kokkos::parallel_for("sst_snapshot_base_lift_jumps", n_if_base, [&](const int f) {
            try {
                compute_interior_face_lift_jump_into(state, mesh, f, all_lift_bits,
                                                     base_lift_face_jumps_.data() +
                                                         static_cast<size_t>(f) *
                                                             static_cast<size_t>(n_fq_base) * 6);
            } catch (...) {
                jump_error.capture(static_cast<std::size_t>(f));
            }
        });
        jump_error.rethrow();
    }
    lift_generation_ = mesh.generation();
    lift_settings_generation_ = settings_generation_;
}

void SSTCoupledResidualOperator::build_element_face_lists(const DGMesh& mesh) const {
    // Element -> faces (ascending face index), built once per mesh (serial).
    const int n_elem = mesh.get_n_elements();
    if (face_lists_generation_ == mesh.generation() &&
        static_cast<int>(element_interior_faces_.size()) == n_elem) {
        return;
    }
    element_interior_faces_.assign(static_cast<size_t>(n_elem), {});
    element_boundary_faces_.assign(static_cast<size_t>(n_elem), {});
    elem_has_coupled_vel_bface_.assign(static_cast<size_t>(n_elem), 0);
    elem_has_noslip_bface_.assign(static_cast<size_t>(n_elem), 0);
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
    }
    face_lists_generation_ = mesh.generation();
}

std::uint8_t
SSTCoupledResidualOperator::active_lift_bits_for_var(std::uint8_t var_mask, bool coupled_vel_bface,
                                                     bool noslip_bface) const noexcept {
    std::uint8_t bits = 0;
    const bool lift_log = uses_lifted_gradient();
    const bool lift_vel = uses_lifted_velocity_gradient();
    const bool lift_cd = uses_lifted_cross_diffusion();
    const bool d0 = (var_mask & (1u << 0)) != 0;
    const bool d1 = (var_mask & (1u << 1)) != 0;
    const bool d2 = (var_mask & (1u << 2)) != 0;
    const bool d3 = (var_mask & (1u << 3)) != 0;
    const bool d4 = (var_mask & (1u << 4)) != 0;
    const bool d5 = (var_mask & (1u << 5)) != 0;
    if (lift_log && (d0 || d5)) {
        bits |= kLiftBitLog;
    }
    if (lift_vel) {
        if (d0) {
            bits |= kLiftBitVelRho;
            if (noslip_bface) {
                bits |= kLiftBitVelRhoU | kLiftBitVelRhoV;
            }
        }
        if (d1) {
            bits |= kLiftBitVelRhoU;
        }
        if (d2) {
            bits |= kLiftBitVelRhoV;
        }
        if (coupled_vel_bface && (d0 || d1 || d2 || d3)) {
            bits |= kLiftBitVelRho | kLiftBitVelRhoU | kLiftBitVelRhoV;
        }
    }
    if (lift_cd) {
        if (d0 || d4) {
            bits |= kLiftBitCdK;
        }
        if (d0 || d5) {
            bits |= kLiftBitCdPhi5;
        }
    }
    return bits;
}

bool SSTCoupledResidualOperator::can_prepare_local(const std::vector<DView2>& state,
                                                   const DGMesh& mesh) const noexcept {
    const bool lift_log_omega = uses_lifted_gradient();
    const bool lift_velocity = uses_lifted_velocity_gradient();
    const bool lift_cd = uses_lifted_cross_diffusion();
    if (!lift_log_omega && !lift_velocity && !lift_cd) {
        return wall_distance_generation_ == mesh.generation();
    }
    const int n_elem = mesh.get_n_elements();
    const int n_if = static_cast<int>(mesh.get_interior_faces().size());
    const size_t base_jumps_needed =
        static_cast<size_t>(n_if) * static_cast<size_t>(lift_face_n_fq_) * 6;
    return wall_distance_generation_ == mesh.generation() &&
           lift_generation_ == mesh.generation() &&
           lift_settings_generation_ == settings_generation_ &&
           static_cast<int>(state.size()) == n_elem && static_cast<int>(lift_.size()) == n_elem &&
           static_cast<int>(base_lift_.size()) == n_elem &&
           static_cast<int>(lift_rhs_.size()) == n_elem &&
           static_cast<int>(mass_inverse_.size()) == n_elem &&
           base_lift_face_jumps_.size() >= base_jumps_needed &&
           (n_elem == 0 || ((!lift_log_omega || lift_[0].lift.extent(0) > 0) &&
                            (!lift_velocity || lift_[0].velocity_lift.extent(0) > 0) &&
                            (!lift_cd || lift_[0].cd_lift.extent(0) > 0)));
}

const std::vector<char>&
SSTCoupledResidualOperator::elem_has_coupled_vel_bface(const DGMesh& mesh) const {
    build_element_face_lists(mesh);
    return elem_has_coupled_vel_bface_;
}

const std::vector<char>&
SSTCoupledResidualOperator::elem_has_noslip_bface(const DGMesh& mesh) const {
    build_element_face_lists(mesh);
    return elem_has_noslip_bface_;
}

void SSTCoupledResidualOperator::prepare_selective_lift_buffers(const DGMesh& mesh) const {
    build_element_face_lists(mesh);
    const int n_if = static_cast<int>(mesh.get_interior_faces().size());
    const int n_fq = static_cast<int>(mesh.get_dg_space()->get_face_quad()->weights.extent(0));
    lift_face_n_fq_ = n_fq;
    const size_t needed = static_cast<size_t>(n_if) * static_cast<size_t>(n_fq) * 6;
    if (lift_face_jumps_.size() < needed) {
        lift_face_jumps_.assign(needed, 0.0);
    }
}

void SSTCoupledResidualOperator::compute_interior_face_lift_jump(const std::vector<DView2>& state,
                                                                 const DGMesh& mesh, int face_index,
                                                                 std::uint8_t lift_bits) const {
    if (lift_bits == 0) {
        return;
    }
    const int n_fq = lift_face_n_fq_;
    double* dst_face =
        lift_face_jumps_.data() + static_cast<size_t>(face_index) * static_cast<size_t>(n_fq) * 6;
    compute_interior_face_lift_jump_into(state, mesh, face_index, lift_bits, dst_face);
}

void SSTCoupledResidualOperator::compute_interior_face_lift_jump_into(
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
    const bool need_log = (lift_bits & kLiftBitLog) != 0;
    const bool need_cd_phi5 = (lift_bits & kLiftBitCdPhi5) != 0;
    const bool need_phi5 = need_log || need_cd_phi5;
    const bool need_cd_k = (lift_bits & kLiftBitCdK) != 0;
    const bool need_vel_rho = (lift_bits & kLiftBitVelRho) != 0;
    const bool need_vel_u = (lift_bits & kLiftBitVelRhoU) != 0;
    const bool need_vel_v = (lift_bits & kLiftBitVelRhoV) != 0;
    const bool need_rho = need_vel_rho || need_phi5 || need_cd_k;
    for (int q = 0; q < n_fq; ++q) {
        const int q_R = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
        double rho_L = 0.0, rho_R = 0.0;
        double u_L = 0.0, u_R = 0.0;
        double v_L = 0.0, v_R = 0.0;
        double rk_L = 0.0, rk_R = 0.0;
        double rw_L = 0.0, rw_R = 0.0;
        for (int i = 0; i < n_basis; ++i) {
            const double pL = fL.phi(q, i);
            const double pR = fR.phi(q_R, i);
            if (need_rho) {
                rho_L += pL * sL(i, 0);
                rho_R += pR * sR(i, 0);
            }
            if (need_vel_u) {
                u_L += pL * sL(i, 1);
                u_R += pR * sR(i, 1);
            }
            if (need_vel_v) {
                v_L += pL * sL(i, 2);
                v_R += pR * sR(i, 2);
            }
            if (need_cd_k) {
                rk_L += pL * sL(i, SSTStateLayout::DENSITY_K);
                rk_R += pR * sR(i, SSTStateLayout::DENSITY_K);
            }
            if (need_phi5) {
                rw_L += pL * sL(i, SSTStateLayout::DENSITY_LOG_OMEGA);
                rw_R += pR * sR(i, SSTStateLayout::DENSITY_LOG_OMEGA);
            }
        }
        double* jq = dst_face + static_cast<size_t>(q) * 6;
        if (need_phi5) {
            const double j_phi5 = 0.5 * (rw_L / rho_L - rw_R / rho_R);
            if (need_log) {
                jq[0] = j_phi5;
            }
            if (need_cd_phi5) {
                jq[5] = j_phi5;
            }
        }
        if (need_vel_rho) {
            jq[1] = 0.5 * (rho_L - rho_R);
        }
        if (need_vel_u) {
            jq[2] = 0.5 * (u_L - u_R);
        }
        if (need_vel_v) {
            jq[3] = 0.5 * (v_L - v_R);
        }
        if (need_cd_k) {
            jq[4] = 0.5 * (rk_L / rho_L - rk_R / rho_R);
        }
    }
}

void SSTCoupledResidualOperator::apply_cd_neumann_correction_for_element(
    const std::vector<DView2>& state, const DGMesh& mesh, int elem_id,
    std::uint8_t lift_bits) const {
    if (!uses_lifted_cross_diffusion() || !uses_consistent_cross_diffusion()) {
        return;
    }
    const bool do_k = (lift_bits & kLiftBitCdK) != 0;
    const bool do_phi5 = (lift_bits & kLiftBitCdPhi5) != 0;
    if (!do_k && !do_phi5) {
        return;
    }
    const auto& bfaces = element_boundary_faces_[static_cast<size_t>(elem_id)];
    if (bfaces.empty()) {
        return;
    }
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& face_weights = space->get_face_quad()->weights;
    const int n_fq = static_cast<int>(face_weights.extent(0));
    const auto& all_bfaces = mesh.get_boundary_faces();
    const DView2& u = state[static_cast<size_t>(elem_id)];
    const LiftCache& cache = lift_[static_cast<size_t>(elem_id)];
    const DView2& m_inv = mass_inverse_[static_cast<size_t>(elem_id)];
    double stack_lx[64], stack_ly[64], stack_cx[64], stack_cy[64];
    std::vector<double> heap_buf;
    double* lx = stack_lx;
    double* ly = stack_ly;
    double* cx = stack_cx;
    double* cy = stack_cy;
    if (n_basis > 64) {
        heap_buf.resize(static_cast<size_t>(n_basis) * 4);
        lx = heap_buf.data();
        ly = lx + n_basis;
        cx = ly + n_basis;
        cy = cx + n_basis;
    }
    for (const int b : bfaces) {
        const int face_id = all_bfaces[static_cast<size_t>(b)].second;
        const FaceData& fd = mesh.get_element_face_data(elem_id, face_id);
        const SSTTurbulenceBoundaryData data = boundary_data(elem_id, face_id);
        const double length = scalar_of(fd.length);
        const auto zero_neumann = [&](ScalarDiffusionBoundaryType type, bool is_k) {
            if (type != ScalarDiffusionBoundaryType::NEUMANN) {
                return false;
            }
            for (int q = 0; q < n_fq; ++q) {
                const Vec2 x = row2(fd.quad_points, q);
                const double g = is_k ? data.evaluate_k_diffusion_data(x)
                                      : data.evaluate_omega_diffusion_data(x);
                if (g != 0.0) {
                    return false;
                }
            }
            return true;
        };
        const bool fix_k = do_k && zero_neumann(data.k_diffusion_type, true);
        const bool fix_phi5 = do_phi5 && zero_neumann(data.omega_diffusion_type, false);
        if (!fix_k && !fix_phi5) {
            continue;
        }
        const Vec2 normal = to_vec2(fd.normal);
        for (int j = 0; j < n_basis; ++j) {
            cx[j] = 0.0;
            cy[j] = 0.0;
        }
        for (int q = 0; q < n_fq; ++q) {
            const double w = face_weights[q] * length * 0.5;
            for (int j = 0; j < n_basis; ++j) {
                cx[j] += w * fd.phi(q, j) * normal[0];
                cy[j] += w * fd.phi(q, j) * normal[1];
            }
        }
        for (int i = 0; i < n_basis; ++i) {
            double sx = 0.0;
            double sy = 0.0;
            for (int j = 0; j < n_basis; ++j) {
                sx += m_inv(i, j) * cx[j];
                sy += m_inv(i, j) * cy[j];
            }
            lx[i] = sx;
            ly[i] = sy;
        }
        for (const int scalar : {0, 1}) {
            if ((scalar == 0 && !fix_k) || (scalar == 1 && !fix_phi5)) {
                continue;
            }
            const int column =
                scalar == 0 ? SSTStateLayout::DENSITY_K : SSTStateLayout::DENSITY_OMEGA;
            double numerator = 0.0;
            double denominator = 0.0;
            for (int q = 0; q < n_fq; ++q) {
                const double w = face_weights[q] * length * 0.5;
                double rho = 0.0;
                double rho_s = 0.0;
                Vec2 grad_rho{0.0, 0.0};
                Vec2 grad_rho_s{0.0, 0.0};
                Vec2 lift_v{0.0, 0.0};
                Vec2 unit{0.0, 0.0};
                for (int i = 0; i < n_basis; ++i) {
                    const double value = fd.phi(q, i);
                    const Vec2 grad_phi = row2(fd.dphi_dx_face, q * n_basis + i);
                    rho += value * u(i, SSTStateLayout::DENSITY);
                    rho_s += value * u(i, column);
                    grad_rho += u(i, SSTStateLayout::DENSITY) * grad_phi;
                    grad_rho_s += u(i, column) * grad_phi;
                    lift_v += value *
                              Vec2{cache.cd_lift(i, 2 * scalar), cache.cd_lift(i, 2 * scalar + 1)};
                    unit += value * Vec2{lx[i], ly[i]};
                }
                const Vec2 broken = (1.0 / rho) * (grad_rho_s - (rho_s / rho) * grad_rho);
                numerator += w * dot(broken + lift_v, normal);
                denominator += w * dot(unit, normal);
            }
            if (!(denominator > 0.0)) {
                continue;
            }
            const double delta = -numerator / denominator;
            for (int i = 0; i < n_basis; ++i) {
                cache.cd_lift(i, 2 * scalar) += delta * lx[i];
                cache.cd_lift(i, 2 * scalar + 1) += delta * ly[i];
            }
        }
    }
}

void SSTCoupledResidualOperator::gather_and_solve_element_lift_selective(
    const std::vector<DView2>& state, const DGMesh& mesh, int e, std::uint8_t var_mask,
    const int* iface_changed_slot, const double* probe_face_jumps, bool use_base_jumps) const {
    const size_t ue = static_cast<size_t>(e);
    const DView2& state_e = state[ue];
    const int n_basis = static_cast<int>(state_e.extent(0));
    const LiftCache& cache = lift_[ue];
    const LiftCache& base = base_lift_[ue];
    const bool lift_log = uses_lifted_gradient();
    const bool lift_vel = uses_lifted_velocity_gradient();
    const bool lift_cd = uses_lifted_cross_diffusion();
    const std::uint8_t elem_bits = active_lift_bits_for_var(
        var_mask, elem_has_coupled_vel_bface_[ue] != 0, elem_has_noslip_bface_[ue] != 0);

    // Always refresh snapshot and restore inactive lift columns from base_lift_ (prevents any
    // cross-probe staleness when consecutive probes perturb different variables).
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < kSSTVariables; ++v) {
            cache.snapshot(i, v) = state_e(i, v);
        }
    }
    if (lift_log && (elem_bits & kLiftBitLog) == 0) {
        for (int i = 0; i < n_basis; ++i) {
            cache.lift(i, 0) = base.lift(i, 0);
            cache.lift(i, 1) = base.lift(i, 1);
        }
    }
    if (lift_vel) {
        if ((elem_bits & kLiftBitVelRho) == 0) {
            for (int i = 0; i < n_basis; ++i) {
                cache.velocity_lift(i, 0) = base.velocity_lift(i, 0);
                cache.velocity_lift(i, 1) = base.velocity_lift(i, 1);
            }
        }
        if ((elem_bits & kLiftBitVelRhoU) == 0) {
            for (int i = 0; i < n_basis; ++i) {
                cache.velocity_lift(i, 2) = base.velocity_lift(i, 2);
                cache.velocity_lift(i, 3) = base.velocity_lift(i, 3);
            }
        }
        if ((elem_bits & kLiftBitVelRhoV) == 0) {
            for (int i = 0; i < n_basis; ++i) {
                cache.velocity_lift(i, 4) = base.velocity_lift(i, 4);
                cache.velocity_lift(i, 5) = base.velocity_lift(i, 5);
            }
        }
    }
    if (lift_cd) {
        if ((elem_bits & kLiftBitCdK) == 0) {
            for (int i = 0; i < n_basis; ++i) {
                cache.cd_lift(i, 0) = base.cd_lift(i, 0);
                cache.cd_lift(i, 1) = base.cd_lift(i, 1);
            }
        }
        if ((elem_bits & kLiftBitCdPhi5) == 0) {
            for (int i = 0; i < n_basis; ++i) {
                cache.cd_lift(i, 2) = base.cd_lift(i, 2);
                cache.cd_lift(i, 3) = base.cd_lift(i, 3);
            }
        }
    }
    if (elem_bits == 0) {
        return;
    }

    // Build compact list of active scalar jump slots (0..5) -> lift_rhs column 2*s.
    int active_slots[6];
    int n_active = 0;
    for (int s = 0; s < 6; ++s) {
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
                return probe_face_jumps + static_cast<size_t>(s_f) * static_cast<size_t>(n_fq) * 6;
            }
            return base_lift_face_jumps_.data() +
                   static_cast<size_t>(f) * static_cast<size_t>(n_fq) * 6;
        }
        if (use_base_jumps) {
            return base_lift_face_jumps_.data() +
                   static_cast<size_t>(f) * static_cast<size_t>(n_fq) * 6;
        }
        return lift_face_jumps_.data() + static_cast<size_t>(f) * static_cast<size_t>(n_fq) * 6;
    };

    // Fast stack-allocated path for interior elements (no boundary faces, n_basis <= 64):
    // eliminates heap lift_rhs_ traffic, specializes active column count, and flips M^{-1} to
    // i -> j -> a for contiguous vectorization while remaining 100% bitwise identical.
    if (element_boundary_faces_[ue].empty() && n_basis <= 64 && m_inv.span_is_contiguous()) {
        double rhs_loc[64 * 12];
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
                    const double* __restrict__ jq = face_j + static_cast<size_t>(q) * 6;
                    const double* __restrict__ phi_q =
                        phi_f.data() + static_cast<size_t>(q_loc) * n_basis;
                    if (n_active == 1) {
                        const double wj = -weight * (sign_j * jq[active_slots[0]]);
                        for (int i = 0; i < n_basis; ++i) {
                            const double v0 = wj * phi_q[i];
                            rhs_loc[2 * i + 0] += v0 * nx;
                            rhs_loc[2 * i + 1] += v0 * ny;
                        }
                    } else if (n_active == 2) {
                        const double wj0 = -weight * (sign_j * jq[active_slots[0]]);
                        const double wj1 = -weight * (sign_j * jq[active_slots[1]]);
                        for (int i = 0; i < n_basis; ++i) {
                            const double p = phi_q[i];
                            const double v0 = wj0 * p;
                            const double v1 = wj1 * p;
                            double* __restrict__ ri = rhs_loc + 4 * i;
                            ri[0] += v0 * nx;
                            ri[1] += v0 * ny;
                            ri[2] += v1 * nx;
                            ri[3] += v1 * ny;
                        }
                    } else if (n_active == 4) {
                        const double wj0 = -weight * (sign_j * jq[active_slots[0]]);
                        const double wj1 = -weight * (sign_j * jq[active_slots[1]]);
                        const double wj2 = -weight * (sign_j * jq[active_slots[2]]);
                        const double wj3 = -weight * (sign_j * jq[active_slots[3]]);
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
                    } else if (n_active == 6) {
                        const double wj0 = -weight * (sign_j * jq[0]);
                        const double wj1 = -weight * (sign_j * jq[1]);
                        const double wj2 = -weight * (sign_j * jq[2]);
                        const double wj3 = -weight * (sign_j * jq[3]);
                        const double wj4 = -weight * (sign_j * jq[4]);
                        const double wj5 = -weight * (sign_j * jq[5]);
                        for (int i = 0; i < n_basis; ++i) {
                            const double p = phi_q[i];
                            double* __restrict__ ri = rhs_loc + 12 * i;
                            const double v0 = wj0 * p;
                            const double v1 = wj1 * p;
                            const double v2 = wj2 * p;
                            const double v3 = wj3 * p;
                            const double v4 = wj4 * p;
                            const double v5 = wj5 * p;
                            ri[0] += v0 * nx;
                            ri[1] += v0 * ny;
                            ri[2] += v1 * nx;
                            ri[3] += v1 * ny;
                            ri[4] += v2 * nx;
                            ri[5] += v2 * ny;
                            ri[6] += v3 * nx;
                            ri[7] += v3 * ny;
                            ri[8] += v4 * nx;
                            ri[9] += v4 * ny;
                            ri[10] += v5 * nx;
                            ri[11] += v5 * ny;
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
        if (n_active == 1) {
            const int col = 2 * active_slots[0];
            double* __restrict__ dst =
                col < kVelocityColumn
                    ? cache.lift.data()
                    : (col < kCdColumn ? (cache.velocity_lift.data() + (col - kVelocityColumn))
                                       : (cache.cd_lift.data() + (col - kCdColumn)));
            const int dst_stride = col < kVelocityColumn ? 2 : (col < kCdColumn ? 6 : 4);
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
                dst[i * dst_stride + 0] = vx;
                dst[i * dst_stride + 1] = vy;
            }
        } else if (n_active == 2) {
            const int col0 = 2 * active_slots[0];
            const int col1 = 2 * active_slots[1];
            double* __restrict__ d0 =
                col0 < kVelocityColumn
                    ? cache.lift.data()
                    : (col0 < kCdColumn ? (cache.velocity_lift.data() + (col0 - kVelocityColumn))
                                        : (cache.cd_lift.data() + (col0 - kCdColumn)));
            const int s0 = col0 < kVelocityColumn ? 2 : (col0 < kCdColumn ? 6 : 4);
            double* __restrict__ d1 =
                col1 < kVelocityColumn
                    ? cache.lift.data()
                    : (col1 < kCdColumn ? (cache.velocity_lift.data() + (col1 - kVelocityColumn))
                                        : (cache.cd_lift.data() + (col1 - kCdColumn)));
            const int s1 = col1 < kVelocityColumn ? 2 : (col1 < kCdColumn ? 6 : 4);
            for (int i = 0; i < n_basis; ++i) {
                const double* __restrict__ mi = mi_base + static_cast<size_t>(i) * n_basis;
                double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0;
                for (int j = 0; j < n_basis; ++j) {
                    const double mij = mi[j];
                    const double* __restrict__ rj = rhs_loc + 4 * j;
                    x0 += mij * rj[0];
                    y0 += mij * rj[1];
                    x1 += mij * rj[2];
                    y1 += mij * rj[3];
                }
                d0[i * s0 + 0] = x0;
                d0[i * s0 + 1] = y0;
                d1[i * s1 + 0] = x1;
                d1[i * s1 + 1] = y1;
            }
        } else if (n_active == 4) {
            double* __restrict__ dsts[4];
            int strides[4];
            for (int a = 0; a < 4; ++a) {
                const int col = 2 * active_slots[a];
                dsts[a] =
                    col < kVelocityColumn
                        ? cache.lift.data()
                        : (col < kCdColumn ? (cache.velocity_lift.data() + (col - kVelocityColumn))
                                           : (cache.cd_lift.data() + (col - kCdColumn)));
                strides[a] = col < kVelocityColumn ? 2 : (col < kCdColumn ? 6 : 4);
            }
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
                dsts[0][i * strides[0] + 0] = a0;
                dsts[0][i * strides[0] + 1] = a1;
                dsts[1][i * strides[1] + 0] = a2;
                dsts[1][i * strides[1] + 1] = a3;
                dsts[2][i * strides[2] + 0] = a4;
                dsts[2][i * strides[2] + 1] = a5;
                dsts[3][i * strides[3] + 0] = a6;
                dsts[3][i * strides[3] + 1] = a7;
            }
        } else if (n_active == 6) {
            double* __restrict__ dl = cache.lift.data();
            double* __restrict__ dv = cache.velocity_lift.data();
            double* __restrict__ dc = cache.cd_lift.data();
            for (int i = 0; i < n_basis; ++i) {
                const double* __restrict__ mi = mi_base + static_cast<size_t>(i) * n_basis;
                double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0, a4 = 0.0, a5 = 0.0;
                double a6 = 0.0, a7 = 0.0, a8 = 0.0, a9 = 0.0, a10 = 0.0, a11 = 0.0;
                for (int j = 0; j < n_basis; ++j) {
                    const double mij = mi[j];
                    const double* __restrict__ rj = rhs_loc + 12 * j;
                    a0 += mij * rj[0];
                    a1 += mij * rj[1];
                    a2 += mij * rj[2];
                    a3 += mij * rj[3];
                    a4 += mij * rj[4];
                    a5 += mij * rj[5];
                    a6 += mij * rj[6];
                    a7 += mij * rj[7];
                    a8 += mij * rj[8];
                    a9 += mij * rj[9];
                    a10 += mij * rj[10];
                    a11 += mij * rj[11];
                }
                dl[2 * i + 0] = a0;
                dl[2 * i + 1] = a1;
                dv[6 * i + 0] = a2;
                dv[6 * i + 1] = a3;
                dv[6 * i + 2] = a4;
                dv[6 * i + 3] = a5;
                dv[6 * i + 4] = a6;
                dv[6 * i + 5] = a7;
                dc[4 * i + 0] = a8;
                dc[4 * i + 1] = a9;
                dc[4 * i + 2] = a10;
                dc[4 * i + 3] = a11;
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double* __restrict__ mi = mi_base + static_cast<size_t>(i) * n_basis;
                double acc[12] = {};
                for (int j = 0; j < n_basis; ++j) {
                    const double mij = mi[j];
                    const double* __restrict__ rj = rhs_loc + j * n_cols;
                    for (int c = 0; c < n_cols; ++c) {
                        acc[c] += mij * rj[c];
                    }
                }
                for (int a = 0; a < n_active; ++a) {
                    const int col = 2 * active_slots[a];
                    const double vx = acc[2 * a];
                    const double vy = acc[2 * a + 1];
                    if (col < kVelocityColumn) {
                        cache.lift(i, 0) = vx;
                        cache.lift(i, 1) = vy;
                    } else if (col < kCdColumn) {
                        cache.velocity_lift(i, col - kVelocityColumn) = vx;
                        cache.velocity_lift(i, col - kVelocityColumn + 1) = vy;
                    } else {
                        cache.cd_lift(i, col - kCdColumn) = vx;
                        cache.cd_lift(i, col - kCdColumn + 1) = vy;
                    }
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
                const double* jq = face_j + static_cast<size_t>(q) * 6;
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
                const double* jq = face_j + static_cast<size_t>(q) * 6;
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

    // Solve M_e^{-1} * lift_rhs for active columns only.
    for (int i = 0; i < n_basis; ++i) {
        for (int a = 0; a < n_active; ++a) {
            const int s = active_slots[a];
            const int col = 2 * s;
            double vx = 0.0;
            double vy = 0.0;
            for (int j = 0; j < n_basis; ++j) {
                const double mij = m_inv(i, j);
                vx += mij * rhs(j, col);
                vy += mij * rhs(j, col + 1);
            }
            if (col < kVelocityColumn) {
                cache.lift(i, 0) = vx;
                cache.lift(i, 1) = vy;
            } else if (col < kCdColumn) {
                cache.velocity_lift(i, col - kVelocityColumn) = vx;
                cache.velocity_lift(i, col - kVelocityColumn + 1) = vy;
            } else {
                cache.cd_lift(i, col - kCdColumn) = vx;
                cache.cd_lift(i, col - kCdColumn + 1) = vy;
            }
        }
    }
    apply_cd_neumann_correction_for_element(state, mesh, e, elem_bits);
}

bool SSTCoupledResidualOperator::prepare_residual_local_selective(const std::vector<DView2>& state,
                                                                  const DGMesh& mesh,
                                                                  const std::vector<int>& elements,
                                                                  std::uint8_t var_mask) const {
    if (assembly_pass_ == AssemblyPass::LAMINAR_ONLY) {
        return true;
    }
    if (!any_lift_enabled()) {
        return true;
    }
    if (!can_prepare_local(state, mesh)) {
        return false;
    }
    prepare_selective_lift_buffers(mesh);
    local_faces_.clear();
    for (int e : elements) {
        const size_t ue = static_cast<size_t>(e);
        const std::uint8_t eb = active_lift_bits_for_var(
            var_mask, elem_has_coupled_vel_bface_[ue] != 0, elem_has_noslip_bface_[ue] != 0);
        if (eb == 0) {
            continue;
        }
        for (int f : element_interior_faces_[ue]) {
            local_faces_.push_back(f);
        }
    }
    std::sort(local_faces_.begin(), local_faces_.end());
    local_faces_.erase(std::unique(local_faces_.begin(), local_faces_.end()), local_faces_.end());
    const std::uint8_t union_bits = active_lift_bits_for_var(var_mask, true, true);
    if (!local_faces_.empty() && union_bits != 0) {
        FirstError error;
        Kokkos::parallel_for(
            "sst_lift_face_jumps_sel", local_faces_.size(), [&](const std::size_t k) {
                try {
                    compute_interior_face_lift_jump(state, mesh, local_faces_[k], union_bits);
                } catch (...) {
                    error.capture(k);
                }
            });
        error.rethrow();
    }
    FirstError error;
    Kokkos::parallel_for("sst_lift_solve_sel", elements.size(), [&](const std::size_t k) {
        try {
            gather_and_solve_element_lift_selective(state, mesh, elements[k], var_mask);
        } catch (...) {
            error.capture(k);
        }
    });
    error.rethrow();
    return true;
}

void SSTCoupledResidualOperator::accumulate_lift_rhs(const std::vector<DView2>& state,
                                                     const DGMesh& mesh,
                                                     const std::vector<int>& elements) const {
    // Lift right-hand sides of the listed elements, in parallel: each element zeroes its own
    // b_e and adds its side of its interior faces (ascending), then its boundary faces
    // (ascending) -- the order in which the serial face loop of prepare_residual adds into b_e,
    // through the same out-of-line per-face functions, so b_e is bitwise the same. Each face's
    // traces are computed once per side (twice per face); race-free (one writer per b_e).
    const auto& interior = mesh.get_interior_faces();
    Kokkos::parallel_for("sst_lift_rhs", elements.size(), [&](const std::size_t k) {
        const int e = elements[k];
        zero_in_place(lift_rhs_[e]);
        for (const int f : element_interior_faces_[e]) {
            add_interior_face_lift_rhs(state, mesh, f, interior[f].elem_L == e,
                                       interior[f].elem_R == e);
        }
        for (const int b : element_boundary_faces_[e]) {
            add_boundary_face_lift_rhs(state, mesh, b);
        }
    });
}

bool SSTCoupledResidualOperator::prepare_residual_local(const std::vector<DView2>& state,
                                                        const DGMesh& mesh,
                                                        const std::vector<int>& elements) const {
    if (assembly_pass_ == AssemblyPass::LAMINAR_ONLY) {
        return true;
    }
    const bool lift_log_omega = uses_lifted_gradient();
    const bool lift_velocity = uses_lifted_velocity_gradient();
    const bool lift_cd = uses_lifted_cross_diffusion();
    if (!lift_log_omega && !lift_velocity && !lift_cd) {
        return true;  // no pre-pass data
    }
    const int n_elem = mesh.get_n_elements();
    // Requires the full prepare_residual's buffers on this mesh (and the same lift switches).
    if (lift_generation_ != mesh.generation() ||
        lift_settings_generation_ != settings_generation_ ||
        static_cast<int>(state.size()) != n_elem || static_cast<int>(lift_.size()) != n_elem ||
        static_cast<int>(lift_rhs_.size()) != n_elem ||
        static_cast<int>(mass_inverse_.size()) != n_elem ||
        (lift_log_omega && lift_[0].lift.extent(0) == 0) ||
        (lift_velocity && lift_[0].velocity_lift.extent(0) == 0) ||
        (lift_cd && lift_[0].cd_lift.extent(0) == 0)) {
        return false;
    }
    build_element_face_lists(mesh);
    local_mark_.assign(static_cast<size_t>(n_elem), 0);
    for (int e : elements) {
        local_mark_[e] = 1;
    }
    if (Kokkos::DefaultHostExecutionSpace().concurrency() > 1) {
        accumulate_lift_rhs(state, mesh, elements);
    } else {
        // Serial: each face touching a listed element once, ascending, adding to the listed
        // sides only (each listed b_e accumulates in the full pass's order).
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
    Kokkos::parallel_for("sst_prepare_lift_local", n_list, [&](const int k) {
        const int e = elements[static_cast<size_t>(k)];
        solve_element_lift(e, state[e]);
    });
    if (lift_cd && uses_consistent_cross_diffusion()) {
        apply_cd_neumann_correction(state, mesh, &local_mark_);
    }
    return true;
}

void SSTCoupledResidualOperator::apply_cd_neumann_correction(const std::vector<DView2>& state,
                                                             const DGMesh& mesh,
                                                             const std::vector<char>* only) const {
    // W48 (ii): weak zero-normal-gradient condition of Neumann (zero datum) faces in the
    // corrected gradients of k and phi5 used by CD_kw (see SSTCrossDiffusionGradient). The BR2
    // lifting of Bassi et al. (2005) carries boundary VALUES only, so on a symmetry plane (whose
    // mirrored ghost equals the interior trace: no jump, no lifting) the corrected gradient kept
    // the broken normal slope. Face F of element K gets the lifting of a constant value offset
    // delta_F of the boundary value, delta_F L_F with L_F = M_K^{-1} int_F phi n (the lifting
    // operator of this code applied to a unit jump on F), chosen so that int_F G . n ds = 0 for
    // G = grad_h w + r (all other liftings, and earlier corrections of K, included).
    // Neumann faces of k/omega on the flat plate: the symmetry plane (dk/dn = domega/dn = 0 by
    // symmetry) and the outflow (zero-gradient extrapolation; the diffusion flux there is zero by
    // definition of the BC, so dw/dn = 0 is the BC's own statement). Serial (cheap: boundary
    // faces only), after the parallel lift solve.
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& face_weights = space->get_face_quad()->weights;
    const int n_fq = static_cast<int>(face_weights.extent(0));
    for (const auto& [elem_id, face_id] : mesh.get_boundary_faces()) {
        if (only != nullptr && (*only)[static_cast<size_t>(elem_id)] == 0) {
            continue;  // local pass: element not refreshed
        }
        const FaceData& fd = mesh.get_element_face_data(elem_id, face_id);
        const SSTTurbulenceBoundaryData data = boundary_data(elem_id, face_id);
        const double length = scalar_of(fd.length);
        const auto zero_neumann = [&](ScalarDiffusionBoundaryType type, bool is_k) {
            if (type != ScalarDiffusionBoundaryType::NEUMANN) {
                return false;
            }
            for (int q = 0; q < n_fq; ++q) {
                const Vec2 x = row2(fd.quad_points, q);
                const double g = is_k ? data.evaluate_k_diffusion_data(x)
                                      : data.evaluate_omega_diffusion_data(x);
                if (g != 0.0) {
                    return false;
                }
            }
            return true;
        };
        const bool fix_k = zero_neumann(data.k_diffusion_type, true);
        const bool fix_phi5 = zero_neumann(data.omega_diffusion_type, false);
        if (!fix_k && !fix_phi5) {
            continue;
        }
        const DView2& u = state[elem_id];
        LiftCache& cache = lift_[elem_id];
        const DView2& m_inv = mass_inverse_[elem_id];
        // c_j = int_F phi_j n ds; L_F = M^{-1} c (coefficients, 2 components).
        std::vector<double> lx(static_cast<size_t>(n_basis), 0.0);
        std::vector<double> ly(static_cast<size_t>(n_basis), 0.0);
        {
            std::vector<double> cx(static_cast<size_t>(n_basis), 0.0);
            std::vector<double> cy(static_cast<size_t>(n_basis), 0.0);
            for (int q = 0; q < n_fq; ++q) {
                const Vec2 normal = to_vec2(fd.normal);
                const double w = face_weights[q] * length * 0.5;
                for (int j = 0; j < n_basis; ++j) {
                    cx[j] += w * fd.phi(q, j) * normal[0];
                    cy[j] += w * fd.phi(q, j) * normal[1];
                }
            }
            for (int i = 0; i < n_basis; ++i) {
                for (int j = 0; j < n_basis; ++j) {
                    lx[i] += m_inv(i, j) * cx[j];
                    ly[i] += m_inv(i, j) * cy[j];
                }
            }
        }
        for (const int scalar : {0, 1}) {  // 0: k (cd_lift columns 0-1), 1: phi5 (2-3)
            if ((scalar == 0 && !fix_k) || (scalar == 1 && !fix_phi5)) {
                continue;
            }
            const int column =
                scalar == 0 ? SSTStateLayout::DENSITY_K : SSTStateLayout::DENSITY_OMEGA;
            double numerator = 0.0;
            double denominator = 0.0;
            for (int q = 0; q < n_fq; ++q) {
                const Vec2 normal = to_vec2(fd.normal);
                const double w = face_weights[q] * length * 0.5;
                double rho = 0.0;
                double rho_s = 0.0;
                Vec2 grad_rho{0.0, 0.0};
                Vec2 grad_rho_s{0.0, 0.0};
                Vec2 lift{0.0, 0.0};
                Vec2 unit{0.0, 0.0};
                for (int i = 0; i < n_basis; ++i) {
                    const double value = fd.phi(q, i);
                    const Vec2 grad_phi = row2(fd.dphi_dx_face, q * n_basis + i);
                    rho += value * u(i, SSTStateLayout::DENSITY);
                    rho_s += value * u(i, column);
                    grad_rho += u(i, SSTStateLayout::DENSITY) * grad_phi;
                    grad_rho_s += u(i, column) * grad_phi;
                    lift += value *
                            Vec2{cache.cd_lift(i, 2 * scalar), cache.cd_lift(i, 2 * scalar + 1)};
                    unit += value * Vec2{lx[i], ly[i]};
                }
                // Broken gradient of the primitive scalar, as in cross_diffusion_gradients_at.
                const Vec2 broken = (1.0 / rho) * (grad_rho_s - (rho_s / rho) * grad_rho);
                numerator += w * dot(broken + lift, normal);
                denominator += w * dot(unit, normal);
            }
            if (!(denominator > 0.0)) {
                continue;  // degenerate face (cannot happen for an SPD mass matrix)
            }
            const double delta = -numerator / denominator;
            for (int i = 0; i < n_basis; ++i) {
                cache.cd_lift(i, 2 * scalar) += delta * lx[i];
                cache.cd_lift(i, 2 * scalar + 1) += delta * ly[i];
            }
        }
    }
}

const SSTCoupledResidualOperator::LiftCache*
SSTCoupledResidualOperator::prepared_lift(int elem_id, const DView2& state,
                                          const char* caller) const {
    if (!uses_lifted_gradient() && !uses_lifted_velocity_gradient() &&
        !uses_lifted_cross_diffusion()) {
        return nullptr;
    }
    const int n_basis = static_cast<int>(state.extent(0));
    if (elem_id < 0 || elem_id >= static_cast<int>(lift_.size()) ||
        lift_[elem_id].snapshot.extent(0) != static_cast<size_t>(n_basis) ||
        (uses_lifted_gradient() && lift_[elem_id].lift.extent(0) == 0) ||
        (uses_lifted_velocity_gradient() && lift_[elem_id].velocity_lift.extent(0) == 0) ||
        (uses_lifted_cross_diffusion() && lift_[elem_id].cd_lift.extent(0) == 0)) {
        throw std::logic_error(
            std::string("SST lifted gradient (model velocity / log-omega BR2 / CD_kw): call "
                        "prepare_residual(state, mesh) before ") +
            caller + " (DGResidualAssembler::assemble and the SSTCoupledSolver wrappers do)");
    }
    const DView2& snapshot = lift_[elem_id].snapshot;
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < kSSTVariables; ++v) {
            if (snapshot(i, v) != state(i, v)) {
                throw std::logic_error(std::string("SST lifted gradient: prepare_residual was "
                                                   "called with another state than ") +
                                       caller + " receives");
            }
        }
    }
    return &lift_[elem_id];
}

std::array<Vec2, 2> SSTCoupledResidualOperator::model_velocity_gradient_at(const LiftCache* cache,
                                                                           const DView2& state,
                                                                           const DView2& phi,
                                                                           const DView2& dphi_dx,
                                                                           int q) const {
    const int n_basis = static_cast<int>(state.extent(0));
    const bool lifted = cache != nullptr && cache->velocity_lift.extent(0) > 0;
    // G(w) = grad_h w + r(w) for w = rho, rho u, rho v (r = 0 for the broken gradient).
    std::array<double, 3> value{};
    std::array<Vec2, 3> grad{};
    for (int i = 0; i < n_basis; ++i) {
        const Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
        for (int c = 0; c < 3; ++c) {
            value[c] += phi(q, i) * state(i, c);
            grad[c] += state(i, c) * grad_phi;
            if (lifted) {
                grad[c] += phi(q, i) *
                           Vec2{cache->velocity_lift(i, 2 * c), cache->velocity_lift(i, 2 * c + 1)};
            }
        }
    }
    const double rho = value[0];
    return {(1.0 / rho) * (grad[1] - (value[1] / rho) * grad[0]),
            (1.0 / rho) * (grad[2] - (value[2] / rho) * grad[0])};
}

std::array<Vec2, 2> SSTCoupledResidualOperator::cross_diffusion_gradients_at(const LiftCache& cache,
                                                                             const DView2& state,
                                                                             const DView2& phi,
                                                                             const DView2& dphi_dx,
                                                                             int q) const {
    // Corrected gradients G(s) = grad_h s + r(s) of the primitive scalars s = k, phi5 (Bassi et
    // al. 2005): the broken part is (grad_h(rho s) - s grad_h rho)/rho, the form used by
    // evaluate_point, plus the lifting of the trace jumps of s (prepare_residual).
    const int n_basis = static_cast<int>(state.extent(0));
    double rho = 0.0;
    double rho_k = 0.0;
    double rho_phi5 = 0.0;
    Vec2 grad_rho{0.0, 0.0};
    Vec2 grad_rho_k{0.0, 0.0};
    Vec2 grad_rho_phi5{0.0, 0.0};
    Vec2 lift_k{0.0, 0.0};
    Vec2 lift_phi5{0.0, 0.0};
    for (int i = 0; i < n_basis; ++i) {
        const Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
        const double value = phi(q, i);
        rho += value * state(i, SSTStateLayout::DENSITY);
        rho_k += value * state(i, SSTStateLayout::DENSITY_K);
        rho_phi5 += value * state(i, SSTStateLayout::DENSITY_OMEGA);
        grad_rho += state(i, SSTStateLayout::DENSITY) * grad_phi;
        grad_rho_k += state(i, SSTStateLayout::DENSITY_K) * grad_phi;
        grad_rho_phi5 += state(i, SSTStateLayout::DENSITY_OMEGA) * grad_phi;
        lift_k += value * Vec2{cache.cd_lift(i, 0), cache.cd_lift(i, 1)};
        lift_phi5 += value * Vec2{cache.cd_lift(i, 2), cache.cd_lift(i, 3)};
    }
    const Vec2 grad_k = (1.0 / rho) * (grad_rho_k - (rho_k / rho) * grad_rho) + lift_k;
    const Vec2 grad_phi5 = (1.0 / rho) * (grad_rho_phi5 - (rho_phi5 / rho) * grad_rho) + lift_phi5;
    if (uses_consistent_cross_diffusion() && model_.negative_k() != SSTNegativeK::SA_NEG_STYLE) {
        return clip_consistent_cd_gradients(grad_k, grad_phi5, rho_k / rho);
    }
    return {grad_k, grad_phi5};
}

// W48 (i), D7 clip (Bassi et al. 2005: k_bar = max(k, 0) everywhere in the closure, here its C^1
// form k_bar = (k + sqrt(k^2 + eps^2))/2 of sst.k_clip_smoothing): CD_kw from grad k_bar =
// (dk_bar/dk) grad k, so the clipped (k <= 0) part of a sub-resolved near-wall cell contributes no
// cross-diffusion. Separate non-inlined function: the LIFTED path's code generation is unchanged.
[[gnu::noinline]] std::array<Vec2, 2>
SSTCoupledResidualOperator::clip_consistent_cd_gradients(const Vec2& grad_k, const Vec2& grad_phi5,
                                                         double k) const {
    const double dk_bar = model_.closure_k_derivative(k);
    return {dk_bar * grad_k, grad_phi5};
}

[[gnu::noinline]] SSTCoupledResidualOperator::PointData
SSTCoupledResidualOperator::evaluate_volume_point_lifted_cd(
    const LiftCache& cache, const DView2& state, const DView2& phi, const DView2& dphi_dx, int q,
    const DynVec& state_q, const GradUDyn& gradient_q, const Vec2& x, const Vec2* lifted_grad_phi5,
    const std::array<Vec2, 2>& model_grad_uv) const {
    const std::array<Vec2, 2> cd_grads =
        cross_diffusion_gradients_at(cache, state, phi, dphi_dx, q);
    if (omega_variable_ != SSTOmegaVariable::RHO_LOG_OMEGA) {
        return evaluate_point(state_q, gradient_q, x, nullptr, &model_grad_uv, &cd_grads);
    }
    // Log path: evaluate_log_omega sees the lifted grad lw (for CD_kw), so Gamma_omega |grad lw|^2
    // is recomputed in evaluate_point from the gradient of the selected log-omega gradient source:
    // the BR2 one (lifted_grad_phi5) or the broken one.
    const double rho = state_q[SSTStateLayout::DENSITY];
    const Vec2 broken_grad_phi5 = (1.0 / rho) * (gradient_q[SSTStateLayout::DENSITY_OMEGA] -
                                                 (state_q[SSTStateLayout::DENSITY_OMEGA] / rho) *
                                                     gradient_q[SSTStateLayout::DENSITY]);
    return evaluate_point(state_q, gradient_q, x,
                          lifted_grad_phi5 != nullptr ? lifted_grad_phi5 : &broken_grad_phi5,
                          &model_grad_uv, &cd_grads);
}

void SSTCoupledResidualOperator::reserve_thread_scratch(int n_basis, int n_vol_quad) const {
    mean_scratch_.for_each_slot([&](std::array<DView2, 2>& slots) {
        for (DView2& mean : slots) {
            reserve_view(mean, n_basis, 4);
        }
    });
    laminar_form_.reserve_thread_scratch(n_basis, 4, n_vol_quad);
}

DView2 SSTCoupledResidualOperator::volume_residual(int elem_id, const DView2& state,
                                                   const ElementData& elem_data,
                                                   std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    DView2 residual("sst_coupled_volume_residual", state.extent(0), kSSTVariables);
    volume_residual_into(elem_id, state, elem_data, dg_space, residual);
    return residual;
}

void SSTCoupledResidualOperator::volume_residual_into(int elem_id, const DView2& state,
                                                      const ElementData& elem_data,
                                                      const std::shared_ptr<DGSpace>& dg_space,
                                                      const DView2& residual) const {
    volume_residual_pass_into(elem_id, state, elem_data, dg_space, residual, assembly_pass_);
}

void SSTCoupledResidualOperator::volume_residual_pass_into(int elem_id, const DView2& state,
                                                           const ElementData& elem_data,
                                                           const std::shared_ptr<DGSpace>& dg_space,
                                                           const DView2& residual,
                                                           AssemblyPass pass,
                                                           bool record_diagnostics) const {
    validate_state_shape(state);
    const int n_basis = static_cast<int>(state.extent(0));
    zero_in_place(residual);
    if (pass != AssemblyPass::TURBULENT_ONLY) {
        laminar_form_.add_laminar_volume_residual_into(elem_id, state, elem_data, dg_space,
                                                       residual);
        if (body_force_x_ != 0.0) {
            add_constant_body_force_source(residual, state, dg_space, elem_data, body_force_x_);
        }
    }
    if (pass == AssemblyPass::LAMINAR_ONLY) {
        return;
    }

    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const LiftCache* cache = prepared_lift(elem_id, state, "volume_residual");
    const DView2* lift = uses_lifted_gradient() ? &cache->lift : nullptr;
    const bool has_vel_lift = cache != nullptr && cache->velocity_lift.extent(0) > 0;
    const bool lifted_cd = uses_lifted_cross_diffusion();
    const bool clip_cd =
        uses_consistent_cross_diffusion() && model_.negative_k() != SSTNegativeK::SA_NEG_STYLE;
    const int n_vq = static_cast<int>(weights.extent(0));
    const double* vol_wd =
        (elem_id >= 0 && elem_id < n_elem_cached_ && n_vq == n_vol_quad_cached_ &&
         vol_elem_ptrs_[static_cast<size_t>(elem_id)] == &elem_data)
            ? (vol_wall_dist_.data() + static_cast<size_t>(elem_id) * n_vq)
            : nullptr;
    GradUDyn grad_scratch(kSSTVariables);
    DynVec state_q(kSSTVariables);
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const bool contiguous_fast = state.span_is_contiguous() && phi.span_is_contiguous() &&
                                 elem_data.dphi_dx_vol.span_is_contiguous() &&
                                 residual.span_is_contiguous() &&
                                 (lift == nullptr || lift->span_is_contiguous()) &&
                                 (!has_vel_lift || cache->velocity_lift.span_is_contiguous()) &&
                                 (!lifted_cd || cache->cd_lift.span_is_contiguous());
    const double* __restrict__ state_ptr = state.data();
    const double* __restrict__ phi_base = phi.data();
    const double* __restrict__ dphi_base = elem_data.dphi_dx_vol.data();
    const double* __restrict__ lift_ptr = lift != nullptr ? lift->data() : nullptr;
    const double* __restrict__ vel_lift_ptr = has_vel_lift ? cache->velocity_lift.data() : nullptr;
    const double* __restrict__ cd_lift_ptr = lifted_cd ? cache->cd_lift.data() : nullptr;
    double* __restrict__ res_ptr = residual.data();
    for (int q = 0; q < n_vq; ++q) {
        const Vec2 x = row2(elem_data.quad_points_vol, q);
        // Single fused basis pass for state_q, gradient_q, and all active BR2 lifts.
        const double* __restrict__ phi_q = phi_base + static_cast<size_t>(q) * n_basis;
        const double* __restrict__ dp_q = dphi_base + static_cast<size_t>(q) * n_basis * 2;
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0, s5 = 0.0;
        double gx0 = 0.0, gx1 = 0.0, gx2 = 0.0, gx3 = 0.0, gx4 = 0.0, gx5 = 0.0;
        double gy0 = 0.0, gy1 = 0.0, gy2 = 0.0, gy3 = 0.0, gy4 = 0.0, gy5 = 0.0;
        double lp_x = 0.0, lp_y = 0.0;
        double vl0x = 0.0, vl0y = 0.0, vl1x = 0.0, vl1y = 0.0, vl2x = 0.0, vl2y = 0.0;
        double cdk_x = 0.0, cdk_y = 0.0, cdp_x = 0.0, cdp_y = 0.0;
        if (contiguous_fast) {
            for (int i = 0; i < n_basis; ++i) {
                const double p = phi_q[i];
                const double gx = dp_q[2 * i];
                const double gy = dp_q[2 * i + 1];
                const double* __restrict__ si = state_ptr + i * 6;
                const double c0 = si[0], c1 = si[1], c2 = si[2];
                const double c3 = si[3], c4 = si[4], c5 = si[5];
                s0 += p * c0;
                s1 += p * c1;
                s2 += p * c2;
                s3 += p * c3;
                s4 += p * c4;
                s5 += p * c5;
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
                gx5 += c5 * gx;
                gy5 += c5 * gy;
                if (lift_ptr != nullptr) {
                    lp_x += p * lift_ptr[2 * i];
                    lp_y += p * lift_ptr[2 * i + 1];
                }
                if (vel_lift_ptr != nullptr) {
                    const double* __restrict__ vl = vel_lift_ptr + i * 6;
                    vl0x += p * vl[0];
                    vl0y += p * vl[1];
                    vl1x += p * vl[2];
                    vl1y += p * vl[3];
                    vl2x += p * vl[4];
                    vl2y += p * vl[5];
                }
                if (cd_lift_ptr != nullptr) {
                    const double* __restrict__ cl = cd_lift_ptr + i * 4;
                    cdk_x += p * cl[0];
                    cdk_y += p * cl[1];
                    cdp_x += p * cl[2];
                    cdp_y += p * cl[3];
                }
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double p = phi(q, i);
                const Vec2 grad_phi = row2(elem_data.dphi_dx_vol, q * n_basis + i);
                const double gx = grad_phi[0];
                const double gy = grad_phi[1];
                const double c0 = state(i, 0), c1 = state(i, 1), c2 = state(i, 2);
                const double c3 = state(i, 3), c4 = state(i, 4), c5 = state(i, 5);
                s0 += p * c0;
                s1 += p * c1;
                s2 += p * c2;
                s3 += p * c3;
                s4 += p * c4;
                s5 += p * c5;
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
                gx5 += c5 * gx;
                gy5 += c5 * gy;
                if (lift != nullptr) {
                    lp_x += p * (*lift)(i, 0);
                    lp_y += p * (*lift)(i, 1);
                }
                if (has_vel_lift) {
                    vl0x += p * cache->velocity_lift(i, 0);
                    vl0y += p * cache->velocity_lift(i, 1);
                    vl1x += p * cache->velocity_lift(i, 2);
                    vl1y += p * cache->velocity_lift(i, 3);
                    vl2x += p * cache->velocity_lift(i, 4);
                    vl2y += p * cache->velocity_lift(i, 5);
                }
                if (lifted_cd) {
                    cdk_x += p * cache->cd_lift(i, 0);
                    cdk_y += p * cache->cd_lift(i, 1);
                    cdp_x += p * cache->cd_lift(i, 2);
                    cdp_y += p * cache->cd_lift(i, 3);
                }
            }
        }
        state_q[0] = s0;
        state_q[1] = s1;
        state_q[2] = s2;
        state_q[3] = s3;
        state_q[4] = s4;
        state_q[5] = s5;
        Vec2* __restrict__ gs_ptr = grad_scratch.data();
        gs_ptr[0] = {gx0, gy0};
        gs_ptr[1] = {gx1, gy1};
        gs_ptr[2] = {gx2, gy2};
        gs_ptr[3] = {gx3, gy3};
        gs_ptr[4] = {gx4, gy4};
        gs_ptr[5] = {gx5, gy5};
        const Vec2 lift_phi5_acc{lp_x, lp_y};
        const std::array<Vec2, 3> vel_grad_lifted{
            {{gx0 + vl0x, gy0 + vl0y}, {gx1 + vl1x, gy1 + vl1y}, {gx2 + vl2x, gy2 + vl2y}}};
        const Vec2 cd_lift_k{cdk_x, cdk_y};
        const Vec2 cd_lift_phi5{cdp_x, cdp_y};
        const double rho_q = state_q[SSTStateLayout::DENSITY];
        const Vec2 broken_grad_phi5 =
            (1.0 / rho_q) * (grad_scratch[SSTStateLayout::DENSITY_OMEGA] -
                             (state_q[SSTStateLayout::DENSITY_OMEGA] / rho_q) *
                                 grad_scratch[SSTStateLayout::DENSITY]);
        const Vec2 lifted_grad = broken_grad_phi5 + lift_phi5_acc;

        // Model velocity gradient: DIAGNOSTIC ONLY override if set, else lifted / broken.
        std::array<Vec2, 2> model_grad_uv{};
        if (!diagnostic_model_grad_uv_.empty()) {
            model_grad_uv = diagnostic_model_grad_uv_.at(elem_id).at(q);
        } else if (has_vel_lift) {
            model_grad_uv = {
                (1.0 / rho_q) * (vel_grad_lifted[1] - (state_q[1] / rho_q) * vel_grad_lifted[0]),
                (1.0 / rho_q) * (vel_grad_lifted[2] - (state_q[2] / rho_q) * vel_grad_lifted[0])};
        } else {
            model_grad_uv = {
                (1.0 / rho_q) * (grad_scratch[1] - (state_q[1] / rho_q) * grad_scratch[0]),
                (1.0 / rho_q) * (grad_scratch[2] - (state_q[2] / rho_q) * grad_scratch[0])};
        }

        const double* wd_ptr = vol_wd != nullptr ? &vol_wd[q] : nullptr;
        PointData point;
        if (lifted_cd) {
            const Vec2 broken_grad_k =
                (1.0 / rho_q) * (grad_scratch[SSTStateLayout::DENSITY_K] -
                                 (state_q[SSTStateLayout::DENSITY_K] / rho_q) *
                                     grad_scratch[SSTStateLayout::DENSITY]);
            std::array<Vec2, 2> cd_grads = {broken_grad_k + cd_lift_k,
                                            broken_grad_phi5 + cd_lift_phi5};
            if (clip_cd) {
                cd_grads = clip_consistent_cd_gradients(cd_grads[0], cd_grads[1],
                                                        state_q[SSTStateLayout::DENSITY_K] / rho_q);
            }
            if (omega_variable_ != SSTOmegaVariable::RHO_LOG_OMEGA) {
                point = evaluate_point(state_q, grad_scratch, x, nullptr, &model_grad_uv, &cd_grads,
                                       wd_ptr, record_diagnostics);
            } else {
                point = evaluate_point(state_q, grad_scratch, x,
                                       lift != nullptr ? &lifted_grad : &broken_grad_phi5,
                                       &model_grad_uv, &cd_grads, wd_ptr, record_diagnostics);
            }
        } else {
            point =
                evaluate_point(state_q, grad_scratch, x, lift != nullptr ? &lifted_grad : nullptr,
                               &model_grad_uv, nullptr, wd_ptr, record_diagnostics);
        }
        const TurbulentFlux turbulent = turbulent_flux(point);
        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        const double tF1 = turbulent.F[1], tG1 = turbulent.G[1];
        const double tF2 = turbulent.F[2], tG2 = turbulent.G[2];
        const double tF3 = turbulent.F[3], tG3 = turbulent.G[3];
        const double rk_q = s4;
        const double rw_q = s5;
        const double vx = point.velocity[0], vy = point.velocity[1];
        const double dk = point.evaluation.coefficients.diffusion_k;
        const double dw = point.evaluation.coefficients.diffusion_omega;
        const double gkx = point.grad_k[0], gky = point.grad_k[1];
        const double gwx = point.grad_phi5[0], gwy = point.grad_phi5[1];
        const double src_k = point.evaluation.sources.source_k();
        const double src_w = point.source_phi5;
        if (contiguous_fast) {
            for (int i = 0; i < n_basis; ++i) {
                const double gx = dp_q[2 * i];
                const double gy = dp_q[2 * i + 1];
                const double test = phi_q[i];
                double* __restrict__ ri = res_ptr + i * 6;
                ri[1] -= weight * (gx * tF1 + gy * tG1);
                ri[2] -= weight * (gx * tF2 + gy * tG2);
                ri[3] -= weight * (gx * tF3 + gy * tG3);
                const double v_dot_g = vx * gx + vy * gy;
                ri[4] += weight * (rk_q * v_dot_g - dk * (gkx * gx + gky * gy) + src_k * test);
                ri[5] += weight * (rw_q * v_dot_g - dw * (gwx * gx + gwy * gy) + src_w * test);
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const Vec2 grad_test = row2(elem_data.dphi_dx_vol, q * n_basis + i);
                const double gx = grad_test[0];
                const double gy = grad_test[1];
                const double test = phi(q, i);
                residual(i, 1) -= weight * (gx * tF1 + gy * tG1);
                residual(i, 2) -= weight * (gx * tF2 + gy * tG2);
                residual(i, 3) -= weight * (gx * tF3 + gy * tG3);
                const double v_dot_g = vx * gx + vy * gy;
                residual(i, 4) +=
                    weight * (rk_q * v_dot_g - dk * (gkx * gx + gky * gy) + src_k * test);
                residual(i, 5) +=
                    weight * (rw_q * v_dot_g - dw * (gwx * gx + gwy * gy) + src_w * test);
            }
        }
    }
}

std::tuple<DView2, DView2> SSTCoupledResidualOperator::interior_face_residual(
    int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    validate_state_shape(state_L);
    DView2 residual_L("sst_coupled_face_residual_L", state_L.extent(0), kSSTVariables);
    DView2 residual_R("sst_coupled_face_residual_R", state_L.extent(0), kSSTVariables);
    interior_face_residual_into(elem_L, elem_R, state_L, state_R, face_data_L, face_data_R,
                                dg_space, permutation, residual_L, residual_R);
    return {residual_L, residual_R};
}

void SSTCoupledResidualOperator::interior_face_residual_into(
    int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R,
    const std::shared_ptr<DGSpace>& dg_space, const IView1& permutation, const DView2& residual_L,
    const DView2& residual_R) const {
    interior_face_residual_pass_into(elem_L, elem_R, state_L, state_R, face_data_L, face_data_R,
                                     dg_space, permutation, residual_L, residual_R, assembly_pass_);
}

void SSTCoupledResidualOperator::interior_face_residual_pass_into(
    int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R,
    const std::shared_ptr<DGSpace>& dg_space, const IView1& permutation, const DView2& residual_L,
    const DView2& residual_R, AssemblyPass pass, int face_L, int face_R,
    bool record_diagnostics) const {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    validate_state_shape(state_L);
    validate_state_shape(state_R);
    const int n_basis = static_cast<int>(state_L.extent(0));
    zero_in_place(residual_L);
    zero_in_place(residual_R);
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

    const int n_fq = static_cast<int>(weights.extent(0));
    auto direct_face_wd = [&](int elem, int face_idx, const FaceData& fd) -> const double* {
        if (n_fq != n_face_quad_cached_) {
            return nullptr;
        }
        if (elem >= 0 && elem < n_elem_cached_ && face_idx >= 0 && face_idx < max_faces_cached_) {
            const size_t slot = static_cast<size_t>(elem) * max_faces_cached_ + face_idx;
            if (face_data_ptrs_[slot] == &fd) {
                return face_wall_dist_.data() + slot * n_fq;
            }
        }
        return find_cached_face_wall_dist(elem, fd);
    };
    const double* wd_L = direct_face_wd(elem_L, face_L, face_data_L);
    const double* wd_R = direct_face_wd(elem_R, face_R, face_data_R);
    GradUDyn grad_L_buf(kSSTVariables);
    GradUDyn grad_R_buf(kSSTVariables);
    DynVec U_L(kSSTVariables);
    DynVec U_R(kSSTVariables);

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

    // Helper: rank-1 turbulent jump flux G_t(U_s)(J (x) n) using already-computed primitives.
    auto turb_jump_flux = [&](const PointData& pt, const double J[4], double GJx[4],
                              double GJy[4]) noexcept {
        const double mu_t = turbulent_flux_scale_ * pt.evaluation.coefficients.turbulent_viscosity;
        const double lambda_t = -2.0 * mu_t / 3.0;
        const double rho = pt.density;
        const double rho_inv = 1.0 / rho;
        const double u = pt.velocity[0];
        const double v = pt.velocity[1];
        const double ju = (J[1] - u * J[0]) * rho_inv;
        const double jv = (J[2] - v * J[0]) * rho_inv;
        const double jdiv = ju * nx + jv * ny;
        const double tau_xx = 2.0 * mu_t * (ju * nx) + lambda_t * jdiv;
        const double tau_yy = 2.0 * mu_t * (jv * ny) + lambda_t * jdiv;
        const double tau_xy = mu_t * (ju * ny + jv * nx);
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

    for (int q = 0; q < n_fq; ++q) {
        const int q_R = has_perm ? permutation(q) : q;
        interpolate_and_gradient(state_L, phi_L, dphi_L, q, U_L, grad_L_buf);
        interpolate_and_gradient(state_R, phi_R, dphi_R, q_R, U_R, grad_R_buf);
        const PointData point_L =
            evaluate_face_point(U_L, grad_L_buf, row2(face_data_L.quad_points, q),
                                wd_L != nullptr ? &wd_L[q] : nullptr, record_diagnostics);
        const PointData point_R =
            evaluate_face_point(U_R, grad_R_buf, row2(face_data_R.quad_points, q_R),
                                wd_R != nullptr ? &wd_R[q_R] : nullptr, record_diagnostics);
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
        const bool left_upwind = mass_flux >= 0.0;
        const double flux_k = mass_flux * (left_upwind ? point_L.k : point_R.k);
        const double flux_omega = mass_flux * (left_upwind ? point_L.phi5 : point_R.phi5);
        const double dk_L = point_L.evaluation.coefficients.diffusion_k;
        const double dk_R = point_R.evaluation.coefficients.diffusion_k;
        const double dw_L = point_L.evaluation.coefficients.diffusion_omega;
        const double dw_R = point_R.evaluation.coefficients.diffusion_omega;
        const double penalty_k =
            penalty_prefactor_ * (p + 1) * (p + 1) * std::max(dk_L / h_L, dk_R / h_R);
        const double penalty_omega =
            penalty_prefactor_ * (p + 1) * (p + 1) * std::max(dw_L / h_L, dw_R / h_R);
        const double weight = weights[q] * face_length * 0.5;
        const double jump_k = point_R.k - point_L.k;
        const double jump_omega = point_R.phi5 - point_L.phi5;
        const double avg_flux_k = 0.5 * (dk_L * (point_L.grad_k[0] * nx + point_L.grad_k[1] * ny) +
                                         dk_R * (point_R.grad_k[0] * nx + point_R.grad_k[1] * ny));
        const double avg_flux_omega =
            0.5 * (dw_L * (point_L.grad_phi5[0] * nx + point_L.grad_phi5[1] * ny) +
                   dw_R * (point_R.grad_phi5[0] * nx + point_R.grad_phi5[1] * ny));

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

        const double fk_net = avg_flux_k - flux_k + penalty_k * jump_k;
        const double fw_net = avg_flux_omega - flux_omega + penalty_omega * jump_omega;
        const double adj = 0.5 * theta * weight;
        const double dk_L_half_jk = 0.5 * dk_L * jump_k;
        const double dk_R_half_jk = 0.5 * dk_R * jump_k;
        const double dw_L_half_jw = 0.5 * dw_L * jump_omega;
        const double dw_R_half_jw = 0.5 * dw_R * jump_omega;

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
                double* __restrict__ rL = rL_ptr + static_cast<size_t>(i) * 6;
                double* __restrict__ rR = rR_ptr + static_cast<size_t>(i) * 6;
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
                rL[4] += wvL * fk_net - weight * dk_L_half_jk * gnL;
                rR[4] += -wvR * fk_net - weight * dk_R_half_jk * gnR;
                rL[5] += wvL * fw_net - weight * dw_L_half_jw * gnL;
                rR[5] += -wvR * fw_net - weight * dw_R_half_jw * gnR;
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
                residual_L(i, 4) += wvL * fk_net - weight * dk_L_half_jk * gnL;
                residual_R(i, 4) += -wvR * fk_net - weight * dk_R_half_jk * gnR;
                residual_L(i, 5) += wvL * fw_net - weight * dw_L_half_jw * gnL;
                residual_R(i, 5) += -wvR * fw_net - weight * dw_R_half_jw * gnR;
            }
        }
    }
}

DView2 SSTCoupledResidualOperator::boundary_face_residual(
    int elem_id, int face_id, const DView2& state, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> mean_boundary,
    std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    DView2 residual("sst_coupled_boundary_residual", state.extent(0), kSSTVariables);
    boundary_face_residual_into(elem_id, face_id, state, face_data, mean_boundary, dg_space,
                                residual);
    return residual;
}

void SSTCoupledResidualOperator::boundary_face_residual_into(
    int elem_id, int face_id, const DView2& state, const FaceData& face_data,
    const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
    const std::shared_ptr<DGSpace>& dg_space, const DView2& residual) const {
    boundary_face_residual_pass_into(elem_id, face_id, state, face_data, mean_boundary, dg_space,
                                     residual, assembly_pass_);
}

void SSTCoupledResidualOperator::boundary_face_residual_pass_into(
    int elem_id, int face_id, const DView2& state, const FaceData& face_data,
    const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
    const std::shared_ptr<DGSpace>& dg_space, const DView2& residual, AssemblyPass pass,
    bool record_diagnostics) const {
    validate_state_shape(state);
    if (!mean_boundary) {
        throw std::invalid_argument(
            "SST boundary residual requires a mean Euler boundary condition");
    }
    const int n_basis = static_cast<int>(state.extent(0));
    zero_in_place(residual);
    if (pass != AssemblyPass::TURBULENT_ONLY) {
        laminar_form_.add_laminar_boundary_face_residual_into(elem_id, state, face_data,
                                                              mean_boundary, dg_space, residual);
    }
    if (pass == AssemblyPass::LAMINAR_ONLY) {
        return;
    }
    const SSTTurbulenceBoundaryData turbulence_boundary = boundary_data(elem_id, face_id);

    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = scalar_of(face_data.length);
    const double h = std::max(scalar_of(face_data.h_perp), kMeshSizeFloor);
    const double h_mean =
        std::max(NavierStokesWeakFormulation::penalty_length_scale(face_data), kMeshSizeFloor);
    const int p = dg_space->get_order();
    const double theta = laminar_form_.get_symmetry_parameter();
    const DView1& weights = dg_space->get_face_quad()->weights;
    const int n_fq = static_cast<int>(weights.extent(0));
    const double* bface_wd = nullptr;
    if (elem_id >= 0 && elem_id < n_elem_cached_ && face_id >= 0 && face_id < max_faces_cached_ &&
        n_fq == n_face_quad_cached_) {
        const size_t slot = static_cast<size_t>(elem_id) * max_faces_cached_ + face_id;
        if (face_data_ptrs_[slot] == &face_data) {
            bface_wd = face_wall_dist_.data() + slot * n_fq;
        }
    }
    GradUDyn bgrad_buf(kSSTVariables);
    DynVec U_L(kSSTVariables);
    for (int q = 0; q < n_fq; ++q) {
        const Vec2 x = row2(face_data.quad_points, q);
        interpolate_and_gradient(state, face_data.phi, face_data.dphi_dx_face, q, U_L, bgrad_buf);
        const GradUDyn& gradient_L = bgrad_buf;
        const PointData point = evaluate_face_point(
            U_L, gradient_L, x, bface_wd != nullptr ? &bface_wd[q] : nullptr, record_diagnostics);
        // Turbulent stress/heat flux boundary terms use the laminar viscous boundary state U_b
        // (wall velocity and interior density at a no-slip wall, T_wall at an isothermal one,
        // the prescribed state at a far field, the interior trace at slip walls and outflows),
        // with mu_t frozen at the interior trace:
        //  * consistency flux F_t(U_b, grad U_h) on every boundary -- wall velocity and, at an
        //    adiabatic wall, no turbulent heat flux (S3); the prescribed state at a far field
        //    (W3b); the interior trace (U_b = U_h) at slip walls and outflows;
        //  * Hartmann--Houston penalty -sigma0 (p+1)^2/h_perp G_t(U_b)(U_L - U_b) (x) n . n
        //    (without the turbulent heat flux at an adiabatic wall; its energy row is then the
        //    work of the momentum penalty at the wall velocity, zero on a stationary wall);
        //  * SIPG adjoint term G_t(U_b)^T grad v : (U_L - U_b) (x) n.
        // This matches NavierStokesWeakFormulation::viscous_boundary_face_residual term by term.
        const NavierStokesWeakFormulation::ViscousBoundaryState boundary =
            laminar_form_.viscous_boundary_state(first_four(U_L), x, mean_boundary, normal);
        const DynVec& U_b = boundary.state;
        const MeanGradients boundary_gradients = mean_gradients(U_b, gradient_L, gamma_);
        const TurbulentFlux turbulent = turbulent_flux(
            point, boundary_gradients.velocity, boundary_gradients.grad_u,
            boundary_gradients.grad_v, boundary_gradients.grad_temperature, boundary.heat_flux);
        const DynVec mean_R = mean_ghost(U_L, normal, x, mean_boundary);
        // R1: continuity mass flux through this boundary face (the laminar form's Rusanov flux
        // with the same mean ghost) times the upwinded specific scalar. Using mass_flux as the
        // single upwinding criterion keeps turbulence advection consistent with continuity; on a
        // symmetry/slip wall the exact mass flux is zero, so keep the interior trace.
        const double mass_flux = laminar_form_.rusanov_flux(first_four(U_L), mean_R, normal)[0];
        const bool interior_upwind =
            mass_flux >= 0.0 || mean_boundary->get_type() == BCTypeEuler::SLIP_WALL;
        const double flux_k =
            mass_flux * (interior_upwind ? point.k : turbulence_boundary.evaluate_k_inflow(x));
        const double flux_omega =
            mass_flux * (interior_upwind
                             ? point.phi5
                             : transported_omega(turbulence_boundary.evaluate_omega_inflow(x)));
        const double penalty_k =
            penalty_prefactor_ * (p + 1) * (p + 1) * point.evaluation.coefficients.diffusion_k / h;
        const double penalty_omega = penalty_prefactor_ * (p + 1) * (p + 1) *
                                     point.evaluation.coefficients.diffusion_omega / h;
        const GradUDyn& jump_n = jump_gradient_scratch(first_four(U_L) - U_b, normal);
        const MeanGradients jump = mean_gradients(U_b, jump_n, gamma_);
        const TurbulentFlux GJ = turbulent_flux(point, jump.velocity, jump.grad_u, jump.grad_v,
                                                jump.grad_temperature, boundary.heat_flux);
        const double pen_scale = -penalty_prefactor_ * (p + 1) * (p + 1) / h_mean;
        const double weight = weights[q] * face_length * 0.5;
        const double k_value = turbulence_boundary.evaluate_k_diffusion_data(x);
        const double omega_datum = turbulence_boundary.evaluate_omega_diffusion_data(x);
        const double omega_value =
            turbulence_boundary.omega_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET
                ? transported_omega(omega_datum)
                : omega_datum;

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
        const bool has_theta = (theta != 0.0);
        for (int i = 0; i < n_basis; ++i) {
            const double v = face_data.phi(q, i);
            const Vec2 grad_test = row2(face_data.dphi_dx_face, q * n_basis + i);
            const double test_flux_k =
                point.evaluation.coefficients.diffusion_k * dot(grad_test, normal);
            const double test_flux_omega =
                point.evaluation.coefficients.diffusion_omega * dot(grad_test, normal);
            for (int variable = 1; variable < 4; ++variable) {
                residual(i, variable) += weight * v * turb_flux_n[variable];
                if (has_theta) {
                    residual(i, variable) +=
                        adj * (grad_test[0] * GJ.F[variable] + grad_test[1] * GJ.G[variable]);
                }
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
                                  dot(point.grad_phi5, normal) +
                              test_flux_omega * (point.phi5 - omega_value) -
                              penalty_omega * v * (point.phi5 - omega_value));
            } else if (turbulence_boundary.omega_diffusion_type ==
                       ScalarDiffusionBoundaryType::NEUMANN) {
                residual(i, SSTStateLayout::DENSITY_OMEGA) += weight * omega_value * v;
            } else {
                residual(i, SSTStateLayout::DENSITY_OMEGA) +=
                    weight *
                    (-turbulence_boundary.omega_robin_alpha * v * point.phi5 + omega_value * v);
            }
        }
    }
}

DynVec SSTCoupledResidualOperator::source_jacobian_diag(int elem_id, const DView2& state,
                                                        const ElementData& elem_data,
                                                        std::shared_ptr<DGSpace> dg_space) const {
    validate_state_shape(state);
    if (!dg_space) {
        throw std::invalid_argument("SST source Jacobian requires a DG space");
    }
    DynVec jacobian(kSSTVariables);
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const LiftCache* cache = prepared_lift(elem_id, state, "source_jacobian_diag");
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const std::array<Vec2, 2> model_grad_uv =
            model_velocity_gradient_at(cache, state, phi, elem_data.dphi_dx_vol, q);
        std::array<Vec2, 2> cd_grads{};
        if (uses_lifted_cross_diffusion()) {
            cd_grads = cross_diffusion_gradients_at(*cache, state, phi, elem_data.dphi_dx_vol, q);
        }
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q), nullptr, &model_grad_uv,
                           uses_lifted_cross_diffusion() ? &cd_grads : nullptr);
        if (omega_variable_ == SSTOmegaVariable::RHO_LOG_OMEGA) {
            // Spec L8 (O6/O7): exact destruction derivatives at frozen rho, F1, mean state:
            // d(-beta* rho k_bar omega_r)/d(rho k) = -beta* omega_r 1[k > 0] (clip; sa_neg_style:
            // -beta* omega_r for all k, see below) and
            // d(-beta rho omega_r)/d(rho log_omega) = -beta omega_r 1[limiter inactive] (the
            // clipped omega_r = 3 lambda_max does not depend on log_omega). With the smoothed
            // limited state (W40) the factor is d log_omega_r/d log_omega in (0, 1); for the exact
            // limiter it is 1 or 0 and the branch below reproduces the original expression.
            // W52 sa_neg_style: destruction beta* rho omega_r k is linear in the raw k, so the
            // rate is -beta* omega_r for every k.
            const double k_rate = point.k > 0.0 || model_.negative_k() == SSTNegativeK::SA_NEG_STYLE
                                      ? -SSTFrozenMeanModel::beta_star() * point.omega_r
                                      : 0.0;
            const double omega_rate =
                (model_.limited_state_smoothing() > 0.0 || model_.omega_floor() > 0.0)
                    ? -point.evaluation.coefficients.beta * point.omega_r * point.d_log_omega_r
                : point.realizability_clipped ? 0.0
                                              : -point.evaluation.coefficients.beta * point.omega_r;
            jacobian[SSTStateLayout::DENSITY_K] =
                std::min(jacobian[SSTStateLayout::DENSITY_K], k_rate);
            jacobian[SSTStateLayout::DENSITY_OMEGA] =
                std::min(jacobian[SSTStateLayout::DENSITY_OMEGA], omega_rate);
            continue;
        }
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

double SSTCoupledResidualOperator::local_stability_rate(int elem_id, const DView2& state,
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
    const LiftCache* cache = prepared_lift(elem_id, state, "local_stability_rate");
    for (int q = 0; q < n_quad; ++q) {
        const std::array<Vec2, 2> model_grad_uv =
            model_velocity_gradient_at(cache, state, phi, elem_data.dphi_dx_vol, q);
        std::array<Vec2, 2> cd_grads{};
        if (uses_lifted_cross_diffusion()) {
            cd_grads = cross_diffusion_gradients_at(*cache, state, phi, elem_data.dphi_dx_vol, q);
        }
        const PointData point =
            evaluate_point(interpolate(state, phi, q), gradient(state, elem_data.dphi_dx_vol, q),
                           row2(elem_data.quad_points_vol, q), nullptr, &model_grad_uv,
                           uses_lifted_cross_diffusion() ? &cd_grads : nullptr);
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

        // Destruction Jacobian magnitudes (source_jacobian_diag): beta* omega, 2 beta omega on
        // the rho*omega path; beta* omega_r, beta omega_r on the log path (spec L8).
        const double omega_factor = omega_variable_ == SSTOmegaVariable::RHO_LOG_OMEGA ? 1.0 : 2.0;
        max_source_rate =
            std::max({max_source_rate, SSTFrozenMeanModel::beta_star() * point.omega_r,
                      omega_factor * coefficients.beta * point.omega_r});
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
