/**
 * @file sst_frozen_mean_model.cpp
 * @brief Frozen-mean Menter SST coefficient and source evaluation.
 */

#include "dgfem/turbulence/sst_frozen_mean_model.hpp"

#include <cmath>

#include <algorithm>
#include <atomic>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace dgfem {
namespace {

double blend(double inner, double outer, double F1) {
    return F1 * inner + (1.0 - F1) * outer;
}

void require_positive_finite(double value, const char* name) {
    if (!is_finite_strict(value) || value <= 0.0) {
        throw std::invalid_argument(std::string("SST ") + name + " must be finite and positive");
    }
}

void require_nonnegative_finite(double value, const char* name) {
    if (!is_finite_strict(value) || value < 0.0) {
        throw std::invalid_argument(std::string("SST ") + name +
                                    " must be finite and non-negative");
    }
}

}  // namespace

void warn_k_clip_smoothing_ignored(SSTNegativeK mode, double k_clip_smoothing) {
    static std::atomic<bool> warned{false};
    if (mode == SSTNegativeK::SA_NEG_STYLE && k_clip_smoothing != 0.0 && !warned.exchange(true)) {
        std::cerr << "WARNING: sst.k_clip_smoothing=" << k_clip_smoothing
                  << " is ignored with sst.negative_k=sa_neg_style (k_plus uses sst.k_delta)\n";
    }
}

void SSTFrozenMeanModel::validate(const SSTFrozenMeanState& state) {
    require_positive_finite(state.density, "density");
    if (!is_finite_strict(state.turbulent_kinetic_energy)) {
        throw std::invalid_argument("SST k must be finite");  // D7: sign handled by k_bar
    }
    require_positive_finite(state.specific_dissipation_rate, "omega");
    require_positive_finite(state.molecular_viscosity, "molecular viscosity");
    require_positive_finite(state.wall_distance, "wall distance");
    require_nonnegative_finite(state.strain_rate, "strain rate");
    require_nonnegative_finite(state.vorticity, "vorticity");
    if (!is_finite_strict(state.velocity_divergence)) {
        throw std::invalid_argument("SST velocity divergence must be finite");
    }
    for (double component :
         {state.grad_turbulent_kinetic_energy[0], state.grad_turbulent_kinetic_energy[1],
          state.grad_specific_dissipation_rate[0], state.grad_specific_dissipation_rate[1]}) {
        if (!is_finite_strict(component)) {
            throw std::invalid_argument("SST turbulence gradients must be finite");
        }
    }
}

void SSTFrozenMeanModel::validate(const SSTLogOmegaState& state) {
    require_positive_finite(state.density, "density");
    if (!is_finite_strict(state.turbulent_kinetic_energy)) {
        throw std::invalid_argument("SST k must be finite");  // D7: sign handled by k_bar
    }
    if (!is_finite_strict(state.log_omega)) {
        throw std::invalid_argument("SST log omega must be finite");
    }
    require_positive_finite(state.omega_ref, "omega_ref");
    require_positive_finite(state.molecular_viscosity, "molecular viscosity");
    require_positive_finite(state.wall_distance, "wall distance");
    require_nonnegative_finite(state.vorticity, "vorticity");
    for (double value :
         {state.strain_xx, state.strain_yy, state.strain_xy, state.grad_turbulent_kinetic_energy[0],
          state.grad_turbulent_kinetic_energy[1], state.grad_log_omega[0],
          state.grad_log_omega[1]}) {
        if (!is_finite_strict(value)) {
            throw std::invalid_argument("SST strain components and gradients must be finite");
        }
    }
}

double SSTFrozenMeanModel::strain_lambda_max(double strain_xx, double strain_yy,
                                             double strain_xy) noexcept {
    // S* = S - div/3 I with S_zz = 0 (2D mean flow): in-plane eigenvalues
    // div/6 +- sqrt((S_xx - S_yy)^2/4 + S_xy^2), out-of-plane eigenvalue -div/3 (spec L4).
    const double divergence = strain_xx + strain_yy;
    const double radius =
        std::sqrt(0.25 * (strain_xx - strain_yy) * (strain_xx - strain_yy) + strain_xy * strain_xy);
    return std::max(divergence / 6.0 + radius, -divergence / 3.0);
}

SSTFrozenMeanEvaluation SSTFrozenMeanModel::evaluate_closure(double rho, double k_input,
                                                             double omega, double mu, double d,
                                                             double strain_rate, double vorticity,
                                                             double divergence, double cd_kw_raw,
                                                             bool record_diagnostics) const {
    // D7 (Bassi et al.): k_bar = max(k, 0) everywhere in the closure; the conserved rho k is
    // untouched by the caller, so conservation holds, and every clip is counted. W14: optional
    // smooth form (k + sqrt(k^2 + eps^2))/2 (differentiable at k = 0; equals max(k,0) for
    // |k|>>eps).
    // W52 sst.negative_k = sa_neg_style: k (below) is the C^1 continuation k_plus = s^2 and
    // sqrt_k = s (smooth_sqrt_k_plus); the destruction uses the raw k_input (SSTNegativeK).
    const bool sa_neg = negative_k_ == SSTNegativeK::SA_NEG_STYLE;
    const bool k_clipped = k_input < 0.0;
    const double eps = k_clip_smoothing_;
    double k = 0.0;
    double sqrt_k = 0.0;
    if (sa_neg) {
        k = smooth_k_plus(k_input, k_delta_);
        sqrt_k = smooth_sqrt_k_plus(k_input, k_delta_);
    } else {
        k = eps > 0.0 ? 0.5 * (k_input + std::sqrt(k_input * k_input + eps * eps))
                      : std::max(k_input, 0.0);
        sqrt_k = std::sqrt(k);
    }
    // k of arg1's CD branch: k_cd (floored at k_delta/2, see smooth_k_cd) for SA_NEG_STYLE.
    const double k_cd = sa_neg ? smooth_k_cd(k_input, k_delta_) : k;
    const double nu = mu / rho;

    const double delta = switch_smoothing_;
    // C^1 smooth max/min (W14c), width relative to the ACTIVE branch (the larger for smax, the
    // smaller for smin), written in the cancellation-free form
    //   smax = max(a,b) + (sqrt(d^2+w^2) - |d|)/2 = max(a,b) + w^2/(2 (sqrt(d^2+w^2) + |d|)),
    // d = a - b (smin mirrored). The naive (a + b -+ sqrt(d^2 + w^2))/2 loses the small branch
    // entirely when the other is huge (arg1's CD branch 4 rho sigma k/(CD_kw d^2) ~ 1e20 at the
    // CD_kw floor), returning 0 and flipping F1; and a width relative to the larger branch made
    // smin ~ a - delta^2 b/4, hugely negative.
    const auto smooth_offset = [](double d, double w) {
        const double ad = std::abs(d);
        const double root = std::sqrt(d * d + w * w);
        return root + ad > 0.0 ? 0.5 * w * w / (root + ad) : 0.0;
    };
    const auto smax = [delta, smooth_offset](double a, double b) {
        if (delta <= 0.0) {
            return std::max(a, b);
        }
        const double w = delta * std::max(std::abs(a), std::abs(b));
        return std::max(a, b) + smooth_offset(a - b, w);
    };
    const auto smin = [delta, smooth_offset](double a, double b) {
        if (delta <= 0.0) {
            return std::min(a, b);
        }
        const double w = delta * std::min(std::abs(a), std::abs(b));
        return std::min(a, b) - smooth_offset(a - b, w);
    };
    const double cd_kw = std::max(cd_kw_raw, 1.0e-20);
    const double arg1 = smin(smax(sqrt_k / (beta_star() * omega * d), 500.0 * nu / (d * d * omega)),
                             4.0 * rho * sigma_omega2() * k_cd / (cd_kw * d * d));
    const double arg2 =
        smax(2.0 * sqrt_k / (beta_star() * omega * d), 500.0 * nu / (d * d * omega));

    SSTFrozenMeanEvaluation evaluation;
    evaluation.k_closure = k;
    evaluation.cross_diffusion_kw = cd_kw;
    evaluation.k_clipped = k_clipped;
    const double arg1_2 = arg1 * arg1;
    const double arg1_4 = arg1_2 * arg1_2;
    const double arg2_2 = arg2 * arg2;
    // Bit-exact IEEE-754 double short-circuit: std::tanh(x) == 1.0 for all x >= 19.1.
    evaluation.coefficients.F1 =
        blending_override_ ? *blending_override_ : (arg1_4 >= 20.0 ? 1.0 : std::tanh(arg1_4));
    evaluation.coefficients.F2 = arg2_2 >= 20.0 ? 1.0 : std::tanh(arg2_2);
    evaluation.coefficients.sigma_k =
        blend(sigma_k_inner(), sigma_k_outer(), evaluation.coefficients.F1);
    evaluation.coefficients.sigma_omega =
        blend(sigma_omega_inner(), sigma_omega_outer(), evaluation.coefficients.F1);
    evaluation.coefficients.beta = blend(beta_inner(), beta_outer(), evaluation.coefficients.F1);
    evaluation.coefficients.gamma = blend(gamma_inner(), gamma_outer(), evaluation.coefficients.F1);

    const double viscosity_denominator = smax(a1() * omega, vorticity * evaluation.coefficients.F2);
    evaluation.coefficients.turbulent_viscosity = rho * a1() * k / viscosity_denominator;
    evaluation.coefficients.diffusion_k =
        mu + evaluation.coefficients.sigma_k * evaluation.coefficients.turbulent_viscosity;
    evaluation.coefficients.diffusion_omega =
        mu + evaluation.coefficients.sigma_omega * evaluation.coefficients.turbulent_viscosity;

    const double mu_t = evaluation.coefficients.turbulent_viscosity;
    if (production_form_ == SSTProductionForm::VORTICITY) {
        // SST-Vm: P = mu_t Omega^2.
        evaluation.production_k_raw = mu_t * vorticity * vorticity;
    } else {
        // SST: P = tau_ij du_i/dx_j = 2 mu_t S_ij S_ij - 2/3 mu_t div^2 - 2/3 rho k div
        // (decision D2 drops -2/3 rho k delta_ij from the mean momentum/energy only, not here).
        const double div = divergence;
        evaluation.production_k_raw = 2.0 * mu_t * strain_rate * strain_rate -
                                      2.0 / 3.0 * mu_t * div * div - 2.0 / 3.0 * rho * k * div;
    }
    // TMR SST (Menter 1994): the production limiter min(P, 20 beta* rho omega k) acts in the
    // k equation only; the omega equation uses (gamma/nu_t) P with the UNLIMITED P. (The
    // SST-2003 form, 10 beta* and the limited P in omega, is a different model variant.)
    evaluation.sources.production_k = smin(
        evaluation.production_k_raw, production_limiter_factor() * beta_star() * rho * k * omega);
    // SA_NEG_STYLE: linear in the raw k (restoring for k < 0); CLIP: beta* rho k_bar omega (D7).
    evaluation.sources.destruction_k = beta_star() * rho * (sa_neg ? k_input : k) * omega;
    // P_omega = gamma rho P/mu_t with the unlimited P, written with k cancelled
    // (rho k/mu_t = max(a1 omega, Omega F2)/a1) so that it keeps its finite k -> 0+ limit when
    // the D7 clip gives k_bar = 0 and mu_t = 0. Algebraically identical for k > 0.
    const double gamma = evaluation.coefficients.gamma;
    if (production_form_ == SSTProductionForm::VORTICITY) {
        evaluation.sources.production_omega = gamma * rho * vorticity * vorticity;
    } else {
        const double div = divergence;
        evaluation.sources.production_omega =
            gamma * rho *
            (2.0 * strain_rate * strain_rate - 2.0 / 3.0 * div * div -
             2.0 / 3.0 * div * viscosity_denominator / a1());
    }
    evaluation.production_limited = evaluation.production_k_raw > evaluation.sources.production_k;
    if (record_diagnostics) {
        const double sqrt_branch = sqrt_k / (beta_star() * omega * d);
        const double visc_branch = 500.0 * nu / (d * d * omega);
        const double inner = std::max(sqrt_branch, visc_branch);
        const double cd_branch = 4.0 * rho * sigma_omega2() * k_cd / (cd_kw * d * d);
        const double limiter_cap = production_limiter_factor() * beta_star() * rho * k * omega;
        std::uint8_t mask = 0;
        mask |= k_clipped ? 1u : 0u;
        mask |= (vorticity * evaluation.coefficients.F2 > a1() * omega) ? 2u : 0u;
        mask |= evaluation.production_limited ? 4u : 0u;
        mask |= (visc_branch > sqrt_branch) ? 8u : 0u;
        mask |= (cd_branch < inner) ? 16u : 0u;
        mask |= (visc_branch > 2.0 * sqrt_branch) ? 32u : 0u;
        mask |= (cd_kw_raw < 1.0e-20) ? 64u : 0u;
        evaluation.switch_mask = mask;
        evaluation.mu_t_limiter_ratio = vorticity * evaluation.coefficients.F2 / (a1() * omega);
        evaluation.production_limiter_ratio =
            limiter_cap > 0.0 ? evaluation.production_k_raw / limiter_cap : 0.0;
        counters_->evaluations.fetch_add(1, std::memory_order_relaxed);
        if (k_clipped) {
            counters_->k_clipped.fetch_add(1, std::memory_order_relaxed);
        }
        if (evaluation.production_limited) {
            counters_->production_limited.fetch_add(1, std::memory_order_relaxed);
        }
    }
    evaluation.sources.destruction_omega = evaluation.coefficients.beta * rho * omega * omega;
    return evaluation;
}

SSTFrozenMeanEvaluation SSTFrozenMeanModel::evaluate(const SSTFrozenMeanState& state,
                                                     bool record_diagnostics) const {
    validate(state);
    const double rho = state.density;
    double omega = state.specific_dissipation_rate;
    if (omega_floor_ > 0.0) {
        const double log_omega = std::log(omega);
        const double log_omega_min = std::log(omega_floor_);
        if (log_omega < log_omega_min + omega_floor_smoothing_) {
            omega =
                std::exp(smooth_log_omega_floor(log_omega, log_omega_min, omega_floor_smoothing_));
            if (record_diagnostics) {
                counters_->omega_floor_clipped.fetch_add(1, std::memory_order_relaxed);
            }
        }
    }
    const double grad_dot =
        dot(state.grad_turbulent_kinetic_energy, state.grad_specific_dissipation_rate);
    const double cd_kw_raw = 2.0 * rho * sigma_omega2() * grad_dot / omega;
    SSTFrozenMeanEvaluation evaluation =
        evaluate_closure(rho, state.turbulent_kinetic_energy, omega, state.molecular_viscosity,
                         state.wall_distance, state.strain_rate, state.vorticity,
                         state.velocity_divergence, cd_kw_raw, record_diagnostics);
    evaluation.cross_diffusion_coefficient =
        2.0 * (1.0 - evaluation.coefficients.F1) * rho * sigma_omega2() / omega;
    evaluation.sources.cross_diffusion_omega = evaluation.cross_diffusion_coefficient * grad_dot;
    return evaluation;
}

SSTLogOmegaEvaluation SSTFrozenMeanModel::evaluate_log_omega(const SSTLogOmegaState& state,
                                                             bool record_diagnostics) const {
    validate(state);
    const double rho = state.density;
    SSTLogOmegaEvaluation result;
    result.omega = state.omega_ref * std::exp(state.log_omega);
    result.lambda_max = strain_lambda_max(state.strain_xx, state.strain_yy, state.strain_xy);
    double base_log_omega = state.log_omega;
    double base_omega = result.omega;
    double d_floor = 1.0;
    double log_omega_min = -std::numeric_limits<double>::infinity();
    if (omega_floor_ > 0.0) {
        log_omega_min = std::log(omega_floor_ / state.omega_ref);
        result.omega_floor_clipped = state.log_omega < log_omega_min + omega_floor_smoothing_;
        if (result.omega_floor_clipped) {
            base_log_omega = smooth_log_omega_floor(state.log_omega, log_omega_min,
                                                    omega_floor_smoothing_, &d_floor);
            base_omega = state.omega_ref * std::exp(base_log_omega);
            if (record_diagnostics) {
                counters_->omega_floor_clipped.fetch_add(1, std::memory_order_relaxed);
            }
        }
    }
    const bool limiter_on = realizability_ == SSTRealizabilityLimiter::ON;
    const double delta = limited_state_smoothing_;
    if (limiter_on && result.lambda_max > 0.0) {
        if (delta > 0.0) {
            result.log_omega_r0 = std::log(3.0 * result.lambda_max / state.omega_ref);
            result.realizability_clipped = base_log_omega < result.log_omega_r0;
            // C^1 smooth max in ln-omega units (see limited_state_smoothing()).
            const double a = base_log_omega;
            const double b = result.log_omega_r0;
            const double root = std::sqrt((a - b) * (a - b) + delta * delta);
            result.log_omega_r = 0.5 * (a + b + root);
            result.d_log_omega_r_d_log_omega = 0.5 * (1.0 + (a - b) / root) * d_floor;
            result.omega_r = state.omega_ref * std::exp(result.log_omega_r);
        } else if (record_diagnostics) {
            result.log_omega_r0 = std::log(3.0 * result.lambda_max / state.omega_ref);
            result.realizability_clipped = base_log_omega < result.log_omega_r0;
            result.log_omega_r =
                result.realizability_clipped ? result.log_omega_r0 : base_log_omega;
            result.omega_r = result.realizability_clipped ? 3.0 * result.lambda_max : base_omega;
            result.d_log_omega_r_d_log_omega = result.realizability_clipped ? 0.0 : d_floor;
        } else {
            // Hard max during non-diagnostic probes: skip std::log when omega >= 3*lambda_max!
            const double omega_bound = 3.0 * result.lambda_max;
            result.realizability_clipped = base_omega < omega_bound;
            result.log_omega_r0 = result.realizability_clipped
                                      ? std::log(omega_bound / state.omega_ref)
                                      : -std::numeric_limits<double>::infinity();
            result.log_omega_r =
                result.realizability_clipped ? result.log_omega_r0 : base_log_omega;
            result.omega_r = result.realizability_clipped ? omega_bound : base_omega;
            result.d_log_omega_r_d_log_omega = result.realizability_clipped ? 0.0 : d_floor;
        }
    } else {
        result.log_omega_r0 = -std::numeric_limits<double>::infinity();
        result.realizability_clipped = false;
        result.log_omega_r = base_log_omega;
        result.omega_r = base_omega;
        result.d_log_omega_r_d_log_omega = d_floor;
    }
    if (!is_finite_strict(result.omega) || !(result.omega > 0.0)) {
        throw std::invalid_argument("SST omega_ref exp(log omega) must be finite and positive");
    }
    if (record_diagnostics && result.realizability_clipped) {
        counters_->omega_realizability_clipped.fetch_add(1, std::memory_order_relaxed);
    }

    const double omega_r = result.omega_r;
    // Skip unused sqrt on SST-Vm (VORTICITY production never reads strain_rate).
    const double strain_rate =
        (production_form_ == SSTProductionForm::VORTICITY)
            ? 0.0
            : std::sqrt(std::max(0.0, state.strain_xx * state.strain_xx +
                                          state.strain_yy * state.strain_yy +
                                          2.0 * state.strain_xy * state.strain_xy));
    // grad k . grad omega/omega = grad k . grad log_omega exactly: C_Dkw carries no 1/omega and
    // keeps its 1e-20 floor in the original units (spec L3). grad log_omega is the unclipped one.
    const double grad_dot = dot(state.grad_turbulent_kinetic_energy, state.grad_log_omega);
    const double cd_kw_raw = 2.0 * rho * sigma_omega2() * grad_dot;
    result.closure =
        evaluate_closure(rho, state.turbulent_kinetic_energy, omega_r, state.molecular_viscosity,
                         state.wall_distance, strain_rate, state.vorticity,
                         state.strain_xx + state.strain_yy, cd_kw_raw, record_diagnostics);
    const auto& coefficients = result.closure.coefficients;
    // rho*omega-unit cross diffusion D_omegak = 2 (1-F1) rho sigma_w2 grad k . grad omega/omega.
    result.closure.cross_diffusion_coefficient =
        2.0 * (1.0 - coefficients.F1) * rho * sigma_omega2() / omega_r;
    double cd_omega = 2.0 * (1.0 - coefficients.F1) * rho * sigma_omega2() * grad_dot;
    if (result.omega_floor_clipped && cd_omega < 0.0) {
        // Below the physical free-stream floor, negative cross-diffusion acts as un-upwinded
        // advection in ln(omega) with cell Peclet number Pe_CD ~ 2(1-F1)|grad k|*dy/k > 1,
        // pumping ln(omega) -> -infinity even when omega_r is floored. Gate only the destabilizing
        // negative branch by the C^1 smoothstep in [0, 1] (exact 1.0 for omega >= e^delta w_floor).
        cd_omega *=
            smooth_log_omega_floor_gate(state.log_omega, log_omega_min, omega_floor_smoothing_);
    }
    result.closure.sources.cross_diffusion_omega = cd_omega;

    // Sources of the rho*log_omega equation: the omega sources divided by omega_r, plus the exact
    // image of the omega diffusion, Gamma_omega |grad log_omega|^2 (spec L2/L3).
    result.sources.production = result.closure.sources.production_omega / omega_r;
    result.sources.destruction = coefficients.beta * rho * omega_r;
    result.sources.cross_diffusion = result.closure.sources.cross_diffusion_omega / omega_r;
    result.sources.gradient =
        coefficients.diffusion_omega * dot(state.grad_log_omega, state.grad_log_omega);
    return result;
}

namespace {

inline SSTFaceCoefficients eval_face_closure_core(const SSTFrozenMeanModel& model, double rho,
                                                  double k_input, double omega, double mu, double d,
                                                  double vorticity, double cd_kw_raw) {
    const bool sa_neg = model.negative_k() == SSTNegativeK::SA_NEG_STYLE;
    const double eps = model.k_clip_smoothing();
    double k = 0.0;
    double sqrt_k = 0.0;
    if (sa_neg) {
        k = SSTFrozenMeanModel::smooth_k_plus(k_input, model.k_delta());
        sqrt_k = SSTFrozenMeanModel::smooth_sqrt_k_plus(k_input, model.k_delta());
    } else {
        k = eps > 0.0 ? 0.5 * (k_input + std::sqrt(k_input * k_input + eps * eps))
                      : std::max(k_input, 0.0);
        sqrt_k = std::sqrt(k);
    }
    const double k_cd = sa_neg ? SSTFrozenMeanModel::smooth_k_cd(k_input, model.k_delta()) : k;
    const double nu = mu / rho;
    const double delta = model.switch_smoothing();
    const auto smooth_offset = [](double diff, double w) {
        const double ad = std::abs(diff);
        const double root = std::sqrt(diff * diff + w * w);
        return root + ad > 0.0 ? 0.5 * w * w / (root + ad) : 0.0;
    };
    const auto smax = [delta, smooth_offset](double a, double b) {
        if (delta <= 0.0) {
            return std::max(a, b);
        }
        const double w = delta * std::max(std::abs(a), std::abs(b));
        return std::max(a, b) + smooth_offset(a - b, w);
    };
    const auto smin = [delta, smooth_offset](double a, double b) {
        if (delta <= 0.0) {
            return std::min(a, b);
        }
        const double w = delta * std::min(std::abs(a), std::abs(b));
        return std::min(a, b) - smooth_offset(a - b, w);
    };
    const double cd_kw = std::max(cd_kw_raw, 1.0e-20);
    const double arg1 = smin(
        smax(sqrt_k / (SSTFrozenMeanModel::beta_star() * omega * d), 500.0 * nu / (d * d * omega)),
        4.0 * rho * SSTFrozenMeanModel::sigma_omega2() * k_cd / (cd_kw * d * d));
    const double arg2 = smax(2.0 * sqrt_k / (SSTFrozenMeanModel::beta_star() * omega * d),
                             500.0 * nu / (d * d * omega));
    const double arg1_2 = arg1 * arg1;
    const double arg1_4 = arg1_2 * arg1_2;
    const double arg2_2 = arg2 * arg2;
    const auto& ov = model.blending_override_for_testing();
    const double F1 = ov ? *ov : (arg1_4 >= 20.0 ? 1.0 : std::tanh(arg1_4));
    const double F2 = arg2_2 >= 20.0 ? 1.0 : std::tanh(arg2_2);
    const double sigma_k =
        blend(SSTFrozenMeanModel::sigma_k_inner(), SSTFrozenMeanModel::sigma_k_outer(), F1);
    const double sigma_omega =
        blend(SSTFrozenMeanModel::sigma_omega_inner(), SSTFrozenMeanModel::sigma_omega_outer(), F1);
    const double viscosity_denominator = smax(SSTFrozenMeanModel::a1() * omega, vorticity * F2);
    const double mu_t = rho * SSTFrozenMeanModel::a1() * k / viscosity_denominator;
    SSTFaceCoefficients out;
    out.omega = omega;
    out.omega_r = omega;
    out.turbulent_viscosity = mu_t;
    out.diffusion_k = mu + sigma_k * mu_t;
    out.diffusion_omega = mu + sigma_omega * mu_t;
    return out;
}

}  // namespace

SSTFaceCoefficients SSTFrozenMeanModel::evaluate_face_coefficients(double rho, double k_input,
                                                                   double omega, double mu,
                                                                   double d, double vorticity,
                                                                   const Vec2& grad_k,
                                                                   const Vec2& grad_omega) const {
    require_positive_finite(rho, "density");
    if (!is_finite_strict(k_input)) {
        throw std::invalid_argument("SST k must be finite");
    }
    require_positive_finite(omega, "omega");
    require_positive_finite(mu, "molecular viscosity");
    require_positive_finite(d, "wall distance");
    require_nonnegative_finite(vorticity, "vorticity");
    if (!is_finite_strict(grad_k[0]) || !is_finite_strict(grad_k[1]) ||
        !is_finite_strict(grad_omega[0]) || !is_finite_strict(grad_omega[1])) {
        throw std::invalid_argument("SST turbulence gradients must be finite");
    }
    double omega_eff = omega;
    if (omega_floor_ > 0.0) {
        const double log_omega = std::log(omega);
        const double log_omega_min = std::log(omega_floor_);
        if (log_omega < log_omega_min + omega_floor_smoothing_) {
            omega_eff =
                std::exp(smooth_log_omega_floor(log_omega, log_omega_min, omega_floor_smoothing_));
        }
    }
    const double cd_kw_raw = 2.0 * rho * sigma_omega2() * dot(grad_k, grad_omega) / omega_eff;
    SSTFaceCoefficients out =
        eval_face_closure_core(*this, rho, k_input, omega_eff, mu, d, vorticity, cd_kw_raw);
    out.omega = omega;
    out.omega_r = omega_eff;
    return out;
}

SSTFaceCoefficients SSTFrozenMeanModel::evaluate_face_coefficients_log_omega(
    double rho, double k_input, double log_omega, double omega_ref, double mu, double d,
    double strain_xx, double strain_yy, double strain_xy, double vorticity, const Vec2& grad_k,
    const Vec2& grad_log_omega) const {
    require_positive_finite(rho, "density");
    if (!is_finite_strict(k_input)) {
        throw std::invalid_argument("SST k must be finite");
    }
    if (!is_finite_strict(log_omega)) {
        throw std::invalid_argument("SST log omega must be finite");
    }
    require_positive_finite(omega_ref, "omega_ref");
    require_positive_finite(mu, "molecular viscosity");
    require_positive_finite(d, "wall distance");
    require_nonnegative_finite(vorticity, "vorticity");
    if (!is_finite_strict(strain_xx) || !is_finite_strict(strain_yy) ||
        !is_finite_strict(strain_xy) || !is_finite_strict(grad_k[0]) ||
        !is_finite_strict(grad_k[1]) || !is_finite_strict(grad_log_omega[0]) ||
        !is_finite_strict(grad_log_omega[1])) {
        throw std::invalid_argument("SST strain components and gradients must be finite");
    }
    const double omega = omega_ref * std::exp(log_omega);
    if (!is_finite_strict(omega) || !(omega > 0.0)) {
        throw std::invalid_argument("SST omega_ref exp(log omega) must be finite and positive");
    }
    double base_log_omega = log_omega;
    double omega_r = omega;
    if (omega_floor_ > 0.0) {
        const double log_omega_min = std::log(omega_floor_ / omega_ref);
        if (log_omega < log_omega_min + omega_floor_smoothing_) {
            base_log_omega =
                smooth_log_omega_floor(log_omega, log_omega_min, omega_floor_smoothing_);
            omega_r = omega_ref * std::exp(base_log_omega);
        }
    }
    if (realizability_ == SSTRealizabilityLimiter::ON) {
        const double lambda_max = strain_lambda_max(strain_xx, strain_yy, strain_xy);
        if (lambda_max > 0.0) {
            const double delta = limited_state_smoothing_;
            if (delta > 0.0) {
                const double log_omega_r0 = std::log(3.0 * lambda_max / omega_ref);
                const double a = base_log_omega;
                const double b = log_omega_r0;
                const double root = std::sqrt((a - b) * (a - b) + delta * delta);
                omega_r = omega_ref * std::exp(0.5 * (a + b + root));
            } else if (omega_r < 3.0 * lambda_max) {
                omega_r = 3.0 * lambda_max;
            }
        }
    }
    const double cd_kw_raw = 2.0 * rho * sigma_omega2() * dot(grad_k, grad_log_omega);
    SSTFaceCoefficients out =
        eval_face_closure_core(*this, rho, k_input, omega_r, mu, d, vorticity, cd_kw_raw);
    out.omega = omega;
    out.omega_r = omega_r;
    return out;
}

}  // namespace dgfem
