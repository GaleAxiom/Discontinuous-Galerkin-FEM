/**
 * @file sst_frozen_mean_model.hpp
 * @brief Source and coefficient evaluator for the frozen-mean Menter SST model.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <cmath>
#include <cstdint>
#include <optional>

#include <atomic>
#include <memory>
#include <stdexcept>
#include <string>

namespace dgfem {

/**
 * Production form of the TMR SST family (decision D1).
 *  - STRESS:    "SST" (Menter 1994), P = tau_ij du_i/dx_j with
 *               tau_ij = mu_t (2 S_ij - 2/3 div(u) delta_ij) - 2/3 rho k delta_ij, i.e.
 *               P = 2 mu_t S_ij S_ij - 2/3 mu_t div(u)^2 - 2/3 rho k div(u).
 *  - VORTICITY: "SST-Vm", P = mu_t Omega^2 (the variant of TMR's flat-plate reference data).
 * Both use the k-equation limiter min(P, 20 beta* rho omega k) and the unlimited P in omega.
 */
enum class SSTProductionForm { STRESS, VORTICITY };

/** Variant name reported in outputs: "SST" or "SST-Vm". */
[[nodiscard]] constexpr const char* sst_variant_name(SSTProductionForm form) noexcept {
    return form == SSTProductionForm::VORTICITY ? "SST-Vm" : "SST";
}

/**
 * Inputs required by the frozen-mean SST model evaluator at one quadrature point.
 *
 * strain_rate is sqrt(S_ij S_ij) (so TMR's S = sqrt(2 S_ij S_ij) = sqrt(2) strain_rate) and
 * vorticity is Omega = sqrt(2 W_ij W_ij) = |dv/dx - du/dy| in 2D.
 */
struct SSTFrozenMeanState {
    double density = 0.0;
    double turbulent_kinetic_energy = 0.0;
    double specific_dissipation_rate = 0.0;
    double molecular_viscosity = 0.0;
    double wall_distance = 0.0;
    double strain_rate = 0.0;
    double vorticity = 0.0;
    /** div(u); enters only the STRESS ("SST") production. */
    double velocity_divergence = 0.0;
    Vec2 grad_turbulent_kinetic_energy{0.0, 0.0};
    Vec2 grad_specific_dissipation_rate{0.0, 0.0};
};

/**
 * Realizability limiter of the log-omega closure (spec L4, decision O3/O4): the closure uses
 * omega_r = max(omega, 3 lambda_max(S*)) so that the model Reynolds stress
 * 2/3 rho k_bar delta_ij - 2 mu_t S*_ij stays positive semi-definite. The bound is DERIVED from
 * Bassi et al.'s stated criterion (non-negative normal stresses, Schwarz inequality), not checked
 * against the paper's formula. Default ON; every activation is counted. Only
 * SSTFrozenMeanModel::evaluate_log_omega applies it (the rho*omega path is exact TMR SST).
 */
enum class SSTRealizabilityLimiter { ON, OFF };

/**
 * Treatment of k < 0 in the closure (W52, option sst.negative_k).
 *  - CLIP (default, decision D7, bit-identical to the pre-W52 code): every closure term uses
 *    k_bar = max(k, 0), or its smooth form (k + sqrt(k^2 + eps^2))/2 with
 *    eps = sst.k_clip_smoothing, INCLUDING the destruction beta* rho k_bar omega.
 *  - SA_NEG_STYLE: the design rules of SA-neg (Allmaras, Johnson & Spalart 2012, ICCFD7-1902)
 *    transferred to k. k < 0 is a legal solution value:
 *      * destruction of k uses the RAW k: D_k = beta* rho omega k (linear in k, restoring for
 *        k < 0: -D_k > 0, smooth through k = 0);
 *      * mu_t, P_k, the production limiter 20 beta* rho omega k_plus, the -2/3 rho k div(u)
 *        term (STRESS form), the arg1 CD branch 4 rho sigma_w2 k/(CD_kw d^2) and the sqrt(k)
 *        of arg1/arg2 use the C^1 continuation k_plus(k) (see smooth_k_plus()), which is
 *        0 for k <= 0 and exactly k for k >= k_delta (so the model is unchanged there),
 *        except the arg1 CD branch, which uses the floored k_cd >= k_delta/2 (smooth_k_cd(),
 *        keeps F1 = 1 at the wall where k <= 0);
 *      * with lifted_consistent cross diffusion, un-scaled lifted grad k enters CD_kw in arg1
 *        (consistent with the floored k_cd, keeping F1 smooth across k = 0 at the boundary-layer
 *        edge). In the omega cross-diffusion source, stabilizing positive cross-diffusion
 *        (grad k . grad ln(omega) >= 0) stays un-scaled across k = 0 (avoiding an O(1/k_delta)
 *        step jump at BL-edge crossings), while negative cross-diffusion is gated by the monotone
 *        C^1 smoothstep s(k/k_delta) = 3t^2 - 2t^3 in [0, 1] so k <= 0 pockets cannot inject
 *        destabilizing negative source into log(omega), while k >= k_delta is exact.
 *    For k < 0: k_plus = 0, so mu_t = 0, P_k = 0, D_k = beta* rho omega k < 0 (a source
 *    -D_k > 0 pushing k back to 0) and the k diffusion coefficient is mu + sigma_k mu_t = mu > 0:
 *    the k equation is linear, dissipative and restoring in the k < 0 region (the SA-neg
 *    energy-stability argument). sst.k_clip_smoothing is ignored in this mode.
 *    The omega equation does not see k_plus except through mu_t (in Gamma_omega) and F1: its
 *    production gamma rho Omega^2 (SST-Vm) or gamma rho (2 S^2 - 2/3 div^2 - 2/3 div
 *    max(a1 omega, Omega F2)/a1) (SST) has k cancelled analytically.
 */
enum class SSTNegativeK { CLIP, SA_NEG_STYLE };

/**
 * Config-time helper for the drivers: prints a one-time (per process) warning to std::cerr if
 * sst.k_clip_smoothing != 0 is combined with SSTNegativeK::SA_NEG_STYLE, where it is ignored.
 */
void warn_k_clip_smoothing_ignored(SSTNegativeK mode, double k_clip_smoothing);

/** Parses sst.negative_k: "clip" | "sa_neg_style". */
[[nodiscard]] inline SSTNegativeK parse_sst_negative_k(const std::string& text) {
    if (text == "clip") {
        return SSTNegativeK::CLIP;
    }
    if (text == "sa_neg_style") {
        return SSTNegativeK::SA_NEG_STYLE;
    }
    throw std::invalid_argument("sst.negative_k must be clip|sa_neg_style, got '" + text + "'");
}

/**
 * Inputs of the log-omega closure (W4, spec L3): log_omega = ln(omega/omega_ref), its broken
 * gradient, and the 2D strain components S_xx = du/dx, S_yy = dv/dy, S_xy = (du/dy + dv/dx)/2
 * (the realizability bound needs lambda_max(S*), not only sqrt(S_ij S_ij)).
 */
struct SSTLogOmegaState {
    double density = 0.0;
    double turbulent_kinetic_energy = 0.0;
    double log_omega = 0.0;
    double omega_ref = 1.0;
    double molecular_viscosity = 0.0;
    double wall_distance = 0.0;
    double strain_xx = 0.0;
    double strain_yy = 0.0;
    double strain_xy = 0.0;
    double vorticity = 0.0;
    Vec2 grad_turbulent_kinetic_energy{0.0, 0.0};
    Vec2 grad_log_omega{0.0, 0.0};
};

/** Sources of the rho*log_omega equation (residual units of rho log_omega per time, spec L3). */
struct SSTLogOmegaSources {
    double production = 0.0;       ///< gamma rho P/(mu_t omega_r), unlimited P, k cancelled
    double destruction = 0.0;      ///< beta rho omega_r
    double cross_diffusion = 0.0;  ///< 2 (1-F1) rho sigma_w2 grad k . grad log_omega / omega_r
    double gradient = 0.0;         ///< Gamma_omega |grad log_omega|^2 (broken gradient, O1)
    [[nodiscard]] double total() const noexcept {
        return production - destruction + cross_diffusion + gradient;
    }
};

/** Blended SST coefficients and derived transport coefficients. */
struct SSTFrozenMeanCoefficients {
    double F1 = 0.0;
    double F2 = 0.0;
    double sigma_k = 0.0;
    double sigma_omega = 0.0;
    double beta = 0.0;
    double gamma = 0.0;
    double turbulent_viscosity = 0.0;
    double diffusion_k = 0.0;
    double diffusion_omega = 0.0;
};

/** Production, destruction, and cross-diffusion terms at one quadrature point. */
struct SSTFrozenMeanSources {
    double production_k = 0.0;
    double destruction_k = 0.0;
    double production_omega = 0.0;
    double destruction_omega = 0.0;
    double cross_diffusion_omega = 0.0;

    [[nodiscard]] double source_k() const noexcept { return production_k - destruction_k; }

    [[nodiscard]] double source_omega() const noexcept {
        return production_omega - destruction_omega + cross_diffusion_omega;
    }
};

/** Transport-only coefficients needed on interior and boundary faces (skips volume sources,
 *  switch masks, and atomic diagnostic counters; bitwise identical to SSTFrozenMeanCoefficients).
 */
struct SSTFaceCoefficients {
    double omega = 0.0;
    double omega_r = 0.0;
    double turbulent_viscosity = 0.0;
    double diffusion_k = 0.0;
    double diffusion_omega = 0.0;
};

/** Complete frozen-mean SST evaluation at one quadrature point. */
struct SSTFrozenMeanEvaluation {
    SSTFrozenMeanCoefficients coefficients;
    SSTFrozenMeanSources sources;
    double production_k_raw = 0.0;
    double cross_diffusion_coefficient = 0.0;
    /** CD_kw = max(2 rho sigma_omega2 grad k . grad omega / omega, 1e-20), as used in F1. */
    double cross_diffusion_kw = 0.0;
    /** k actually used by the closure: k_bar (D7, CLIP) or k_plus (SA_NEG_STYLE). */
    double k_closure = 0.0;
    /** True when the input k was negative (CLIP: clipped to k_bar; SA_NEG: k_plus = 0). */
    bool k_clipped = false;
    /** True when min(P, 20 beta* rho omega k_bar) cut the k production. */
    bool production_limited = false;
    /**
     * Diagnostics (W14b): which branch every non-smooth switch of the closure takes, and how
     * close the two branches of the mu_t and production limiters are (ratio 1 = on the kink).
     * Bits: 0 k clipped, 1 mu_t limiter (Omega F2 > a1 omega), 2 production limited,
     * 3 arg1 inner max = viscous 500 nu/(d^2 omega) branch, 4 arg1 outer min = CD branch,
     * 5 arg2 max = viscous branch, 6 CD_kw floor active.
     */
    std::uint8_t switch_mask = 0;
    double mu_t_limiter_ratio = 0.0;        ///< Omega F2 / (a1 omega)
    double production_limiter_ratio = 0.0;  ///< P_raw / (20 beta* rho omega k_bar)
};

/**
 * Complete log-omega evaluation. `closure` holds the shared SST closure evaluated at omega_r
 * (coefficients, mu_t, F1/F2, k sources, and the rho*omega-unit omega sources used by the T2
 * identity omega_r (P - D + C) = P_omega - D_omega + D_omegak).
 */
struct SSTLogOmegaEvaluation {
    SSTFrozenMeanEvaluation closure;
    SSTLogOmegaSources sources;
    double omega = 0.0;    ///< omega_ref e^{log_omega} (unclipped, informational)
    double omega_r = 0.0;  ///< omega used by the closure
    double log_omega_r = 0.0;
    /// ln(3 lambda_max/omega_ref), or -infinity when realizability == OFF or lambda_max <= 0.
    double log_omega_r0 = 0.0;
    double lambda_max = 0.0;  ///< largest eigenvalue of S* = S - div(u)/3 I (3x3, 2D mean flow)
    /// True when log_omega < log_omega_r0 with the limiter ON (counted; with the smooth max the
    /// closure already departs from omega slightly above the bound, see limited_state_smoothing).
    bool realizability_clipped = false;
    /// True when omega_floor > 0 and log_omega entered the smooth floor band
    /// (log_omega < ln(omega_floor / omega_ref) + omega_floor_smoothing).
    bool omega_floor_clipped = false;
    /// d log_omega_r / d log_omega: 1 (limiter inactive) or 0 (clipped) for the exact max, the
    /// smooth-max weight in (0, 1) otherwise (used by the point-implicit Jacobian).
    double d_log_omega_r_d_log_omega = 1.0;
};

/** Snapshot of how often the closure's regularizations were active. */
struct SSTModelActivationCounts {
    std::int64_t evaluations = 0;
    std::int64_t k_clipped = 0;
    std::int64_t production_limited = 0;
    /// Log-omega realizability limiter activations (omega < 3 lambda_max, spec L4).
    std::int64_t omega_realizability_clipped = 0;
    /// Log-omega lower-floor activations (log_omega < ln(omega_floor/omega_ref) + smoothing).
    std::int64_t omega_floor_clipped = 0;
};

/** Thread-safe activation counters shared by all copies of one SSTFrozenMeanModel. */
struct SSTModelActivationCounters {
    std::atomic<std::int64_t> evaluations{0};
    std::atomic<std::int64_t> k_clipped{0};
    std::atomic<std::int64_t> production_limited{0};
    std::atomic<std::int64_t> omega_realizability_clipped{0};
    std::atomic<std::int64_t> omega_floor_clipped{0};
};

/**
 * @brief Evaluates the TMR SST closure (Menter 1994) at one point.
 *
 * Non-finite inputs and non-positive rho, omega, mu, d are rejected. A negative k is NOT rejected
 * (decision D7, Bassi et al.): the closure uses k_bar = max(k, 0) in mu_t, every source, F1/F2
 * and the limiter, and counts each clip. The counters are shared by copies of the model, so a
 * solver that hands its model to a transport or residual operator reads one set of counts.
 */
class SSTFrozenMeanModel {
public:
    SSTFrozenMeanModel() = default;
    explicit SSTFrozenMeanModel(SSTProductionForm production_form,
                                SSTRealizabilityLimiter realizability = SSTRealizabilityLimiter::ON)
        : production_form_(production_form), realizability_(realizability) {}

    /** Evaluations / k clips / limiter activations since construction or the last reset. */
    [[nodiscard]] SSTModelActivationCounts activation_counts() const noexcept {
        return {counters_->evaluations.load(std::memory_order_relaxed),
                counters_->k_clipped.load(std::memory_order_relaxed),
                counters_->production_limited.load(std::memory_order_relaxed),
                counters_->omega_realizability_clipped.load(std::memory_order_relaxed),
                counters_->omega_floor_clipped.load(std::memory_order_relaxed)};
    }
    void reset_activation_counts() const noexcept {
        counters_->evaluations.store(0, std::memory_order_relaxed);
        counters_->k_clipped.store(0, std::memory_order_relaxed);
        counters_->production_limited.store(0, std::memory_order_relaxed);
        counters_->omega_realizability_clipped.store(0, std::memory_order_relaxed);
        counters_->omega_floor_clipped.store(0, std::memory_order_relaxed);
    }

    /** rho*omega closure (TMR SST, exact). Pass record_diagnostics=false during FD probes to skip
     *  switch_mask diagnostics and cross-core atomic counter increments. */
    [[nodiscard]] SSTFrozenMeanEvaluation evaluate(const SSTFrozenMeanState& state,
                                                   bool record_diagnostics = true) const;

    /**
     * Log-omega closure (W4, spec L3/L4): omega_r = omega_ref e^{max(log_omega, log_omega_r0)}
     * (realizability ON) replaces omega in mu_t, F1/F2 and every source; returns the
     * rho*log_omega sources including Gamma_omega |grad log_omega|^2. Shares the blending, mu_t
     * and source code with evaluate(), so with the limiter inactive the closure is identical.
     */
    [[nodiscard]] SSTLogOmegaEvaluation evaluate_log_omega(const SSTLogOmegaState& state,
                                                           bool record_diagnostics = true) const;

    /**
     * D7 k clip, smoothed (W14): k_bar = (k + sqrt(k^2 + eps^2)) / 2 instead of max(k, 0).
     * eps = 0 (default) is the hard Bassi clip. eps > 0 keeps k_bar > 0 and makes the closure
     * differentiable at k = 0, which removes Newton limit cycles caused by near-wall points
     * toggling across k = 0; for |k| >> eps it equals max(k, 0). Activations (k < 0) are still
     * counted. Units: those of k.
     */
    [[nodiscard]] double k_clip_smoothing() const noexcept { return k_clip_smoothing_; }
    void set_k_clip_smoothing(double eps) {
        if (!(eps >= 0.0) || !std::isfinite(eps)) {
            throw std::invalid_argument("k_clip_smoothing must be finite and >= 0");
        }
        k_clip_smoothing_ = eps;
    }

    /**
     * Negative-k treatment (W52, see SSTNegativeK). k_delta (ABSOLUTE, in the units of k, like
     * k_clip_smoothing) is the width of the C^1 blend of k_plus; it must be finite and > 0 for
     * SA_NEG_STYLE and is ignored for CLIP. It is an ABSOLUTE scale, not relative to the local k:
     * the flat-plate driver defaults it to 1e-3 k_inf, the wall-flow driver requires it
     * explicitly. It is a numerical blend width, not a model parameter: k_plus = k exactly for
     * k >= delta, so converged results should be insensitive to it as long as delta is well
     * below the k of the resolved flow (to be verified by a k_delta sweep run, not by a unit
     * test). sst.k_clip_smoothing is ignored in SA_NEG_STYLE (warn_k_clip_smoothing_ignored).
     */
    [[nodiscard]] SSTNegativeK negative_k() const noexcept { return negative_k_; }
    [[nodiscard]] double k_delta() const noexcept { return k_delta_; }
    void set_negative_k(SSTNegativeK mode, double k_delta) {
        if (mode == SSTNegativeK::SA_NEG_STYLE && (!(k_delta > 0.0) || !std::isfinite(k_delta))) {
            throw std::invalid_argument("sst.k_delta must be finite and > 0 for sa_neg_style");
        }
        negative_k_ = mode;
        k_delta_ = mode == SSTNegativeK::SA_NEG_STYLE ? k_delta : 0.0;
    }

    /**
     * C^1 continuation of max(k, 0) used by SA_NEG_STYLE (delta = k_delta > 0, t = k/delta):
     *   s(k) = 0                                  k <= 0
     *        = sqrt(delta) (5/2 t^2 - 3/2 t^3)    0 < k < delta
     *        = sqrt(k)                            k >= delta
     *   k_plus(k) = s(k)^2  (= k exactly for k >= delta).
     * s is the blended SQUARE ROOT: q(t) = 5/2 t^2 - 3/2 t^3 is the cubic with q(0) = q'(0) = 0,
     * q(1) = 1, q'(1) = 1/2 = d sqrt(t)/dt at t = 1, so s is C^1 at k = 0 (slope 0) and at
     * k = delta (slope 1/(2 sqrt(delta))), and |ds/dk| <= (25/18)/sqrt(delta) is bounded, unlike
     * d sqrt(k)/dk. Defining k_plus = s^2 (rather than blending k and taking sqrt) makes the
     * arg1/arg2 sqrt(k_plus) = s C^1 too: a C^1 blend of k that starts like t^2 would give
     * sqrt(k_plus) ~ t, a kink at k = 0. k_plus = delta q^2 = delta t^4 (5 - 3t)^2/4 has
     * dk_plus/dk = 2 q q'(t) = 0 at t = 0 and 1 at t = 1 (C^1; only C^0 in the second
     * derivative at k = delta). On [0, delta]: q is increasing (q' = t (5 - 9t/2) > 0) and
     * q <= sqrt(t), so 0 <= k_plus <= k: the blend only reduces mu_t, P_k.
     */
    [[nodiscard]] static double smooth_sqrt_k_plus(double k, double delta) noexcept {
        if (k <= 0.0) {
            return 0.0;
        }
        if (k >= delta) {
            return std::sqrt(k);
        }
        const double t = k / delta;
        return std::sqrt(delta) * t * t * (2.5 - 1.5 * t);
    }
    [[nodiscard]] static double smooth_k_plus(double k, double delta) noexcept {
        if (k >= delta) {
            return k;
        }
        const double s = smooth_sqrt_k_plus(k, delta);
        return s * s;
    }
    /**
     * k of arg1's cross-diffusion branch 4 rho sigma_w2 k_cd/(CD_kw d^2) under SA_NEG_STYLE: a
     * C^1 floored continuation (t = k/delta)
     *   k_cd(k) = delta/2                  k <= 0
     *           = delta (1 + t^2)/2        0 < k < delta
     *           = k                        k >= delta
     * (r(t) = (1 + t^2)/2: r(0) = 1/2, r'(0) = 0, r(1) = 1, r'(1) = 1, so C^1 at both ends;
     * k_cd >= max(k, delta/2) since r(t) - t = (1 - t)^2/2 >= 0). With k_plus itself the branch
     * collapses to exactly 0 in k <= 0 pockets, which forces F1 = 0 (outer coefficients) at
     * the wall, an artefact of k_plus == 0: in the continuous model k ~ y^2 > 0 there. The floor
     * keeps the branch finite and removes the ~1/CD_kw-floor amplification of dk_plus/dk; it is
     * passive for k >= delta (model unchanged). Only arg1's CD branch uses k_cd.
     * What this does to F1 as k -> 0 depends on CD_kw: if CD_kw sits at its 1e-20 floor
     * (grad k . grad omega <= 0, the near-wall case) the branch is ~1e20 and inactive, so
     * arg1 = max(sqrt(k_plus)/(beta* omega d), 500 nu/(d^2 omega)) and F1 = tanh(arg1^4) is
     * the continuous-model value (1 at the wall). For an ordinary positive CD_kw the branch is
     * 2 rho sigma_w2 delta/(CD_kw d^2) at k <= 0, so F1 = tanh(min(500 nu/(d^2 omega),
     * that)^4) is a CONSTANT in k <= 0 (not necessarily 1, possibly ~0 if delta is small): F1
     * stays continuous, in [0, 1], but is not pinned to 1.
     */
    [[nodiscard]] static double smooth_k_cd(double k, double delta) noexcept {
        if (k >= delta) {
            return k;
        }
        if (k <= 0.0) {
            return 0.5 * delta;
        }
        const double t = k / delta;
        return 0.5 * delta * (1.0 + t * t);
    }
    /** dk_plus/dk = 2 q(t) q'(t) on (0, delta), 0 for k <= 0, 1 for k >= delta. */
    [[nodiscard]] static double smooth_k_plus_derivative(double k, double delta) noexcept {
        if (k <= 0.0) {
            return 0.0;
        }
        if (k >= delta) {
            return 1.0;
        }
        const double t = k / delta;
        const double q = t * t * (2.5 - 1.5 * t);
        const double dq = t * (5.0 - 4.5 * t);
        return 2.0 * q * dq;
    }
    /**
     * d k_closure / dk of the k actually used by the closure (both modes): CLIP -> d k_bar/dk
     * (1[k > 0] or 0.5 (1 + k/sqrt(k^2 + eps^2))), SA_NEG_STYLE -> dk_plus/dk.
     */
    [[nodiscard]] double closure_k_derivative(double k) const noexcept {
        if (negative_k_ == SSTNegativeK::SA_NEG_STYLE) {
            return smooth_k_plus_derivative(k, k_delta_);
        }
        const double eps = k_clip_smoothing_;
        return eps > 0.0 ? 0.5 * (1.0 + k / std::sqrt(k * k + eps * eps)) : (k > 0.0 ? 1.0 : 0.0);
    }

    /**
     * Smoothing of the closure's max/min switches (W14c): mu_t denominator max(a1 omega,
     * Omega F2), arg1 = min(max(.,.), CD term), arg2 = max(.,.) and the production limiter use
     * smax(a,b) = (a + b + sqrt((a-b)^2 + (delta max(|a|,|b|))^2))/2 (smin likewise). delta = 0
     * (default) is the exact TMR model; delta > 0 differs only where the two branches are within
     * about delta of each other and makes the closure differentiable there (removes Newton
     * limit cycles when many points sit on a switch, e.g. the channel log layer).
     */
    [[nodiscard]] double switch_smoothing() const noexcept { return switch_smoothing_; }
    void set_switch_smoothing(double delta) {
        if (!(delta >= 0.0) || !std::isfinite(delta)) {
            throw std::invalid_argument("switch_smoothing must be finite and >= 0");
        }
        switch_smoothing_ = delta;
    }

    /**
     * Bassi et al. (2005) "limited state", smoothed (W40): with the realizability limiter ON the
     * closure uses log_omega_r = smax(log_omega, log_omega_r0) with the C^1 smooth max
     *   smax(a, b) = (a + b + sqrt((a - b)^2 + delta^2)) / 2      (a, b in ln-omega units)
     * instead of the exact max. delta = 0 (default) is the exact max (bit-identical to the hard
     * limiter). The width is ABSOLUTE in ln omega (a relative width delta in omega), unlike
     * switch_smoothing's relative width: ln omega has no natural scale (it depends on omega_ref),
     * so the switch_smoothing scaling delta*max(|a|,|b|) would make the closure omega_ref
     * dependent. smax >= max, and smax - max <= delta/2, attained on the bound itself; for
     * |a - b| >> delta it equals max to O(delta^2/|a - b|). When lambda_max <= 0 there is no bound
     * (log_omega_r0 = -inf) and log_omega_r = log_omega exactly.
     */
    [[nodiscard]] double limited_state_smoothing() const noexcept {
        return limited_state_smoothing_;
    }
    void set_limited_state_smoothing(double delta) {
        if (!(delta >= 0.0) || !std::isfinite(delta)) {
            throw std::invalid_argument("limited_state_smoothing must be finite and >= 0");
        }
        limited_state_smoothing_ = delta;
    }

    [[nodiscard]] SSTRealizabilityLimiter realizability() const noexcept { return realizability_; }
    void set_realizability(SSTRealizabilityLimiter realizability) noexcept {
        realizability_ = realizability;
    }

    /**
     * Smooth C^1 lower floor on omega_r (physical omega units, default 0 = OFF, bit-identical).
     *
     * In the continuous SST-Vm PDE, pure free-stream decay satisfies d(omega)/dt = -beta_2 omega^2,
     * so omega can never drop below the analytical outflow free-stream value omega_fs(x_max).
     * Under-resolved DG polynomials across sharp wake edges can undershoot ln(omega) far below
     * ln(omega_fs), where negative cross-diffusion S_CD ~ (grad k . grad ln(omega)) * exp(-ln w)
     * triggers an exponential runaway (dS_CD/d(ln w) = -S_CD -> +inf).
     *
     * Setting omega_floor << omega_fs(x_max) (with transition half-width delta in ln-omega units)
     * bounds omega_r >= omega_floor via a C^1 quadratic Hermite splice that is EXACTLY
     * log_omega_r = log_omega for all omega >= exp(delta) * omega_floor (zero perturbation
     * anywhere physical) and exactly log_omega_r = ln(omega_floor / omega_ref) for
     * omega <= exp(-delta) * omega_floor (zero destabilizing exp(-ln w) feedback).
     */
    [[nodiscard]] double omega_floor() const noexcept { return omega_floor_; }
    [[nodiscard]] double omega_floor_smoothing() const noexcept { return omega_floor_smoothing_; }
    void set_omega_floor(double omega_floor, double smoothing = 0.5) {
        if (!is_finite_strict(omega_floor) || !(omega_floor >= 0.0)) {
            throw std::invalid_argument("sst.omega_floor must be finite and >= 0");
        }
        if (!is_finite_strict(smoothing) || !(smoothing >= 0.0)) {
            throw std::invalid_argument("sst.omega_floor_smoothing must be finite and >= 0");
        }
        omega_floor_ = omega_floor;
        omega_floor_smoothing_ = smoothing;
    }

    /**
     * C^1 exact-above-threshold lower floor in ln-omega space:
     *   f(x) = x                                          for x >= x_min + delta
     *        = x_min                                      for x <= x_min - delta
     *        = x_min + delta * t^2,  t = (x - (x_min - delta)) / (2 delta)  in between.
     * Monotone (f' = t in [0, 1]), convex, C^{1,1} globally, and f(x) >= max(x, x_min).
     */
    [[nodiscard]] static double smooth_log_omega_floor(double log_omega, double log_omega_min,
                                                       double delta,
                                                       double* deriv = nullptr) noexcept {
        if (delta <= 0.0) {
            if (log_omega >= log_omega_min) {
                if (deriv != nullptr) {
                    *deriv = 1.0;
                }
                return log_omega;
            }
            if (deriv != nullptr) {
                *deriv = 0.0;
            }
            return log_omega_min;
        }
        if (log_omega >= log_omega_min + delta) {
            if (deriv != nullptr) {
                *deriv = 1.0;
            }
            return log_omega;
        }
        if (log_omega <= log_omega_min - delta) {
            if (deriv != nullptr) {
                *deriv = 0.0;
            }
            return log_omega_min;
        }
        const double t = (log_omega - (log_omega_min - delta)) / (2.0 * delta);
        if (deriv != nullptr) {
            *deriv = t;
        }
        return log_omega_min + delta * t * t;
    }

    /**
     * C^1 monotone smoothstep gate in [0, 1] paired with smooth_log_omega_floor:
     *   g(x) = 1                     for x >= x_min + delta  (exact PDE everywhere physical)
     *        = 0                     for x <= x_min - delta  (suppresses destabilizing negative
     *                                                         cross-diffusion pumping below floor)
     *        = 3 t^2 - 2 t^3,  t = (x - (x_min - delta)) / (2 delta)  in between.
     */
    [[nodiscard]] static double smooth_log_omega_floor_gate(double log_omega, double log_omega_min,
                                                            double delta) noexcept {
        if (delta <= 0.0) {
            return log_omega >= log_omega_min ? 1.0 : 0.0;
        }
        if (log_omega >= log_omega_min + delta) {
            return 1.0;
        }
        if (log_omega <= log_omega_min - delta) {
            return 0.0;
        }
        const double t = (log_omega - (log_omega_min - delta)) / (2.0 * delta);
        return t * t * (3.0 - 2.0 * t);
    }

    /**
     * TEST HOOK (spec L12 O8): force F1 to a fixed value in both closures (e.g. F1 = 1 for the
     * beta1 near-wall exact solution with k = 0, where the literal model gives F1 = 0). Not a
     * model option; std::nullopt (default) restores the model's F1.
     */
    void set_blending_override_for_testing(std::optional<double> F1) noexcept {
        blending_override_ = F1;
    }
    [[nodiscard]] std::optional<double> blending_override_for_testing() const noexcept {
        return blending_override_;
    }

    /** Largest eigenvalue of S* = S - div/3 I for a 2D mean flow (3x3, S_zz = 0), spec L4. */
    [[nodiscard]] static double strain_lambda_max(double strain_xx, double strain_yy,
                                                  double strain_xy) noexcept;

    /** Face-only transport coefficients (mu_t, D_k, D_omega) for rho*omega path: bitwise identical
     *  to evaluate() without computing sources, switch masks, or updating atomic counters. */
    [[nodiscard]] SSTFaceCoefficients
    evaluate_face_coefficients(double rho, double k_input, double omega, double mu, double d,
                               double vorticity, const Vec2& grad_k, const Vec2& grad_omega) const;

    /** Face-only transport coefficients (mu_t, D_k, D_omega) for rho*log_omega path: bitwise
     *  identical to evaluate_log_omega() without computing sources, switch masks, or updating
     *  atomic counters. */
    [[nodiscard]] SSTFaceCoefficients
    evaluate_face_coefficients_log_omega(double rho, double k_input, double log_omega,
                                         double omega_ref, double mu, double d, double strain_xx,
                                         double strain_yy, double strain_xy, double vorticity,
                                         const Vec2& grad_k, const Vec2& grad_log_omega) const;

    [[nodiscard]] SSTProductionForm production_form() const noexcept { return production_form_; }
    [[nodiscard]] const char* variant_name() const noexcept {
        return sst_variant_name(production_form_);
    }

    [[nodiscard]] static constexpr double beta_star() noexcept { return 0.09; }
    [[nodiscard]] static constexpr double a1() noexcept { return 0.31; }
    [[nodiscard]] static constexpr double sigma_k_inner() noexcept { return 0.85; }
    [[nodiscard]] static constexpr double sigma_k_outer() noexcept { return 1.0; }
    [[nodiscard]] static constexpr double sigma_omega_inner() noexcept { return 0.5; }
    [[nodiscard]] static constexpr double sigma_omega_outer() noexcept { return 0.856; }
    [[nodiscard]] static constexpr double beta_inner() noexcept { return 0.075; }
    [[nodiscard]] static constexpr double beta_outer() noexcept { return 0.0828; }
    [[nodiscard]] static constexpr double kappa() noexcept { return 0.41; }
    /** TMR SST k-production limiter P_k = min(P, 20 beta* rho omega k) (k equation only). */
    [[nodiscard]] static constexpr double production_limiter_factor() noexcept { return 20.0; }
    /** sqrt(beta*) = 0.3 exactly for beta* = 0.09 (spelled out so gamma stays constexpr). */
    [[nodiscard]] static constexpr double sqrt_beta_star() noexcept { return 0.3; }
    /**
     * TMR SST (Menter 1994): gamma_{1,2} = beta_{1,2}/beta* - sigma_omega_{1,2}
     * kappa^2/sqrt(beta*), computed from the other constants (gamma_1 ~ 0.5531667, gamma_2 ~
     * 0.4403547), not the rounded 5/9 and 0.44 of the SST-2003 coefficient set.
     */
    [[nodiscard]] static constexpr double gamma_inner() noexcept {
        return beta_inner() / beta_star() -
               sigma_omega_inner() * kappa() * kappa() / sqrt_beta_star();
    }
    [[nodiscard]] static constexpr double gamma_outer() noexcept {
        return beta_outer() / beta_star() -
               sigma_omega_outer() * kappa() * kappa() / sqrt_beta_star();
    }
    [[nodiscard]] static constexpr double sigma_omega2() noexcept { return 0.856; }

private:
    static void validate(const SSTFrozenMeanState& state);
    static void validate(const SSTLogOmegaState& state);
    /** Shared closure at a given (positive) omega: everything except the cross diffusion. */
    [[nodiscard]] SSTFrozenMeanEvaluation evaluate_closure(double rho, double k_input, double omega,
                                                           double mu, double d, double strain_rate,
                                                           double vorticity, double divergence,
                                                           double cd_kw_raw,
                                                           bool record_diagnostics = true) const;

    SSTProductionForm production_form_ = SSTProductionForm::STRESS;
    SSTRealizabilityLimiter realizability_ = SSTRealizabilityLimiter::ON;
    double k_clip_smoothing_ = 0.0;
    SSTNegativeK negative_k_ = SSTNegativeK::CLIP;
    double k_delta_ = 0.0;
    double switch_smoothing_ = 0.0;
    double limited_state_smoothing_ = 0.0;
    double omega_floor_ = 0.0;
    double omega_floor_smoothing_ = 0.5;
    std::optional<double> blending_override_;
    std::shared_ptr<SSTModelActivationCounters> counters_ =
        std::make_shared<SSTModelActivationCounters>();
};

}  // namespace dgfem
