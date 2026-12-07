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

/** Complete frozen-mean SST evaluation at one quadrature point. */
struct SSTFrozenMeanEvaluation {
    SSTFrozenMeanCoefficients coefficients;
    SSTFrozenMeanSources sources;
    double production_k_raw = 0.0;
    double cross_diffusion_coefficient = 0.0;
    /** CD_kw = max(2 rho sigma_omega2 grad k . grad omega / omega, 1e-20), as used in F1. */
    double cross_diffusion_kw = 0.0;
    /** k_bar = max(k, 0) actually used by the closure (decision D7). */
    double k_closure = 0.0;
    /** True when the input k was negative and was clipped to k_bar = 0 (D7). */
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
    /// ln(3 lambda_max/omega_ref), -infinity when lambda_max <= 0.
    double log_omega_r0 = 0.0;
    double lambda_max = 0.0;  ///< largest eigenvalue of S* = S - div(u)/3 I (3x3, 2D mean flow)
    /// True when log_omega < log_omega_r0 with the limiter ON (counted; with the smooth max the
    /// closure already departs from omega slightly above the bound, see limited_state_smoothing).
    bool realizability_clipped = false;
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
};

/** Thread-safe activation counters shared by all copies of one SSTFrozenMeanModel. */
struct SSTModelActivationCounters {
    std::atomic<std::int64_t> evaluations{0};
    std::atomic<std::int64_t> k_clipped{0};
    std::atomic<std::int64_t> production_limited{0};
    std::atomic<std::int64_t> omega_realizability_clipped{0};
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
                counters_->omega_realizability_clipped.load(std::memory_order_relaxed)};
    }
    void reset_activation_counts() const noexcept {
        counters_->evaluations.store(0, std::memory_order_relaxed);
        counters_->k_clipped.store(0, std::memory_order_relaxed);
        counters_->production_limited.store(0, std::memory_order_relaxed);
        counters_->omega_realizability_clipped.store(0, std::memory_order_relaxed);
    }

    /** rho*omega closure (TMR SST, exact). */
    [[nodiscard]] SSTFrozenMeanEvaluation evaluate(const SSTFrozenMeanState& state) const;

    /**
     * Log-omega closure (W4, spec L3/L4): omega_r = omega_ref e^{max(log_omega, log_omega_r0)}
     * (realizability ON) replaces omega in mu_t, F1/F2 and every source; returns the
     * rho*log_omega sources including Gamma_omega |grad log_omega|^2. Shares the blending, mu_t
     * and source code with evaluate(), so with the limiter inactive the closure is identical.
     */
    [[nodiscard]] SSTLogOmegaEvaluation evaluate_log_omega(const SSTLogOmegaState& state) const;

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
                                                           double cd_kw_raw) const;

    SSTProductionForm production_form_ = SSTProductionForm::STRESS;
    SSTRealizabilityLimiter realizability_ = SSTRealizabilityLimiter::ON;
    double k_clip_smoothing_ = 0.0;
    double switch_smoothing_ = 0.0;
    double limited_state_smoothing_ = 0.0;
    std::optional<double> blending_override_;
    std::shared_ptr<SSTModelActivationCounters> counters_ =
        std::make_shared<SSTModelActivationCounters>();
};

}  // namespace dgfem
