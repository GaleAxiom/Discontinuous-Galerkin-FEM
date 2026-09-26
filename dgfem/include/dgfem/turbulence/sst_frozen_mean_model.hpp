/**
 * @file sst_frozen_mean_model.hpp
 * @brief Source and coefficient evaluator for the frozen-mean Menter SST model.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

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
};

/**
 * @brief Evaluates the fixed baseline SST closure without assembling a coupled residual.
 *
 * The evaluator rejects inadmissible inputs instead of clipping them. This makes the first
 * frozen-mean tests expose positivity and regularization failures before a time integrator or
 * coupled six-variable state is introduced.
 */
class SSTFrozenMeanModel {
public:
    SSTFrozenMeanModel() = default;
    explicit SSTFrozenMeanModel(SSTProductionForm production_form)
        : production_form_(production_form) {}

    [[nodiscard]] SSTFrozenMeanEvaluation evaluate(const SSTFrozenMeanState& state) const;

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
     * kappa^2/sqrt(beta*), computed from the other constants (gamma_1 ~ 0.553167, gamma_2 ~
     * 0.440349), not the rounded 5/9 and 0.44 of the SST-2003 coefficient set.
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

    SSTProductionForm production_form_ = SSTProductionForm::STRESS;
};

}  // namespace dgfem
