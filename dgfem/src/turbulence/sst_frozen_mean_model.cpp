/**
 * @file sst_frozen_mean_model.cpp
 * @brief Frozen-mean Menter SST coefficient and source evaluation.
 */

#include "dgfem/turbulence/sst_frozen_mean_model.hpp"

#include <cmath>

#include <algorithm>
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

SSTFrozenMeanEvaluation SSTFrozenMeanModel::evaluate(const SSTFrozenMeanState& state) const {
    validate(state);

    const double rho = state.density;
    // D7 (Bassi et al.): k_bar = max(k, 0) everywhere in the closure; the conserved rho k is
    // untouched by the caller, so conservation holds, and every clip is counted.
    const bool k_clipped = state.turbulent_kinetic_energy < 0.0;
    const double k = std::max(state.turbulent_kinetic_energy, 0.0);
    const double omega = state.specific_dissipation_rate;
    const double mu = state.molecular_viscosity;
    const double d = state.wall_distance;
    const double nu = mu / rho;
    const double grad_dot =
        dot(state.grad_turbulent_kinetic_energy, state.grad_specific_dissipation_rate);

    const double cd_kw_raw = 2.0 * rho * sigma_omega2() * grad_dot / omega;
    const double cd_kw = std::max(cd_kw_raw, 1.0e-20);
    const double arg1 =
        std::min(std::max(std::sqrt(k) / (beta_star() * omega * d), 500.0 * nu / (d * d * omega)),
                 4.0 * rho * sigma_omega2() * k / (cd_kw * d * d));
    const double arg2 =
        std::max(2.0 * std::sqrt(k) / (beta_star() * omega * d), 500.0 * nu / (d * d * omega));

    SSTFrozenMeanEvaluation evaluation;
    evaluation.k_closure = k;
    evaluation.cross_diffusion_kw = cd_kw;
    evaluation.k_clipped = k_clipped;
    evaluation.coefficients.F1 = std::tanh(std::pow(arg1, 4.0));
    evaluation.coefficients.F2 = std::tanh(std::pow(arg2, 2.0));
    evaluation.coefficients.sigma_k =
        blend(sigma_k_inner(), sigma_k_outer(), evaluation.coefficients.F1);
    evaluation.coefficients.sigma_omega =
        blend(sigma_omega_inner(), sigma_omega_outer(), evaluation.coefficients.F1);
    evaluation.coefficients.beta = blend(beta_inner(), beta_outer(), evaluation.coefficients.F1);
    evaluation.coefficients.gamma = blend(gamma_inner(), gamma_outer(), evaluation.coefficients.F1);

    const double viscosity_denominator =
        std::max(a1() * omega, state.vorticity * evaluation.coefficients.F2);
    evaluation.coefficients.turbulent_viscosity = rho * a1() * k / viscosity_denominator;
    evaluation.coefficients.diffusion_k =
        mu + evaluation.coefficients.sigma_k * evaluation.coefficients.turbulent_viscosity;
    evaluation.coefficients.diffusion_omega =
        mu + evaluation.coefficients.sigma_omega * evaluation.coefficients.turbulent_viscosity;

    const double mu_t = evaluation.coefficients.turbulent_viscosity;
    if (production_form_ == SSTProductionForm::VORTICITY) {
        // SST-Vm: P = mu_t Omega^2.
        evaluation.production_k_raw = mu_t * state.vorticity * state.vorticity;
    } else {
        // SST: P = tau_ij du_i/dx_j = 2 mu_t S_ij S_ij - 2/3 mu_t div^2 - 2/3 rho k div
        // (decision D2 drops -2/3 rho k delta_ij from the mean momentum/energy only, not here).
        const double div = state.velocity_divergence;
        evaluation.production_k_raw = 2.0 * mu_t * state.strain_rate * state.strain_rate -
                                      2.0 / 3.0 * mu_t * div * div - 2.0 / 3.0 * rho * k * div;
    }
    // TMR SST (Menter 1994): the production limiter min(P, 20 beta* rho omega k) acts in the
    // k equation only; the omega equation uses (gamma/nu_t) P with the UNLIMITED P. (The
    // SST-2003 form, 10 beta* and the limited P in omega, is a different model variant.)
    evaluation.sources.production_k = std::min(
        evaluation.production_k_raw, production_limiter_factor() * beta_star() * rho * k * omega);
    evaluation.sources.destruction_k = beta_star() * rho * k * omega;
    // P_omega = gamma rho P/mu_t with the unlimited P, written with k cancelled
    // (rho k/mu_t = max(a1 omega, Omega F2)/a1) so that it keeps its finite k -> 0+ limit when
    // the D7 clip gives k_bar = 0 and mu_t = 0. Algebraically identical for k > 0.
    const double gamma = evaluation.coefficients.gamma;
    if (production_form_ == SSTProductionForm::VORTICITY) {
        evaluation.sources.production_omega = gamma * rho * state.vorticity * state.vorticity;
    } else {
        const double div = state.velocity_divergence;
        evaluation.sources.production_omega =
            gamma * rho *
            (2.0 * state.strain_rate * state.strain_rate - 2.0 / 3.0 * div * div -
             2.0 / 3.0 * div * viscosity_denominator / a1());
    }
    evaluation.production_limited = evaluation.production_k_raw > evaluation.sources.production_k;
    counters_->evaluations.fetch_add(1, std::memory_order_relaxed);
    if (k_clipped) {
        counters_->k_clipped.fetch_add(1, std::memory_order_relaxed);
    }
    if (evaluation.production_limited) {
        counters_->production_limited.fetch_add(1, std::memory_order_relaxed);
    }
    evaluation.sources.destruction_omega = evaluation.coefficients.beta * rho * omega * omega;
    evaluation.cross_diffusion_coefficient =
        2.0 * (1.0 - evaluation.coefficients.F1) * rho * sigma_omega2() / omega;
    evaluation.sources.cross_diffusion_omega = evaluation.cross_diffusion_coefficient * grad_dot;

    return evaluation;
}

}  // namespace dgfem
