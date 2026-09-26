/**
 * @file sst_state_layout.cpp
 * @brief Six-variable conservative SST state conversions and admissibility checks.
 */

#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cmath>

#include <limits>
#include <stdexcept>

namespace dgfem {

SSTConservativeState SSTStateLayout::unpack(const DynVec& conserved) {
    if (conserved.size() != N_VARIABLES) {
        throw std::invalid_argument("SST conservative state must contain exactly six variables");
    }
    return {conserved[DENSITY],           conserved[MOMENTUM_X], conserved[MOMENTUM_Y],
            conserved[MEAN_TOTAL_ENERGY], conserved[DENSITY_K],  conserved[DENSITY_OMEGA]};
}

DynVec SSTStateLayout::pack(const SSTConservativeState& conserved) {
    return {conserved.density,
            conserved.momentum_x,
            conserved.momentum_y,
            conserved.mean_total_energy,
            conserved.density_turbulent_kinetic_energy,
            conserved.density_specific_dissipation_rate};
}

double SSTStateLayout::turbulent_kinetic_energy(const SSTConservativeState& state) {
    return state.density_turbulent_kinetic_energy / state.density;
}

double SSTStateLayout::specific_dissipation_rate(const SSTConservativeState& state) {
    return state.density_specific_dissipation_rate / state.density;
}

double SSTStateLayout::log_specific_dissipation_rate(const SSTConservativeState& state) {
    return state.density_specific_dissipation_rate / state.density;
}

double SSTStateLayout::specific_dissipation_rate(const SSTConservativeState& state,
                                                 SSTOmegaVariable variable, double omega_ref) {
    if (variable == SSTOmegaVariable::RHO_LOG_OMEGA) {
        return omega_ref * std::exp(log_specific_dissipation_rate(state));
    }
    return specific_dissipation_rate(state);
}

double SSTStateLayout::log_omega_max(double omega_ref) noexcept {
    return std::log(std::numeric_limits<double>::max() / omega_ref) - 10.0;
}

double SSTStateLayout::pressure(const SSTConservativeState& state, double gamma) {
    const double u = state.momentum_x / state.density;
    const double v = state.momentum_y / state.density;
    return (gamma - 1.0) * (state.mean_total_energy - 0.5 * state.density * (u * u + v * v));
}

bool SSTStateLayout::is_admissible(const SSTConservativeState& state, double gamma,
                                   double positive_floor) noexcept {
    if (!is_finite_strict(gamma) || gamma <= 1.0 || !is_finite_strict(positive_floor) ||
        positive_floor <= 0.0) {
        return false;
    }
    for (double value :
         {state.density, state.momentum_x, state.momentum_y, state.mean_total_energy,
          state.density_turbulent_kinetic_energy, state.density_specific_dissipation_rate}) {
        if (!is_finite_strict(value)) {
            return false;
        }
    }
    // D7 (Bassi, spec L7): rho k only has to be finite -- the closure uses k_bar = max(k, 0).
    if (state.density <= positive_floor || state.density_specific_dissipation_rate <= 0.0) {
        return false;
    }
    const double p = pressure(state, gamma);
    return is_finite_strict(p) && p > positive_floor;
}

void SSTStateLayout::validate(const SSTConservativeState& state, double gamma,
                              double positive_floor) {
    if (!is_admissible(state, gamma, positive_floor)) {
        throw std::invalid_argument(
            "SST state must be finite with positive density, pressure and rho*omega");
    }
}

bool SSTStateLayout::is_admissible(const SSTConservativeState& state, SSTOmegaVariable variable,
                                   double omega_ref, double gamma, double positive_floor) noexcept {
    if (variable == SSTOmegaVariable::RHO_OMEGA) {
        return is_admissible(state, gamma, positive_floor);
    }
    if (!is_finite_strict(gamma) || gamma <= 1.0 || !is_finite_strict(positive_floor) ||
        positive_floor <= 0.0 || !is_finite_strict(omega_ref) || omega_ref <= 0.0) {
        return false;
    }
    for (double value :
         {state.density, state.momentum_x, state.momentum_y, state.mean_total_energy,
          state.density_turbulent_kinetic_energy, state.density_specific_dissipation_rate}) {
        if (!is_finite_strict(value)) {
            return false;
        }
    }
    if (state.density <= positive_floor) {
        return false;
    }
    // Spec L7: rho k and rho log_omega only have to be finite (omega > 0 is automatic); log_omega
    // is bounded above so that omega_ref e^{log_omega} cannot overflow.
    const double log_omega = log_specific_dissipation_rate(state);
    if (!is_finite_strict(log_omega) || log_omega > log_omega_max(omega_ref)) {
        return false;
    }
    const double p = pressure(state, gamma);
    return is_finite_strict(p) && p > positive_floor;
}

void SSTStateLayout::validate(const SSTConservativeState& state, SSTOmegaVariable variable,
                              double omega_ref, double gamma, double positive_floor) {
    if (!is_admissible(state, variable, omega_ref, gamma, positive_floor)) {
        throw std::invalid_argument(
            variable == SSTOmegaVariable::RHO_LOG_OMEGA
                ? "SST state must be finite with positive density and pressure and log omega "
                  "below log_omega_max"
                : "SST state must be finite with positive density, pressure and rho*omega");
    }
}

SSTConservativeState SSTStateLayout::from_mean_state(const Vec4& mean_conserved,
                                                     double turbulent_kinetic_energy,
                                                     double specific_dissipation_rate,
                                                     SSTOmegaVariable variable, double omega_ref) {
    if (variable == SSTOmegaVariable::RHO_OMEGA) {
        return from_mean_state(mean_conserved, turbulent_kinetic_energy, specific_dissipation_rate);
    }
    if (!(specific_dissipation_rate > 0.0) || !(omega_ref > 0.0)) {
        throw std::invalid_argument("SST log-omega state requires omega > 0 and omega_ref > 0");
    }
    return {mean_conserved[0],
            mean_conserved[1],
            mean_conserved[2],
            mean_conserved[3],
            mean_conserved[0] * turbulent_kinetic_energy,
            mean_conserved[0] * std::log(specific_dissipation_rate / omega_ref)};
}

SSTConservativeState SSTStateLayout::from_mean_state(const Vec4& mean_conserved,
                                                     double turbulent_kinetic_energy,
                                                     double specific_dissipation_rate) {
    return {mean_conserved[0],
            mean_conserved[1],
            mean_conserved[2],
            mean_conserved[3],
            mean_conserved[0] * turbulent_kinetic_energy,
            mean_conserved[0] * specific_dissipation_rate};
}

}  // namespace dgfem
