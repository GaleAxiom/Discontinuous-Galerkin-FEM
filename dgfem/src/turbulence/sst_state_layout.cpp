/**
 * @file sst_state_layout.cpp
 * @brief Six-variable conservative SST state conversions and admissibility checks.
 */

#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cmath>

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
