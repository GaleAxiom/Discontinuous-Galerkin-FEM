/**
 * @file channel_diagnostics.hpp
 * @brief Header-only helpers for the SST turbulent-channel driver diagnostics.
 *
 * Conventions follow the 1D reference model (tools/sst_channel_1d.py): cf = tau_w/(0.5 rho_b U_b^2)
 * with the bulk density rho_b = <rho> and the mass-weighted bulk velocity U_b = <rho u>/<rho>.
 */
#pragma once

#include <cmath>
#include <cstddef>
#include <dgfem/turbulence/sst_boundary.hpp>

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace dgfem::channel {

/** Skin friction cf = 2 tau_w / (rho_b U_b^2), bulk density (1D reference convention). */
[[nodiscard]] inline double skin_friction(double tau_w, double bulk_density, double bulk_velocity) {
    if (!(bulk_density > 0.0) || bulk_velocity == 0.0 || !std::isfinite(bulk_velocity)) {
        throw std::invalid_argument("skin_friction requires rho_b > 0 and a finite U_b != 0");
    }
    return 2.0 * tau_w / (bulk_density * bulk_velocity * bulk_velocity);
}

/**
 * D6 wall omega for a channel with wall density rho_w and wall shear tau_w: nu = mu/rho_w
 * (kinematic viscosity, NOT mu), u_tau = sqrt(tau_w/rho_w), Delta_d1 = Delta_d1+ nu/u_tau.
 */
[[nodiscard]] inline double wall_omega(double mu, double rho_wall, double tau_w,
                                       double delta_d1_plus) {
    if (!(mu > 0.0) || !(rho_wall > 0.0) || !(tau_w > 0.0)) {
        throw std::invalid_argument("wall_omega requires positive mu, rho_wall and tau_w");
    }
    const double nu = mu / rho_wall;
    const double u_tau = std::sqrt(tau_w / rho_wall);
    return sst_wall_omega(nu, sst_wall_first_distance(nu, u_tau, delta_d1_plus));
}

}  // namespace dgfem::channel
