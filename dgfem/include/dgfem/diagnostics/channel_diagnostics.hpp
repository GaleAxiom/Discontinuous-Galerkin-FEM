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
#include <string>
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

/**
 * Total-shear identity of a fully developed channel (body-force balance): the sign-symmetrised
 * total shear, tau_total(y)/tau_w with tau_total = (mu + mu_t) du/dy (+ mu_t dv/dx) flipped on the
 * upper half, equals 1 - d/delta, d = min(y, 2 delta - y) the wall distance.
 *
 * Returns max_i |s_i - (1 - d_i/delta)|, i.e. the deviation relative to tau_w (a pointwise relative
 * deviation is ill-defined at the centreline where the shear vanishes).
 */
[[nodiscard]] inline double
total_shear_max_relative_deviation(const std::vector<double>& wall_distance,
                                   const std::vector<double>& total_shear_over_tau_w,
                                   double delta) {
    if (wall_distance.size() != total_shear_over_tau_w.size() || !(delta > 0.0)) {
        throw std::invalid_argument("total_shear_max_relative_deviation: bad input");
    }
    double worst = 0.0;
    for (std::size_t i = 0; i < wall_distance.size(); ++i) {
        worst =
            std::max(worst, std::abs(total_shear_over_tau_w[i] - (1.0 - wall_distance[i] / delta)));
    }
    return worst;
}

/** True when the identity holds to `tolerance` (relative to tau_w). */
[[nodiscard]] inline bool
check_total_shear_identity(const std::vector<double>& wall_distance,
                           const std::vector<double>& total_shear_over_tau_w, double delta,
                           double tolerance) {
    return total_shear_max_relative_deviation(wall_distance, total_shear_over_tau_w, delta) <=
           tolerance;
}

/**
 * Unit-assumption guard of the channel driver. y+ = Re_tau*y, u+ = u, k+ = k, omega+ = omega*mu and
 * the mesh sizing all assume rho_w = 1 (p_w = T_w for R = 1), u_tau = sqrt(f delta/rho_w) = 1 and
 * mu = 1/Re_tau. Throws std::invalid_argument naming the violated assumption otherwise.
 */
inline void check_unit_assumptions(double pressure, double wall_temperature, double body_force,
                                   double delta, double molecular_viscosity, double re_tau,
                                   double tolerance = 1.0e-10) {
    const double rho_w = pressure / wall_temperature;
    if (!(std::abs(rho_w - 1.0) < tolerance)) {
        throw std::invalid_argument("sst_channel unit assumption violated: rho_w = p_w/T_w = " +
                                    std::to_string(rho_w) + " (must be 1)");
    }
    const double f_delta = body_force * delta;
    if (!(std::abs(f_delta - 1.0) < tolerance)) {
        throw std::invalid_argument("sst_channel unit assumption violated: body_force_x*delta = " +
                                    std::to_string(f_delta) + " (must be 1, i.e. u_tau = 1)");
    }
    const double mu_re = molecular_viscosity * re_tau;
    if (!(std::abs(mu_re - 1.0) < tolerance)) {
        throw std::invalid_argument("sst_channel unit assumption violated: mu*Re_tau = " +
                                    std::to_string(mu_re) + " (must be 1)");
    }
}

}  // namespace dgfem::channel
