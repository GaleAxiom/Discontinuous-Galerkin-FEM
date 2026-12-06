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

}  // namespace dgfem::channel
