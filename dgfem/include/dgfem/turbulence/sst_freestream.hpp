/**
 * @file sst_freestream.hpp
 * @brief Free-stream k and omega for the TMR SST model (decision D3).
 */

#pragma once

#include "dgfem/turbulence/sst_frozen_mean_model.hpp"

namespace dgfem {

/** Dimensional free-stream reference state used to set k_inf and omega_inf. */
struct SSTFreestreamReference {
    double density = 1.0;              ///< rho_inf
    double velocity = 1.0;             ///< |U_inf|
    double sound_speed = 1.0;          ///< a_inf
    double molecular_viscosity = 1.0;  ///< mu_inf
    double length = 1.0;               ///< reference length L of Re_L = rho U L/mu

    [[nodiscard]] double reynolds_number() const {
        return density * velocity * length / molecular_viscosity;
    }
};

/**
 * Whether values lie inside the TMR SST page's far-field guidance:
 * U/L <= omega <= 10 U/L, 1e-5 U^2/Re_L <= k <= 0.1 U^2/Re_L, 1e-5 <= mu_t/mu <= 1e-2.
 */
struct SSTFreestreamGuidance {
    bool omega_in_range = false;
    bool k_in_range = false;
    bool mu_t_ratio_in_range = false;
    [[nodiscard]] bool all() const noexcept {
        return omega_in_range && k_in_range && mu_t_ratio_in_range;
    }
};

struct SSTFreestreamValues {
    double k = 0.0;
    double omega = 0.0;
    /// Free-stream mu_t/mu = rho k/(omega mu) (Omega = 0, so the SST limiter is inactive).
    double mu_t_over_mu = 0.0;
    SSTFreestreamGuidance guidance;
};

/**
 * TMR guidance values omega = omega_factor U/L and k = k_factor U^2/Re_L, which give
 * mu_t/mu = k_factor/omega_factor. Throws if omega_factor is outside [1, 10] or k_factor outside
 * [1e-5, 0.1]. The defaults (5, 5e-3) give mu_t/mu = 1e-3.
 */
[[nodiscard]] SSTFreestreamValues
sst_freestream_from_tmr_guidance(const SSTFreestreamReference& reference, double omega_factor = 5.0,
                                 double k_factor = 5.0e-3);

/** Per-case values (D3): accepted as given (k >= 0, omega > 0), with the guidance check. */
[[nodiscard]] SSTFreestreamValues
sst_freestream_from_values(const SSTFreestreamReference& reference, double k, double omega);

/**
 * TMR flat-plate values: k = 9e-9 a^2 and omega = 1e-6 rho a^2/mu, giving mu_t/mu = 0.009. The
 * omega lies outside the SST page's U/L..10U/L range, which the guidance flags report.
 */
[[nodiscard]] SSTFreestreamValues
sst_tmr_flat_plate_freestream(const SSTFreestreamReference& reference);

}  // namespace dgfem
