/**
 * @file sst_admissibility.hpp
 * @brief Quadrature-point admissibility checks for the six-variable SST state.
 */

#pragma once

#include "dgfem/turbulence/sst_state_layout.hpp"

#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace dgfem {

class DGSpace;

/** Floors and line-search margin used by SST admissibility checks. */
struct SSTAdmissibilityOptions {
    double gamma = 1.4;
    double density_floor = 1.0e-12;
    double pressure_floor = 1.0e-12;
    /// Unused since D7 (Bassi, spec L7): k only has to be finite. Kept (validated positive) for
    /// source compatibility of callers that set it.
    double turbulent_kinetic_energy_floor = 1.0e-12;
    double specific_dissipation_rate_floor = 1.0e-12;

    /**
     * Fraction of each base-state primitive quantity that a trial state must retain.
     * A value of zero enforces only the absolute floors; the default 0.5 is a
     * fraction-to-the-boundary margin suitable for an explicit or Newton step.
     */
    double fraction_to_boundary = 0.5;

    /// Meaning of column 5 (W4). On the log path there is no omega floor or margin: log_omega
    /// only has to be finite and <= SSTStateLayout::log_omega_max(omega_ref) (spec L7).
    SSTOmegaVariable omega_variable = kDefaultSSTOmegaVariable;
    double omega_ref = 1.0;
    /// Optional Newton trust-region bound on one log-omega update. Infinity disables it, which
    /// preserves the explicit SSPRK3 path. W5 uses log(10), limiting each accepted update to one
    /// decade in physical omega.
    double log_omega_step_limit = std::numeric_limits<double>::infinity();
};

enum class SSTAdmissibilityFailure {
    NONE,
    NONFINITE_STATE,
    DENSITY,
    PRESSURE,
    TURBULENT_KINETIC_ENERGY,   ///< non-finite k only (D7: a negative k is admissible)
    SPECIFIC_DISSIPATION_RATE,  ///< rho*omega path: omega non-finite or below its floor
    LOG_OMEGA,                  ///< log path: log_omega non-finite or above log_omega_max
    STATE_LAYOUT,
};

/** Summary of a quadrature-point scan. */
struct SSTAdmissibilityReport {
    bool admissible = false;
    int first_invalid_element = -1;
    /// Local face of the first invalid point, or -1 when it is a volume quadrature point.
    int first_invalid_face = -1;
    /// Index within the volume quadrature rule (face == -1) or within that face's rule.
    int first_invalid_quadrature_point = -1;
    SSTAdmissibilityFailure first_failure = SSTAdmissibilityFailure::NONE;

    // Minima ignore non-finite values. They remain +infinity if no finite value was observed.
    double min_density = std::numeric_limits<double>::infinity();
    double min_pressure = std::numeric_limits<double>::infinity();
    double min_turbulent_kinetic_energy = std::numeric_limits<double>::infinity();
    /// Physical omega (decoded on the log path).
    double min_specific_dissipation_rate = std::numeric_limits<double>::infinity();
    /// ln(omega/omega_ref) (computed on both paths).
    double min_log_omega = std::numeric_limits<double>::infinity();
};

/**
 * @brief Quadrature-level admissibility and positivity checks for conservative SST coefficients.
 *
 * Each element view must have shape (n_basis, 6), with columns ordered according to
 * SSTStateLayout. The helper reconstructs every volume quadrature point and every face-quadrature
 * trace of every local face before checking density, pressure, k (finite only, decision D7) and
 * omega: the coupled residual
 * evaluates the closure at both, and checking modal coefficients alone is insufficient for a DG
 * polynomial.
 */
class SSTAdmissibility {
public:
    [[nodiscard]] static SSTAdmissibilityReport
    inspect(const std::vector<DView2>& coefficients, std::shared_ptr<DGSpace> dg_space,
            const SSTAdmissibilityOptions& options = {});

    /**
     * @brief Return the largest alpha in [0,1] that preserves admissibility along
     * state+alpha*delta.
     *
     * The base state must already be admissible. Trial states additionally retain at least
     * fraction_to_boundary of every finite base-state quantity, as well as the absolute floors.
     * The result is found by bisection after a direct alpha=1 check.
     */
    [[nodiscard]] static double max_admissible_step(const std::vector<DView2>& state,
                                                    const std::vector<DView2>& delta,
                                                    std::shared_ptr<DGSpace> dg_space,
                                                    const SSTAdmissibilityOptions& options = {});

    /**
     * @brief Zero-allocation single-element variant of max_admissible_step (thread-safe; skips
     *        heap std::vector wrapping for element-local FD feasibility probes).
     */
    [[nodiscard]] static double
    max_admissible_step_element(const DView2& state_e, const DView2& delta_e,
                                const DGSpace& dg_space,
                                const SSTAdmissibilityOptions& options = {});
};

// Free-function aliases keep the small helper convenient for residual-context callbacks while
// retaining the named class API for callers that prefer an explicit SST namespace-like type.
[[nodiscard]] inline SSTAdmissibilityReport inspect(const std::vector<DView2>& coefficients,
                                                    std::shared_ptr<DGSpace> dg_space,
                                                    const SSTAdmissibilityOptions& options = {}) {
    return SSTAdmissibility::inspect(coefficients, std::move(dg_space), options);
}

[[nodiscard]] inline double max_admissible_step(const std::vector<DView2>& state,
                                                const std::vector<DView2>& delta,
                                                std::shared_ptr<DGSpace> dg_space,
                                                const SSTAdmissibilityOptions& options = {}) {
    return SSTAdmissibility::max_admissible_step(state, delta, std::move(dg_space), options);
}

}  // namespace dgfem
