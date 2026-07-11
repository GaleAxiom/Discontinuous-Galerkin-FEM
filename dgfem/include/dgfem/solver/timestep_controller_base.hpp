/**
 * @file timestep_controller_base.hpp
 * @brief Strategy interface for turning per-element explicit-stability rates (see
 * EulerWeakFormulation::compute_local_stability_rate and its overrides) into the dt(s) actually
 * used to advance the solution -- independent of HOW the state is advanced given those dt(s)
 * (that's TimeIntegrator's job, see time_integrator_base.hpp).
 */

#pragma once

#include <string>
#include <vector>

namespace dgfem {

class TimestepController {
public:
    virtual ~TimestepController() = default;
    [[nodiscard]] virtual std::string get_type() const = 0;

    // local_rates: one explicit-stability rate (1/dt, i.e. CFL_elem = dt*rate) per element,
    // from CompressibleDGSolverBase::compute_local_stability_rates. target_cfl: the safety
    // factor applied (dt_e = target_cfl / rate_e), should stay comfortably below the scheme's
    // true stability limit (empirically, SSP-RK3 here tolerates up to ~CFL 1.3 before any sign
    // of instability, but 1.0 is the standard, conservative target).
    // Returns one dt per element, same length as local_rates.
    [[nodiscard]] virtual std::vector<double> compute_dt(const std::vector<double>& local_rates,
                                                         double target_cfl) const = 0;
};

// Today's behavior: every element gets the SAME dt, set by the single most-restrictive element
// (min stable dt over the whole mesh) -- exactly what compute_max_cfl-based manual dt selection
// already did, just automated.
class GlobalTimestepController : public TimestepController {
public:
    [[nodiscard]] std::string get_type() const override { return "Global"; }
    [[nodiscard]] std::vector<double> compute_dt(const std::vector<double>& local_rates,
                                                 double target_cfl) const override;
};

// New capability: each element gets its own locally-stable dt. Correct ONLY for a
// steady-state-seeking calculation (solve_to_steady_state) -- the resulting "state" has no
// single meaningful physical time, since different elements have effectively integrated
// different amounts of time by any given step count. Must not be used with the time-accurate
// solve(ic, T_final, dt, ...) path.
class LocalTimestepController : public TimestepController {
public:
    [[nodiscard]] std::string get_type() const override { return "Local"; }
    [[nodiscard]] std::vector<double> compute_dt(const std::vector<double>& local_rates,
                                                 double target_cfl) const override;
};

}  // namespace dgfem
