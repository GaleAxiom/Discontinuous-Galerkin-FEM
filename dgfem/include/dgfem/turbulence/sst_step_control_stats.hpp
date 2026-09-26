/**
 * @file sst_step_control_stats.hpp
 * @brief Step-control and regularization activation counts reported by the SST solvers.
 */

#pragma once

#include "dgfem/turbulence/sst_frozen_mean_model.hpp"

#include <cstdint>

#include <algorithm>

namespace dgfem {

/**
 * Counts accumulated since construction or the last reset_step_control_stats() of an SST
 * solver. Closure counts are per closure evaluation (one per volume or face quadrature point
 * per residual evaluation), so they are best read as fractions of closure_evaluations.
 */
struct SSTStepControlStats {
    /// advance()/advance_point_implicit() calls.
    int steps = 0;
    /// Newton pseudo-steps rejected and retried with a halved local timestep.
    int rejected_steps = 0;
    /// Calls of the step-fraction (max_physical_step) callback, how many returned alpha < 1,
    /// and the smallest alpha returned (1 if none was limited).
    int step_fraction_evaluations = 0;
    int step_fraction_limited = 0;
    double min_step_fraction = 1.0;
    /// Closure evaluations, D7 clips k_bar = max(k,0) with k < 0, and k-production limiter
    /// activations min(P, 20 beta* rho omega k).
    std::int64_t closure_evaluations = 0;
    std::int64_t k_clipped = 0;
    std::int64_t production_limited = 0;
    /// Log-omega realizability limiter activations omega_r = 3 lambda_max(S*) > omega (spec L4,
    /// decision O4: must be 0 in the verification cases).
    std::int64_t omega_realizability_clipped = 0;

    void record_step_fraction(double alpha) {
        ++step_fraction_evaluations;
        if (alpha < 1.0) {
            ++step_fraction_limited;
            min_step_fraction = std::min(min_step_fraction, alpha);
        }
    }

    void set_closure_counts(const SSTModelActivationCounts& counts) {
        closure_evaluations = counts.evaluations;
        k_clipped = counts.k_clipped;
        production_limited = counts.production_limited;
        omega_realizability_clipped = counts.omega_realizability_clipped;
    }
};

}  // namespace dgfem
