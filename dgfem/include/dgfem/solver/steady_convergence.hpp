/**
 * @file steady_convergence.hpp
 * @brief Normalised per-equation steady residuals and a steady-state stop criterion (W5b), shared
 * by CompressibleDGSolverBase::solve_to_steady_state and the pseudo-transient Newton solver
 * (pseudo_transient_newton.hpp).
 *
 * Definitions (documented choice):
 *  - r_v: the discrete L2 norm, over every element and basis coefficient, of equation v's residual
 *    vector as the caller supplies it (solve_to_steady_state: the assembled residual R(u);
 *    pseudo-transient Newton: the mass-inverted right-hand side du/dt = M^{-1} R(u)).
 *  - Measured reference r_ref_v: the maximum of r_v over the first `reference_window` recorded
 *    iterations (default 1, i.e. the initial residual; reference_window = 0: over ALL records
 *    so far, i.e. the running peak -- for starts close to the steady state, whose residual first
 *    grows during the transient, e.g. the pipe example started from the analytic profile),
 *    floored at reference_floor_rel * max_w r_ref_w (default 1e-3) so that an equation whose
 *    initial residual is (nearly) zero -- e.g. rho v in a shear-free start -- does not make its
 *    ratio meaningless or limited by round-off.
 *  - Normalised residual rhat_v = r_v / s_v with s_v = reference_scales[v] when the caller gives
 *    fixed (e.g. free-stream-based) scales, else s_v = r_ref_v.
 *  - Relative-drop test: max_v r_v / r_ref_v <= relative_tol (i.e. every equation has dropped by
 *    at least 1/relative_tol from its own reference).
 *  - Absolute test: max_v r_v / reference_scales[v] <= absolute_tol, or max_v r_v <= absolute_tol
 *    when no scales are given (raw absolute tolerance per equation).
 *  - Units (W5b round 2): r_v carries the units of U_v / time, so r_v of DIFFERENT equations are
 *    not comparable. Optional equation_scales s_v (units of U_v, e.g. the L2 norm of the
 *    conserved variable over the domain) make them comparable: q_v = r_v / s_v (units 1/time).
 *    With equation_scales set, (a) the reference floor is applied to q_v:
 *    r_ref_v >= reference_floor_rel * s_v * max_w (r_ref_w / s_w), and (b) scaled_l2 =
 *    sqrt(sum_v q_v^2) is the combined norm (used by PTC for the SER CFL law and the growth
 *    test). Without equation_scales the old unscaled behaviour is kept (s_v = 1).
 *    The relative-drop test compares each equation only with ITSELF, so it is unit-free.
 *  - A disabled test (tolerance <= 0) never passes. Converged = (rel OR abs), or (rel AND abs)
 *    when require_both is set and both are enabled.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <string>
#include <vector>

namespace dgfem {

struct SteadyConvergenceCriterion {
    /// Relative drop per equation against the measured reference; <= 0 disables.
    double relative_tol = 0.0;
    /// Absolute tolerance on r_v / reference_scales[v] (raw r_v without scales); <= 0 disables.
    double absolute_tol = 0.0;
    /// Optional fixed per-equation scales (one per equation, positive). Empty: measured reference.
    std::vector<double> reference_scales;
    /// Both enabled tests must pass (default: either one suffices).
    bool require_both = false;
    /// The measured reference is the maximum over this many first records (>= 1), or over all
    /// records so far (running peak) when 0.
    int reference_window = 1;
    /// Floor on every measured reference, relative to the largest one. An equation whose own
    /// reference is far below the dominant one (e.g. rho v ~ 1e-6 x rho E) is judged against
    /// this floor instead, so its relative drop is not limited by round-off of the others.
    double reference_floor_rel = 1.0e-3;
    /// Optional per-equation magnitude scales (units of the conserved variable, positive) used
    /// only for cross-equation comparisons (reference floor, scaled_l2). Empty: s_v = 1.
    std::vector<double> equation_scales;
    /// Optional preset measured reference r_ref_v (one per equation, positive), e.g. the
    /// measured_reference() of an earlier solve continued from a restart: used as is, nothing is
    /// measured (reference_window and reference_floor_rel are then ignored). Empty: measured.
    std::vector<double> preset_reference;
};

struct SteadyResidualRecord {
    int iteration = 0;
    /// sqrt(sum_v r_v^2).
    double total_l2 = 0.0;
    /// sqrt(sum_v (r_v / s_v)^2) with the criterion's equation_scales (= total_l2 without).
    double scaled_l2 = 0.0;
    std::vector<double> per_equation;
    /// rhat_v (see the file comment).
    std::vector<double> normalized;
    /// max_v r_v / r_ref_v (the relative-drop test quantity).
    double max_relative = 0.0;
    /// RMS of rhat_v over equations.
    double normalized_rms = 0.0;
    bool converged = false;
};

class SteadyResidualMonitor {
public:
    explicit SteadyResidualMonitor(SteadyConvergenceCriterion criterion = {});

    /** Records one iteration's per-equation L2 norms (all finite, same size every call). */
    const SteadyResidualRecord& record(int iteration, const std::vector<double>& per_equation_l2);

    [[nodiscard]] bool converged() const noexcept {
        return !history_.empty() && history_.back().converged;
    }
    [[nodiscard]] const std::vector<SteadyResidualRecord>& history() const noexcept {
        return history_;
    }
    [[nodiscard]] const SteadyConvergenceCriterion& criterion() const noexcept {
        return criterion_;
    }
    /** sqrt(sum_v (r_v / s_v)^2) with the criterion's equation_scales (s_v = 1 if unset). */
    [[nodiscard]] double scaled_l2(const std::vector<double>& per_equation) const;
    /** Measured references r_ref_v (empty before the first record). */
    [[nodiscard]] const std::vector<double>& measured_reference() const noexcept {
        return reference_;
    }
    /** log10(max_relative at the first record / at the last record); 0 with < 1 record. */
    [[nodiscard]] double orders_dropped() const;

    /** CSV: iteration,total_l2,r_0..r_{n-1},rhat_0..rhat_{n-1},max_relative,converged. */
    void write_csv(const std::string& path) const;

    /** Per-equation L2 norms of a per-element (n_basis x n_vars) residual. */
    [[nodiscard]] static std::vector<double> per_equation_l2(const std::vector<DView2>& residual);
    /** Same for a flattened vector with global_dof = (e * n_basis + i) * n_vars + v. */
    [[nodiscard]] static std::vector<double> per_equation_l2(const std::vector<double>& flat,
                                                             int n_vars);
    /**
     * Mass-weighted (physical L2) per-equation norms of a flattened modal field
     * c (global_dof = (e * n_basis + i) * n_vars + v): r_v = sqrt(sum_e c_ev^T M_e c_ev) with the
     * element mass matrices M_e (n_basis x n_basis) = ||c_v||_{L2(Omega)} of the DG function.
     */
    [[nodiscard]] static std::vector<double>
    per_equation_mass_l2(const std::vector<double>& flat, int n_vars,
                         const std::vector<DView2>& mass_matrices);

private:
    SteadyConvergenceCriterion criterion_;
    std::vector<double> reference_;
    std::vector<SteadyResidualRecord> history_;
};

}  // namespace dgfem
