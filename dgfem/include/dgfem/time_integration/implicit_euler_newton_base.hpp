/**
 * @file implicit_euler_newton_base.hpp
 * @brief Shared backward-Euler-Newton driver for every implicit integrator that solves
 * G(u) := (u-u_n)/dt - L(u) = 0 via Newton's method with a backtracking-line-search-plus-
 * realizability-limiter globalization -- factored out so ImplicitEulerNewtonTimeIntegrator
 * (colored finite-difference Jacobian + Amesos2 direct solve) and ImplicitEulerJFNKTimeIntegrator
 * (matrix-free Jacobian-vector products + Belos GMRES) share ONE implementation of everything
 * except "how is the Newton direction delta computed from G" -- exactly the seam
 * solve_newton_direction() is built around (Template Method pattern: step() implements the fixed
 * outer algorithm, deferring only that one step to the derived class).
 *
 * What's shared (identical for both derived integrators, lives here):
 *  - G(u) itself, and reusing the mandatory precomputed ctx.rhs_at_u_n for Stage 1 (see
 *    ResidualContext's doc comment) -- no integrator may call rhs_func(u_n) itself.
 *  - The reference-scaled Newton tolerance floor (jacobian_noise_floor_rel*g0_norm_reference_,
 *    see Config's doc comment) -- ties the inner stopping criterion to the ACTUAL achievable
 *    accuracy of whichever Newton-direction method is in use (FD-Jacobian truncation error for
 *    the colored integrator, matvec/Krylov truncation for JFNK), not an arbitrary constant.
 *  - The Armijo backtracking line search, bounded above by ctx.max_physical_step (the fraction-
 *    to-boundary realizability limiter) -- this is the PRIMARY realizability guarantee and does
 *    not depend on how delta was computed, only on delta itself being applied safely.
 *  - Role-separated scratch buffers (scratch_u_state_/scratch_pert_state_/scratch_delta_) --
 *    see the .cpp's NewtonScratch doc comment in newton_integrator_detail.hpp for why these must
 *    stay distinct rather than one shared buffer.
 *  - StepDiagnostics population (converged/newton_iters/min_line_search_alpha/
 *    final_linear_residual/krylov_iters).
 *
 * What varies (the ONE thing each derived class implements): solve_newton_direction() -- given
 * the current iterate and G, return delta = -J^{-1}G (exactly, for a direct solve; approximately,
 * for a Krylov solve) plus whatever linear-solve diagnostics it has.
 */
#pragma once

#include "dgfem/time_integration/newton_integrator_detail.hpp"
#include "dgfem/time_integration/time_integrator_base.hpp"

#include <optional>

#include <string>
#include <vector>

namespace dgfem {

// Config knobs shared by every ImplicitEulerNewtonBase-derived integrator. Deliberately
// duplicated (not composed via a nested member) into each derived integrator's own Config struct
// (ImplicitEulerNewtonConfig, ImplicitEulerJFNKConfig) rather than referenced through a
// `.base.newton_tol_rel`-style path -- preserves the flat-field ergonomics
// (`cfg.newton_tol_rel = ...`) every existing caller of ImplicitEulerNewtonConfig already uses,
// so this refactor is a zero-breaking-change extraction, not an API migration. See each derived
// Config's doc comment for its own additional (solve-method-specific) fields.
struct NewtonBaseConfig {
    // Newton stops once ||G(u_k)|| drops below
    // max(newton_tol_abs, jacobian_noise_floor_rel*g0_norm_reference_, newton_tol_rel*||G(u_0)||).
    double newton_tol_rel = 1.0e-4;
    // True machine-eps safety net only -- NOT the mechanism that limits precision near the outer
    // residual floor (that's jacobian_noise_floor_rel below). A bare absolute constant here would
    // eventually become binding as ||G(u_0)|| shrinks toward the outer solve's convergence floor,
    // demanding Newton accuracy the underlying linear solve's own truncation error cannot supply.
    double newton_tol_abs = 1.0e-12;
    // Absolute floor scaled by the largest ||G(u_0)|| seen so far this solve (g0_norm_reference_,
    // a per-instance running max, NOT the current step's own value -- see step()'s "CRITICAL
    // ORDERING" comment in the .cpp for why using the current step's value would be
    // self-referential and vacuous on step 0). Default 10x fd_eps_rel: ties the floor to the
    // dominant linear-solve method's own known relative accuracy instead of an arbitrary
    // unit-less constant.
    double jacobian_noise_floor_rel = 1.0e-7;
    int max_newton_iters = 15;
    // Armijo sufficient-decrease constant for the backtracking line search on
    // phi(alpha) = 0.5*||G(u_k + alpha*delta)||^2.
    double ls_c1 = 1.0e-4;
    // Line search gives up (reports failure) once alpha drops below this.
    double ls_alpha_min = 1.0e-4;
    // Relative finite-difference perturbation size: eps_j = fd_eps_rel*max(|u_j|, 1.0). Used by
    // both derived integrators' feasibility-aware perturbation logic (colored FD Jacobian columns
    // and JFNK's directional-derivative matvecs alike).
    double fd_eps_rel = 1.0e-8;
};

// Result of one solve_newton_direction() call: the Newton step itself, plus whatever the
// underlying linear solve has to report. final_linear_residual/krylov_iters default to 0 (a
// direct solve, e.g. the colored integrator's Amesos2 klu2, has neither -- it's exact up to
// floating point, no iterative residual or iteration count to report).
struct NewtonLinearSolveResult {
    std::vector<double> delta_flat;
    double final_linear_residual = 0.0;
    int krylov_iters = 0;
    // False if an iterative linear solve stopped before reaching its tolerance (direct solves
    // always report true).
    bool linear_converged = true;
};

class ImplicitEulerNewtonBase : public TimeIntegrator {
public:
    explicit ImplicitEulerNewtonBase(NewtonBaseConfig base_config);
    ~ImplicitEulerNewtonBase() override = default;

    [[nodiscard]] std::vector<DView2> step(const std::vector<DView2>& u_n,
                                           const std::vector<double>& dt,
                                           const ResidualContext& ctx) const final;

    [[nodiscard]] std::optional<StepDiagnostics> last_step_diagnostics() const override {
        return last_diag_;
    }

protected:
    // The ONE thing a derived integrator implements: compute the Newton direction delta such
    // that u_k + delta approximately solves G(u_k+delta)=0 to first order (delta = -J^{-1}G_k).
    // u_state is scratch_u_state_ unflattened by the base class immediately before this call --
    // safe to read for the ENTIRE duration of this call (won't be touched by the base class
    // again until the next Newton iteration), but derived implementations must route their OWN
    // internal residual-perturbation work through scratch.pert_state/scratch.delta_state (NOT
    // scratch_u_state_) to avoid aliasing it -- see newton_integrator_detail.hpp's NewtonScratch
    // doc comment.
    [[nodiscard]] virtual NewtonLinearSolveResult solve_newton_direction(
        const std::vector<double>& u_flat, const newton_detail::StateVector& u_state,
        const std::vector<double>& u_n_flat, const std::vector<double>& dt, int n_elem, int n_basis,
        int n_vars, const std::vector<double>& G, const ResidualContext& ctx,
        newton_detail::NewtonScratch& scratch) const = 0;

    NewtonBaseConfig base_config_;

private:
    mutable std::optional<StepDiagnostics> last_diag_;
    // Largest ||G(u_0)|| observed across this instance's step() calls -- a stable early-solve
    // anchor for jacobian_noise_floor_rel's tolerance floor. Requires one integrator instance per
    // solve_to_steady_state call (true at every current call site) -- reused across independent
    // solves would carry a stale reference forward.
    mutable double g0_norm_reference_ = 0.0;

    // Role-separated scratch buffers for the hot Newton-direction path: scratch_u_state_ is the
    // long-lived per-Newton-iteration current iterate (must stay valid/unmodified across an
    // entire solve_newton_direction() call); scratch_pert_state_/scratch_delta_ are short-lived,
    // reused across every compute_G/choose_feasible_eps call within that same call. All three are
    // mutable for the same reason last_diag_/g0_norm_reference_ are: pure computation scratch
    // that step() (a const method) rebuilds fresh each call, never read across calls.
    mutable newton_detail::StateVector scratch_u_state_;
    mutable newton_detail::StateVector scratch_pert_state_;
    mutable newton_detail::StateVector scratch_delta_;
    mutable int scratch_last_delta_dof_ = -1;
};

}  // namespace dgfem
