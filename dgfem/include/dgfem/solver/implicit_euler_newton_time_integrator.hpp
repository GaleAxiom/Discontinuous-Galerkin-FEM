/**
 * @file implicit_euler_newton_time_integrator.hpp
 * @brief Backward-Euler dual-time-stepping Newton integrator, genuinely implicit in convection
 * AND diffusion (unlike PointImplicitTimeIntegrator, which is implicit only in a local source/
 * reaction-term correction) -- so it is not bound by the explicit advective/viscous CFL ceiling.
 *
 * Mechanism: one pseudo-step advances u_n to u_np1 by solving the nonlinear equation
 *   G(u) := (u - u_n)/dt - L(u) = 0
 * (dt per-element; L = ctx.rhs_func, the complete mass-inverted spatial residual) via Newton's
 * method: J(u_k)*delta = -G(u_k), starting from u_0 = u_n (so G(u_0) = -ctx.rhs_at_u_n, reusing
 * the mandatory precomputed value exactly as every other integrator's first stage does).
 *
 * J is a finite-difference Jacobian of G, assembled column-by-column (brute-force/uncolored -- an
 * empirical conditioning experiment on the real SA turbulent-channel case, 1600 DOFs, measured
 * Amesos2 klu2 factorization+solve at ~2.2ms total, negligible next to the ~500ms FD-assembly
 * cost itself; graph-coloring and any iterative/Krylov fallback are explicitly deferred until a
 * future, larger mesh's measured cost actually warrants them -- see the design plan).
 *
 * ROBUSTNESS IS THE DESIGN PRIORITY HERE, NOT SPEED (per explicit direction after a prior,
 * reverted attempt hit real, measured failures -- see the design plan's Context section for the
 * full history). Concretely:
 *  - Every FD probe is FEASIBILITY-AWARE: perturbing a DOF that is near a physical boundary
 *    (e.g. Spalart-Allmaras's nu_tilde, which sits at exactly 0 at the wall BC) can otherwise
 *    push the probed state unphysical, corrupting that Jacobian column even though the residual
 *    code's own realizability clamps (std::max(nu_tilde, 0.0), etc.) keep the VALUE finite --
 *    the clamp makes the DERIVATIVE through it wrong/zero instead, which silently degrades
 *    Newton's convergence. See assemble_fd_jacobian's doc comment in the .cpp for the exact
 *    sign-flip/shrink procedure, which reuses ctx.max_physical_step (see ResidualContext's doc
 *    comment in time_integrator_base.hpp) as the feasibility predicate.
 *  - Every accepted Newton update goes through a backtracking line search bounded by
 *    ctx.max_physical_step, so the ACCEPTED state can never itself violate realizability
 *    (density>0, pressure>0, any turbulence transport variable>=0) -- this is the primary
 *    guarantee, independent of whether any individual Jacobian column was ever imperfect.
 *  - Hitting max_newton_iters without converging, or the line search failing to find a
 *    decreasing step, is a REPORTED failure (via last_step_diagnostics()), not a silent stall --
 *    exactly the class of bug (Newton grinding at its iteration cap while looking superficially
 *    "fine") that killed the prior attempt.
 *
 * SCOPE: targets smooth, steady RANS solves where any slope limiter is inactive. A limiter is a
 * non-smooth projection; if it ever activates, the Newton+limiter fixed point is not a fixed
 * point of L(u)=0 and the scheme will not converge to the true steady state. This integrator does
 * not detect or guard against that -- it is the caller's responsibility to confirm the limiter
 * stays inactive for the case being solved.
 */
#pragma once

#include "dgfem/solver/time_integrator_base.hpp"

namespace dgfem {

// Deliberately namespace-scope, not nested inside the integrator class: a nested class's default
// member initializers aren't usable from a default CONSTRUCTOR ARGUMENT of the enclosing class
// (confirmed the hard way earlier this session -- the enclosing class is still incomplete at
// that point).
struct ImplicitEulerNewtonConfig {
    // Newton stops once ||G(u_k)|| drops below max(newton_tol_abs, newton_tol_rel*||G(u_0)||).
    double newton_tol_rel = 1.0e-4;
    double newton_tol_abs = 1.0e-12;
    int max_newton_iters = 15;
    // Armijo sufficient-decrease constant for the backtracking line search on
    // phi(alpha) = 0.5*||G(u_k + alpha*delta)||^2.
    double ls_c1 = 1.0e-4;
    // Line search gives up (reports failure) once alpha drops below this.
    double ls_alpha_min = 1.0e-4;
    // Relative finite-difference perturbation size: eps_j = fd_eps_rel*max(|u_j|, 1.0).
    double fd_eps_rel = 1.0e-8;
    // Jacobian entries with |value| below this are dropped before sparse assembly (matches
    // DGAssembler::add_to_matrix's own threshold convention).
    double jac_drop_tol = 1.0e-14;
};

class ImplicitEulerNewtonTimeIntegrator : public TimeIntegrator {
public:
    using Config = ImplicitEulerNewtonConfig;

    explicit ImplicitEulerNewtonTimeIntegrator(Config config = Config());

    [[nodiscard]] std::string get_type() const override { return "ImplicitEulerNewton"; }
    [[nodiscard]] std::vector<DView2> step(const std::vector<DView2>& u_n,
                                           const std::vector<double>& dt,
                                           const ResidualContext& ctx) const override;
    [[nodiscard]] std::optional<StepDiagnostics> last_step_diagnostics() const override {
        return last_diag_;
    }

private:
    Config config_;
    mutable std::optional<StepDiagnostics> last_diag_;
};

}  // namespace dgfem
