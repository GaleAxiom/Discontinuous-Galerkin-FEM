/**
 * @file implicit_euler_newton_time_integrator.hpp
 * @brief Backward-Euler dual-time-stepping Newton integrator, genuinely implicit in convection
 * AND diffusion (unlike PointImplicitTimeIntegrator, which is implicit only in a local source/
 * reaction-term correction) -- so it is not bound by the explicit advective/viscous CFL ceiling.
 *
 * The shared Newton driver (G(u), tolerance floor, Armijo line search bounded by the
 * realizability limiter, diagnostics) lives in ImplicitEulerNewtonBase
 * (implicit_euler_newton_base.hpp) -- this class implements ONLY solve_newton_direction():
 * assemble a finite-difference Jacobian of G (distance-2 graph-colored when
 * ResidualContext::element_adjacency is available, cutting the number of full residual
 * evaluations from O(n_dofs) down to O(n_basis*n_vars*n_colors); brute-force one-DOF-at-a-time
 * otherwise) and solve it exactly via Amesos2 klu2 (an empirical conditioning experiment on the
 * real SA turbulent-channel case, 1600 DOFs, measured factorization+solve at ~2.2ms total,
 * negligible next to the FD-assembly cost itself -- see the design plan). See
 * ImplicitEulerJFNKTimeIntegrator (implicit_euler_jfnk_time_integrator.hpp) for the sibling
 * matrix-free/Krylov Newton-direction method, sharing this exact same outer driver.
 *
 * ROBUSTNESS IS THE DESIGN PRIORITY HERE, NOT SPEED (per explicit direction after a prior,
 * reverted attempt hit real, measured failures -- see the design plan's Context section for the
 * full history). Concretely:
 *  - Every FD probe is FEASIBILITY-AWARE: perturbing a DOF that is near a physical boundary
 *    (e.g. Spalart-Allmaras's nu_tilde, which sits at exactly 0 at the wall BC) can otherwise
 *    push the probed state unphysical, corrupting that Jacobian column even though the residual
 *    code's own realizability clamps (std::max(nu_tilde, 0.0), etc.) keep the VALUE finite --
 *    the clamp makes the DERIVATIVE through it wrong/zero instead, which silently degrades
 *    Newton's convergence. See newton_integrator_detail.hpp's choose_feasible_eps doc comment for
 *    the exact sign-flip/central-difference procedure, which reuses ctx.max_physical_step (see
 *    ResidualContext's doc comment in time_integrator_base.hpp) as the feasibility predicate.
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

#include "dgfem/time_integration/implicit_euler_newton_base.hpp"

namespace dgfem {

// Deliberately namespace-scope, not nested inside the integrator class: a nested class's default
// member initializers aren't usable from a default CONSTRUCTOR ARGUMENT of the enclosing class
// (confirmed the hard way earlier this session -- the enclosing class is still incomplete at
// that point). Field duplication vs. NewtonBaseConfig is deliberate, not an oversight -- see
// NewtonBaseConfig's doc comment for why (flat-field API backward compatibility).
struct ImplicitEulerNewtonConfig {
    double newton_tol_rel = 1.0e-4;
    double newton_tol_abs = 1.0e-12;
    double jacobian_noise_floor_rel = 1.0e-7;
    int max_newton_iters = 15;
    double ls_c1 = 1.0e-4;
    double ls_alpha_min = 1.0e-4;
    double fd_eps_rel = 1.0e-8;
    // Jacobian entries with |value| below this are dropped before sparse assembly (matches
    // DGAssembler::add_to_matrix's own threshold convention). Colored-Jacobian-specific: JFNK has
    // no explicit Jacobian to drop entries from.
    double jac_drop_tol = 1.0e-14;
};

class ImplicitEulerNewtonTimeIntegrator : public ImplicitEulerNewtonBase {
public:
    using Config = ImplicitEulerNewtonConfig;

    explicit ImplicitEulerNewtonTimeIntegrator(Config config = Config());

    [[nodiscard]] std::string get_type() const override { return "ImplicitEulerNewton"; }

protected:
    [[nodiscard]] NewtonLinearSolveResult solve_newton_direction(
        const std::vector<double>& u_flat, const newton_detail::StateVector& u_state,
        const std::vector<double>& u_n_flat, const std::vector<double>& dt, int n_elem,
        int n_basis, int n_vars, const std::vector<double>& G, const ResidualContext& ctx,
        newton_detail::NewtonScratch& scratch) const override;

private:
    // Colored-Jacobian-specific knob not in NewtonBaseConfig (jac_drop_tol) -- kept alongside the
    // base fields the constructor forwards, so this integrator's own solve_newton_direction() can
    // read it without threading an extra parameter through the base class.
    double jac_drop_tol_;
};

}  // namespace dgfem
