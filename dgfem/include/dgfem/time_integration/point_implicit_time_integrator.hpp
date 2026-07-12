/**
 * @file point_implicit_time_integrator.hpp
 * @brief Point-implicit SSP-RK3 TimeIntegrator: SSP-RK3's own 3-stage explicit structure,
 * unchanged, for everything except a per-DOF linearized-implicit correction of stiff pointwise
 * source terms (e.g. k-omega SST's destruction terms), via EulerWeakFormulation::
 * compute_source_jacobian_diag / ResidualContext::source_jacobian_diag_func.
 */

#pragma once

#include "dgfem/time_integration/time_integrator_base.hpp"

namespace dgfem {

/**
 * @brief Standard "point-implicit Runge-Kutta" scheme (Blazek; Kim & Lee): the SAME SSP-RK3
 * Shu-Osher stage structure as SSPRK3TimeIntegrator, byte-for-byte, EXCEPT each stage's forward-
 * Euler-like sub-step is corrected by a per-DOF linearized-implicit factor wherever a stiff
 * source Jacobian is available. Critically, this is NOT a separate, single-stage scheme (an
 * earlier version of this class was exactly that, and diverged in practice -- see below) -- it
 * keeps SSP-RK3's full 3-stage explicit treatment, and therefore its full stability region, for
 * every non-stiff term (all mean-flow variables, and k/omega wherever no Jacobian is supplied).
 *
 * Per stage i, with u_prev the Shu-Osher convex combination of earlier stages and dt_i that
 * stage's own effective sub-step size (dt, dt/4, (2/3)*dt for SSP-RK3's three stages):
 *
 *   R_i = rhs_func({u_stage})                          // evaluated at THIS stage's state
 *   J_i = source_jacobian_diag_func ? ...(u_stage) : 0  // d(source_v)/d(u_v) at the SAME state
 *   denom_i = max(1 - dt_i*J_i, 1.0)
 *   u_stage_next = u_prev + dt_i*R_i / denom_i
 *
 * exactly SSP-RK3's own Shu-Osher formula with the `dt_i*R_i` term rescaled in place by
 * 1/denom_i -- NOT a separate additive correction term. This distinction is why this scheme does
 * NOT repeat the earlier, reverted operator-split attempt's failure mode (see
 * time_integrator_base.hpp's history note): that attempt applied an EXTRA backward-Euler
 * destruction term after each stage with a UNIFORM weight regardless of the stage's actual
 * Shu-Osher coefficient (1, 1/4, 2/3 of dt), over-weighting destruction by ~11/6x relative to
 * production. Here, whichever coefficient SSP-RK3 already assigns `dt*L(u_stage)` at that stage
 * is exactly the coefficient the correction divides -- there is no second, independently-weighted
 * term to get inconsistent.
 *
 * Two properties hold for ANY dt and ANY quality of the Jacobian, including 0 everywhere:
 *   1. Reduces EXACTLY to SSPRK3TimeIntegrator, byte-for-byte, whenever source_jacobian_diag_func
 *      is absent or returns all-zero (every denom_i == 1) -- this is what makes the scheme safe
 *      for the mean-flow variables: they get the FULL, unmodified SSP-RK3 stability region, not
 *      a degraded single-stage one.
 *   2. Exact consistency at a true fixed point: whenever R(u_n) == 0 identically (so R_i == 0 at
 *      every stage, since each stage's input is then also u_n), every stage's correction
 *      numerator is 0 and the whole step reduces to u_np1 == u_n exactly, for arbitrary dt/J.
 * For the model linear stiff ODE du/dt = -lambda*u with an exact J = -lambda (state-independent,
 * so identical at every stage), this gives a bounded, sign-preserving 3-stage generalization of
 * the classical A-stable backward-Euler decay for ANY lambda*dt -- see the unit tests for the
 * exact closed form (each stage's own u_prev + dt_i*R/denom_i expression, evaluated in sequence;
 * the correction only ever divides the dt_i*R term, never the Shu-Osher blend it's added to, so
 * it does not telescope into a single closed-form ratio the way stage 1 alone does).
 *
 * The limiter (if supplied) is applied after EVERY stage, exactly matching SSPRK3TimeIntegrator's
 * own convention (not just once at the end) -- intermediate stage states can be troubled even if
 * the final state isn't.
 *
 * HISTORY: an earlier version of this class implemented only stage 1 of the above (a genuinely
 * single-stage, backward-Euler-style scheme) on the reasoning that its exact-fixed-point
 * consistency proof didn't depend on how many stages there were. That proof is correct, but
 * consistency at the fixed point says nothing about the PATH to it: collapsing the non-stiff
 * terms to a single explicit Euler stage discards SSP-RK3's much larger stability region for
 * those terms, and this codebase's `(2p+1)` CFL constant (compute_local_stability_rate) is
 * calibrated for RKDG's multi-stage RK stability limit, not Euler's much smaller one. Confirmed
 * empirically: the single-stage version diverged within ~300-1500 steps at the SSP-RK3-calibrated
 * target_cfl=0.6, and only survived at target_cfl <~ 0.3 -- i.e. it was trading away most of the
 * timestep-size benefit it was built to capture. This class's current (multi-stage) form is the
 * fix: keep SSP-RK3's stability region for everything the Jacobian hook doesn't cover.
 *
 * Does NOT (yet) let the solver take a larger dt than SSP-RK3 for the mean-flow/advective/
 * viscous terms -- that stability limit is unchanged by construction (property 1 above). The
 * benefit is specifically that the k-omega destruction terms no longer need to be resolved
 * explicitly, which matters wherever they -- not the mean-flow terms -- are the binding CFL
 * constraint (e.g. very near a wall, where the Wilcox omega BC makes the reaction rate large).
 * A follow-up that lets the TimestepController exclude the reaction-rate term from the CFL budget
 * when this integrator is active (see the point-implicit integrator plan's Decision 5) is what
 * would let dt itself grow -- a separate, explicitly out-of-scope change.
 */
class PointImplicitTimeIntegrator : public TimeIntegrator {
public:
    [[nodiscard]] std::string get_type() const override { return "PointImplicit"; }
    [[nodiscard]] std::vector<DView2> step(const std::vector<DView2>& u_n,
                                           const std::vector<double>& dt,
                                           const ResidualContext& ctx) const override;
};

}  // namespace dgfem
