/**
 * @file implicit_euler_jfnk_time_integrator.hpp
 * @brief Sibling of ImplicitEulerNewtonTimeIntegrator sharing the exact same outer Newton driver
 * (ImplicitEulerNewtonBase -- G(u), tolerance floor, Armijo line search bounded by the
 * realizability limiter, diagnostics) but computing the Newton direction via matrix-free
 * Jacobian-vector products and a Krylov (GMRES) solve instead of assembling an explicit
 * (colored-FD) Jacobian and direct-solving it.
 *
 * Never forms J. Solves J*delta = -G with GMRES (Belos), which needs only the Jacobian-vector
 * product J*v -- approximated by a single directional finite difference
 *   J*v ~= (G(u + eps*v) - G(u)) / eps
 * (one residual evaluation per Krylov iteration, vs. the colored integrator's ~n_basis*n_vars*
 * n_colors evaluations per Newton iteration -- see the design plan,
 * plans/jfnk_matrix_free_newton_krylov.md, for the full context/rationale/preconditioning
 * roadmap this is Phase 0-1 of).
 *
 * PHASE 0-1 SCOPE (correctness first, matching this whole implicit-solver effort's "robustness
 * before speed" direction): NO preconditioner yet -- plain GMRES. This is expected to need more
 * Krylov iterations than a well-preconditioned solve would, and is not yet claimed to be faster
 * than the colored-Jacobian integrator; it exists to validate the matrix-free machinery itself
 * (matvec correctness, feasibility handling, convergence) is right before layering
 * preconditioning on top. See last_step_diagnostics()'s krylov_iters field to see how hard GMRES
 * is working.
 *
 * FEASIBILITY: unlike the colored integrator's per-DOF perturbation (where the direction is
 * always a single coordinate axis, so a per-DOF +eps/-eps/central branch is well-defined -- see
 * newton_integrator_detail.hpp's choose_feasible_eps), a Krylov direction v is an ARBITRARY dense
 * vector mixing every variable and both signs. There is no per-DOF sign to flip. This integrator
 * uses the "global epsilon bound" strategy (plan section 5.1): scale the nominal
 * Walker-Pernice-style perturbation eps down via ctx.max_physical_step evaluated along v itself,
 * so u+eps*v never itself probes an infeasible state -- combined with a loose Krylov tolerance
 * (inexact Newton), matching what production JFNK codes actually rely on. This bounds the PROBE,
 * not the accepted step -- the accepted step is still independently bounded by the same
 * ctx.max_physical_step call in ImplicitEulerNewtonBase::step()'s line search, so realizability of
 * the ACCEPTED state never depends on any matvec being noise-free.
 */
#pragma once

#include "dgfem/time_integration/implicit_euler_newton_base.hpp"

namespace dgfem {

// See NewtonBaseConfig's doc comment for why the shared fields are duplicated here rather than
// composed via a nested member (flat-field API consistency with ImplicitEulerNewtonConfig).
struct ImplicitEulerJFNKConfig {
    double newton_tol_rel = 1.0e-4;
    double newton_tol_abs = 1.0e-12;
    double jacobian_noise_floor_rel = 1.0e-7;
    int max_newton_iters = 15;
    double ls_c1 = 1.0e-4;
    double ls_alpha_min = 1.0e-4;
    double fd_eps_rel = 1.0e-8;

    // JFNK-specific (no analog in the colored integrator, which has no linear-solve tolerance of
    // its own -- Amesos2 klu2 is a direct solve).
    int gmres_max_iters = 200;
    int gmres_restart = 50;
    // Fixed (not yet Eisenstat-Walker-adaptive -- see the file doc comment's Phase 0-1 scope)
    // relative Krylov convergence tolerance ||J*delta+G|| / ||G|| <= linear_tol.
    double linear_tol = 1.0e-3;

    // Block-Jacobi (Ifpack2::BlockRelaxation, one dense block per mesh element) right
    // preconditioner for GMRES, built from a cheap distance-1-colored approximate diagonal
    // Jacobian (see assemble_block_diagonal_jacobian's doc comment in the .cpp). Default on --
    // plain GMRES saturates its iteration cap well before the CFL needed to be competitive with
    // the colored integrator (confirmed empirically: unpreconditioned, CFL=500 fails to converge
    // at all). Exposed as a toggle for A/B measurement, not because the unpreconditioned path is
    // expected to be a real alternative in production.
    bool use_preconditioner = true;
};

class ImplicitEulerJFNKTimeIntegrator : public ImplicitEulerNewtonBase {
public:
    using Config = ImplicitEulerJFNKConfig;

    explicit ImplicitEulerJFNKTimeIntegrator(Config config = Config());

    [[nodiscard]] std::string get_type() const override { return "ImplicitEulerJFNK"; }

protected:
    [[nodiscard]] NewtonLinearSolveResult solve_newton_direction(
        const std::vector<double>& u_flat, const newton_detail::StateVector& u_state,
        const std::vector<double>& u_n_flat, const std::vector<double>& dt, int n_elem, int n_basis,
        int n_vars, const std::vector<double>& G, const ResidualContext& ctx,
        newton_detail::NewtonScratch& scratch) const override;

private:
    int gmres_max_iters_;
    int gmres_restart_;
    double linear_tol_;
    bool use_preconditioner_;
};

}  // namespace dgfem
