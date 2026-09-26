#include "dgfem/time_integration/implicit_euler_newton_base.hpp"

#include <algorithm>

namespace dgfem {

using namespace newton_detail;

ImplicitEulerNewtonBase::ImplicitEulerNewtonBase(NewtonBaseConfig base_config)
    : base_config_(base_config) {}

std::vector<DView2> ImplicitEulerNewtonBase::step(const std::vector<DView2>& u_n,
                                                  const std::vector<double>& dt,
                                                  const ResidualContext& ctx) const {
    if (u_n.empty()) {
        return u_n;
    }
    const int n_elem = static_cast<int>(u_n.size());
    const int n_basis = static_cast<int>(u_n[0].extent(0));
    const int n_vars = static_cast<int>(u_n[0].extent(1));
    const int n_dofs = n_elem * n_basis * n_vars;

    NewtonScratch scratch{scratch_pert_state_, scratch_delta_, scratch_last_delta_dof_};

    const std::vector<double> u_n_flat = flatten(u_n, n_basis, n_vars);
    std::vector<double> u_flat = u_n_flat;

    // Stage 1's G reuses the mandatory precomputed rhs_func(u_n) -- (u_flat-u_n_flat) is 0 at
    // k=0, so G_0 = -ctx.rhs_at_u_n, no redundant residual assembly.
    const std::vector<double> L_at_u_n = flatten(ctx.rhs_at_u_n, n_basis, n_vars);
    std::vector<double> G(n_dofs);
    for (int j = 0; j < n_dofs; ++j) {
        G[j] = -L_at_u_n[j];
    }

    const double G0_norm = l2_norm(G);
    // CRITICAL ORDERING: tol must be computed using g0_norm_reference_ as it stood BEFORE this
    // step (0.0 on the very first step of a fresh instance), then g0_norm_reference_ is updated
    // for FUTURE steps' use, below. Updating first would make every step self-referential (the
    // floor term would use THIS step's own G0_norm as its own reference), which is vacuous on
    // step 0 and would demand an absurdly loose tolerance exactly when the problem is best-
    // conditioned -- see NewtonBaseConfig::jacobian_noise_floor_rel's doc comment.
    const double tol = std::max({base_config_.newton_tol_abs,
                                 base_config_.jacobian_noise_floor_rel * g0_norm_reference_,
                                 base_config_.newton_tol_rel * G0_norm});
    g0_norm_reference_ = std::max(g0_norm_reference_, G0_norm);

    StepDiagnostics diag;
    diag.min_line_search_alpha = 1.0;

    int newton_iter = 0;
    bool line_search_failed = false;
    for (; newton_iter < base_config_.max_newton_iters; ++newton_iter) {
        const double G_norm = l2_norm(G);
        if (G_norm < tol) {
            diag.converged = true;
            break;
        }

        // u_state must stay valid/unmodified for the whole solve_newton_direction() call below
        // (read many times via choose_feasible_eps/max_physical_step by whichever derived
        // integrator implements it) -- reuses scratch_u_state_, a buffer DISTINCT from
        // scratch.pert_state/scratch.delta_state (which get overwritten many times during that
        // same call) to avoid aliasing it.
        unflatten_into(u_flat, n_elem, n_basis, n_vars, scratch_u_state_);
        const StateVector& u_state = scratch_u_state_;

        NewtonLinearSolveResult lsr = solve_newton_direction(u_flat, u_state, u_n_flat, dt, n_elem,
                                                             n_basis, n_vars, G, ctx, scratch);
        diag.final_linear_residual = lsr.final_linear_residual;
        diag.krylov_iters += lsr.krylov_iters;
        diag.linear_solve_converged = diag.linear_solve_converged && lsr.linear_converged;
        const std::vector<double>& delta_flat = lsr.delta_flat;

        StateVector delta_state = unflatten(delta_flat, n_elem, n_basis, n_vars);

        // Backtracking Armijo line search, bounded above by the realizability limiter.
        double alpha_max =
            ctx.max_physical_step ? ctx.max_physical_step(u_state, delta_state) : 1.0;
        alpha_max = std::clamp(alpha_max, 0.0, 1.0);

        const double phi0 = 0.5 * G_norm * G_norm;
        double alpha = alpha_max;
        bool accepted = false;
        std::vector<double> u_trial_flat, G_trial;
        while (alpha >= base_config_.ls_alpha_min) {
            u_trial_flat = u_flat;
            for (int j = 0; j < n_dofs; ++j) {
                u_trial_flat[j] += alpha * delta_flat[j];
            }
            G_trial = compute_G(u_trial_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func,
                                scratch);
            const double phi_trial = 0.5 * l2_norm(G_trial) * l2_norm(G_trial);
            if (phi_trial <= (1.0 - base_config_.ls_c1 * alpha) * phi0) {
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }

        if (!accepted) {
            line_search_failed = true;
            break;
        }

        diag.min_line_search_alpha = std::min(diag.min_line_search_alpha, alpha);
        u_flat = u_trial_flat;
        G = G_trial;
        if (ctx.limiter_func) {
            StateVector limited = ctx.limiter_func(unflatten(u_flat, n_elem, n_basis, n_vars));
            u_flat = flatten(limited, n_basis, n_vars);
            G = compute_G(u_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func, scratch);
        }
    }

    diag.newton_iters = newton_iter;
    if (!line_search_failed && l2_norm(G) < tol) {
        diag.converged = true;
    }
    last_diag_ = diag;

    return unflatten(u_flat, n_elem, n_basis, n_vars);
}

}  // namespace dgfem
