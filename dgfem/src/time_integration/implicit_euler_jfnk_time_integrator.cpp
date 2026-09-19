#include "dgfem/time_integration/implicit_euler_jfnk_time_integrator.hpp"

#include "dgfem/profiling.hpp"
#include "dgfem/trilinos_types.hpp"

#include <BelosLinearProblem.hpp>
#include <BelosPseudoBlockGmresSolMgr.hpp>
#include <BelosTpetraAdapter.hpp>
#include <Ifpack2_BlockRelaxation.hpp>
#include <cmath>

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace dgfem {

using namespace newton_detail;

namespace {

// Matrix-free Jacobian-vector product operator: apply(X, Y) computes, for each column v of X,
// J*v ~= (G(u + eps*v) - G(u)) / eps -- a single directional finite difference, one residual
// evaluation per column (per Krylov iteration, since Belos::PseudoBlockGmresSolMgr calls apply()
// with one column at a time for a single right-hand side). See the header's doc comment for the
// feasibility-bound (global epsilon scaling) rationale.
//
// Holds its own COPIES of u_flat/u_state/u_n_flat/dt/G_at_u for the duration of one linear solve
// (one Newton iteration's worth of GMRES calls) -- these must stay valid/unchanged across every
// apply() call Belos makes; u_state's Kokkos::View entries are shallow-copied (shared storage),
// which is safe here since nothing else mutates them while this Operator is alive (the base
// class only rebuilds scratch_u_state_ on the NEXT Newton iteration, after this linear solve and
// the line search that consumes its result have both completed).
class JFNKOperator : public TpetraOperator {
public:
    JFNKOperator(Teuchos::RCP<const TpetraMap> map, std::vector<double> u_flat, StateVector u_state,
                 std::vector<double> u_n_flat, std::vector<double> dt, int n_elem, int n_basis,
                 int n_vars, std::vector<double> G_at_u, const ResidualContext& ctx,
                 NewtonScratch& scratch)
        : map_(std::move(map)), u_flat_(std::move(u_flat)), u_state_(std::move(u_state)),
          u_n_flat_(std::move(u_n_flat)), dt_(std::move(dt)), n_elem_(n_elem), n_basis_(n_basis),
          n_vars_(n_vars), G_at_u_(std::move(G_at_u)), ctx_(ctx), scratch_(scratch) {}

    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override { return map_; }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override { return map_; }

    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y,
               Teuchos::ETransp /*mode*/ = Teuchos::NO_TRANS,
               TpetraScalar alpha = Teuchos::ScalarTraits<TpetraScalar>::one(),
               TpetraScalar beta = Teuchos::ScalarTraits<TpetraScalar>::zero()) const override {
        DGFEM_SCOPED_TIMER("jfnk_matvec");
        const size_t n_dofs = u_flat_.size();
        const size_t n_cols = X.getNumVectors();
        auto x_view = X.getLocalViewHost(Tpetra::Access::ReadOnly);
        auto y_view = Y.getLocalViewHost(Tpetra::Access::ReadWrite);

        for (size_t col = 0; col < n_cols; ++col) {
            std::vector<double> v(n_dofs);
            double v_norm_sq = 0.0;
            for (size_t j = 0; j < n_dofs; ++j) {
                v[j] = x_view(j, col);
                v_norm_sq += v[j] * v[j];
            }
            const double v_norm = std::sqrt(v_norm_sq);
            if (v_norm < std::numeric_limits<double>::min()) {
                for (size_t j = 0; j < n_dofs; ++j) {
                    y_view(j, col) = beta * y_view(j, col);
                }
                continue;
            }

            // Walker-Pernice-style perturbation scaling, then bounded via ctx.max_physical_step
            // evaluated along v itself (the arbitrary-direction analog of choose_feasible_eps's
            // per-DOF feasibility check -- see the header's doc comment).
            const double u_norm = l2_norm(u_flat_);
            double eps =
                std::sqrt(std::numeric_limits<double>::epsilon()) * (1.0 + u_norm) / v_norm;
            if (ctx_.max_physical_step) {
                std::vector<double> v_scaled(n_dofs);
                for (size_t j = 0; j < n_dofs; ++j) {
                    v_scaled[j] = eps * v[j];
                }
                unflatten_into(v_scaled, n_elem_, n_basis_, n_vars_, scratch_.delta_state);
                double alpha_feasible = ctx_.max_physical_step(u_state_, scratch_.delta_state);
                alpha_feasible = std::clamp(alpha_feasible, 0.0, 1.0);
                // A tiny floor keeps eps finite (avoids a division-by-zero-adjacent blowup in
                // the matvec below) if max_physical_step returns exactly 0 -- the resulting
                // matvec entry is then just very noisy for this one Krylov iteration, not
                // infinite; GMRES's own residual-based convergence check is the safety net for
                // an occasional bad matvec, not this floor.
                eps *= std::max(alpha_feasible, 1.0e-3);
            }

            std::vector<double> u_pert(n_dofs);
            for (size_t j = 0; j < n_dofs; ++j) {
                u_pert[j] = u_flat_[j] + eps * v[j];
            }
            std::vector<double> G_pert = compute_G(u_pert, u_n_flat_, dt_, n_elem_, n_basis_,
                                                   n_vars_, ctx_.rhs_func, scratch_);

            for (size_t j = 0; j < n_dofs; ++j) {
                const double Jv_j = (G_pert[j] - G_at_u_[j]) / eps;
                y_view(j, col) = alpha * Jv_j + beta * y_view(j, col);
            }
        }
    }

private:
    Teuchos::RCP<const TpetraMap> map_;
    std::vector<double> u_flat_;
    StateVector u_state_;
    std::vector<double> u_n_flat_;
    std::vector<double> dt_;
    int n_elem_;
    int n_basis_;
    int n_vars_;
    std::vector<double> G_at_u_;
    const ResidualContext& ctx_;
    NewtonScratch& scratch_;
};

// Cheap approximate block-diagonal Jacobian, used ONLY to build a preconditioner for the exact
// matrix-free GMRES solve above -- never the solve itself, so its accuracy only affects how many
// Krylov iterations GMRES needs, never correctness of the converged answer. Distance-1 colored
// (see compute_greedy_coloring's doc comment): unlike the colored integrator's distance-2
// requirement (which must protect OFF-diagonal entries too), this only ever reads back each
// perturbed element's OWN residual row and discards everything else, so a weaker distance-1
// separation (no two same-colored elements share a face) is sufficient -- far fewer colors, and
// total cost is O(n_basis*n_vars*n_colors) residual evaluations independent of n_elem, not the
// full colored Jacobian's cost.
Teuchos::RCP<TpetraCrsMatrix>
assemble_block_diagonal_jacobian(const std::vector<double>& u_flat, const StateVector& u_state,
                                 const std::vector<double>& u_n_flat, const std::vector<double>& dt,
                                 int n_elem, int n_basis, int n_vars, const std::vector<double>& G,
                                 const std::vector<std::vector<int>>& adjacency,
                                 const ResidualContext& ctx, double fd_eps_rel,
                                 NewtonScratch& scratch, const Teuchos::RCP<const TpetraMap>& map) {
    const int n_local = n_basis * n_vars;

    std::vector<int> color = compute_greedy_coloring(adjacency, /*distance=*/1);
    int num_colors = 0;
    for (int c : color) {
        num_colors = std::max(num_colors, c + 1);
    }
    std::vector<std::vector<int>> groups(num_colors);
    for (int e = 0; e < n_elem; ++e) {
        groups[color[e]].push_back(e);
    }

    // block_vals[e]: element e's own n_local x n_local dense Jacobian block, row-major over
    // (local_row = li*n_vars+lv, local_col = i*n_vars+v).
    std::vector<std::vector<double>> block_vals(n_elem,
                                                std::vector<double>(n_local * n_local, 0.0));

    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < n_vars; ++v) {
            const int local_col = i * n_vars + v;
            for (int c = 0; c < num_colors; ++c) {
                const std::vector<int>& group = groups[c];
                if (group.empty()) {
                    continue;
                }

                std::vector<double> u_pert_flat = u_flat;
                std::vector<double> eps_of_elem(n_elem, 0.0);
                for (int e : group) {
                    const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                    const double base_val = u_flat[j];
                    double eps = fd_eps_rel * std::max(std::abs(base_val), 1.0);
                    // A one-sided feasible probe is enough here -- this is only an approximate
                    // preconditioner block, not the exact Newton Jacobian the colored integrator
                    // needs a central-difference correction for (see choose_feasible_eps's doc
                    // comment); fe.eps_fwd alone is always populated and feasible in every branch
                    // choose_feasible_eps can return.
                    const FeasibleEps fe =
                        choose_feasible_eps(u_state, n_elem, n_basis, n_vars, static_cast<int>(j),
                                            eps, ctx.max_physical_step, scratch);
                    eps_of_elem[e] = fe.eps_fwd;
                    u_pert_flat[j] += fe.eps_fwd;
                }

                std::vector<double> G_pert = compute_G(u_pert_flat, u_n_flat, dt, n_elem, n_basis,
                                                       n_vars, ctx.rhs_func, scratch);

                for (int e : group) {
                    const double eps_used = eps_of_elem[e];
                    for (int li = 0; li < n_basis; ++li) {
                        for (int lv = 0; lv < n_vars; ++lv) {
                            const size_t row =
                                (static_cast<size_t>(e) * n_basis + li) * n_vars + lv;
                            const int local_row = li * n_vars + lv;
                            const double val = (G_pert[row] - G[row]) / eps_used;
                            block_vals[e][local_row * n_local + local_col] = val;
                        }
                    }
                }
            }
        }
    }

    std::vector<size_t> num_entries_per_row(static_cast<size_t>(n_elem) * n_local,
                                            static_cast<size_t>(n_local));
    auto block_matrix = Teuchos::rcp(
        new TpetraCrsMatrix(map, Teuchos::ArrayView<const size_t>(num_entries_per_row)));
    for (int e = 0; e < n_elem; ++e) {
        std::vector<TpetraGlobalOrdinal> col_ids(n_local);
        for (int c = 0; c < n_local; ++c) {
            col_ids[c] = static_cast<TpetraGlobalOrdinal>(e) * n_local + c;
        }
        for (int r = 0; r < n_local; ++r) {
            const TpetraGlobalOrdinal row = static_cast<TpetraGlobalOrdinal>(e) * n_local + r;
            std::vector<TpetraScalar> values(n_local);
            for (int c = 0; c < n_local; ++c) {
                values[c] = block_vals[e][static_cast<size_t>(r) * n_local + c];
            }
            block_matrix->insertGlobalValues(row, col_ids, values);
        }
    }
    block_matrix->fillComplete();
    return block_matrix;
}

}  // namespace

ImplicitEulerJFNKTimeIntegrator::ImplicitEulerJFNKTimeIntegrator(Config config)
    : ImplicitEulerNewtonBase(NewtonBaseConfig{
          config.newton_tol_rel, config.newton_tol_abs, config.jacobian_noise_floor_rel,
          config.max_newton_iters, config.ls_c1, config.ls_alpha_min, config.fd_eps_rel}),
      gmres_max_iters_(config.gmres_max_iters), gmres_restart_(config.gmres_restart),
      linear_tol_(config.linear_tol), use_preconditioner_(config.use_preconditioner) {}

NewtonLinearSolveResult ImplicitEulerJFNKTimeIntegrator::solve_newton_direction(
    const std::vector<double>& u_flat, const StateVector& u_state,
    const std::vector<double>& u_n_flat, const std::vector<double>& dt, int n_elem, int n_basis,
    int n_vars, const std::vector<double>& G, const ResidualContext& ctx,
    NewtonScratch& scratch) const {
    const int n_dofs = n_elem * n_basis * n_vars;
    const int n_local = n_basis * n_vars;
    auto map = make_serial_map(n_dofs);

    NewtonLinearSolveResult result;
    {
        DGFEM_SCOPED_TIMER("jfnk_linear_solve");
        auto J_op = Teuchos::rcp(new JFNKOperator(map, u_flat, u_state, u_n_flat, dt, n_elem,
                                                  n_basis, n_vars, G, ctx, scratch));

        auto rhs_vec = Teuchos::rcp(new TpetraMultiVector(map, 1));
        {
            auto view = rhs_vec->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (int i = 0; i < n_dofs; ++i) {
                view(i, 0) = -G[i];
            }
        }
        auto delta_vec = Teuchos::rcp(new TpetraMultiVector(map, 1));
        delta_vec->putScalar(0.0);

        using LinearProblem = Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        using SolverManager =
            Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator>;

        auto problem = Teuchos::rcp(new LinearProblem(J_op, delta_vec, rhs_vec));

        // Block-Jacobi preconditioner (Ifpack2), one dense n_local x n_local block per mesh
        // element, built from the cheap distance-1-colored approximate diagonal Jacobian above --
        // needs element_adjacency (unavailable for synthetic/unit-test ResidualContexts, which
        // fall back to plain unpreconditioned GMRES, same as the colored integrator's own
        // uncolored fallback).
        Teuchos::RCP<Ifpack2::BlockRelaxation<TpetraRowMatrix>> precond;
        if (use_preconditioner_ && static_cast<int>(ctx.element_adjacency.size()) == n_elem) {
            DGFEM_SCOPED_TIMER("jfnk_preconditioner_assembly");
            Teuchos::RCP<const TpetraRowMatrix> block_matrix = assemble_block_diagonal_jacobian(
                u_flat, u_state, u_n_flat, dt, n_elem, n_basis, n_vars, G, ctx.element_adjacency,
                ctx, base_config_.fd_eps_rel, scratch, map);

            precond = Teuchos::rcp(new Ifpack2::BlockRelaxation<TpetraRowMatrix>(block_matrix));
            Teuchos::ArrayRCP<int> partition_map(n_dofs);
            for (int e = 0; e < n_elem; ++e) {
                for (int local = 0; local < n_local; ++local) {
                    partition_map[e * n_local + local] = e;
                }
            }
            Teuchos::ParameterList precond_params;
            precond_params.set("partitioner: type", "user");
            precond_params.set("partitioner: map", partition_map);
            precond_params.set("partitioner: local parts", n_elem);
            precond_params.set("relaxation: type", "Jacobi");
            precond_params.set("relaxation: container", "Dense");
            precond_params.set("relaxation: sweeps", 1);
            precond->setParameters(precond_params);
            precond->initialize();
            precond->compute();

            problem->setRightPrec(precond);
        }

        if (!problem->setProblem()) {
            throw std::runtime_error(
                "ImplicitEulerJFNKTimeIntegrator: Belos::LinearProblem::setProblem() failed");
        }

        auto params = Teuchos::rcp(new Teuchos::ParameterList());
        params->set("Maximum Iterations", gmres_max_iters_);
        params->set("Num Blocks", gmres_restart_);
        params->set("Convergence Tolerance", linear_tol_);

        SolverManager solver(problem, params);
        try {
            solver.solve();  // ReturnType (Converged/Unconverged) intentionally not checked as a
                             // hard failure here: an unconverged GMRES still returns its best
                             // iterate, and the OUTER Armijo line search (ImplicitEulerNewtonBase
                             // ::step()) is the real safety net -- it will simply reject a bad
                             // direction and shrink alpha, exactly as it already does for a noisy
                             // colored-Jacobian column. Surfacing this as a hard throw would turn
                             // an ordinary "GMRES needed a few extra iterations" into a fatal
                             // error instead of letting the existing globalization handle it.
        } catch (const std::exception& e) {
            throw std::runtime_error(
                std::string("ImplicitEulerJFNKTimeIntegrator: GMRES solve failed: ") + e.what());
        }

        result.krylov_iters = solver.getNumIters();
        result.final_linear_residual = solver.achievedTol();

        result.delta_flat.resize(n_dofs);
        auto view = delta_vec->getLocalViewHost(Tpetra::Access::ReadOnly);
        for (int j = 0; j < n_dofs; ++j) {
            result.delta_flat[j] = view(j, 0);
        }
    }
    return result;
}

}  // namespace dgfem
