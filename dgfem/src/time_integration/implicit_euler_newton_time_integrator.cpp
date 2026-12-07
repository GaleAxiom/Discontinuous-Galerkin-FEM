#include "dgfem/time_integration/implicit_euler_newton_time_integrator.hpp"

#include "dgfem/profiling.hpp"
#include "dgfem/time_integration/colored_fd_jacobian.hpp"
#include "dgfem/trilinos_types.hpp"

#include <Amesos2.hpp>
#include <cmath>

#include <algorithm>
#include <map>
#include <stdexcept>
#include <vector>

namespace dgfem {

using namespace newton_detail;

namespace {

// Brute-force (uncolored) feasibility-aware finite-difference Jacobian of G: one full residual
// evaluation per DOF, O(n_dofs) evaluations total. Always correct; used whenever the caller
// doesn't supply element_adjacency (e.g. synthetic/unit-test ResidualContexts with no mesh).
std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>>
assemble_jacobian_rows_uncolored(const std::vector<double>& u_flat, const StateVector& u_state,
                                 const std::vector<double>& u_n_flat, const std::vector<double>& dt,
                                 int n_elem, int n_basis, int n_vars, const std::vector<double>& G,
                                 const ResidualContext& ctx, double fd_eps_rel, double jac_drop_tol,
                                 NewtonScratch& scratch) {
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
    const int n_dofs = n_elem * n_basis * n_vars;
    for (int j = 0; j < n_dofs; ++j) {
        const double base_val = u_flat[j];
        double eps = fd_eps_rel * std::max(std::abs(base_val), 1.0);
        const FeasibleEps fe =
            choose_feasible_eps(u_state, n_elem, n_basis, n_vars, j, eps, ctx.max_physical_step,
                                scratch, ctx.max_physical_step_element);

        if (!fe.central) {
            std::vector<double> u_pert_flat = u_flat;
            u_pert_flat[j] += fe.eps_fwd;
            std::vector<double> G_pert = compute_G(u_pert_flat, u_n_flat, dt, n_elem, n_basis,
                                                   n_vars, ctx.rhs_func, scratch);
            for (int i = 0; i < n_dofs; ++i) {
                const double val = (G_pert[i] - G[i]) / fe.eps_fwd;
                if (std::abs(val) > jac_drop_tol) {
                    rows[i][j] = val;
                }
            }
        } else {
            std::vector<double> u_fwd_flat = u_flat;
            u_fwd_flat[j] += fe.eps_fwd;
            std::vector<double> u_bwd_flat = u_flat;
            u_bwd_flat[j] += fe.eps_bwd;
            std::vector<double> G_fwd =
                compute_G(u_fwd_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func, scratch);
            std::vector<double> G_bwd =
                compute_G(u_bwd_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func, scratch);
            const double denom = fe.eps_fwd - fe.eps_bwd;
            for (int i = 0; i < n_dofs; ++i) {
                const double val = (G_fwd[i] - G_bwd[i]) / denom;
                if (std::abs(val) > jac_drop_tol) {
                    rows[i][j] = val;
                }
            }
        }
    }
    return rows;
}

}  // namespace

ImplicitEulerNewtonTimeIntegrator::ImplicitEulerNewtonTimeIntegrator(Config config)
    : ImplicitEulerNewtonBase(NewtonBaseConfig{
          config.newton_tol_rel, config.newton_tol_abs, config.jacobian_noise_floor_rel,
          config.max_newton_iters, config.ls_c1, config.ls_alpha_min, config.fd_eps_rel}),
      jac_drop_tol_(config.jac_drop_tol) {}

NewtonLinearSolveResult ImplicitEulerNewtonTimeIntegrator::solve_newton_direction(
    const std::vector<double>& u_flat, const StateVector& u_state,
    const std::vector<double>& u_n_flat, const std::vector<double>& dt, int n_elem, int n_basis,
    int n_vars, const std::vector<double>& G, const ResidualContext& ctx,
    NewtonScratch& scratch) const {
    const int n_dofs = n_elem * n_basis * n_vars;

    // Feasibility-aware finite-difference Jacobian of G -- graph-colored (see
    // ResidualContext::element_adjacency) whenever the solver supplies element adjacency, cutting
    // the number of full residual evaluations from O(n_dofs) down to O(n_basis*n_vars*n_colors);
    // falls back to the uncolored one-DOF-at-a-time path otherwise (always correct, just slower --
    // used by synthetic/unit-test ResidualContexts with no mesh).
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
    {
        DGFEM_SCOPED_TIMER("newton_jacobian_assembly");
        if (static_cast<int>(ctx.element_adjacency.size()) == n_elem) {
            const ElementColoring coloring = make_distance2_coloring(ctx.element_adjacency);
            ElementBlockJacobian jacobian(ctx.element_adjacency, n_basis, n_vars);
            const FlatResidualFunction residual = [&](const std::vector<double>& probe) {
                return compute_G(probe, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func,
                                 scratch);
            };
            assemble_colored_fd_jacobian(
                u_flat, u_state, G, residual, coloring, ctx.element_adjacency,
                ctx.max_physical_step,
                FDJacobianOptions{base_config_.fd_eps_rel, {}, ctx.max_physical_step_element},
                scratch, jacobian);
            rows = jacobian.to_rows(jac_drop_tol_);
        } else {
            rows = assemble_jacobian_rows_uncolored(u_flat, u_state, u_n_flat, dt, n_elem, n_basis,
                                                    n_vars, G, ctx, base_config_.fd_eps_rel,
                                                    jac_drop_tol_, scratch);
        }
    }

    auto map = make_serial_map(n_dofs);
    Teuchos::RCP<TpetraCrsMatrix> J_sparse;
    Teuchos::RCP<TpetraMultiVector> rhs_vec, delta_vec;
    {
        DGFEM_SCOPED_TIMER("newton_sparse_matrix_build");
        std::vector<size_t> num_entries_per_row(n_dofs, 0);
        for (const auto& [row, cols] : rows) {
            num_entries_per_row[row] = cols.size();
        }
        J_sparse = Teuchos::rcp(
            new TpetraCrsMatrix(map, Teuchos::ArrayView<const size_t>(num_entries_per_row)));
        for (const auto& [row, cols] : rows) {
            std::vector<TpetraGlobalOrdinal> col_ids;
            std::vector<TpetraScalar> values;
            col_ids.reserve(cols.size());
            values.reserve(cols.size());
            for (const auto& [col, value] : cols) {
                col_ids.push_back(col);
                values.push_back(value);
            }
            J_sparse->insertGlobalValues(row, col_ids, values);
        }
        J_sparse->fillComplete();

        rhs_vec = Teuchos::rcp(new TpetraMultiVector(map, 1));
        {
            auto view = rhs_vec->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (int i = 0; i < n_dofs; ++i) {
                view(i, 0) = -G[i];
            }
        }
        delta_vec = Teuchos::rcp(new TpetraMultiVector(map, 1));
        delta_vec->putScalar(0.0);
    }

    {
        DGFEM_SCOPED_TIMER("newton_linear_solve");
        auto solver = Amesos2::create<TpetraCrsMatrix, TpetraMultiVector>("klu2", J_sparse,
                                                                          delta_vec, rhs_vec);
        try {
            solver->symbolicFactorization().numericFactorization().solve();
        } catch (const std::exception& e) {
            throw std::runtime_error(
                std::string("ImplicitEulerNewtonTimeIntegrator: linear solve failed: ") + e.what());
        }
    }

    NewtonLinearSolveResult result;
    result.delta_flat.resize(n_dofs);
    {
        auto view = delta_vec->getLocalViewHost(Tpetra::Access::ReadOnly);
        for (int j = 0; j < n_dofs; ++j) {
            result.delta_flat[j] = view(j, 0);
        }
    }
    result.final_linear_residual = 0.0;  // Amesos2 klu2 is direct -- no iterative residual.
    result.krylov_iters = 0;
    return result;
}

}  // namespace dgfem
