#include "dgfem/time_integration/implicit_euler_newton_time_integrator.hpp"

#include "dgfem/profiling.hpp"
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
        const FeasibleEps fe = choose_feasible_eps(u_state, n_elem, n_basis, n_vars, j, eps,
                                                   ctx.max_physical_step, scratch);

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

// Graph-colored feasibility-aware finite-difference Jacobian of G: perturbs the same local
// (basis, var) DOF simultaneously across every element of one distance-2 color, evaluating the
// combined residual once per (basis, var, color) instead of once per DOF -- cutting the number
// of full residual evaluations from O(n_dofs) down to O(n_basis*n_vars*n_colors). Each row's
// change is attributed back to its single responsible perturbed element (guaranteed unique by
// the distance-2 coloring property, see compute_distance2_coloring's doc comment).
std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> assemble_jacobian_rows_colored(
    const std::vector<double>& u_flat, const StateVector& u_state,
    const std::vector<double>& u_n_flat, const std::vector<double>& dt, int n_elem, int n_basis,
    int n_vars, const std::vector<double>& G, const std::vector<std::vector<int>>& adjacency,
    const std::vector<int>& color, int num_colors, const ResidualContext& ctx, double fd_eps_rel,
    double jac_drop_tol, NewtonScratch& scratch) {
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;

    std::vector<std::vector<int>> groups(num_colors);
    for (int e = 0; e < n_elem; ++e) {
        groups[color[e]].push_back(e);
    }

    // DOFs where choose_feasible_eps found neither pure one-sided direction feasible (near a hard
    // boundary, e.g. SA's nu_tilde=0 wall BC). The main colored pass below still fills these in
    // with a one-sided value (using fe.eps_fwd, the group-coloring logic is NOT touched -- lower
    // risk, most elements in a color group are interior/unconstrained anyway); a small correction
    // pass afterward overwrites just these entries with a genuine central-difference probe.
    std::vector<std::tuple<int, int, int>> central_dofs;

    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < n_vars; ++v) {
            for (int c = 0; c < num_colors; ++c) {
                const std::vector<int>& group = groups[c];
                if (group.empty()) {
                    continue;
                }

                std::vector<double> u_pert_flat = u_flat;
                std::vector<double> eps_of_elem(n_elem, 0.0);
                std::vector<char> in_group(n_elem, 0);
                for (int e : group) {
                    in_group[e] = 1;
                    const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                    const double base_val = u_flat[j];
                    double eps = fd_eps_rel * std::max(std::abs(base_val), 1.0);
                    const FeasibleEps fe =
                        choose_feasible_eps(u_state, n_elem, n_basis, n_vars, static_cast<int>(j),
                                            eps, ctx.max_physical_step, scratch);
                    if (fe.central) {
                        central_dofs.emplace_back(e, i, v);
                    }
                    eps_of_elem[e] = fe.eps_fwd;
                    u_pert_flat[j] += fe.eps_fwd;
                }

                std::vector<double> G_pert = compute_G(u_pert_flat, u_n_flat, dt, n_elem, n_basis,
                                                       n_vars, ctx.rhs_func, scratch);

                // Only this color's elements and their direct neighbors can have a changed
                // residual this round (single-hop coupling) -- restrict the attribution scan to
                // exactly those instead of all n_elem elements.
                std::vector<char> visited(n_elem, 0);
                std::vector<int> affected;
                affected.reserve(group.size() * 4);
                for (int e : group) {
                    if (!visited[e]) {
                        visited[e] = 1;
                        affected.push_back(e);
                    }
                    for (int nbr : adjacency[e]) {
                        if (nbr >= 0 && nbr < n_elem && !visited[nbr]) {
                            visited[nbr] = 1;
                            affected.push_back(nbr);
                        }
                    }
                }

                for (int e_row : affected) {
                    int responsible = -1;
                    if (in_group[e_row]) {
                        responsible = e_row;
                    } else {
                        for (int nbr : adjacency[e_row]) {
                            if (nbr >= 0 && nbr < n_elem && in_group[nbr]) {
                                responsible = nbr;
                                break;
                            }
                        }
                    }
                    if (responsible < 0) {
                        continue;
                    }
                    const double eps = eps_of_elem[responsible];
                    const TpetraGlobalOrdinal col_j =
                        (static_cast<TpetraGlobalOrdinal>(responsible) * n_basis + i) * n_vars + v;
                    for (int li = 0; li < n_basis; ++li) {
                        for (int lv = 0; lv < n_vars; ++lv) {
                            const size_t row =
                                (static_cast<size_t>(e_row) * n_basis + li) * n_vars + lv;
                            const double val = (G_pert[row] - G[row]) / eps;
                            if (std::abs(val) > jac_drop_tol) {
                                rows[static_cast<TpetraGlobalOrdinal>(row)][col_j] = val;
                            }
                        }
                    }
                }
            }
        }
    }

    // Correction pass: for each flagged (element, i, v), do a genuine single-element forward+
    // backward probe and OVERWRITE just its Jacobian entries with the central-difference values
    // -- bounded cost (2 residual evals per flagged DOF, expected tiny: bounded by wall-adjacent
    // element count, not the whole mesh).
    for (const auto& [e, i, v] : central_dofs) {
        const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
        const double base_val = u_flat[j];
        double eps = fd_eps_rel * std::max(std::abs(base_val), 1.0);
        const FeasibleEps fe = choose_feasible_eps(u_state, n_elem, n_basis, n_vars,
                                                   static_cast<int>(j), eps, ctx.max_physical_step,
                                                   scratch);
        if (!fe.central) {
            continue;  // u_state/predicate unchanged since the main pass -- shouldn't happen.
        }

        std::vector<double> u_fwd_flat = u_flat;
        u_fwd_flat[j] += fe.eps_fwd;
        std::vector<double> u_bwd_flat = u_flat;
        u_bwd_flat[j] += fe.eps_bwd;
        std::vector<double> G_fwd =
            compute_G(u_fwd_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func, scratch);
        std::vector<double> G_bwd =
            compute_G(u_bwd_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func, scratch);
        const double denom = fe.eps_fwd - fe.eps_bwd;

        const TpetraGlobalOrdinal col_j = static_cast<TpetraGlobalOrdinal>(j);
        std::vector<int> affected_rows{e};
        for (int nbr : adjacency[e]) {
            if (nbr >= 0 && nbr < n_elem) {
                affected_rows.push_back(nbr);
            }
        }
        for (int e_row : affected_rows) {
            for (int li = 0; li < n_basis; ++li) {
                for (int lv = 0; lv < n_vars; ++lv) {
                    const size_t row = (static_cast<size_t>(e_row) * n_basis + li) * n_vars + lv;
                    const double val = (G_fwd[row] - G_bwd[row]) / denom;
                    if (std::abs(val) > jac_drop_tol) {
                        rows[static_cast<TpetraGlobalOrdinal>(row)][col_j] = val;
                    } else if (auto row_it = rows.find(static_cast<TpetraGlobalOrdinal>(row));
                               row_it != rows.end()) {
                        row_it->second.erase(col_j);
                    }
                }
            }
        }
    }

    return rows;
}

}  // namespace

ImplicitEulerNewtonTimeIntegrator::ImplicitEulerNewtonTimeIntegrator(Config config)
    : ImplicitEulerNewtonBase(NewtonBaseConfig{config.newton_tol_rel, config.newton_tol_abs,
                                               config.jacobian_noise_floor_rel,
                                               config.max_newton_iters, config.ls_c1,
                                               config.ls_alpha_min, config.fd_eps_rel}),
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
            std::vector<int> color = compute_greedy_coloring(ctx.element_adjacency, /*distance=*/2);
            int num_colors = 0;
            for (int c : color) {
                num_colors = std::max(num_colors, c + 1);
            }
            rows = assemble_jacobian_rows_colored(u_flat, u_state, u_n_flat, dt, n_elem, n_basis,
                                                  n_vars, G, ctx.element_adjacency, color,
                                                  num_colors, ctx, base_config_.fd_eps_rel,
                                                  jac_drop_tol_, scratch);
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
                std::string("ImplicitEulerNewtonTimeIntegrator: linear solve failed: ") +
                e.what());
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
