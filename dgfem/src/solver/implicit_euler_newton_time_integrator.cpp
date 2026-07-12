#include "dgfem/solver/implicit_euler_newton_time_integrator.hpp"

#include "dgfem/solver/trilinos_types.hpp"

#include <Amesos2.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace dgfem {

namespace {

using StateVector = std::vector<DView2>;

// Flatten/unflatten convention: global_dof = (e*n_basis + i)*n_vars + v -- deliberately NOT
// DGAssembler::get_dof_indices's single-variable convention (confirmed unusable for the coupled
// layout: it ignores var_id entirely).
std::vector<double> flatten(const StateVector& u, int n_basis, int n_vars) {
    std::vector<double> flat(u.size() * n_basis * n_vars);
    for (size_t e = 0; e < u.size(); ++e) {
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                flat[(e * n_basis + i) * n_vars + v] = u[e](i, v);
            }
        }
    }
    return flat;
}

StateVector unflatten(const std::vector<double>& flat, int n_elem, int n_basis, int n_vars) {
    StateVector u(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        DView2 coeffs("newton_state", n_basis, n_vars);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                coeffs(i, v) = flat[(static_cast<size_t>(e) * n_basis + i) * n_vars + v];
            }
        }
        u[e] = coeffs;
    }
    return u;
}

// A StateVector that is all-zero except a single global DOF set to `value` -- used both to probe
// feasibility (via ctx.max_physical_step) and as the actual FD perturbation once a feasible
// (sign, magnitude) pair is chosen.
StateVector make_unit_delta(int n_elem, int n_basis, int n_vars, int global_dof, double value) {
    std::vector<double> flat(static_cast<size_t>(n_elem) * n_basis * n_vars, 0.0);
    flat[global_dof] = value;
    return unflatten(flat, n_elem, n_basis, n_vars);
}

double l2_norm(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) {
        s += x * x;
    }
    return std::sqrt(s);
}

// G(u) = (u - u_n)/dt - L(u), flattened. dt is per-element; every DOF within an element shares
// its element's dt (matching local time-stepping's convention everywhere else in this codebase).
std::vector<double> compute_G(const std::vector<double>& u_flat,
                              const std::vector<double>& u_n_flat, const std::vector<double>& dt,
                              int n_elem, int n_basis, int n_vars,
                              const std::function<StateVector(const StateVector&)>& rhs_func) {
    StateVector u_state = unflatten(u_flat, n_elem, n_basis, n_vars);
    std::vector<double> L_flat = flatten(rhs_func(u_state), n_basis, n_vars);

    std::vector<double> G(u_flat.size());
    for (int e = 0; e < n_elem; ++e) {
        const double inv_dt = 1.0 / dt[e];
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                G[j] = (u_flat[j] - u_n_flat[j]) * inv_dt - L_flat[j];
            }
        }
    }
    return G;
}

// Feasibility-aware perturbation for FD-probing DOF j (see the header's doc comment for why this
// matters -- an epsilon-sized perturbation of a near-zero-bounded variable, e.g. Spalart-
// Allmaras's nu_tilde at the wall, can otherwise push the probed state unphysical and corrupt
// that Jacobian column). Tries +eps first; if ctx.max_physical_step says that's not fully
// feasible, tries -eps; if neither is fully feasible, shrinks toward whichever direction had the
// larger feasible fraction. ctx.max_physical_step == nullptr means "no feasibility predicate
// available" -- falls back to the plain +eps perturbation (matching pre-realizability-aware
// behavior).
double choose_feasible_eps(const StateVector& u_state, int n_elem, int n_basis, int n_vars,
                          int global_dof, double eps,
                          const std::function<double(const StateVector&, const StateVector&)>&
                              max_physical_step) {
    if (!max_physical_step) {
        return eps;
    }
    constexpr double kFeasibleEnough = 1.0 - 1e-9;

    StateVector delta_plus = make_unit_delta(n_elem, n_basis, n_vars, global_dof, eps);
    const double alpha_plus = max_physical_step(u_state, delta_plus);
    if (alpha_plus >= kFeasibleEnough) {
        return eps;
    }

    StateVector delta_minus = make_unit_delta(n_elem, n_basis, n_vars, global_dof, -eps);
    const double alpha_minus = max_physical_step(u_state, delta_minus);
    if (alpha_minus >= kFeasibleEnough) {
        return -eps;
    }

    // Neither direction is fully feasible at the full eps -- shrink toward whichever had the
    // larger feasible fraction, landing safely inside the feasible region (0.99x margin).
    if (alpha_plus >= alpha_minus) {
        return eps * alpha_plus * 0.99;
    }
    return -eps * alpha_minus * 0.99;
}

// Greedy distance-2 coloring of the element adjacency graph: two elements sharing a color are
// guaranteed to be neither the same element, nor face-neighbors, nor share a common
// face-neighbor. This is exactly the condition needed to perturb the same local (basis, var)
// DOF simultaneously across every element of one color and still unambiguously attribute each
// changed residual row back to a single perturbed element -- since (per
// ResidualContext::element_adjacency's doc comment) a residual row only ever depends on its own
// element and that element's direct face-neighbors, distance-2 separation between two
// same-colored elements means no row can depend on both.
std::vector<int> compute_distance2_coloring(const std::vector<std::vector<int>>& adjacency) {
    const int n = static_cast<int>(adjacency.size());
    std::vector<int> color(n, -1);
    for (int e = 0; e < n; ++e) {
        std::set<int> forbidden;
        for (int nbr : adjacency[e]) {
            if (nbr < 0 || nbr >= n) {
                continue;
            }
            if (color[nbr] >= 0) {
                forbidden.insert(color[nbr]);
            }
            for (int nbr2 : adjacency[nbr]) {
                if (nbr2 >= 0 && nbr2 < n && color[nbr2] >= 0) {
                    forbidden.insert(color[nbr2]);
                }
            }
        }
        int c = 0;
        while (forbidden.count(c) > 0) {
            ++c;
        }
        color[e] = c;
    }
    return color;
}

// Brute-force (uncolored) feasibility-aware finite-difference Jacobian of G: one full residual
// evaluation per DOF, O(n_dofs) evaluations total. Always correct; used whenever the caller
// doesn't supply element_adjacency (e.g. synthetic/unit-test ResidualContexts with no mesh).
std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>>
assemble_jacobian_rows_uncolored(const std::vector<double>& u_flat, const StateVector& u_state,
                                 const std::vector<double>& u_n_flat,
                                 const std::vector<double>& dt, int n_elem, int n_basis,
                                 int n_vars, const std::vector<double>& G,
                                 const ResidualContext& ctx, double fd_eps_rel,
                                 double jac_drop_tol) {
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
    const int n_dofs = n_elem * n_basis * n_vars;
    for (int j = 0; j < n_dofs; ++j) {
        const double base_val = u_flat[j];
        double eps = fd_eps_rel * std::max(std::abs(base_val), 1.0);
        eps = choose_feasible_eps(u_state, n_elem, n_basis, n_vars, j, eps, ctx.max_physical_step);

        std::vector<double> u_pert_flat = u_flat;
        u_pert_flat[j] += eps;
        std::vector<double> G_pert =
            compute_G(u_pert_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func);

        for (int i = 0; i < n_dofs; ++i) {
            const double val = (G_pert[i] - G[i]) / eps;
            if (std::abs(val) > jac_drop_tol) {
                rows[i][j] = val;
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
std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>>
assemble_jacobian_rows_colored(const std::vector<double>& u_flat, const StateVector& u_state,
                               const std::vector<double>& u_n_flat, const std::vector<double>& dt,
                               int n_elem, int n_basis, int n_vars, const std::vector<double>& G,
                               const std::vector<std::vector<int>>& adjacency,
                               const std::vector<int>& color, int num_colors,
                               const ResidualContext& ctx, double fd_eps_rel,
                               double jac_drop_tol) {
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;

    std::vector<std::vector<int>> groups(num_colors);
    for (int e = 0; e < n_elem; ++e) {
        groups[color[e]].push_back(e);
    }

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
                    eps = choose_feasible_eps(u_state, n_elem, n_basis, n_vars,
                                              static_cast<int>(j), eps, ctx.max_physical_step);
                    eps_of_elem[e] = eps;
                    u_pert_flat[j] += eps;
                }

                std::vector<double> G_pert =
                    compute_G(u_pert_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func);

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
    return rows;
}

}  // namespace

ImplicitEulerNewtonTimeIntegrator::ImplicitEulerNewtonTimeIntegrator(Config config)
    : config_(config) {}

std::vector<DView2> ImplicitEulerNewtonTimeIntegrator::step(const std::vector<DView2>& u_n,
                                                            const std::vector<double>& dt,
                                                            const ResidualContext& ctx) const {
    if (u_n.empty()) {
        return u_n;
    }
    const int n_elem = static_cast<int>(u_n.size());
    const int n_basis = static_cast<int>(u_n[0].extent(0));
    const int n_vars = static_cast<int>(u_n[0].extent(1));
    const int n_dofs = n_elem * n_basis * n_vars;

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
    const double tol = std::max(config_.newton_tol_abs, config_.newton_tol_rel * G0_norm);

    auto map = make_serial_map(n_dofs);

    StepDiagnostics diag;
    diag.min_line_search_alpha = 1.0;

    int newton_iter = 0;
    bool line_search_failed = false;
    for (; newton_iter < config_.max_newton_iters; ++newton_iter) {
        const double G_norm = l2_norm(G);
        if (G_norm < tol) {
            diag.converged = true;
            break;
        }

        // Feasibility-aware finite-difference Jacobian of G -- graph-colored (see
        // ResidualContext::element_adjacency) whenever the solver supplies element adjacency,
        // cutting the number of full residual evaluations from O(n_dofs) down to
        // O(n_basis*n_vars*n_colors); falls back to the uncolored one-DOF-at-a-time path
        // otherwise (always correct, just slower -- used by synthetic/unit-test
        // ResidualContexts with no mesh).
        StateVector u_state = unflatten(u_flat, n_elem, n_basis, n_vars);
        std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
        if (static_cast<int>(ctx.element_adjacency.size()) == n_elem) {
            std::vector<int> color = compute_distance2_coloring(ctx.element_adjacency);
            int num_colors = 0;
            for (int c : color) {
                num_colors = std::max(num_colors, c + 1);
            }
            rows = assemble_jacobian_rows_colored(u_flat, u_state, u_n_flat, dt, n_elem, n_basis,
                                                  n_vars, G, ctx.element_adjacency, color,
                                                  num_colors, ctx, config_.fd_eps_rel,
                                                  config_.jac_drop_tol);
        } else {
            rows = assemble_jacobian_rows_uncolored(u_flat, u_state, u_n_flat, dt, n_elem,
                                                     n_basis, n_vars, G, ctx, config_.fd_eps_rel,
                                                     config_.jac_drop_tol);
        }

        std::vector<size_t> num_entries_per_row(n_dofs, 0);
        for (const auto& [row, cols] : rows) {
            num_entries_per_row[row] = cols.size();
        }
        auto J_sparse = Teuchos::rcp(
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

        auto rhs_vec = Teuchos::rcp(new TpetraMultiVector(map, 1));
        {
            auto view = rhs_vec->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (int i = 0; i < n_dofs; ++i) {
                view(i, 0) = -G[i];
            }
        }
        auto delta_vec = Teuchos::rcp(new TpetraMultiVector(map, 1));
        delta_vec->putScalar(0.0);

        auto solver = Amesos2::create<TpetraCrsMatrix, TpetraMultiVector>("klu2", J_sparse,
                                                                         delta_vec, rhs_vec);
        try {
            solver->symbolicFactorization().numericFactorization().solve();
        } catch (const std::exception& e) {
            throw std::runtime_error(
                std::string("ImplicitEulerNewtonTimeIntegrator: linear solve failed: ") +
                e.what());
        }
        diag.final_linear_residual = 0.0;  // Amesos2 klu2 is direct -- no iterative residual.

        std::vector<double> delta_flat(n_dofs);
        {
            auto view = delta_vec->getLocalViewHost(Tpetra::Access::ReadOnly);
            for (int j = 0; j < n_dofs; ++j) {
                delta_flat[j] = view(j, 0);
            }
        }
        StateVector delta_state = unflatten(delta_flat, n_elem, n_basis, n_vars);

        // Backtracking Armijo line search, bounded above by the realizability limiter.
        double alpha_max = ctx.max_physical_step ? ctx.max_physical_step(u_state, delta_state)
                                                 : 1.0;
        alpha_max = std::clamp(alpha_max, 0.0, 1.0);

        const double phi0 = 0.5 * G_norm * G_norm;
        double alpha = alpha_max;
        bool accepted = false;
        std::vector<double> u_trial_flat, G_trial;
        while (alpha >= config_.ls_alpha_min) {
            u_trial_flat = u_flat;
            for (int j = 0; j < n_dofs; ++j) {
                u_trial_flat[j] += alpha * delta_flat[j];
            }
            G_trial = compute_G(u_trial_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func);
            const double phi_trial = 0.5 * l2_norm(G_trial) * l2_norm(G_trial);
            if (phi_trial <= (1.0 - config_.ls_c1 * alpha) * phi0) {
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
            G = compute_G(u_flat, u_n_flat, dt, n_elem, n_basis, n_vars, ctx.rhs_func);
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
