#include "dgfem/time_integration/implicit_euler_newton_time_integrator.hpp"

#include "dgfem/profiling.hpp"
#include "dgfem/trilinos_types.hpp"

#include <Amesos2.hpp>
#include <cmath>

#include <algorithm>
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

// Reusable-buffer variant of unflatten: overwrites `out` in place, only (re)allocating a given
// element's Kokkos::View if its extents don't already match (mirrors CompressibleDGSolverBase::
// assemble_euler_residual's resize-if-mismatched pattern, dgfem/src/solver/assembler.cpp -- the
// only "reuse if same shape" precedent in dgfem/src/solver/). Every entry is fully overwritten on
// every call (never accumulated into), so -- unlike that precedent -- no Kokkos::deep_copy-zero
// step is needed here; a plain assignment is correct and even cheaper. Exists because unflatten()
// gets called ~60-1600+ times per Newton iteration in the hot FD-Jacobian path, and a fresh
// n_elem-element Kokkos::View allocation every single call is measurable overhead at that rate.
void unflatten_into(const std::vector<double>& flat, int n_elem, int n_basis, int n_vars,
                    StateVector& out) {
    if (static_cast<int>(out.size()) != n_elem) {
        out.assign(n_elem, DView2());
    }
    for (int e = 0; e < n_elem; ++e) {
        if (static_cast<int>(out[e].extent(0)) != n_basis ||
            static_cast<int>(out[e].extent(1)) != n_vars) {
            out[e] = DView2("newton_state", n_basis, n_vars);
        }
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                out[e](i, v) = flat[(static_cast<size_t>(e) * n_basis + i) * n_vars + v];
            }
        }
    }
}

// A StateVector that is all-zero except a single global DOF set to `value` -- used both to probe
// feasibility (via ctx.max_physical_step) and as the actual FD perturbation once a feasible
// (sign, magnitude) pair is chosen.
StateVector make_unit_delta(int n_elem, int n_basis, int n_vars, int global_dof, double value) {
    std::vector<double> flat(static_cast<size_t>(n_elem) * n_basis * n_vars, 0.0);
    flat[global_dof] = value;
    return unflatten(flat, n_elem, n_basis, n_vars);
}

// Reusable-buffer variant: sets `buf` (a persistent all-zero StateVector, (re)allocated to
// n_elem/n_basis/n_vars on first use or if the shape changed, tracked via `last_dof`) to all-zero
// except `global_dof`=`value`. Zeros only the PREVIOUSLY touched entry (O(1)) instead of the
// whole buffer, then sets the new one (O(1)) -- cuts choose_feasible_eps's per-probe cost from
// O(n_elem*n_basis*n_vars) (a fresh mostly-zero StateVector every call, ~1600+ calls/Jacobian) to
// O(1). Kokkos::View default-zero-initializes on construction (same assumption existing code
// already relies on, e.g. accumulate-via-+= scratch views elsewhere in this codebase), so a freshly
// (re)allocated buffer starts correctly zeroed.
void set_unit_delta_into(int n_elem, int n_basis, int n_vars, int global_dof, double value,
                         StateVector& buf, int& last_dof) {
    const int n_local = n_basis * n_vars;
    if (static_cast<int>(buf.size()) != n_elem) {
        buf.assign(n_elem, DView2());
        for (int e = 0; e < n_elem; ++e) {
            buf[e] = DView2("newton_delta", n_basis, n_vars);
        }
        last_dof = -1;
    }
    if (last_dof >= 0 && last_dof != global_dof) {
        const int e_old = last_dof / n_local;
        const int local_old = last_dof % n_local;
        buf[e_old](local_old / n_vars, local_old % n_vars) = 0.0;
    }
    const int e_new = global_dof / n_local;
    const int local_new = global_dof % n_local;
    buf[e_new](local_new / n_vars, local_new % n_vars) = value;
    last_dof = global_dof;
}

double l2_norm(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) {
        s += x * x;
    }
    return std::sqrt(s);
}

// Bundles the per-step() scratch buffers threaded through the hot FD-Jacobian path, so
// compute_G/choose_feasible_eps/assemble_jacobian_rows_* don't need 3 separate reference
// parameters each. References into ImplicitEulerNewtonTimeIntegrator's mutable scratch members
// (see the header) -- constructed fresh (cheaply, it's just 3 references) at the top of each
// step() call.
struct NewtonScratch {
    StateVector& pert_state;   // reused by compute_G's internal unflatten_into
    StateVector& delta_state;  // reused by choose_feasible_eps's feasibility probes
    int& last_delta_dof;
};

// G(u) = (u - u_n)/dt - L(u), flattened. dt is per-element; every DOF within an element shares
// its element's dt (matching local time-stepping's convention everywhere else in this codebase).
// Uses scratch.pert_state as compute_G's own internal unflatten target -- safe to share across
// every compute_G call site within one Newton iteration since each call fully consumes it (reads
// it via rhs_func, which returns a fresh independent result) before returning; nothing ever holds
// a reference into it across two compute_G calls.
std::vector<double> compute_G(const std::vector<double>& u_flat,
                              const std::vector<double>& u_n_flat, const std::vector<double>& dt,
                              int n_elem, int n_basis, int n_vars,
                              const std::function<StateVector(const StateVector&)>& rhs_func,
                              NewtonScratch& scratch) {
    unflatten_into(u_flat, n_elem, n_basis, n_vars, scratch.pert_state);
    std::vector<double> L_flat = flatten(rhs_func(scratch.pert_state), n_basis, n_vars);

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

// A one-sided perturbation (eps_fwd used alone, eps_bwd==0, central==false) OR, when neither pure
// one-sided direction is feasible, both feasible-extent perturbations for a generalized central
// difference (central==true; the caller must probe both and combine via
// (G(u+eps_fwd)-G(u+eps_bwd))/(eps_fwd-eps_bwd)).
struct FeasibleEps {
    double eps_fwd = 0.0;
    double eps_bwd = 0.0;
    bool central = false;
};

// Feasibility-aware perturbation for FD-probing DOF j (see the header's doc comment for why this
// matters -- an epsilon-sized perturbation of a near-zero-bounded variable, e.g. Spalart-
// Allmaras's nu_tilde at the wall, can otherwise push the probed state unphysical and corrupt
// that Jacobian column). Tries +eps first; if ctx.max_physical_step says that's not fully
// feasible, tries -eps; if NEITHER pure direction is feasible, a hard one-sided boundary is
// nearby (e.g. SA's nu_tilde=0 wall BC) -- rather than shrinking to whichever side has more room
// and discarding the other side's information (the old behavior, which also suffers round-off
// blowup once the shrunk eps gets very small), use the FULL feasible extent on BOTH sides and
// signal the caller to central-difference across them: more accurate (O(eps^2) truncation, not
// O(eps)) and uses all the feasibility information available. ctx.max_physical_step == nullptr
// means "no feasibility predicate available" -- falls back to the plain +eps perturbation
// (matching pre-realizability-aware behavior).
FeasibleEps choose_feasible_eps(
    const StateVector& u_state, int n_elem, int n_basis, int n_vars, int global_dof, double eps,
    const std::function<double(const StateVector&, const StateVector&)>& max_physical_step,
    NewtonScratch& scratch) {
    if (!max_physical_step) {
        return {eps, 0.0, false};
    }
    constexpr double kFeasibleEnough = 1.0 - 1e-9;

    set_unit_delta_into(n_elem, n_basis, n_vars, global_dof, eps, scratch.delta_state,
                        scratch.last_delta_dof);
    const double alpha_plus = max_physical_step(u_state, scratch.delta_state);
    if (alpha_plus >= kFeasibleEnough) {
        return {eps, 0.0, false};
    }

    set_unit_delta_into(n_elem, n_basis, n_vars, global_dof, -eps, scratch.delta_state,
                        scratch.last_delta_dof);
    const double alpha_minus = max_physical_step(u_state, scratch.delta_state);
    if (alpha_minus >= kFeasibleEnough) {
        return {-eps, 0.0, false};
    }

    return {eps * alpha_plus * 0.99, -eps * alpha_minus * 0.99, true};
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
        const FeasibleEps fe =
            choose_feasible_eps(u_state, n_elem, n_basis, n_vars, static_cast<int>(j), eps,
                                ctx.max_physical_step, scratch);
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
    // conditioned -- see Config::jacobian_noise_floor_rel's doc comment.
    const double tol =
        std::max({config_.newton_tol_abs, config_.jacobian_noise_floor_rel * g0_norm_reference_,
                  config_.newton_tol_rel * G0_norm});
    g0_norm_reference_ = std::max(g0_norm_reference_, G0_norm);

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
        // ResidualContexts with no mesh). u_state must stay valid/unmodified for the whole
        // Jacobian assembly below (read many times via choose_feasible_eps/max_physical_step) --
        // reuses scratch_u_state_, a buffer DISTINCT from scratch.pert_state/scratch.delta_state
        // (which get overwritten many times during that same assembly) to avoid aliasing it.
        unflatten_into(u_flat, n_elem, n_basis, n_vars, scratch_u_state_);
        const StateVector& u_state = scratch_u_state_;
        std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
        {
            DGFEM_SCOPED_TIMER("newton_jacobian_assembly");
            if (static_cast<int>(ctx.element_adjacency.size()) == n_elem) {
                std::vector<int> color = compute_distance2_coloring(ctx.element_adjacency);
                int num_colors = 0;
                for (int c : color) {
                    num_colors = std::max(num_colors, c + 1);
                }
                rows = assemble_jacobian_rows_colored(
                    u_flat, u_state, u_n_flat, dt, n_elem, n_basis, n_vars, G,
                    ctx.element_adjacency, color, num_colors, ctx, config_.fd_eps_rel,
                    config_.jac_drop_tol, scratch);
            } else {
                rows = assemble_jacobian_rows_uncolored(u_flat, u_state, u_n_flat, dt, n_elem,
                                                        n_basis, n_vars, G, ctx,
                                                        config_.fd_eps_rel, config_.jac_drop_tol,
                                                        scratch);
            }
        }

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
        double alpha_max =
            ctx.max_physical_step ? ctx.max_physical_step(u_state, delta_state) : 1.0;
        alpha_max = std::clamp(alpha_max, 0.0, 1.0);

        const double phi0 = 0.5 * G_norm * G_norm;
        double alpha = alpha_max;
        bool accepted = false;
        std::vector<double> u_trial_flat, G_trial;
        {
            DGFEM_SCOPED_TIMER("newton_line_search");
            while (alpha >= config_.ls_alpha_min) {
                u_trial_flat = u_flat;
                for (int j = 0; j < n_dofs; ++j) {
                    u_trial_flat[j] += alpha * delta_flat[j];
                }
                G_trial = compute_G(u_trial_flat, u_n_flat, dt, n_elem, n_basis, n_vars,
                                    ctx.rhs_func, scratch);
                const double phi_trial = 0.5 * l2_norm(G_trial) * l2_norm(G_trial);
                if (phi_trial <= (1.0 - config_.ls_c1 * alpha) * phi0) {
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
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
