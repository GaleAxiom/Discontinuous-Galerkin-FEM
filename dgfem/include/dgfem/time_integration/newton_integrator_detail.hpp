/**
 * @file newton_integrator_detail.hpp
 * @brief Internal implementation detail shared by every backward-Euler-Newton-based
 * TimeIntegrator (ImplicitEulerNewtonTimeIntegrator's colored FD Jacobian + direct solve, and
 * ImplicitEulerJFNKTimeIntegrator's matrix-free Jacobian-vector products + Krylov solve) -- NOT
 * part of the public integrator API surface. Both integrators share the identical G(u)=(u-u_n)/dt
 * -L(u) residual, the identical feasibility-aware finite-difference perturbation logic (see
 * choose_feasible_eps's doc comment), and the identical flatten/unflatten DOF convention; they
 * differ ONLY in how the Newton direction delta = -J^{-1}G is computed from that G, which is
 * exactly the seam ImplicitEulerNewtonBase's solve_newton_direction() hook (implicit_euler_newton_
 * base.hpp) is built around.
 *
 * Every function here is `inline` in a NAMED namespace (not an anonymous one): each including .cpp
 * gets its own compiled copy (anonymous-namespace-style internal linkage would work too, but
 * `inline` documents the intent -- "this is meant to be included and used identically everywhere,
 * not accidentally diverge per translation unit" -- and is required for the ODR once two .cpp
 * files include the same definitions).
 */
#pragma once

#include "dgfem/kokkos_math.hpp"
#include "dgfem/time_integration/time_integrator_base.hpp"

#include <cmath>

#include <functional>
#include <set>
#include <vector>

namespace dgfem::newton_detail {

// Greedy graph coloring of the element adjacency graph at the requested separation distance.
// distance=2: two same-colored elements are guaranteed to be neither the same element, nor
// face-neighbors, nor share a common face-neighbor -- the condition
// ImplicitEulerNewtonTimeIntegrator needs to perturb a DOF simultaneously across a whole color and
// still unambiguously attribute every changed residual ROW (including neighbor-coupling entries)
// back to a single perturbed element (see assemble_jacobian_rows_colored's doc comment).
// distance=1: the weaker condition that no two same-colored elements are direct face-neighbors --
// sufficient (and needs far fewer colors) when the caller only ever reads back each perturbed
// element's OWN residual row and discards neighbor-coupling entries entirely, e.g.
// ImplicitEulerJFNKTimeIntegrator's block-diagonal-only preconditioner assembly, which has no use
// for the off-diagonal (inter-element) Jacobian entries a distance-2 coloring exists to protect.
inline std::vector<int> compute_greedy_coloring(const std::vector<std::vector<int>>& adjacency,
                                                int distance) {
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
            if (distance >= 2) {
                for (int nbr2 : adjacency[nbr]) {
                    if (nbr2 >= 0 && nbr2 < n && color[nbr2] >= 0) {
                        forbidden.insert(color[nbr2]);
                    }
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

using StateVector = std::vector<DView2>;

// Flatten/unflatten convention: global_dof = (e*n_basis + i)*n_vars + v -- deliberately NOT
// DGAssembler::get_dof_indices's single-variable convention (confirmed unusable for the coupled
// layout: it ignores var_id entirely).
inline std::vector<double> flatten(const StateVector& u, int n_basis, int n_vars) {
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

inline StateVector unflatten(const std::vector<double>& flat, int n_elem, int n_basis, int n_vars) {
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
// assemble_euler_residual's resize-if-mismatched pattern). Every entry is fully overwritten on
// every call (never accumulated into), so no Kokkos::deep_copy-zero step is needed here -- a
// plain assignment is correct and even cheaper.
inline void unflatten_into(const std::vector<double>& flat, int n_elem, int n_basis, int n_vars,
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
inline StateVector make_unit_delta(int n_elem, int n_basis, int n_vars, int global_dof,
                                   double value) {
    std::vector<double> flat(static_cast<size_t>(n_elem) * n_basis * n_vars, 0.0);
    flat[global_dof] = value;
    return unflatten(flat, n_elem, n_basis, n_vars);
}

// Reusable-buffer variant: sets `buf` (a persistent all-zero StateVector, (re)allocated to
// n_elem/n_basis/n_vars on first use or if the shape changed, tracked via `last_dof`) to all-zero
// except `global_dof`=`value`. Zeros only the PREVIOUSLY touched entry (O(1)) instead of the
// whole buffer, then sets the new one (O(1)).
inline void set_unit_delta_into(int n_elem, int n_basis, int n_vars, int global_dof, double value,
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

inline double l2_norm(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) {
        s += x * x;
    }
    return std::sqrt(s);
}

// Bundles the per-step() scratch buffers threaded through the hot FD path, so compute_G/
// choose_feasible_eps/the per-integrator Newton-direction solvers don't need 3 separate
// reference parameters each. References into the owning integrator's mutable scratch members
// (ImplicitEulerNewtonBase) -- constructed fresh (cheaply, it's just 3 references) at the top of
// each step() call.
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
inline std::vector<double>
compute_G(const std::vector<double>& u_flat, const std::vector<double>& u_n_flat,
          const std::vector<double>& dt, int n_elem, int n_basis, int n_vars,
          const std::function<StateVector(const StateVector&)>& rhs_func, NewtonScratch& scratch) {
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

// Feasibility-aware perturbation for FD-probing DOF j (see ImplicitEulerNewtonBase's doc comment
// for why this matters -- an epsilon-sized perturbation of a near-zero-bounded variable can
// otherwise push the probed state unphysical and
// corrupt that Jacobian column/matvec). Tries +eps first; if the feasibility predicate says that's
// not fully feasible, tries -eps; if NEITHER pure direction is feasible, a hard one-sided
// boundary is nearby -- rather than shrinking to whichever side has more room and discarding the
// other side's information, use the FULL feasible extent on BOTH sides and signal the caller to
// central-difference across them.
//
// Two predicate forms:
//  - element_step_fraction (OPT-IN, fast path): an element-local predicate, evaluated on the
//    perturbed element only ({u_e}, {delta_e}): O(1) per probe instead of O(n_elem) (the FD
//    Jacobian was O(N^2): ~60-70 % of a PTC step on 4500 elements, W33 profile). Only valid for
//    predicates that are a minimum over elements of an element-local quantity equal to 1 for a
//    zero delta (CompressibleDGSolverBase::compute_max_physical_step, sa_flat_plate's
//    admissible_fraction, SSTCoupledSolver::fd_element_admissible_step) -- the provider guarantees
//    this by setting it.
//  - max_physical_step (full state): evaluated on the full state with the unit delta. Always
//    correct, including predicates that require the full state (SST's validate_state throws
//    unless state.size() == n_elements).
// Neither set means "no feasibility predicate available" -- plain +eps.
inline FeasibleEps choose_feasible_eps(
    const StateVector& u_state, int n_elem, int n_basis, int n_vars, int global_dof, double eps,
    const std::function<double(const StateVector&, const StateVector&)>& max_physical_step,
    NewtonScratch& scratch, const ElementStepFractionFunction& element_step_fraction = nullptr) {
    constexpr double kFeasibleEnough = 1.0 - 1e-9;
    if (element_step_fraction) {
        const int n_local = n_basis * n_vars;
        const int e = global_dof / n_local;
        const int local = global_dof % n_local;
        // Plain thread_local storage + UNMANAGED views (no Kokkos allocation tracking):
        // thread_local Kokkos Views would be destroyed after Kokkos::finalize at exit (abort).
        thread_local std::vector<double> u_buf, d_buf;
        u_buf.assign(static_cast<size_t>(n_local), 0.0);
        d_buf.assign(static_cast<size_t>(n_local), 0.0);
        const DView2 u_one(u_buf.data(), n_basis, n_vars);
        const DView2 d_one(d_buf.data(), n_basis, n_vars);
        // Element copy by hand (no Kokkos::deep_copy: it fences, which deadlocks when this runs
        // inside a parallel_for, as assemble_colored_fd_jacobian's group loop does).
        const DView2& u_e = u_state[static_cast<size_t>(e)];
        for (int b = 0; b < n_basis; ++b) {
            for (int w = 0; w < n_vars; ++w) {
                u_one(b, w) = u_e(b, w);
            }
        }
        d_one(local / n_vars, local % n_vars) = eps;
        const double alpha_plus = element_step_fraction(u_one, d_one);
        if (alpha_plus >= kFeasibleEnough) {
            return {eps, 0.0, false};
        }
        d_one(local / n_vars, local % n_vars) = -eps;
        const double alpha_minus = element_step_fraction(u_one, d_one);
        if (alpha_minus >= kFeasibleEnough) {
            return {-eps, 0.0, false};
        }
        return {eps * alpha_plus * 0.99, -eps * alpha_minus * 0.99, true};
    }
    if (!max_physical_step) {
        return {eps, 0.0, false};
    }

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

}  // namespace dgfem::newton_detail
