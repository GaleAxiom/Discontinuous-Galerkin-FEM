/**
 * @file compressible_solver_diagnostics.cpp
 * @brief CompressibleDGSolverBase's per-state diagnostic queries: local stability rates (for
 * CFL/dt selection), source-term Jacobian diagonal, global max CFL, density range, and the
 * realizability limiter compute_max_physical_step. Split out of compressible_solver_base.cpp
 * by concern -- see that file's header comment; every function here is byte-identical to
 * before the split, just relocated.
 */
#include "dgfem/profiling.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/weak_forms/euler_weak_formulation.hpp"

#include <cmath>

#include <algorithm>
#include <limits>

namespace dgfem {

std::vector<double>
CompressibleDGSolverBase::compute_local_stability_rates(const StateVector& u_coeffs) const {
    int n_elem = mesh_->get_n_elements();
    auto dg_space = mesh_->get_dg_space();
    std::vector<double> rates(n_elem);

    // Not parallelized (unlike the old compute_max_cfl): compute_local_stability_rate calls
    // through the weak-form virtual chain, which isn't currently guaranteed thread-safe/const
    // across all overrides the way the tight numeric loop it replaces was. Called once per RK
    // step (not per RK stage), so the cost is small relative to the residual assembly it's
    // paired with.
    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        DView2 vertices = mesh_->get_element_vertices(elem_id);
        int n_verts = static_cast<int>(vertices.extent(0));

        double h_elem = std::numeric_limits<double>::max();
        for (int i = 0; i < n_verts; ++i) {
            for (int j = i + 1; j < n_verts; ++j) {
                double dist = norm(row2(vertices, i) - row2(vertices, j));
                h_elem = std::min(h_elem, dist);
            }
        }

        const auto& elem_data = mesh_->get_element_data(elem_id);
        rates[elem_id] = weak_form_->compute_local_stability_rate(elem_id, u_coeffs[elem_id],
                                                                  elem_data, dg_space, h_elem);
    }
    return rates;
}

std::vector<DynVec>
CompressibleDGSolverBase::compute_source_jacobian_diag(const StateVector& u_coeffs) const {
    int n_elem = mesh_->get_n_elements();
    auto dg_space = mesh_->get_dg_space();
    std::vector<DynVec> diag;
    diag.reserve(n_elem);
    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);
        diag.push_back(weak_form_->compute_source_jacobian_diag(elem_id, u_coeffs[elem_id],
                                                                elem_data, dg_space));
    }
    return diag;
}

double CompressibleDGSolverBase::compute_max_cfl(const StateVector& u_coeffs, double dt) const {
    // Density/pressure validity check kept as its own fast parallel pass (the old
    // compute_max_cfl's short-circuit-to-infinity behavior on a non-finite/negative state,
    // needed before compute_local_stability_rate's own quadrature-point evaluations would
    // otherwise produce NaN rates silently).
    int n_elem = mesh_->get_n_elements();
    auto dg_space = mesh_->get_dg_space();
    const DView2& phi = dg_space->get_volume_basis_values();
    int n_quad = static_cast<int>(phi.extent(0));
    int invalid_found = 0;

    // Per-thread U_quad scratch, pre-sized SERIALLY: a View allocation/deallocation inside a
    // Kokkos::parallel_reduce body deadlocks under Kokkos::OpenMP (the kernel holds the instance
    // mutex that the View's fence takes).
    PerThreadScratch<DView2> u_quad_scratch;
    if (n_elem > 0) {
        const int n_vars = static_cast<int>(u_coeffs[0].extent(1));
        u_quad_scratch.for_each_slot([&](DView2& s) { reserve_view(s, n_quad, n_vars); });
    }

    Kokkos::parallel_reduce(
        "compute_max_cfl_validity", n_elem,
        [&](const int elem_id, int& local_invalid) {
            const DView2& u_elem = u_coeffs[elem_id];
            DView2& U_quad = u_quad_scratch.local();
            reserve_view(U_quad, n_quad, static_cast<int>(u_elem.extent(1)));
            gemm('N', 'N', 1.0, phi, u_elem, 0.0, U_quad);
            for (int q = 0; q < n_quad; ++q) {
                double rho = U_quad(q, 0);
                double rho_u = U_quad(q, 1);
                double rho_v = U_quad(q, 2);
                double E = U_quad(q, 3);
                if (rho <= 0.0 || !std::isfinite(rho)) {
                    local_invalid = 1;
                    return;
                }
                double p = pressure_from_conserved(rho, rho_u, rho_v, E, gamma_);
                if (p <= 0.0 || !std::isfinite(p)) {
                    local_invalid = 1;
                    return;
                }
            }
        },
        Kokkos::Sum<int, Kokkos::HostSpace>(invalid_found));

    if (invalid_found > 0) {
        return std::numeric_limits<double>::infinity();
    }

    std::vector<double> rates = compute_local_stability_rates(u_coeffs);
    double max_rate = 0.0;
    for (double rate : rates) {
        max_rate = std::max(max_rate, rate);
    }
    return dt * max_rate;
}

std::pair<double, double>
CompressibleDGSolverBase::compute_density_range(const StateVector& u_coeffs) const {
    auto dg_space = mesh_->get_dg_space();
    const DView2& phi = dg_space->get_volume_basis_values();
    int n_quad = static_cast<int>(phi.extent(0));

    double rho_min = std::numeric_limits<double>::infinity();
    double rho_max = std::numeric_limits<double>::lowest();

    // Per-thread U_quad scratch, pre-sized serially (no View allocation inside the reduce body;
    // see compute_max_cfl).
    PerThreadScratch<DView2> u_quad_scratch;
    if (!u_coeffs.empty()) {
        const int n_vars = static_cast<int>(u_coeffs[0].extent(1));
        u_quad_scratch.for_each_slot([&](DView2& s) { reserve_view(s, n_quad, n_vars); });
    }

    Kokkos::parallel_reduce(
        "compute_density_range", u_coeffs.size(),
        [&](const size_t idx, double& local_min, double& local_max) {
            const auto& elem_coeffs = u_coeffs[idx];
            DView2& U_quad = u_quad_scratch.local();
            reserve_view(U_quad, n_quad, static_cast<int>(elem_coeffs.extent(1)));
            gemm('N', 'N', 1.0, phi, elem_coeffs, 0.0, U_quad);
            for (int q = 0; q < n_quad; ++q) {
                double rho = U_quad(q, 0);
                if (!std::isfinite(rho)) {
                    continue;
                }
                local_min = std::min(local_min, rho);
                local_max = std::max(local_max, rho);
            }
        },
        Kokkos::Min<double, Kokkos::HostSpace>(rho_min),
        Kokkos::Max<double, Kokkos::HostSpace>(rho_max));

    if (!std::isfinite(rho_min) || !std::isfinite(rho_max)) {
        double nan_value = std::numeric_limits<double>::quiet_NaN();
        return {nan_value, nan_value};
    }

    return {rho_min, rho_max};
}

double CompressibleDGSolverBase::compute_max_physical_step(const StateVector& u,
                                                           const StateVector& delta) const {
    DGFEM_SCOPED_TIMER("compute_max_physical_step");
    // The supported compressible weak forms use the four conserved variables below. The
    // feasibility check therefore focuses on density and pressure.
    constexpr double kFractionToBoundary = 0.5;
    auto dg_space = mesh_->get_dg_space();
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(phi.extent(0));

    auto is_feasible = [&](double alpha) -> bool {
        for (size_t e = 0; e < u.size(); ++e) {
            const DView2& u_elem = u[e];
            const DView2& d_elem = delta[e];
            const int n_vars = static_cast<int>(u_elem.extent(1));

            // Fast path: an all-zero delta for this element cannot change its physicality at any
            // alpha (rho_new=rho+alpha*0=rho, etc.) -- skip the quadrature reconstruction below
            // entirely. This matters enormously for FD-Jacobian epsilon-selection
            // (implicit_euler_newton_time_integrator.cpp's choose_feasible_eps), which probes a
            // single-DOF (hence single-element) delta up to twice per Jacobian column: without
            // this check, a feasibility probe touching one element still re-scanned every
            // element in the mesh, an O(n_elem) cost paid O(n_dofs) times per Jacobian.
            bool any_nonzero = false;
            for (int i = 0; i < static_cast<int>(d_elem.extent(0)) && !any_nonzero; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    if (d_elem(i, v) != 0.0) {
                        any_nonzero = true;
                        break;
                    }
                }
            }
            if (!any_nonzero) {
                continue;
            }

            DView2 U_quad("mps_U_quad", n_quad, n_vars);
            DView2 D_quad("mps_D_quad", n_quad, n_vars);
            gemm('N', 'N', 1.0, phi, u_elem, 0.0, U_quad);
            gemm('N', 'N', 1.0, phi, d_elem, 0.0, D_quad);

            for (int q = 0; q < n_quad; ++q) {
                const double rho = U_quad(q, 0);
                const double rho_u = U_quad(q, 1);
                const double rho_v = U_quad(q, 2);
                const double E = U_quad(q, 3);
                const double d_rho = D_quad(q, 0);
                const double d_rho_u = D_quad(q, 1);
                const double d_rho_v = D_quad(q, 2);
                const double d_E = D_quad(q, 3);

                const double p = pressure_from_conserved(rho, rho_u, rho_v, E, gamma_);
                // The fraction-to-boundary bound is relative to a realizable base state. Where the
                // base itself is already non-realizable (rho <= 0 or p <= 0, e.g. a near-vacuum
                // point after reconstruction) no alpha > 0 can satisfy it, and returning alpha=0
                // would only freeze the update (or, for a time-accurate step, make dt-halving
                // retries futile): such points do not constrain alpha.
                if (!(rho > 0.0) || !(p > 0.0) || !std::isfinite(rho) || !std::isfinite(p)) {
                    continue;
                }

                const double rho_new = rho + alpha * d_rho;
                if (!std::isfinite(rho_new) || !(rho_new >= kFractionToBoundary * rho)) {
                    return false;
                }

                const double p_new =
                    pressure_from_conserved(rho_new, rho_u + alpha * d_rho_u,
                                            rho_v + alpha * d_rho_v, E + alpha * d_E, gamma_);
                if (!std::isfinite(p_new) || !(p_new >= kFractionToBoundary * p)) {
                    return false;
                }
            }
        }
        return true;
    };

    if (is_feasible(1.0)) {
        return 1.0;
    }

    double lo = 0.0, hi = 1.0;
    constexpr int kMaxBisections = 30;
    for (int i = 0; i < kMaxBisections; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (is_feasible(mid)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

}  // namespace dgfem
