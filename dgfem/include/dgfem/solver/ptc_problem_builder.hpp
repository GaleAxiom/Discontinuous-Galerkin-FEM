#pragma once
/**
 * @file ptc_problem_builder.hpp
 * @brief Small header-only helper that builds a PseudoTransientProblem for a steady DG operator
 *        with a conserved [rho, rho u, rho v, rho E, ...] state layout, as sa_flat_plate.cpp does:
 *        rhs = M^{-1} R (DGResidualAssembler), per-element stability rates from a callback,
 *        face adjacency, element mass matrices, conserved equation scales and the rho > 0 / p > 0
 *        volume-point positivity guard (max_step, fd_feasibility, fd_element_feasibility).
 *
 * Plus gmres_block_ilu_ptc_config(): the robust PTC setting used for the SA runs
 * (GMRES + block ILU with MDF ordering, gmres_tol 1e-6, 400 iterations, restart 200,
 * fd_variable_floor, relative tolerance 1e-10 by default).
 */

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/kokkos_math.hpp"
#include "dgfem/solver/dg_residual_assembler.hpp"
#include "dgfem/solver/dg_residual_operator.hpp"
#include "dgfem/solver/element_adjacency.hpp"
#include "dgfem/solver/pseudo_transient_newton.hpp"

#include <cmath>

#include <algorithm>
#include <functional>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace dgfem {

namespace ptc_builder_detail {

/** rho > 0 and p > 0 of u + alpha du at one point (conserved [rho, rho u, rho v, rho E, ...]). */
inline bool positive_point(const double* u, const double* du, double alpha, double gamma) {
    const double rho = u[0] + alpha * du[0];
    if (!(rho > 0.0) || !std::isfinite(rho)) {
        return false;
    }
    const double mx = u[1] + alpha * du[1];
    const double my = u[2] + alpha * du[2];
    const double rho_e = u[3] + alpha * du[3];
    const double p = (gamma - 1.0) * (rho_e - 0.5 * (mx * mx + my * my) / rho);
    return p > 0.0 && std::isfinite(p);
}

}  // namespace ptc_builder_detail

/**
 * Largest alpha in [0, 1] with rho > 0 and p > 0 at every volume quadrature point of u + alpha du
 * (per point bisection, 40 iterations; points with a non-physical base state are skipped).
 * Same predicate as sa_flat_plate.cpp's admissible_fraction with relative = false.
 */
inline double ptc_positivity_fraction(const std::vector<DView2>& u, const std::vector<DView2>& du,
                                      const DGSpace& space, double gamma) {
    const DView2& phi = space.get_volume_basis_values();
    const int n_q = static_cast<int>(phi.extent(0));
    const int n_basis = static_cast<int>(phi.extent(1));
    double alpha = 1.0;
    std::vector<double> uq;
    std::vector<double> dq;
    for (std::size_t e = 0; e < u.size(); ++e) {
        const int n_vars = static_cast<int>(u[e].extent(1));
        uq.assign(n_vars, 0.0);
        dq.assign(n_vars, 0.0);
        for (int q = 0; q < n_q; ++q) {
            std::fill(uq.begin(), uq.end(), 0.0);
            std::fill(dq.begin(), dq.end(), 0.0);
            for (int i = 0; i < n_basis; ++i) {
                for (int k = 0; k < n_vars; ++k) {
                    uq[k] += phi(q, i) * u[e](i, k);
                    dq[k] += phi(q, i) * du[e](i, k);
                }
            }
            if (!ptc_builder_detail::positive_point(uq.data(), dq.data(), 0.0, gamma) ||
                ptc_builder_detail::positive_point(uq.data(), dq.data(), alpha, gamma)) {
                continue;
            }
            double lo = 0.0;
            double hi = alpha;
            for (int it = 0; it < 40; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (ptc_builder_detail::positive_point(uq.data(), dq.data(), mid, gamma)) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            alpha = lo;
        }
    }
    return alpha;
}

/** Shortest vertex-to-vertex distance of element e (h_elem of the stability rates). */
inline double ptc_element_h(const DGMesh& mesh, int e) {
    const DView2 vertices = mesh.get_element_vertices(e);
    const int n_vertices = static_cast<int>(vertices.extent(0));
    double h = std::numeric_limits<double>::max();
    for (int i = 0; i < n_vertices; ++i) {
        for (int j = i + 1; j < n_vertices; ++j) {
            h = std::min(
                h, std::hypot(vertices(i, 0) - vertices(j, 0), vertices(i, 1) - vertices(j, 1)));
        }
    }
    return h;
}

/// Per-element stability rate (1/time) of element e at u_e (called after prepare_residual).
using PtcElementStabilityRate =
    std::function<double(int elem_id, const DView2& u_e, const ElementData& data,
                         const std::shared_ptr<DGSpace>& space, double h_elem)>;

/**
 * PseudoTransientProblem for the steady problem R(U) = 0 of `op` on `mesh`:
 * rhs = M^{-1} R(U), stability_rates from `rate` (op->prepare_residual(U) is called first),
 * positivity guards, adjacency, mass matrices and conserved equation scales (momentum
 * components 1, 2). The returned callbacks own the assembler (shared_ptr), so the problem may
 * outlive this call; mesh and op must stay alive.
 */
inline PseudoTransientProblem
make_mass_inverted_ptc_problem(const std::shared_ptr<DGMesh>& mesh,
                               const std::shared_ptr<DGResidualOperator>& op,
                               PtcElementStabilityRate rate, double gamma) {
    using State = std::vector<DView2>;
    auto assembler = std::make_shared<DGResidualAssembler>(mesh, op);
    auto mass_inverse =
        std::make_shared<const std::vector<DView2>>(assembler->assemble_mass_inverse_blocks());
    const auto space = mesh->get_dg_space();

    PseudoTransientProblem problem;
    problem.rhs = [assembler, mass_inverse](const State& u) {
        const State residual = assembler->assemble(u);
        State rhs(residual.size());
        for (std::size_t e = 0; e < residual.size(); ++e) {
            rhs[e] = DView2("ptc_rhs", residual[e].extent(0), residual[e].extent(1));
            gemm('N', 'N', 1.0, (*mass_inverse)[e], residual[e], 0.0, rhs[e]);
        }
        return rhs;
    };
    problem.stability_rates = [mesh, op, space, rate = std::move(rate)](const State& u) {
        op->prepare_residual(u, *mesh);
        std::vector<double> rates(u.size());
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            rates[e] = rate(e, u[e], mesh->get_element_data(e), space, ptc_element_h(*mesh, e));
        }
        return rates;
    };
    problem.max_step = [space, gamma](const State& u, const State& du) {
        return ptc_positivity_fraction(u, du, *space, gamma);
    };
    problem.fd_feasibility = problem.max_step;
    // The fraction is a minimum over elements, so the one-element form is exact for
    // single-element FD probes.
    problem.fd_element_feasibility = [space, gamma](const DView2& u_e, const DView2& du_e) {
        return ptc_positivity_fraction(State{u_e}, State{du_e}, *space, gamma);
    };
    problem.adjacency = build_face_adjacency(*mesh);
    problem.mass_matrices = mass_matrices_from_inverse(*mass_inverse);
    problem.equation_scales = [mass = problem.mass_matrices](const State& u) {
        return conserved_equation_scales(u, mass, {1, 2});
    };
    return problem;
}

/** Robust PTC configuration of the SA runs (sa_flat_plate gmres_block_ilu + MDF setting). */
inline PseudoTransientConfig gmres_block_ilu_ptc_config(double relative_tol = 1.0e-10) {
    PseudoTransientConfig ptc;
    ptc.linear_solver = PTCLinearSolver::GMRES_BLOCK_ILU;
    ptc.block_ilu_ordering = PTCBlockIluOrdering::MDF;
    ptc.gmres_tol = 1.0e-6;
    ptc.gmres_max_iters = 400;
    ptc.gmres_restart = 200;
    ptc.fd_variable_floor = true;
    ptc.criterion.relative_tol = relative_tol;
    return ptc;
}

}  // namespace dgfem
