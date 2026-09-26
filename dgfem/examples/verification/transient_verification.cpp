/**
 * @file transient_verification.cpp
 * @brief Small verification driver for the time-accurate compressible (Euler) path: runs a few
 * cases with an exact solution, prints error norms against it, and writes VTK output
 * (initial / final numerical / exact-at-T_final) for visual inspection.
 *
 * Usage: transient_verification <output_root> <stage_label> [case]
 *   case in {dense_vortex, isentropic_vortex, sod, all} (default all)
 * Output: <output_root>/<case>/<stage_label>/{initial,final,exact}.vtk
 *
 * Cases:
 *  - dense_vortex: isentropic vortex on a dense, fast background (rho=2, u=2, p=1), periodic.
 *    Exercises the realizability limiter (compute_max_physical_step) on a state where
 *    rho*|u|^2/2 is large compared with p.
 *  - isentropic_vortex: standard Shu vortex (rho=1, p=1) advected diagonally, periodic, with a
 *    T_final that is not an integer multiple of dt (exercises the final-step clipping).
 *  - sod: quasi-1D Sod shock tube with the default Persson-Peraire + WENO limiter.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/utils/riemann_solver.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <filesystem>

#include <functional>
#include <iomanip>
#include <iostream>
#include <string>

namespace {

using namespace dgfem;

constexpr double kGamma = 1.4;

struct VortexParams {
    double rho0, u0, v0, p0, beta;
    double xmin = -5.0, xmax = 5.0, ymin = -5.0, ymax = 5.0;
};

// Exact isentropic vortex (Shu) on an arbitrary uniform background: T = p/rho,
// T = T_inf - (gamma-1) beta^2/(8 gamma pi^2) exp(1-r^2), rho = rho0 (T/T_inf)^(1/(gamma-1)),
// p = rho T, plus the rotational velocity perturbation. Exact for any (rho0, p0) since the radial
// balance dp/dr = rho u_theta^2/r only involves T. Advected at (u0, v0), periodically wrapped.
Vec4 vortex_primitive(const VortexParams& vp, const Vec2& x, double t) {
    const double Lx = vp.xmax - vp.xmin;
    const double Ly = vp.ymax - vp.ymin;
    double dx = x[0] - vp.u0 * t;
    double dy = x[1] - vp.v0 * t;
    dx = dx - Lx * std::floor((dx - vp.xmin) / Lx);
    dy = dy - Ly * std::floor((dy - vp.ymin) / Ly);
    const double r2 = dx * dx + dy * dy;
    const double T_inf = vp.p0 / vp.rho0;
    const double T = T_inf - (kGamma - 1.0) * vp.beta * vp.beta / (8.0 * kGamma * M_PI * M_PI) *
                                 std::exp(1.0 - r2);
    const double rho = vp.rho0 * std::pow(T / T_inf, 1.0 / (kGamma - 1.0));
    const double amp = vp.beta / (2.0 * M_PI) * std::exp(0.5 * (1.0 - r2));
    return Vec4{rho, vp.u0 - dy * amp, vp.v0 + dx * amp, rho * T};
}

// L2 (absolute, domain-integrated) and max pointwise error of primitive var `var_idx` against
// an exact primitive-state function, at volume quadrature points.
std::pair<double, double> primitive_error(const std::shared_ptr<DGMesh>& mesh, const DView2& sol,
                                          const std::function<Vec4(const Vec2&)>& exact,
                                          int var_idx) {
    auto space = mesh->get_dg_space();
    auto mapping = space->get_mapping();
    const auto& phi = space->get_volume_basis_values();
    const auto& quad_pts = space->get_volume_quad()->points;
    const auto& quad_wts = space->get_volume_quad()->weights;
    const int n_basis = space->get_basis()->get_n_basis();
    double err_sq = 0.0, err_max = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& J_det = mesh->get_element_data(e).J_det_vol;
        DView2 verts = mesh->get_element_vertices(e);
        for (int q = 0; q < static_cast<int>(quad_wts.size()); ++q) {
            const Vec2 xq = mapping->map_to_physical(verts, row2(quad_pts, q));
            Vec4 U{0.0, 0.0, 0.0, 0.0};
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 4; ++v) {
                    U[v] += sol(e, i * 4 + v) * phi(q, i);
                }
            }
            const double diff = conserved_to_primitive(U, kGamma)[var_idx] - exact(xq)[var_idx];
            err_sq += diff * diff * quad_wts(q) * std::abs(J_det(q, 0));
            err_max = std::max(err_max, std::abs(diff));
        }
    }
    return {std::sqrt(err_sq), err_max};
}

// L2 projection of an arbitrary conserved-state function onto the DG space, obtained as frame 0
// of a (throwaway) solve: every solve's first frame is the projected initial condition.
DView2 project(const std::shared_ptr<DGMesh>& mesh, const std::function<DynVec(const Vec2&)>& f) {
    EulerDGSolver projector(mesh, kGamma);
    return projector.solve(f, 1e-12, 1e-12, 1000).front();
}

std::function<DynVec(const Vec2&)> as_conserved(std::function<Vec4(const Vec2&)> prim) {
    return [prim](const Vec2& x) -> DynVec {
        const Vec4 U = primitive_to_conserved(prim(x), kGamma);
        return DynVec{U[0], U[1], U[2], U[3]};
    };
}

void write_frames(const std::shared_ptr<DGMesh>& mesh, const std::string& dir,
                  const DView2& initial, const DView2& final_sol, const DView2& exact) {
    std::filesystem::create_directories(dir);
    VTKWriter::write_euler_solution(mesh, initial, dir + "/initial", kGamma, 3, 4);
    VTKWriter::write_euler_solution(mesh, final_sol, dir + "/final", kGamma, 3, 4);
    VTKWriter::write_euler_solution(mesh, exact, dir + "/exact", kGamma, 3, 4);
}

void report_stats(const EulerDGSolver& solver) {
    const auto& st = solver.step_control_stats();
    std::cout << "  steps=" << solver.telemetry().steps_completed
              << " final_time=" << std::setprecision(10) << st.final_time
              << " rejected_steps=" << st.rejected_steps
              << " admissibility_rejections=" << st.admissibility_rejections
              << " limited_stages=" << st.admissibility_limited_stages
              << " diverged=" << (solver.has_diverged() ? "yes" : "no") << std::endl;
}

void run_vortex(const std::string& name, const VortexParams& vp, int order, double h,
                double T_final, double dt, const std::string& out_dir) {
    std::cout << "\n=== " << name << " (p=" << order << ", h=" << h << ", T=" << T_final
              << ", dt=" << dt << ") ===" << std::endl;
    auto mesh =
        MeshSetup::create_standard_mesh(false, order, h, 4, vp.xmin, vp.xmax, vp.ymin, vp.ymax);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");

    auto ic = as_conserved([vp](const Vec2& x) { return vortex_primitive(vp, x, 0.0); });
    auto exact_T = [vp, T_final](const Vec2& x) { return vortex_primitive(vp, x, T_final); };

    EulerDGSolver solver(mesh, kGamma);
    auto frames = solver.solve(ic, T_final, dt, 1000000);
    report_stats(solver);

    const DView2 exact_frame = project(mesh, as_conserved(exact_T));
    const auto [l2_rho, max_rho] = primitive_error(mesh, frames.back(), exact_T, 0);
    const auto [l2_p, max_p] = primitive_error(mesh, frames.back(), exact_T, 3);
    const auto [l2_rho0, max_rho0] = primitive_error(mesh, frames.front(), exact_T, 0);
    std::cout << std::scientific << std::setprecision(4)
              << "  final vs exact(T): L2(rho)=" << l2_rho << " max(rho)=" << max_rho
              << " L2(p)=" << l2_p << " max(p)=" << max_p << "\n"
              << "  (reference: frozen/initial state vs exact(T): L2(rho)=" << l2_rho0 << ")"
              << std::endl;
    write_frames(mesh, out_dir, frames.front(), frames.back(), exact_frame);
    MeshCreator::finalize_gmsh();
}

void run_sod(double T_final, double dt, const std::string& out_dir) {
    std::cout << "\n=== sod (p=1, h=0.01, T=" << T_final << ", dt=" << dt
              << ", PP+WENO) ===" << std::endl;
    constexpr double rhoL = 1.0, pL = 1.0, rhoR = 0.125, pR = 0.1, x0 = 0.5;
    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.01, 4, 0.0, 1.0, 0.0, 0.02);
    const Vec4 left_prim{rhoL, 0.0, 0.0, pL};
    const Vec4 right_prim{rhoR, 0.0, 0.0, pR};
    const Vec4 left_conserved = primitive_to_conserved(left_prim, kGamma);
    const Vec4 right_conserved = primitive_to_conserved(right_prim, kGamma);
    mesh->set_boundary_condition_euler(
        "Left", std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, left_conserved));
    mesh->set_boundary_condition_euler(
        "Right", std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, right_conserved));
    auto slip =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, Vec4{1.0, 0.0, 0.0, 1.0});
    mesh->set_boundary_condition_euler("Bottom", slip);
    mesh->set_boundary_condition_euler("Top", slip);

    auto ic = as_conserved([&](const Vec2& x) { return x[0] < x0 ? left_prim : right_prim; });
    ExactRiemannSolution exact(kGamma, rhoL, 0.0, pL, rhoR, 0.0, pR, x0);
    auto exact_T = [&](const Vec2& x) {
        auto [r, u, p] = exact.sample(x[0], T_final);
        return Vec4{r, u, 0.0, p};
    };

    EulerDGSolver solver(mesh, kGamma);
    solver.set_limiter_enabled(true);
    auto frames = solver.solve(ic, T_final, dt, 1000000);
    report_stats(solver);

    const DView2 exact_frame = project(mesh, as_conserved(exact_T));
    const auto [l2_rho, max_rho] = primitive_error(mesh, frames.back(), exact_T, 0);
    const auto [l2_u, max_u] = primitive_error(mesh, frames.back(), exact_T, 1);
    std::cout << std::scientific << std::setprecision(4)
              << "  final vs exact(T): L2(rho)=" << l2_rho << " max(rho)=" << max_rho
              << " L2(u)=" << l2_u << " max(u)=" << max_u << std::endl;
    write_frames(mesh, out_dir, frames.front(), frames.back(), exact_frame);
    MeshCreator::finalize_gmsh();
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    if (argc < 3) {
        std::cerr << "usage: " << argv[0] << " <output_root> <stage_label> [case]\n";
        return 2;
    }
    const std::string root = argv[1];
    const std::string stage = argv[2];
    const std::string which = argc > 3 ? argv[3] : "all";
    try {
        if (which == "all" || which == "dense_vortex") {
            // rho*|u|^2/2 = 4 > E - ... : the double-counted-rho pressure is negative here.
            VortexParams vp{2.0, 2.0, 0.0, 1.0, 2.0};
            run_vortex("dense_vortex", vp, 2, 0.5, 2.0, 0.015, root + "/dense_vortex/" + stage);
        }
        if (which == "all" || which == "isentropic_vortex") {
            // T_final / dt = 55.6 -> not an integer number of steps.
            VortexParams vp{1.0, 1.0, 1.0, 1.0, 5.0};
            run_vortex("isentropic_vortex", vp, 2, 0.5, 1.0, 0.018,
                       root + "/isentropic_vortex/" + stage);
        }
        if (which == "all" || which == "sod") {
            // T_final / dt = 769.2 -> not an integer number of steps.
            run_sod(0.2, 2.6e-4, root + "/sod/" + stage);
        }
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        MeshCreator::finalize_gmsh();
        return 1;
    }
    return 0;
}
