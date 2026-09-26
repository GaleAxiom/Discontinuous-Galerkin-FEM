/**
 * @file s1_advection_inflow.cpp
 * @brief Verification driver: scalar advection-diffusion with a non-zero advection velocity and
 * non-zero inflow data (beta = (1, 0.5), k = 1e-3).
 *
 * Usage: s1_advection_inflow <output_dir>
 * Writes <output_dir>/mms_p{1,2}_n16.vtk (numerical, analytical, error) and
 * <output_dir>/constant_inflow_p1_n16.vtk, and prints L2 errors and observed rates.
 */

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/scalar_advection_diffusion_solver.hpp"
#include "dgfem/utils/mesh_creation.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <filesystem>

#include <iomanip>
#include <iostream>
#include <string>

#include <gmsh.h>

using namespace dgfem;

namespace {

constexpr double kA = 1.3 * M_PI;
constexpr double kB = 1.1 * M_PI;

double exact(const Vec2& x) {
    return std::cos(kA * x[0] + 0.2) * std::sin(kB * x[1] + 0.4) + 0.5;
}
Vec2 gradient(const Vec2& x) {
    return Vec2{-kA * std::sin(kA * x[0] + 0.2) * std::sin(kB * x[1] + 0.4),
                kB * std::cos(kA * x[0] + 0.2) * std::cos(kB * x[1] + 0.4)};
}
double laplacian(const Vec2& x) {
    return -(kA * kA + kB * kB) * (exact(x) - 0.5);
}

std::shared_ptr<DGMesh> make_mesh(int n, int order) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {  // NOLINT(bugprone-empty-catch): gmsh may not be initialized yet
    }
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0 / n, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
    return mesh;
}

double run_mms(int n, int order, const std::string& vtk_path) {
    const Vec2 beta{1.0, 0.5};
    const double k = 1.0e-3;
    auto mesh = make_mesh(n, order);
    ScalarAdvectionDiffusionDGSolver solver(mesh, beta, k);
    solver.set_verbose(false);
    const DView1 u = solver.solve(
        [beta, k](const Vec2& x) { return dot(beta, gradient(x)) - k * laplacian(x); }, exact);
    if (!vtk_path.empty()) {
        VTKWriter::write_with_analytical(mesh, u, exact, vtk_path, 4);
    }
    return solver.compute_error(exact, gradient).at("L2");
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " <output_dir>" << std::endl;
        return 2;
    }
    const std::filesystem::path out(argv[1]);
    std::filesystem::create_directories(out);

    std::cout << std::scientific << std::setprecision(4);
    std::cout << "=== S1 verification: beta=(1,0.5), k=1e-3, MMS u=cos(1.3pi x+0.2)"
                 " sin(1.1pi y+0.4)+0.5 ==="
              << std::endl;
    for (int order = 1; order <= 2; ++order) {
        double prev = 0.0;
        for (int n : {4, 8, 16}) {
            const std::string vtk =
                (n == 16) ? (out / ("mms_p" + std::to_string(order) + "_n16")).string() : "";
            const double l2 = run_mms(n, order, vtk);
            std::cout << "RESULT mms p=" << order << " n=" << n << " L2=" << l2;
            if (prev > 0.0) {
                std::cout << " rate=" << std::fixed << std::setprecision(3)
                          << std::log(prev / l2) / std::log(2.0) << std::scientific
                          << std::setprecision(4);
            }
            std::cout << std::endl;
            prev = l2;
        }
    }

    // Constant inflow g=2 with (almost) no diffusion: exact solution is u == 2 everywhere.
    {
        const double g = 2.0;
        auto mesh = make_mesh(16, 1);
        ScalarAdvectionDiffusionDGSolver solver(mesh, Vec2{1.0, 0.5}, 1.0e-10);
        solver.set_verbose(false);
        const DView1 u =
            solver.solve([](const Vec2&) { return 0.0; }, [g](const Vec2&) { return g; });
        auto exact_g = [g](const Vec2&) { return g; };
        VTKWriter::write_with_analytical(mesh, u, exact_g,
                                         (out / "constant_inflow_p1_n16").string(), 2);
        std::cout << "RESULT constant_inflow g=2 p=1 n=16 L2="
                  << solver.compute_error(exact_g).at("L2") << std::endl;
    }
    return 0;
}
