/**
 * @file s2_periodic_advection.cpp
 * @brief Verification driver: linear advection of a sine wave on a fully periodic unit square.
 *
 * u_t + beta.grad u = 0, beta = (1,1), u0 = 1 + 0.5 sin(2 pi (x+y)), T = 1 (one full period, so
 * the exact final state equals u0). Uses AdvectionDGSolver (SSP-RK3, upwind DG).
 *
 * Usage: s2_periodic_advection <output_dir>
 * Writes <output_dir>/periodic_sine_p{1,2}_n16_T1.vtk (numerical, analytical, error) and
 * prints mass drift and L2 errors / observed rates.
 */

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/mesh_creation.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <filesystem>

#include <exception>
#include <iomanip>
#include <iostream>
#include <string>

#include <gmsh.h>

using namespace dgfem;

namespace {

double sine_wave(const Vec2& x) {
    return 1.0 + 0.5 * std::sin(2.0 * M_PI * (x[0] + x[1]));
}

double integrate(const std::shared_ptr<DGMesh>& mesh, const DView1& c, bool squared_error) {
    const auto space = mesh->get_dg_space();
    const int nb = space->get_basis()->get_n_basis();
    const DView1& w = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    double s = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& ed = mesh->get_element_data(e);
        for (int q = 0; q < static_cast<int>(w.extent(0)); ++q) {
            double u = 0.0;
            for (int i = 0; i < nb; ++i) {
                u += c[e * nb + i] * phi(q, i);
            }
            const double wq = w[q] * std::abs(ed.J_det_vol(q, 0));
            if (squared_error) {
                const double d = u - sine_wave(row2(ed.quad_points_vol, q));
                s += wq * d * d;
            } else {
                s += wq * u;
            }
        }
    }
    return squared_error ? std::sqrt(s) : s;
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
    std::cout << "=== S2 verification: periodic advection, beta=(1,1), T=1 ===" << std::endl;

    for (int order = 1; order <= 2; ++order) {
        double prev = 0.0;
        for (int n : {4, 8, 16}) {
            try {
                gmsh::clear();
                gmsh::finalize();
            } catch (...) {  // NOLINT(bugprone-empty-catch): gmsh may not be initialized yet
            }
            gmsh::initialize();
            auto mesh = MeshCreator::create_rectangular_mesh(1.0 / n, false);
            mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
            mesh->set_periodic_boundaries("Left", "Right");
            mesh->set_periodic_boundaries("Bottom", "Top");
            std::cout << "INFO n=" << n << " boundary_faces=" << mesh->get_boundary_faces().size()
                      << " boundary_face_data=" << mesh->get_boundary_face_data().size()
                      << " interior_faces=" << mesh->get_interior_faces().size() << std::endl;

            AdvectionDGSolver solver(mesh, Vec2{1.0, 1.0});
            solver.set_verbose(false);
            const double dt_target = 0.1 / n / (2.0 * order + 1.0);
            const int steps = static_cast<int>(std::ceil(1.0 / dt_target));
            const double dt = 1.0 / steps;
            try {
                auto frames = solver.solve(sine_wave, 1.0 - 0.5 * dt, dt, nullptr, steps + 1);
                const DView1 u0 = tpetra_to_view(*frames.front());
                const DView1 uT = tpetra_to_view(*frames.back());
                const double m0 = integrate(mesh, u0, false);
                const double mT = integrate(mesh, uT, false);
                const double l2 = integrate(mesh, uT, true);
                std::cout << "RESULT p=" << order << " n=" << n << " steps=" << steps
                          << " mass0=" << m0 << " massT=" << mT
                          << " rel_mass_drift=" << (mT - m0) / m0 << " L2=" << l2;
                if (prev > 0.0) {
                    std::cout << " rate=" << std::fixed << std::setprecision(3)
                              << std::log(prev / l2) / std::log(2.0) << std::scientific
                              << std::setprecision(4);
                }
                std::cout << std::endl;
                prev = l2;
                if (n == 16) {
                    VTKWriter::write_with_analytical(
                        mesh, uT, sine_wave,
                        (out / ("periodic_sine_p" + std::to_string(order) + "_n16_T1")).string(),
                        4);
                }
            } catch (const std::exception& e) {
                std::cout << "RESULT p=" << order << " n=" << n << " THREW: " << e.what()
                          << std::endl;
            }
        }
    }
    return 0;
}
