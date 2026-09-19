/**
 * @file advection_solver_test.cpp
 * @brief Test the Advection DG solver with a Gaussian pulse
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/utils/vtk_writer.hpp"
#include "dgfem/utils/yaml_config.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>

#include <iostream>

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        std::cout << "=== DGFEM Advection Solver Test ===" << std::endl;

        dgfem::config::YamlConfig cfg(dgfem::config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/advection_solver_test_config.yaml"));

        const bool use_triangles = cfg.require<bool>("mesh", "use_triangles");
        const int order = cfg.require<int>("mesh", "order");
        const double dx = cfg.require<double>("mesh", "dx");
        const double xmin = cfg.require<double>("mesh", "xmin");
        const double xmax = cfg.require<double>("mesh", "xmax");
        const double ymin = cfg.require<double>("mesh", "ymin");
        const double ymax = cfg.require<double>("mesh", "ymax");

        // Create mesh (triangles, order 2, spacing 0.01, 1 variable, domain [0,1]x[0,1])
        auto mesh = dgfem::MeshSetup::create_standard_mesh(use_triangles, order, dx, 1, xmin, xmax,
                                                           ymin, ymax);
        dgfem::MeshSetup::print_info(mesh);

        // Advection velocity (diagonal flow)
        dgfem::Vec2 velocity{cfg.require<double>("advection", "velocity_x"),
                             cfg.require<double>("advection", "velocity_y")};
        std::cout << "  Advection velocity: [" << velocity[0] << ", " << velocity[1] << "]"
                  << std::endl;

        // Boundary conditions: Inflow (Left/Bottom) = 0, Outflow (Right/Top) = natural
        auto bc_zero = dgfem::make_dirichlet_bc(0.0);
        mesh->set_boundary_condition("Bottom", bc_zero);
        mesh->set_boundary_condition("Left", bc_zero);

        // Initial condition: Gaussian pulse at center
        const double center_x = cfg.require<double>("initial_condition", "center_x");
        const double center_y = cfg.require<double>("initial_condition", "center_y");
        const double ic_sigma = cfg.require<double>("initial_condition", "sigma");
        auto initial_condition = [center_x, center_y, ic_sigma](const dgfem::Vec2& x) -> double {
            double r2 = std::pow(x[0] - center_x, 2) + std::pow(x[1] - center_y, 2);
            return std::exp(-r2 / (2.0 * ic_sigma * ic_sigma));
        };

        // Time stepping
        const double T_final = cfg.require<double>("time", "t_final");
        const double dt = cfg.require<double>("time", "dt");
        const int save_every = cfg.require<int>("time", "save_every");

        std::cout << "\n--- Solving ---" << std::endl;
        std::cout << "  T_final = " << T_final << ", dt = " << dt
                  << ", frames = " << static_cast<int>(T_final / dt) / save_every + 1 << std::endl;

        dgfem::Timer timer("Advection solve");
        dgfem::AdvectionDGSolver solver(mesh, velocity);
        auto solutions = solver.solve(initial_condition, T_final, dt, bc_zero, save_every);

        auto to_dview = [](const Teuchos::RCP<const dgfem::TpetraMultiVector>& v) {
            auto view = v->getLocalViewHost(Tpetra::Access::ReadOnly);
            dgfem::DView1 out("frame", v->getLocalLength());
            for (size_t i = 0; i < v->getLocalLength(); ++i) {
                out(i) = view(i, 0);
            }
            return out;
        };
        auto sum_of = [](const Teuchos::RCP<dgfem::TpetraMultiVector>& v) {
            auto view = v->getLocalViewHost(Tpetra::Access::ReadOnly);
            double s = 0.0;
            for (size_t i = 0; i < v->getLocalLength(); ++i) {
                s += view(i, 0);
            }
            return s;
        };

        // Export and validate
        std::cout << "\n--- Exporting " << solutions.size() << " frames ---" << std::endl;
        for (size_t i = 0; i < solutions.size(); ++i) {
            dgfem::VTKWriter::write_advection_solution(
                mesh, to_dview(solutions[i]), "output/advection_solution_" + std::to_string(i),
                /*refinement=*/1, /*n_vars=*/1);
            if (i % 5 == 0 || i == solutions.size() - 1)
                std::cout << "  Frame " << i << std::endl;
        }

        // Statistics
        double norm_final = solutions.back()->getVector(0)->norm2();
        double norm_initial = solutions[0]->getVector(0)->norm2();
        double norm_ratio = norm_final / norm_initial;
        std::cout << "\n--- Results ---" << std::endl;
        std::cout << "  Solution norm ratio (final/initial): " << norm_ratio << std::endl;
        std::cout << "  Mass change: "
                  << std::abs(sum_of(solutions.back()) - sum_of(solutions[0])) /
                         std::abs(sum_of(solutions[0])) * 100
                  << "%" << std::endl;

        bool passed = !std::isnan(norm_final) && norm_ratio < 2.0;
        dgfem::MeshCreator::finalize_gmsh();

        std::cout << "\n=== Test " << (passed ? "PASSED" : "FAILED") << " ===" << std::endl;
        return passed ? 0 : 1;

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        dgfem::MeshCreator::finalize_gmsh();
        return 1;
    }
}
