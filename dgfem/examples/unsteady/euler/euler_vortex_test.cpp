/**
 * @file euler_vortex_test.cpp
 * @brief Test the Euler DG solver with isentropic vortex
 *
 * This test implements an isentropic vortex - a smooth exact solution
 * of the Euler equations useful for testing accuracy and stability.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/utils/vtk_writer.hpp"
#include "dgfem/utils/yaml_config.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>

#include <iostream>

/**
 * @brief Isentropic vortex initial condition
 *
 * This analytical solution features a Gaussian vortex with specified strength.
 * Parameters are captured by value for thread-safety and simplicity.
 */
auto create_vortex_initial_condition(double gamma, double x_c, double y_c, double R, double sigma,
                                     double alpha, double beta, double M_inf, double u_inf,
                                     double v_inf) {
    return [=](const dgfem::Vec2& x) -> dgfem::Vec4 {
        // Compute vortex perturbation based on distance from center
        double dx = x[0] - x_c;
        double dy = x[1] - y_c;
        double r2 = (dx * dx + dy * dy) / (R * R);

        // Gaussian profile for vortex strength
        double omega = beta * std::exp(-r2 / (2.0 * sigma * sigma));

        // Velocity and temperature perturbations
        double du = -dy / R * omega;
        double dv = dx / R * omega;
        double dT = -(gamma - 1.0) / 2.0 * omega * omega;

        // Isentropic relations for primitive variables
        double rho = std::pow(1.0 + dT, 1.0 / (gamma - 1.0));
        double u = M_inf * std::cos(alpha) + du + u_inf;
        double v = M_inf * std::sin(alpha) + dv + v_inf;
        double p = (1.0 / gamma) * std::pow(1.0 + dT, gamma / (gamma - 1.0));

        return dgfem::primitive_to_conserved(dgfem::Vec4{rho, u, v, p}, gamma);
    };
}

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        std::cout << "=== DGFEM C++ Euler Vortex Test ===" << std::endl;

        dgfem::config::YamlConfig cfg(dgfem::config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/euler_vortex_test_config.yaml"));

        // Physics and vortex parameters
        const double gamma = cfg.require<double>("physics", "gamma");  // Ratio of specific heats
        const double beta = 5.0 / (2.0 * M_PI * std::sqrt(gamma)) * std::exp(0.5);

        const bool use_triangles = cfg.require<bool>("mesh", "use_triangles");
        const int order = cfg.require<int>("mesh", "order");
        const double dx = cfg.require<double>("mesh", "dx");
        const double xmin = cfg.require<double>("mesh", "xmin");
        const double xmax = cfg.require<double>("mesh", "xmax");
        const double ymin = cfg.require<double>("mesh", "ymin");
        const double ymax = cfg.require<double>("mesh", "ymax");

        // Create mesh using helper (triangles, order 3, spacing 0.2, 4 variables)
        auto mesh = dgfem::MeshSetup::create_standard_mesh(use_triangles, order, dx, 4, xmin, xmax,
                                                           ymin, ymax);
        dgfem::MeshSetup::print_info(mesh);

        // Set periodic boundaries for stationary vortex
        mesh->set_periodic_boundaries("Left", "Right");
        mesh->set_periodic_boundaries("Bottom", "Top");
        std::cout << "  Boundary conditions: PERIODIC on all sides" << std::endl;

        // Time stepping parameters -- scaled down from the original T_final=100 (40000 steps
        // on a 0.1-spacing mesh) for a quick sanity/visualization run rather than a long-time
        // drift study; still several vortex advection times given the O(1) vortex core size.
        const double dt = cfg.require<double>("time", "dt");
        const double T_final = cfg.require<double>("time", "t_final");
        const int save_every = cfg.require<int>("time", "save_every");

        std::cout << "\n--- Time Stepping ---" << std::endl;
        std::cout << "  dt = " << dt << ", T_final = " << T_final
                  << ", frames = " << static_cast<int>(T_final / dt) / save_every + 1 << std::endl;

        // Initial condition: stationary vortex at origin
        const double x_c = cfg.require<double>("vortex", "x_c");
        const double y_c = cfg.require<double>("vortex", "y_c");
        const double radius = cfg.require<double>("vortex", "radius");
        const double sigma = cfg.require<double>("vortex", "sigma");
        const double alpha = cfg.require<double>("vortex", "alpha");
        const double m_inf = cfg.require<double>("vortex", "m_inf");
        const double u_inf = cfg.require<double>("vortex", "u_inf");
        const double v_inf = cfg.require<double>("vortex", "v_inf");
        auto ic = create_vortex_initial_condition(gamma, x_c, y_c, radius, sigma, alpha, beta,
                                                  m_inf, u_inf, v_inf);

        // Solve
        dgfem::Timer solve_timer("Euler solve");
        dgfem::EulerDGSolver solver(mesh, gamma);
        auto solutions = solver.solve(ic, T_final, dt, save_every);

        std::cout << "\n--- Exporting " << solutions.size() << " frames to VTK ---" << std::endl;
        for (size_t i = 0; i < solutions.size(); ++i) {
            dgfem::VTKWriter::write_euler_solution(mesh, solutions[i],
                                                   "output/euler_vortex_" + std::to_string(i),
                                                   gamma, 2, /*n_vars=*/4);
            if (i % 5 == 0 || i == solutions.size() - 1)
                std::cout << "  Frame " << i << "/" << solutions.size() - 1 << std::endl;
        }

        dgfem::MeshCreator::finalize_gmsh();
        std::cout << "\n=== Test COMPLETED! ===" << std::endl;
        return 0;

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        dgfem::MeshCreator::finalize_gmsh();
        return 1;
    }
}
