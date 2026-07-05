/**
 * @file taylor_green_viscous_example.cpp
 * @brief Viscous Taylor-Green vortex: visualizes genuine, physically-driven decay.
 *
 * Unlike taylor_green_test.cpp (inviscid Euler, nu=0), which is an exact STEADY-STATE
 * solution and therefore never visibly moves, this uses the Navier-Stokes solver with
 * mu > 0, so the vortex genuinely decays over time: u ~ exp(-nu (kx^2+ky^2) t), and total
 * kinetic energy KE(t) = KE(0) * exp(-4 nu t).
 *
 * Physics parameters match dgfem/tests/solver/taylor_green_viscous_test.cpp exactly (already
 * validated there: measured KE decay rate within 20-30% of the theoretical 4*nu on a coarse
 * 9x9-cell mesh via IMEX). This example reuses that validated (gamma, rho0, U0, mu, IMEX)
 * combination but at a finer mesh for a cleaner visualization, and prints the same KE-decay
 * check inline so the run is self-validating, not just pretty pictures.
 */

#include "dgfem/core/space.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/utils/mesh_creation.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <cmath>

#include <iomanip>
#include <iostream>
#include <memory>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;

double kinetic_energy(const std::shared_ptr<dgfem::DGMesh>& mesh, const Eigen::MatrixXd& frame,
                      double gamma) {
    auto space = mesh->get_dg_space();
    const auto& phi = space->get_volume_basis_values();
    const auto& quad_wts = space->get_volume_quad()->weights;
    const int n_basis = space->get_basis()->get_n_basis();

    double ke = 0.0;
    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        const Eigen::VectorXd& J_det = elem_data.at("J_det_vol");
        for (int q = 0; q < quad_wts.size(); ++q) {
            Eigen::Vector4d U = Eigen::Vector4d::Zero();
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 4; ++v) {
                    U[v] += frame(elem, i * 4 + v) * phi(q, i);
                }
            }
            const double rho = U[0];
            const double ke_density = 0.5 * (U[1] * U[1] + U[2] * U[2]) / rho;
            ke += ke_density * quad_wts(q) * std::abs(J_det(q));
        }
    }
    return ke;
}

}  // namespace

int main() {
    try {
        std::cout << "=== DGFEM Viscous Taylor-Green Vortex ===\n";

        // Same parameters as the validated gtest (taylor_green_viscous_test.cpp).
        constexpr double gamma = 1.4;
        constexpr double prandtl = 0.72;
        constexpr double penalty = 10.0;
        constexpr double rho0 = 1.0;
        constexpr double U0 = 0.2;   // peak velocity (Mach ~ 0.2 with c0 = 1)
        constexpr double mu = 0.05;  // dynamic viscosity => nu = mu/rho0 (stiff: needs IMEX)
        const double nu = mu / rho0;
        const double p0 = 1.0 / gamma;  // c0 = sqrt(gamma p0 / rho0) = 1

        const double L = 2.0 * kPi;

        // Finer than the gtest's validation mesh (dx=0.7, ~9x9 cells) purely for a cleaner
        // visualization; physics (gamma/U0/mu/order/IMEX) are unchanged from the validated case.
        constexpr double dx = 0.1;
        constexpr int order = 2;

        std::cout << "  Re-like parameter nu = mu/rho0 = " << nu << "\n";
        std::cout << "  Theoretical KE decay rate (4 nu) = " << 4.0 * nu << "\n";

        dgfem::MeshCreator::initialize_gmsh();
        auto mesh = dgfem::MeshCreator::create_rectangular_mesh(dx, false, 0.0, L, 0.0, L);
        auto space = std::make_shared<dgfem::DGSpace>(mesh->get_element_type(), order);
        mesh->initialize_dg_space(space, 4);

        mesh->set_periodic_boundaries("Left", "Right");
        mesh->set_periodic_boundaries("Bottom", "Top");
        std::cout << "  Boundary conditions: PERIODIC\n";
        std::cout << "  Elements: " << mesh->get_n_elements() << "\n";

        auto ic = [=](const Eigen::Vector2d& x) -> Eigen::Vector4d {
            const double u = U0 * std::cos(x[0]) * std::sin(x[1]);
            const double v = -U0 * std::sin(x[0]) * std::cos(x[1]);
            const double p =
                p0 + (rho0 * U0 * U0 / 4.0) * (std::cos(2.0 * x[0]) + std::cos(2.0 * x[1]));
            return dgfem::primitive_to_conserved(Eigen::Vector4d(rho0, u, v, p), gamma);
        };

        constexpr double dt = 1.0e-3;
        constexpr double T_final = 1.0;
        constexpr int save_every = 50;

        std::cout << "\n--- Time Stepping (IMEX) ---\n";
        std::cout << "  dt = " << dt << ", T_final = " << T_final << "\n";
        std::cout << "  Total steps: " << static_cast<int>(T_final / dt) << "\n";

        dgfem::Timer timer("Viscous Taylor-Green solve");
        dgfem::NavierStokesDGSolver solver(mesh, gamma, mu, prandtl, penalty);
        solver.set_implicit_viscous(true);

        std::cout << "\n--- Solving ---\n";
        auto solutions = solver.solve(ic, T_final, dt, save_every);

        std::cout << "\n--- Kinetic Energy Decay Check ---\n";
        std::vector<double> ke, times;
        for (size_t k = 0; k < solutions.size(); ++k) {
            ke.push_back(kinetic_energy(mesh, solutions[k], gamma));
            times.push_back(static_cast<double>(k) * save_every * dt);
            std::cout << "  t = " << std::fixed << std::setprecision(3) << times.back()
                      << "  KE = " << std::scientific << std::setprecision(6) << ke.back() << "\n";
        }

        const double t_end = times.back();
        const double r_measured = -std::log(ke.back() / ke.front()) / t_end;
        const double r_theory = 4.0 * nu;
        std::cout << std::fixed << std::setprecision(4);
        std::cout << "\n  Measured decay rate: " << r_measured << "\n";
        std::cout << "  Theoretical decay rate (4 nu): " << r_theory << "\n";
        std::cout << "  Ratio (measured/theory): " << r_measured / r_theory << "\n";
        if (r_measured > 0.8 * r_theory && r_measured < 1.3 * r_theory) {
            std::cout << "  -> within the validated 20-30% band.\n";
        } else {
            std::cout << "  -> WARNING: outside the validated 20-30% band; treat this run with "
                         "suspicion before trusting the VTK output.\n";
        }

        std::cout << "\n--- Exporting " << solutions.size() << " frames to VTK ---\n";
        for (size_t i = 0; i < solutions.size(); ++i) {
            dgfem::VTKWriter::write_euler_solution(
                mesh, solutions[i], "../../output/taylor_green_viscous_" + std::to_string(i), gamma,
                2);
        }
        std::cout << "  Wrote output/taylor_green_viscous_0.vtk .. " << solutions.size() - 1
                  << ".vtk\n";

        dgfem::MeshCreator::finalize_gmsh();
        std::cout << "\n=== Viscous Taylor-Green Test COMPLETED! ===\n";
        return 0;

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        dgfem::MeshCreator::finalize_gmsh();
        return 1;
    }
}
