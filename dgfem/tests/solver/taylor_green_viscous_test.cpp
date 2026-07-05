/**
 * @file taylor_green_viscous_test.cpp
 * @brief Viscous decay of a Taylor-Green vortex (canonical Navier-Stokes benchmark).
 *
 * The 2D Taylor-Green vortex is a smooth, fully periodic flow whose velocity field
 * decays under viscosity as u ~ exp(-2 nu t), so the total kinetic energy decays as
 *     KE(t) = KE(0) * exp(-4 nu t),   nu = mu / rho.
 * This exercises the full pipeline on a genuinely unsteady 2D vortical flow with
 * periodic connectivity on every side (so the viscous volume + interior-face SIPG
 * terms are what drive the dissipation), and provides a *quantitative* check that
 * the measured energy-decay rate matches the physical viscous rate.
 */

#include <Eigen/Dense>
#include <cmath>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/solver/weak_form.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <iostream>
#include <memory>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

constexpr double kPi = 3.14159265358979323846;

/// Total kinetic energy KE = integral of 0.5 * rho * |u|^2 over the domain.
[[nodiscard]] double kinetic_energy(const std::shared_ptr<DGMesh>& mesh,
                                    const Eigen::MatrixXd& frame, double gamma) {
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
            const double ke_density = 0.5 * (U[1] * U[1] + U[2] * U[2]) / rho;  // 0.5 rho |u|^2
            ke += ke_density * quad_wts(q) * std::abs(J_det(q));
        }
    }
    return ke;
}

}  // namespace

class NavierStokesTaylorGreenViscousTest : public ::testing::Test {
protected:
    void SetUp() override { MeshCreator::initialize_gmsh(); }
    void TearDown() override { MeshCreator::finalize_gmsh(); }
};

TEST_F(NavierStokesTaylorGreenViscousTest, KineticEnergyDecaysAtViscousRate) {
    constexpr double gamma = 1.4;
    constexpr double prandtl = 0.72;
    constexpr double penalty = 10.0;
    constexpr double rho0 = 1.0;
    constexpr double U0 = 0.2;   // peak velocity (Mach ~ 0.2 with c0 = 1)
    constexpr double mu = 0.05;  // dynamic viscosity => nu = mu/rho0 (stiff: needs IMEX)
    const double nu = mu / rho0;
    const double p0 = 1.0 / gamma;  // c0 = sqrt(gamma p0 / rho0) = 1

    const double L = 2.0 * kPi;
    constexpr double dx = 0.7;  // ~9 cells across the period
    constexpr int order = 2;

    auto mesh = MeshCreator::create_rectangular_mesh(dx, false, 0.0, L, 0.0, L);
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), order);
    mesh->initialize_dg_space(space, 4);

    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");

    auto initial_condition = [=](const Eigen::Vector2d& x) -> Eigen::Vector4d {
        const double u = U0 * std::cos(x[0]) * std::sin(x[1]);
        const double v = -U0 * std::sin(x[0]) * std::cos(x[1]);
        const double p =
            p0 + (rho0 * U0 * U0 / 4.0) * (std::cos(2.0 * x[0]) + std::cos(2.0 * x[1]));
        return primitive_to_conserved(Eigen::Vector4d(rho0, u, v, p), gamma);
    };

    // dt = 1e-2 with mu = 0.05 is far beyond the explicit viscous stability limit (the explicit
    // scheme diverges immediately here); IMEX treats the viscous term implicitly so dt is bounded
    // only by the mild convective CFL.
    constexpr double dt = 1.0e-2;
    constexpr double T_final = 1.0;
    constexpr int save_every = 10;

    NavierStokesDGSolver solver(mesh, gamma, mu, prandtl, penalty);
    solver.set_implicit_viscous(true);
    auto frames = solver.solve(initial_condition, T_final, dt, save_every);
    ASSERT_GE(frames.size(), 3u);

    // Kinetic energy at each saved frame (frame k is at t = k * save_every * dt).
    std::vector<double> ke, times;
    for (size_t k = 0; k < frames.size(); ++k) {
        ke.push_back(kinetic_energy(mesh, frames[k], gamma));
        times.push_back(static_cast<double>(k) * save_every * dt);
    }
    ASSERT_TRUE(std::isfinite(ke.back())) << "Solution diverged (non-finite kinetic energy)";

    // Net dissipation: viscosity must remove kinetic energy over the run. (Compressible TG
    // carries small acoustic oscillations in KE, so we check the net envelope, not every step.)
    EXPECT_LT(ke.back(), ke.front()) << "Viscosity failed to dissipate kinetic energy";

    // Measured decay rate from KE(t) = KE(0) exp(-r t); theory: r = 4 nu.
    const double t_end = times.back();
    const double r_measured = -std::log(ke.back() / ke.front()) / t_end;
    const double r_theory = 4.0 * nu;
    std::cout << "Taylor-Green: KE0 = " << ke.front() << ", KE(" << t_end << ") = " << ke.back()
              << ", measured decay rate = " << r_measured << ", theory (4 nu) = " << r_theory
              << " (ratio " << r_measured / r_theory << ")" << std::endl;

    // With the viscous term treated implicitly (IMEX), the measured energy-decay rate should
    // match the physical 4 nu closely; a modest band absorbs the coarse-mesh numerical
    // dissipation and the first-order IMEX temporal error.
    EXPECT_GT(r_measured, 0.8 * r_theory) << "Decay slower than physical viscosity";
    EXPECT_LT(r_measured, 1.3 * r_theory) << "Excess (non-physical) dissipation";
}
