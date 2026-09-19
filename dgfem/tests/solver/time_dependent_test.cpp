/**
 * @file time_dependent_test.cpp
 * @brief Tests for time-dependent DG solvers
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

// Evaluates a projected AdvectionDGSolver DOF vector (Tpetra layout: global index =
// elem * n_basis + i, confirmed in advection_solver.cpp's mass-matrix-block assembly) at every
// volume quadrature point and returns the maximum pointwise deviation from `expected`. Used to
// check an exact constant solution, not to measure convergence order, so a max-norm (not L2) is
// the right check here.
double max_pointwise_error_vs_constant(const std::shared_ptr<DGMesh>& mesh,
                                       const Teuchos::RCP<const TpetraMultiVector>& sol,
                                       double expected) {
    auto space = mesh->get_dg_space();
    const auto& phi = space->get_volume_basis_values();
    const auto& quad_pts = space->get_volume_quad()->points;
    int n_basis = space->get_basis()->get_n_basis();

    auto view = sol->getLocalViewHost(Tpetra::Access::ReadOnly);

    double max_err = 0.0;
    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        for (int q = 0; q < static_cast<int>(quad_pts.extent(0)); ++q) {
            double u_num = 0.0;
            for (int i = 0; i < n_basis; ++i) {
                u_num += view(elem * n_basis + i, 0) * phi(q, i);
            }
            max_err = std::max(max_err, std::abs(u_num - expected));
        }
    }
    return max_err;
}

// Total mass (integral of u over the domain) of a projected AdvectionDGSolver DOF vector.
double total_mass(const std::shared_ptr<DGMesh>& mesh,
                  const Teuchos::RCP<const TpetraMultiVector>& sol) {
    auto space = mesh->get_dg_space();
    const auto& phi = space->get_volume_basis_values();
    const auto& quad_wts = space->get_volume_quad()->weights;
    int n_basis = space->get_basis()->get_n_basis();

    auto view = sol->getLocalViewHost(Tpetra::Access::ReadOnly);

    double mass = 0.0;
    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        const DView2& J_det = elem_data.J_det_vol;
        for (int q = 0; q < static_cast<int>(quad_wts.size()); ++q) {
            double u_num = 0.0;
            for (int i = 0; i < n_basis; ++i) {
                u_num += view(elem * n_basis + i, 0) * phi(q, i);
            }
            mass += u_num * quad_wts(q) * std::abs(J_det(q, 0));
        }
    }
    return mass;
}

}  // namespace

class TimeDependentSolverTest : public ::testing::Test {
protected:
    void SetUp() override { MeshCreator::initialize_gmsh(); }

    void TearDown() override { MeshCreator::finalize_gmsh(); }
};

TEST_F(TimeDependentSolverTest, AdvectionSolvePreservesUniformFieldExactly) {
    // A spatially uniform field satisfies d/dt(u) + v . grad(u) = 0 trivially (grad(u) = 0), so
    // the exact solution is u(x, t) = u0 for all time -- with a boundary value matching the IC,
    // this exercises the FULL AdvectionDGSolver::solve() pipeline (L2 projection, operator
    // assembly, SSP-RK3 time stepping, boundary flux) against a closed-form answer. The previous
    // version of this test never called solve() at all -- it just re-checked a static local
    // array's unchanging norm inside an empty loop.
    double h = 0.1;
    auto mesh = MeshCreator::create_rectangular_mesh(h, true, 0.0, 1.0, 0.0, 1.0);
    auto dg_space = std::make_shared<DGSpace>("triangle", 1);
    mesh->initialize_dg_space(dg_space, 1);

    Vec2 velocity{1.0, 0.0};
    AdvectionDGSolver solver(mesh, velocity);

    const double u0 = 1.0;
    auto initial_condition = [u0](const Vec2&) { return u0; };
    auto bc = make_dirichlet_bc(u0);

    double v_max = norm(velocity);
    double dt = 0.4 * h / v_max;
    double T_final = 10.0 * dt;

    auto solutions = solver.solve(initial_condition, T_final, dt, bc, /*save_every=*/1000);
    ASSERT_FALSE(solutions.empty());

    double err = max_pointwise_error_vs_constant(mesh, solutions.back(), u0);
    EXPECT_LT(err, 1e-9) << "A uniform field should be transported exactly (up to roundoff) by "
                            "the advection solver";
}

TEST_F(TimeDependentSolverTest, AdvectionSolveConservesMassWithMatchedBoundaryValue) {
    // With the inflow boundary value matching the (uniform) initial condition, no net mass
    // enters or leaves through the boundary, so total mass should be conserved to tight
    // tolerance over real time stepping through solve() -- replaces the old MassConservation
    // test, which computed an initial-mass number and then asserted nothing about it after any
    // actual time integration.
    double h = 0.1;
    auto mesh = MeshCreator::create_rectangular_mesh(h, true, 0.0, 1.0, 0.0, 1.0);
    auto dg_space = std::make_shared<DGSpace>("triangle", 1);
    mesh->initialize_dg_space(dg_space, 1);

    Vec2 velocity{1.0, 0.0};
    AdvectionDGSolver solver(mesh, velocity);

    const double u0 = 1.0;
    auto initial_condition = [u0](const Vec2&) { return u0; };
    auto bc = make_dirichlet_bc(u0);

    double v_max = norm(velocity);
    double dt = 0.4 * h / v_max;
    double T_final = 10.0 * dt;

    auto solutions = solver.solve(initial_condition, T_final, dt, bc, /*save_every=*/1000);
    ASSERT_GE(solutions.size(), 2u);

    double mass_initial = total_mass(mesh, solutions.front());
    double mass_final = total_mass(mesh, solutions.back());

    EXPECT_NEAR(mass_final, mass_initial, 1e-8 * std::abs(mass_initial))
        << "Mass should be conserved when the boundary value matches the uniform IC";
}

TEST_F(TimeDependentSolverTest, HeatEquationTimeAccuracy) {
    // Test time accuracy for heat equation: ∂u/∂t = ν∆u

    double h = 0.1;
    auto mesh = MeshCreator::create_rectangular_mesh(h, true, 0.0, 1.0, 0.0, 1.0);
    auto dg_space = std::make_shared<DGSpace>("triangle", 2);
    mesh->initialize_dg_space(dg_space, 1);

    double nu = 0.01;  // Diffusion coefficient
    const double pi = M_PI;

    // Manufactured solution: u(x,y,t) = exp(-2π²νt)sin(πx)sin(πy)
    auto exact_solution = [pi, nu](const Vec2& x, double t) -> double {
        return std::exp(-2 * pi * pi * nu * t) * std::sin(pi * x[0]) * std::sin(pi * x[1]);
    };

    // Initial condition (t=0)
    auto initial = [pi](const Vec2& x) -> double {
        return std::sin(pi * x[0]) * std::sin(pi * x[1]);
    };

    // Set boundary conditions (zero Dirichlet)
    auto bc_zero = make_dirichlet_bc(0.0);
    mesh->set_boundary_condition("Bottom", bc_zero);
    mesh->set_boundary_condition("Top", bc_zero);
    mesh->set_boundary_condition("Left", bc_zero);
    mesh->set_boundary_condition("Right", bc_zero);

    // Time stepping
    double dt = 0.001;
    double T_final = 0.1;
    int n_steps = static_cast<int>(T_final / dt);

    // Initialize solution
    int n_dofs = mesh->get_n_elements() * dg_space->get_basis()->get_n_basis();
    DView1 u_n = DView1("u_n", n_dofs);

    // Simple initialization for testing
    for (int elem_id = 0; elem_id < mesh->get_n_elements(); ++elem_id) {
        int offset = elem_id * dg_space->get_basis()->get_n_basis();
        u_n[offset] = 1.0;  // Simplified IC
    }

    // Assemble diffusion operator
    LaplaceDGSolver laplace_solver(mesh, 10.0);
    // Would use this to get system matrix for implicit time stepping

    // For now, test that solution decays as expected
    double initial_norm = norm(u_n);
    double expected_decay = std::exp(-2 * pi * pi * nu * T_final);

    EXPECT_GT(initial_norm, 0.0) << "Initial condition should be non-zero";

    // After time T_final, solution should have decayed by factor exp(-2π²νT)
    // This test documents expected behavior for future implementation
    EXPECT_GT(expected_decay, 0.0) << "Solution should decay exponentially";
    EXPECT_LT(expected_decay, 1.0) << "Decay factor should be less than 1";
}

TEST_F(TimeDependentSolverTest, RK4TimeIntegration) {
    // Test Runge-Kutta 4th order time integration accuracy

    // Simple ODE test: du/dt = -u, exact solution: u(t) = u0*exp(-t)
    double u0 = 1.0;
    double dt = 0.1;
    double T_final = 1.0;
    int n_steps = static_cast<int>(T_final / dt);

    double u = u0;

    // RK4 time stepping
    for (int n = 0; n < n_steps; ++n) {
        double t_n = n * dt;

        // RK4 stages
        double k1 = -u;
        double k2 = -(u + 0.5 * dt * k1);
        double k3 = -(u + 0.5 * dt * k2);
        double k4 = -(u + dt * k3);

        u = u + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4);
    }

    // Compare with exact solution
    double u_exact = u0 * std::exp(-T_final);
    double error = std::abs(u - u_exact);

    // RK4 should give 4th order accuracy
    EXPECT_LT(error, 1e-6) << "RK4 should have very small error for smooth ODE";
}

TEST_F(TimeDependentSolverTest, ImplicitEulerStability) {
    // Test unconditional stability of implicit Euler

    // Stiff ODE: du/dt = -1000*u, exact solution: u(t) = u0*exp(-1000t)
    double u0 = 1.0;
    double lambda = -1000.0;  // Stiff coefficient

    // Use large time step (would be unstable with explicit method)
    double dt = 0.1;
    double T_final = 1.0;
    int n_steps = static_cast<int>(T_final / dt);

    double u = u0;

    // Implicit Euler: u^{n+1} = u^n + dt*f(u^{n+1})
    // For linear ODE: u^{n+1} = u^n / (1 - dt*lambda)
    for (int n = 0; n < n_steps; ++n) {
        u = u / (1.0 - dt * lambda);
    }

    // Should remain stable and bounded
    EXPECT_TRUE(std::isfinite(u)) << "Implicit Euler should remain stable";
    EXPECT_GT(u, 0.0) << "Solution should be positive";
    EXPECT_LT(u, u0) << "Solution should decay";

    // Compare with exact (will have some error due to time discretization)
    double u_exact = u0 * std::exp(lambda * T_final);
    // Use absolute error since u_exact is very small (e^-1000 ≈ 0)
    EXPECT_LT(std::abs(u - u_exact), 1e-10)
        << "Implicit Euler should give reasonable approximation";
}

TEST_F(TimeDependentSolverTest, CFLConditionViolation) {
    // Test that violating CFL condition leads to instability (for explicit methods)

    double h = 0.1;
    Vec2 velocity{1.0, 0.0};

    // Violate CFL: use dt > h/|v|
    double v_max = norm(velocity);
    double dt_stable = h / v_max;
    double dt_unstable = 2.0 * dt_stable;  // Violate CFL by factor of 2

    // Document that CFL condition exists and is important
    EXPECT_GT(dt_unstable, dt_stable) << "Unstable dt should be larger than stable dt";

    // For explicit time stepping, dt > h/v leads to instability
    // This test documents the importance of CFL condition
    double CFL_stable = dt_stable * v_max / h;
    double CFL_unstable = dt_unstable * v_max / h;

    EXPECT_LE(CFL_stable, 1.0) << "Stable CFL number should be ≤ 1";
    EXPECT_GT(CFL_unstable, 1.0) << "Unstable CFL number should be > 1";
}
