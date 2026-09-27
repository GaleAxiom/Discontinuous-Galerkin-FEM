/**
 * @file steady_convergence_test.cpp
 * @brief W5b normalised per-equation steady residuals and the steady stop criterion
 * (SteadyResidualMonitor), and their use by CompressibleDGSolverBase::solve_to_steady_state on
 * the pipe example's physics (body-forced laminar channel, isothermal walls, Re = 100) on a
 * coarse mesh.
 */

#include <cmath>
#include <cstdlib>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/solver/steady_convergence.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/body_forced_navier_stokes_weak_formulation.hpp>
#include <filesystem>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

TEST(SteadyResidualMonitorTest, RelativeDropIsPerEquationAgainstTheInitialResidual) {
    SteadyConvergenceCriterion c;
    c.relative_tol = 1.0e-3;
    SteadyResidualMonitor monitor(c);
    EXPECT_FALSE(monitor.record(0, {1.0, 100.0}).converged);
    // Combined L2 dropped by > 1e3 but equation 0 only by 1e2: not converged.
    const auto& r1 = monitor.record(1, {1.0e-2, 1.0e-3});
    EXPECT_FALSE(r1.converged);
    EXPECT_NEAR(r1.max_relative, 1.0e-2, 1e-15);
    EXPECT_NEAR(r1.normalized[1], 1.0e-5, 1e-18);
    const auto& r2 = monitor.record(2, {1.0e-3, 1.0e-3});
    EXPECT_TRUE(r2.converged);
    EXPECT_NEAR(monitor.orders_dropped(), 3.0, 1e-12);
}

TEST(SteadyResidualMonitorTest, ZeroInitialEquationUsesTheFlooredReference) {
    SteadyConvergenceCriterion c;
    c.relative_tol = 1.0e-6;
    c.reference_floor_rel = 1.0e-4;
    SteadyResidualMonitor monitor(c);
    monitor.record(0, {2.0, 0.0});
    ASSERT_EQ(monitor.measured_reference().size(), 2U);
    EXPECT_DOUBLE_EQ(monitor.measured_reference()[1], 2.0e-4);
    EXPECT_FALSE(monitor.record(1, {1.0e-7, 1.0e-9}).converged);  // 1e-9/2e-4 = 5e-6 > 1e-6
    EXPECT_TRUE(monitor.record(2, {1.0e-7, 1.0e-10}).converged);
}

TEST(SteadyResidualMonitorTest, AbsoluteToleranceUsesFixedScalesAndCanBeRequiredTogether) {
    SteadyConvergenceCriterion c;
    c.absolute_tol = 1.0e-6;
    c.reference_scales = {10.0, 0.1};
    SteadyResidualMonitor abs_only(c);
    EXPECT_FALSE(abs_only.record(0, {1.0e-6, 1.0e-6}).converged);  // 1e-6 / 0.1 = 1e-5
    EXPECT_TRUE(abs_only.record(1, {0.9e-5, 1.0e-8}).converged);
    EXPECT_NEAR(abs_only.history().back().normalized[0], 0.9e-6, 1e-20);

    c.relative_tol = 1.0e-3;
    c.require_both = true;
    SteadyResidualMonitor both(c);
    both.record(0, {1.0e-3, 1.0e-3});
    EXPECT_FALSE(both.record(1, {2.0e-6, 1.0e-8}).converged);  // abs ok, rel 2e-3 > 1e-3
    EXPECT_TRUE(both.record(2, {1.0e-7, 1.0e-8}).converged);

    SteadyConvergenceCriterion raw;
    raw.absolute_tol = 1.0e-12;  // no scales: raw per-equation absolute tolerance
    SteadyResidualMonitor raw_monitor(raw);
    EXPECT_FALSE(raw_monitor.record(0, {2.0e-7, 1.0e-13}).converged);
}

TEST(SteadyResidualMonitorTest, ReferenceWindowTakesTheMaximumOfTheFirstRecords) {
    SteadyConvergenceCriterion c;
    c.relative_tol = 0.1;
    c.reference_window = 2;
    SteadyResidualMonitor monitor(c);
    monitor.record(0, {1.0});
    monitor.record(1, {5.0});
    EXPECT_DOUBLE_EQ(monitor.measured_reference()[0], 5.0);
    EXPECT_TRUE(monitor.record(2, {0.5}).converged);
    EXPECT_THROW(SteadyResidualMonitor(SteadyConvergenceCriterion{0.1, 0.0, {}, false, -1}),
                 std::invalid_argument);

    // reference_window = 0: running peak (a residual that first grows, then decays).
    c.reference_window = 0;
    SteadyResidualMonitor peak(c);
    peak.record(0, {1.0});
    EXPECT_FALSE(peak.record(1, {100.0}).converged);
    EXPECT_FALSE(peak.record(2, {20.0}).converged);
    EXPECT_DOUBLE_EQ(peak.measured_reference()[0], 100.0);
    EXPECT_TRUE(peak.record(3, {9.0}).converged);
}

namespace {

/**
 * The pipe example's physics (pipe_gt1_laminar_config.yaml: Re = 100, mu = 1e-3, Pr = 0.72,
 * penalty 1, isothermal walls T = 1) on a coarse 1 x 10 p = 1 strip, started from the analytic
 * velocity profile at uniform T = 1 exactly as the example.
 */
struct PipeCase {
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<BodyForcedNavierStokesWeakFormulation> weak_form;
    double force_x = 0.0;
    double mu = 1.0e-3;
    double height = 1.0;
    std::function<DynVec(const Vec2&)> ic;
};

PipeCase make_pipe_case(double dx) {
    PipeCase c;
    const double gamma = 1.4;
    const double re_target = 100.0;
    const double u_bulk = re_target * c.mu / c.height;
    c.force_x = 12.0 * c.mu * u_bulk / (c.height * c.height);
    c.mesh = MeshSetup::create_standard_mesh(false, 1, dx, 4, 0.0, dx, 0.0, c.height);
    c.mesh->set_periodic_boundaries("Left", "Right");
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         DynVec{1.0, 0.0, 0.0, 1.0});
    wall->set_isothermal_wall_temperature(1.0);
    c.mesh->set_boundary_condition_euler("Bottom", wall);
    c.mesh->set_boundary_condition_euler("Top", wall);
    c.weak_form =
        std::make_shared<BodyForcedNavierStokesWeakFormulation>(gamma, c.mu, 0.72, 1.0, c.force_x);
    const double f = c.force_x;
    const double mu = c.mu;
    const double h = c.height;
    c.ic = [gamma, f, mu, h](const Vec2& x) -> DynVec {
        const double u = f / (2.0 * mu) * x[1] * (h - x[1]);
        return primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
    };
    return c;
}

}  // namespace

TEST(SteadyResidualMonitorTest, EquationScalesMakeTheFloorAndCombinedNormUnitConsistent) {
    // Equation 0 has large units (e.g. rho E ~ 1e3), equation 1 small (rho ~ 1). Residuals
    // (1e3, 1e-2) are the SAME relative size 1 and 1e-2 per unit magnitude. Unscaled, the floor
    // 1e-3 * 1e3 = 1 would lift equation 1's reference 100x; scaled it must not.
    SteadyConvergenceCriterion c;
    c.relative_tol = 1.0e-6;
    c.reference_floor_rel = 1.0e-3;
    SteadyResidualMonitor unscaled(c);
    unscaled.record(0, {1.0e3, 1.0e-2});
    EXPECT_DOUBLE_EQ(unscaled.measured_reference()[1], 1.0);
    c.equation_scales = {1.0e3, 1.0};
    SteadyResidualMonitor scaled(c);
    const auto& r0 = scaled.record(0, {1.0e3, 1.0e-2});
    EXPECT_DOUBLE_EQ(scaled.measured_reference()[1], 1.0e-2);
    EXPECT_NEAR(r0.scaled_l2, std::sqrt(1.0 + 1.0e-4), 1e-14);
    EXPECT_NEAR(r0.total_l2, std::hypot(1.0e3, 1.0e-2), 1e-9);
    // Floor in scaled units: equation 1 with residual 1e-8 (scaled 1e-8 << 1e-3 x 1) is lifted to
    // 1e-3 x 1 x s_1 = 1e-3.
    SteadyResidualMonitor floored(c);
    floored.record(0, {1.0e3, 1.0e-8});
    EXPECT_DOUBLE_EQ(floored.measured_reference()[1], 1.0e-3);
    c.equation_scales = {1.0};
    EXPECT_THROW(SteadyResidualMonitor(c).record(0, {1.0, 2.0}), std::invalid_argument);
    c.equation_scales = {1.0, 0.0};
    EXPECT_THROW(SteadyResidualMonitor{c}, std::invalid_argument);
}

TEST(SteadyResidualMonitorTest, MassWeightedNormIsThePhysicalL2Norm) {
    // Two 1D P1 elements of widths 1 and 1e-2 (Legendre basis 1, x on [-1,1]; M = h/2 diag(2,
    // 2/3)). A unit coefficient on the thin element counts 1e-2 as much as on the thick one;
    // the unweighted coefficient norm treats them equally.
    std::vector<DView2> mass;
    for (double h : {1.0, 1.0e-2}) {
        DView2 m("m", 2, 2);
        m(0, 0) = h;
        m(1, 1) = h / 3.0;
        mass.push_back(m);
    }
    // n_vars = 1: flat = [e0 c0, e0 c1, e1 c0, e1 c1].
    const std::vector<double> thick{1.0, 0.0, 0.0, 0.0};
    const std::vector<double> thin{0.0, 0.0, 1.0, 0.0};
    EXPECT_NEAR(SteadyResidualMonitor::per_equation_mass_l2(thick, 1, mass)[0], 1.0, 1e-15);
    EXPECT_NEAR(SteadyResidualMonitor::per_equation_mass_l2(thin, 1, mass)[0], 0.1, 1e-15);
    EXPECT_NEAR(SteadyResidualMonitor::per_equation_l2(thin, 1)[0], 1.0, 1e-15);
    const std::vector<double> two_vars{3.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0};
    const auto r = SteadyResidualMonitor::per_equation_mass_l2(two_vars, 2, mass);
    EXPECT_NEAR(r[0], 3.0, 1e-14);
    EXPECT_NEAR(r[1], std::sqrt(1.0 / 3.0), 1e-14);
    EXPECT_THROW((void)SteadyResidualMonitor::per_equation_mass_l2(thick, 2, mass),
                 std::invalid_argument);
}

TEST(SteadyConvergenceSolverTest, PipePhysicsAbsoluteToleranceIsUnreachableButRelativeStops) {
    // Before (fail-before evidence): the pipe example's raw absolute tolerance 1e-12 on the
    // assembled residual is not reached in max_steps (explicit local time stepping at the
    // example's CFL 0.6), so the solve reports NOT converged.
    constexpr int kMaxSteps = 1500;
    {
        PipeCase c = make_pipe_case(0.1);
        NavierStokesDGSolver solver(c.mesh, c.weak_form);
        solver.set_verbose(false);
        (void)solver.solve_to_steady_state(c.ic, kMaxSteps, 1.0e-12, 1000000, 0.6);
        EXPECT_FALSE(solver.step_control_stats().steady_converged);
        EXPECT_TRUE(solver.step_control_stats().reached_max_steps);
    }
    // After: a normalised per-equation relative criterion (the absolute test disabled with
    // residual_tol = 0) stops the same solve once every equation dropped by 10x below its peak
    // (reference_window = 0: this start is the analytic velocity profile, so the residual first
    // grows while the temperature field develops).
    PipeCase c = make_pipe_case(0.1);
    NavierStokesDGSolver solver(c.mesh, c.weak_form);
    solver.set_verbose(false);
    SteadyConvergenceCriterion criterion;
    criterion.relative_tol = 1.0e-1;
    criterion.reference_window = 0;
    solver.set_steady_convergence_criterion(criterion);
    (void)solver.solve_to_steady_state(c.ic, kMaxSteps, 0.0, 1000000, 0.6);
    EXPECT_TRUE(solver.step_control_stats().steady_converged);
    EXPECT_FALSE(solver.step_control_stats().reached_max_steps);
    const auto& history = solver.steady_residual_history();
    ASSERT_GT(history.size(), 2U);
    EXPECT_LT(static_cast<int>(history.size()), kMaxSteps);
    EXPECT_TRUE(history.back().converged);
    EXPECT_LE(history.back().max_relative, 1.0e-1);
    ASSERT_EQ(history.front().per_equation.size(), 4U);
}

TEST(SteadyConvergenceSolverTest, PipePhysicsPseudoTransientNewtonDropsTenOrders) {
    PipeCase c = make_pipe_case(0.1);
    NavierStokesDGSolver solver(c.mesh, c.weak_form);
    solver.set_verbose(false);
    PseudoTransientConfig config;
    config.criterion.relative_tol = 1.0e-10;
    config.criterion.reference_window = 0;
    config.max_steps = 100;
    config.verbose = std::getenv("DGFEM_W5B_OUT") != nullptr;
    const PseudoTransientResult r = solver.solve_to_steady_state_ptc(c.ic, config);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_TRUE(solver.step_control_stats().steady_converged);
    EXPECT_GE(r.orders_dropped, 10.0);
    EXPECT_LT(r.steps, 60);
    EXPECT_EQ(r.symbolic_factorizations, 1);
    // Cell-average velocity against the analytic Poiseuille profile (p = 1, 10 cells).
    const DView2 flat = solver.flatten_state(r.state);
    double max_rel = 0.0;
    for (int e = 0; e < c.mesh->get_n_elements(); ++e) {
        const DView2 vertices = c.mesh->get_element_vertices(e);
        double y0 = 1e30;
        double y1 = -1e30;
        for (int k = 0; k < static_cast<int>(vertices.extent(0)); ++k) {
            y0 = std::min(y0, vertices(k, 1));
            y1 = std::max(y1, vertices(k, 1));
        }
        // Mean of f/(2 mu) y (H - y) over [y0, y1].
        auto antiderivative = [&](double y) {
            return c.force_x / (2.0 * c.mu) * (c.height * y * y / 2.0 - y * y * y / 3.0);
        };
        const double u_avg = (antiderivative(y1) - antiderivative(y0)) / (y1 - y0);
        const double u_h = flat(e, 1) / flat(e, 0);
        max_rel = std::max(max_rel, std::abs(u_h - u_avg) / u_avg);
    }
    EXPECT_LT(max_rel, 0.05);
    if (const char* dir = std::getenv("DGFEM_W5B_OUT")) {
        std::filesystem::create_directories(dir);
        r.write_csv(std::string(dir) + "/pipe_physics_ptc_history.csv");
        std::cout << "PIPE_PTC steps=" << r.steps << " orders=" << r.orders_dropped
                  << " refreshes=" << r.jacobian_refreshes << " evals=" << r.residual_evaluations
                  << " wall=" << r.wall_seconds << " max_rel_u=" << max_rel << std::endl;
    }
}

// Experiment (not part of the suite): how far the explicit pipe-physics solve gets in a given
// number of steps. DGFEM_W5B_STEPS / DGFEM_W5B_DX select the run.
TEST(SteadyConvergenceSolverTest, DISABLED_PipePhysicsExplicitDecayExperiment) {
    const int steps =
        std::getenv("DGFEM_W5B_STEPS") ? std::atoi(std::getenv("DGFEM_W5B_STEPS")) : 10000;
    const double dx = std::getenv("DGFEM_W5B_DX") ? std::atof(std::getenv("DGFEM_W5B_DX")) : 0.1;
    PipeCase c = make_pipe_case(dx);
    NavierStokesDGSolver solver(c.mesh, c.weak_form);
    solver.set_verbose(false);
    SteadyConvergenceCriterion criterion;
    criterion.relative_tol = 1.0e-14;
    criterion.reference_window = 0;
    solver.set_steady_convergence_criterion(criterion);
    (void)solver.solve_to_steady_state(c.ic, steps, 0.0, 1000000, 0.6);
    const auto& h = solver.steady_residual_history();
    for (size_t i = 0; i < h.size(); i += std::max<size_t>(1, h.size() / 20)) {
        std::cout << "EXPLICIT step=" << h[i].iteration << " total=" << h[i].total_l2
                  << " max_rel=" << h[i].max_relative << std::endl;
    }
    std::cout << "EXPLICIT final step=" << h.back().iteration << " total=" << h.back().total_l2
              << " max_rel=" << h.back().max_relative << std::endl;
}
