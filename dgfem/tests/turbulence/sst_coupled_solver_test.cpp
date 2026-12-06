#include <cmath>
#include <cstdlib>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

// W4: these tests exercise the retained rho*omega path (their states store rho*omega), so the
// operator pins SSTOmegaVariable::RHO_OMEGA (the default is now the log path).

namespace {

std::shared_ptr<DGMesh> make_mesh() {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    return mesh;
}

SSTCoupledSolver::State constant_state(const std::shared_ptr<DGMesh>& mesh) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView2 element("sst_solver_state", n_basis, SSTStateLayout::N_VARIABLES);
    element(0, SSTStateLayout::DENSITY) = 1.0;
    element(0, SSTStateLayout::MEAN_TOTAL_ENERGY) = 3.0;
    element(0, SSTStateLayout::DENSITY_K) = 0.04;
    element(0, SSTStateLayout::DENSITY_OMEGA) = 2.0;
    return {element};
}

void set_boundaries(const std::shared_ptr<DGMesh>& mesh) {
    const Vec4 primitive{1.0, 0.0, 0.0, 1.2};
    const auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive);
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, bc);
    }
}

std::shared_ptr<SSTCoupledResidualOperator> make_operator() {
    SSTBoundaryProvider turbulence_boundaries = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.04; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        return data;
    };
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        std::move(turbulence_boundaries), 1.0,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_OMEGA);
}

}  // namespace

TEST(SSTCoupledSolverTest, UsesOrdinarySixComponentMassAndReturnsACompleteRhs) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    const auto rhs = solver.compute_rhs(state);

    ASSERT_EQ(rhs.size(), 1U);
    EXPECT_EQ(rhs[0].extent(1), static_cast<std::size_t>(SSTStateLayout::N_VARIABLES));
    EXPECT_NE(rhs[0](0, SSTStateLayout::DENSITY_K), 0.0);
    EXPECT_NE(rhs[0](0, SSTStateLayout::DENSITY_OMEGA), 0.0);
}

TEST(SSTCoupledSolverTest, SSPRKAndPointImplicitAdvancePreserveAdmissibility) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    const std::vector<double> dt{1.0e-5};

    const auto explicit_step = solver.advance(state, dt);
    const auto point_implicit_step = solver.advance_point_implicit(state, dt);
    EXPECT_TRUE(SSTAdmissibility::inspect(explicit_step, mesh->get_dg_space()).admissible);
    EXPECT_TRUE(SSTAdmissibility::inspect(point_implicit_step, mesh->get_dg_space()).admissible);
}

TEST(SSTCoupledSolverTest, NewtonAdvancePreservesAdmissibilityAndRecordsStep) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    solver.reset_step_control_stats();

    ImplicitEulerNewtonConfig config;
    config.max_newton_iters = 12;
    const auto next = solver.advance_implicit(state, std::vector<double>{1.0e-5}, config);

    EXPECT_TRUE(SSTAdmissibility::inspect(next, mesh->get_dg_space()).admissible);
    EXPECT_EQ(solver.step_control_stats().steps, 1);
}

TEST(SSTCoupledSolverTest, ComputesAPhysicalStepFractionForANegativeTurbulenceUpdate) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    auto delta = constant_state(mesh);
    // D7: a negative k is admissible, so the physical step fraction is exercised on omega.
    delta[0](0, SSTStateLayout::DENSITY_OMEGA) = -8.0;

    const double alpha = solver.max_admissible_step(state, delta);
    EXPECT_GT(alpha, 0.0);
    EXPECT_LT(alpha, 1.0);
}

TEST(SSTCoupledSolverTest, FiniteDifferenceFeasibilityIsElementLocalAndMatchesTheGlobalStep) {
    // W12: the FD-Jacobian feasibility probe perturbs one DOF, so only that element can become
    // infeasible; the element-local check must return exactly the whole-state step fraction.
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    const int n_elem = static_cast<int>(state.size());
    const int n_basis = static_cast<int>(state[0].extent(0));
    auto zero = constant_state(mesh);
    for (auto& block : zero) {
        Kokkos::deep_copy(block, 0.0);
    }
    EXPECT_EQ(solver.fd_admissible_step(state, zero), 1.0);
    for (int e : {0, n_elem / 2, n_elem - 1}) {
        for (int v = 0; v < 6; ++v) {
            for (double magnitude : {1e-8, -0.5, -8.0, -50.0}) {
                auto delta = zero;
                for (auto& block : delta) {
                    block = DView2("delta", n_basis, 6);
                }
                delta[e](0, v) = magnitude;
                EXPECT_EQ(solver.fd_admissible_step(state, delta),
                          solver.max_admissible_step(state, delta))
                    << "elem " << e << " var " << v << " magnitude " << magnitude;
            }
        }
    }
}

TEST(SSTCoupledSolverTest, StableStepMatchesTheAdvectiveViscousAndSourceRateFormula) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto op = make_operator();
    auto solver = SSTCoupledSolver(mesh, op);
    const auto state = constant_state(mesh);

    // Constant state: every quadrature point carries the same values.
    const auto space = mesh->get_dg_space();
    const double phi0 = space->get_volume_basis_values()(0, 0);
    const double rho = phi0 * state[0](0, SSTStateLayout::DENSITY);
    const double rho_E = phi0 * state[0](0, SSTStateLayout::MEAN_TOTAL_ENERGY);
    const double k = phi0 * state[0](0, SSTStateLayout::DENSITY_K) / rho;
    const double omega = phi0 * state[0](0, SSTStateLayout::DENSITY_OMEGA) / rho;
    const double gamma = 1.4;
    const double pressure = (gamma - 1.0) * rho_E;  // zero velocity
    SSTFrozenMeanState model_state;
    model_state.density = rho;
    model_state.turbulent_kinetic_energy = k;
    model_state.specific_dissipation_rate = omega;
    model_state.molecular_viscosity = 1.0e-3;
    model_state.wall_distance = 0.1;
    const auto evaluation = SSTFrozenMeanModel().evaluate(model_state);
    const double mu = 1.0e-3;
    const double mu_t = evaluation.coefficients.turbulent_viscosity;
    ASSERT_GT(mu_t, 10.0 * mu);  // the turbulent part must dominate for the check to bite
    const double nu = std::max(
        {4.0 / 3.0 * (mu + mu_t) / rho, gamma * (mu / 0.72 + mu_t / 0.9) / rho,
         evaluation.coefficients.diffusion_k / rho, evaluation.coefficients.diffusion_omega / rho});
    const int p = space->get_order();
    const double h = 1.0;  // unit square, one element
    const double expected_rate = (2.0 * p + 1.0) * std::sqrt(gamma * pressure / rho) / h +
                                 2.0 * 5.0 * std::pow(p + 1.0, 4) * nu / (h * h) +
                                 std::max(SSTFrozenMeanModel::beta_star() * omega,
                                          2.0 * evaluation.coefficients.beta * omega);

    const auto rates = solver.local_stability_rates(state);
    ASSERT_EQ(rates.size(), 1U);
    EXPECT_NEAR(rates[0], expected_rate, 1.0e-12 * expected_rate);
    EXPECT_NEAR(solver.max_stable_dt(state), 0.8 / expected_rate, 1.0e-12 / expected_rate);
    EXPECT_NEAR(solver.max_stable_dt(state, 0.5), 0.5 / expected_rate, 1.0e-12 / expected_rate);
    EXPECT_EQ(solver.local_max_stable_dt(state, 0.5).size(), 1U);
    EXPECT_THROW((void)solver.max_stable_dt(state, 0.0), std::invalid_argument);
}

TEST(SSTCoupledSolverTest, StableStepShrinksWithTheEddyViscosity) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    auto state = constant_state(mesh);
    const double dt_low = solver.max_stable_dt(state);
    // 25x rho k at fixed omega: mu_t = rho k/omega grows 25x and the viscous rate dominates.
    state[0](0, SSTStateLayout::DENSITY_K) *= 25.0;
    const double dt_high = solver.max_stable_dt(state);
    EXPECT_LT(dt_high, 0.2 * dt_low);
}

// W3a item 5: the coupled solver reports steps, step-fraction activations and the closure's
// clip/limiter counts (read from the residual operator's model).
TEST(SSTCoupledSolverTest, StepControlStatsCountStepsClosureAndStepFraction) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    solver.reset_step_control_stats();
    static_cast<void>(solver.advance(state, std::vector<double>{1.0e-5}));
    auto stats = solver.step_control_stats();
    EXPECT_EQ(stats.steps, 1);
    EXPECT_EQ(stats.step_fraction_evaluations, 3);  // one per SSPRK3 stage
    EXPECT_EQ(stats.step_fraction_limited, 0);
    EXPECT_GT(stats.closure_evaluations, 0);
    EXPECT_EQ(stats.k_clipped, 0);
    EXPECT_EQ(stats.production_limited, 0);
    EXPECT_EQ(stats.closure_evaluations,
              solver.residual_operator()->model().activation_counts().evaluations);

    // A step far beyond the source time scale drives omega through the fraction-to-boundary
    // margin: the step fraction is limited.
    static_cast<void>(solver.advance_point_implicit(state, std::vector<double>{50.0}));
    static_cast<void>(solver.advance(state, std::vector<double>{50.0}));
    stats = solver.step_control_stats();
    EXPECT_EQ(stats.steps, 3);
    EXPECT_GT(stats.step_fraction_limited, 0);
    EXPECT_LT(stats.min_step_fraction, 1.0);

    solver.reset_step_control_stats();
    EXPECT_EQ(solver.step_control_stats().steps, 0);
    EXPECT_EQ(solver.residual_operator()->model().activation_counts().evaluations, 0);
}

TEST(SSTCoupledSolverTest, PseudoTransientSteadySolveConvergesWithTheLocalLogOmegaTrustRegion) {
    // W5b: 3 x 3 p = 1 box, far field (u = 0.3) with k/omega Dirichlet data, log-omega path. The
    // start is the uniform far-field state with log omega raised by 5 (> ln 10) in the centre
    // element, so the one-decade trust region is active there. The steady state balances
    // inflow, diffusion and destruction.
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0 / 3.0, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    const Vec4 primitive{1.0, 0.3, 0.0, 1.0};
    const auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive);
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, bc);
    }
    SSTBoundaryProvider turbulence_boundaries = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.01; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        return data;
    };
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-2, 0.72, 0.9, 5.0, [](const Vec2& x) { return 0.1 + x[1]; },
        std::move(turbulence_boundaries), 1.0,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA);
    SSTCoupledSolver solver(mesh, op);
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    SSTCoupledSolver::State state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 c("sst_ptc_state", n_basis, SSTStateLayout::N_VARIABLES);
        c(0, SSTStateLayout::DENSITY) = 1.0;
        c(0, SSTStateLayout::MOMENTUM_X) = 0.3;
        c(0, SSTStateLayout::MEAN_TOTAL_ENERGY) = 1.0 / 0.4 + 0.5 * 0.09;
        c(0, SSTStateLayout::DENSITY_K) = 0.01;
        c(0, SSTStateLayout::DENSITY_LOG_OMEGA) = std::log(2.0) + (e == 4 ? 5.0 : 0.0);
        state.push_back(c);
    }
    PseudoTransientConfig config;
    config.criterion.relative_tol = 1.0e-9;
    config.max_steps = 100;
    config.cfl_initial = 100.0;  // large first step: the trust region must act
    solver.reset_step_control_stats();
    const PseudoTransientResult r = solver.solve_steady(state, config);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_GE(r.orders_dropped, 9.0);
    EXPECT_EQ(r.symbolic_factorizations, 1);
    int limited = 0;
    for (const auto& row : r.history) {
        limited += row.locally_limited_elements;
    }
    EXPECT_GT(limited, 0);
    EXPECT_EQ(solver.step_control_stats().steps, r.steps);
    SSTAdmissibilityOptions log_options;
    log_options.omega_variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    EXPECT_TRUE(SSTAdmissibility::inspect(r.state, mesh->get_dg_space(), log_options).admissible);
    // The steady state satisfies the discrete equations: rhs 9 orders below the start.
    const auto rhs0 = solver.compute_rhs(state);
    const auto rhs1 = solver.compute_rhs(r.state);
    double n0 = 0.0;
    double n1 = 0.0;
    for (size_t e = 0; e < rhs0.size(); ++e) {
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                n0 += rhs0[e](i, v) * rhs0[e](i, v);
                n1 += rhs1[e](i, v) * rhs1[e](i, v);
            }
        }
    }
    EXPECT_LT(std::sqrt(n1), 1.0e-8 * std::sqrt(n0));
}

TEST(SSTCoupledSolverTest, TurbulentKineticEnergyScaleIsFlooredByTheMeanKineticEnergy) {
    // W17: a free-stream-dominated state has ||rho k|| ~ 0; the floor uses ||rho u||^2/||rho||.
    std::vector<double> scales(6, 0.0);
    scales[SSTStateLayout::DENSITY] = 2.0;
    scales[SSTStateLayout::MOMENTUM_X] = scales[SSTStateLayout::MOMENTUM_Y] = 4.0;
    scales[SSTStateLayout::MEAN_TOTAL_ENERGY] = 10.0;
    scales[SSTStateLayout::DENSITY_K] = 1e-9;
    scales[SSTStateLayout::DENSITY_LOG_OMEGA] = 2.0;
    const auto floored = floor_turbulent_kinetic_energy_scale(scales);
    EXPECT_DOUBLE_EQ(floored[SSTStateLayout::DENSITY_K], 1e-3 * 16.0 / 2.0);
    for (int v : {0, 1, 2, 3, 5}) {
        EXPECT_EQ(floored[v], scales[v]);
    }
    // A turbulent state (channel: k ~ u_tau^2 ~ U^2/300) keeps its own norm.
    scales[SSTStateLayout::DENSITY_K] = 0.5;
    EXPECT_EQ(floor_turbulent_kinetic_energy_scale(scales)[SSTStateLayout::DENSITY_K], 0.5);
}
