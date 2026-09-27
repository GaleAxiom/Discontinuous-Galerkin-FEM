/**
 * @file sst_manufactured_solution_test.cpp
 * @brief Trimmed W7 MMS gates: scalar gates, all-state MMS, conservation and mu_t -> 0.
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/sst_consistency_checks.hpp>
#include <dgfem/diagnostics/sst_manufactured_solution.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

#include <array>
#include <functional>
#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

void reset_gmsh() {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {  // NOLINT(bugprone-empty-catch): gmsh may not be initialized yet
    }
    gmsh::initialize();
}

SSTManufacturedOptions scalar_mms_options(SSTManufacturedCase which,
                                          SSTOmegaVariable omega_variable) {
    SSTManufacturedOptions options;
    options.solution.which = which;
    options.solution.omega_variable = omega_variable;
    options.cells_per_side = 2;
    // Two levels at p=1 were pre-asymptotic for this nonlinear coupled closure; p=2
    // resolves the expected DG convergence regime used by this gate.
    options.order = 2;
    options.distortion = 0.08;
    options.t_final = 0.02;
    // Keep temporal error well below the spatial error so this gate measures h-convergence.
    options.max_dt = 0.00025;
    options.cfl = 0.2;
    return options;
}

SSTCoupledSolver::State
project_state(const std::shared_ptr<DGMesh>& mesh,
              const std::function<std::array<double, 6>(const Vec2&)>& exact) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    SSTCoupledSolver::State state;
    state.reserve(mesh->get_n_elements());
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 coefficients("w7_state", n_basis, SSTStateLayout::N_VARIABLES);
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            const auto projected =
                sst_project_scalar(*mesh, e, [&, v](const Vec2& x) { return exact(x)[v]; });
            for (int i = 0; i < n_basis; ++i) {
                coefficients(i, v) = projected[i];
            }
        }
        state.push_back(coefficients);
    }
    return state;
}

std::shared_ptr<SSTCoupledResidualOperator> make_periodic_operator(SSTOmegaVariable omega_variable,
                                                                   double wall_distance = 10.0) {
    SSTBoundaryProvider no_boundaries = [](int, int) -> SSTTurbulenceBoundaryData { return {}; };
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [wall_distance](const Vec2&) { return wall_distance; },
        std::move(no_boundaries), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        omega_variable, 1.0);
}

double integrate_test_function(const std::shared_ptr<DGMesh>& mesh, int elem_id, int basis_id) {
    const auto space = mesh->get_dg_space();
    const auto& element = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const auto& phi = space->get_volume_basis_values();
    double integral = 0.0;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        integral += weights[q] * std::abs(element.J_det_vol(q, 0)) * phi(q, basis_id);
    }
    return integral;
}

SSTCoupledSolver::State constant_log_state(const std::shared_ptr<DGMesh>& mesh, double rho,
                                           double k, double omega) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    SSTCoupledSolver::State state;
    state.reserve(mesh->get_n_elements());
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 coefficients("w7_constant_state", n_basis, SSTStateLayout::N_VARIABLES);
        coefficients(0, SSTStateLayout::DENSITY) = rho;
        coefficients(0, SSTStateLayout::MOMENTUM_X) = 0.3 * rho;
        coefficients(0, SSTStateLayout::MOMENTUM_Y) = -0.1 * rho;
        coefficients(0, SSTStateLayout::MEAN_TOTAL_ENERGY) =
            rho / (1.4 - 1.0) + 0.5 * rho * (0.3 * 0.3 + 0.1 * 0.1);
        coefficients(0, SSTStateLayout::DENSITY_K) = rho * k;
        coefficients(0, SSTStateLayout::DENSITY_LOG_OMEGA) = rho * std::log(omega);
        state.push_back(coefficients);
    }
    return state;
}

}  // namespace

TEST(SSTManufacturedSolutionTest, Gate3KOnlyMmsHasSpatialConvergence) {
    auto coarse_options =
        scalar_mms_options(SSTManufacturedCase::K_ONLY, SSTOmegaVariable::RHO_LOG_OMEGA);
    auto fine_options = coarse_options;
    fine_options.cells_per_side = 4;

    const auto coarse = run_sst_manufactured(coarse_options);
    const auto fine = run_sst_manufactured(fine_options);

    ASSERT_GT(coarse.l2_error_k, 0.0);
    ASSERT_GT(fine.l2_error_k, 0.0);
    const double rate = std::log(coarse.l2_error_k / fine.l2_error_k) / std::log(2.0);
    EXPECT_GT(rate, 1.2) << "coarse=" << coarse.l2_error_k << " fine=" << fine.l2_error_k
                         << " projection=" << fine.l2_projection_error[4]
                         << " steps=" << coarse.n_steps << "/" << fine.n_steps;
    EXPECT_LT(fine.l2_error_k, 0.2);
    EXPECT_GT(coarse.F1_max, coarse.F1_min);
}

TEST(SSTManufacturedSolutionTest, Gate3LogOmegaOnlyMmsHasSpatialConvergence) {
    auto coarse_options =
        scalar_mms_options(SSTManufacturedCase::OMEGA_ONLY, SSTOmegaVariable::RHO_LOG_OMEGA);
    auto fine_options = coarse_options;
    fine_options.cells_per_side = 4;

    const auto coarse = run_sst_manufactured(coarse_options);
    const auto fine = run_sst_manufactured(fine_options);

    ASSERT_GT(coarse.l2_error_phi5, 0.0);
    ASSERT_GT(fine.l2_error_phi5, 0.0);
    const double rate = std::log(coarse.l2_error_phi5 / fine.l2_error_phi5) / std::log(2.0);
    EXPECT_GT(rate, 1.2) << "coarse=" << coarse.l2_error_phi5 << " fine=" << fine.l2_error_phi5
                         << " projection=" << fine.l2_projection_error[5]
                         << " steps=" << coarse.n_steps << "/" << fine.n_steps;
    EXPECT_LT(fine.l2_error_phi5, 0.2);
    EXPECT_GT(fine.realizability_ratio_min, 1.0);
}

TEST(SSTManufacturedSolutionTest, Gate5AllSixVariablesMmsUsesTheLogOmegaState) {
    auto options = scalar_mms_options(SSTManufacturedCase::ALL, SSTOmegaVariable::RHO_LOG_OMEGA);
    options.cells_per_side = 3;
    options.order = 2;
    options.t_final = 0.01;
    options.max_dt = 0.0005;

    const auto result = run_sst_manufactured(options);

    EXPECT_EQ(result.order, 2);
    EXPECT_GT(result.n_steps, 1);
    EXPECT_LT(result.l2_error[0], 0.2);
    EXPECT_LT(result.l2_error[1], 0.2);
    EXPECT_LT(result.l2_error[2], 0.2);
    EXPECT_LT(result.l2_error[3], 0.2);
    EXPECT_LT(result.l2_error[4], 0.2);
    EXPECT_LT(result.l2_error[5], 0.2);
    EXPECT_GT(result.evaluations, 0);
    EXPECT_EQ(result.realizability_clipped, 0);
}

TEST(SSTManufacturedSolutionTest, Gate5PeriodicAssemblyConservesFluxesGlobally) {
    reset_gmsh();
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");

    auto op = make_periodic_operator(SSTOmegaVariable::RHO_LOG_OMEGA);
    DGResidualAssembler assembler(mesh, op);
    const auto state = constant_log_state(mesh, 1.0, 0.04, 2.0);
    const auto residual = assembler.assemble(state);
    const auto evaluation = SSTFrozenMeanModel{}.evaluate_log_omega(
        SSTLogOmegaState{1.0, 0.04, std::log(2.0), 1.0, 1.0e-3, 10.0, 0.0, 0.0, 0.0, 0.0,
                         Vec2{0.0, 0.0}, Vec2{0.0, 0.0}});
    const double expected_k = evaluation.closure.sources.source_k();
    const double expected_log_omega = evaluation.sources.total();

    double domain = 0.0;
    std::array<double, 6> integrated{};
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        domain += integrate_test_function(mesh, e, 0);
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            integrated[v] += residual[e](0, v);
        }
    }

    EXPECT_NEAR(integrated[0], 0.0, 1.0e-12);
    EXPECT_NEAR(integrated[1], 0.0, 1.0e-12);
    EXPECT_NEAR(integrated[2], 0.0, 1.0e-12);
    EXPECT_NEAR(integrated[3], 0.0, 1.0e-12);
    EXPECT_NEAR(integrated[4], expected_k * domain, 1.0e-12);
    EXPECT_NEAR(integrated[5], expected_log_omega * domain, 1.0e-12);
}

TEST(SSTManufacturedSolutionTest, Gate5MultiElementMuTToZeroRecoversLaminarMeanResidual) {
    reset_gmsh();
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");

    SSTManufacturedParameters parameters;
    parameters.omega_variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    parameters.k0 = 1.0e-10;
    parameters.wall_offset = 10.0;
    SSTManufacturedSolution solution(parameters);
    const auto state =
        project_state(mesh, [&](const Vec2& x) { return solution.conserved(x, 0.0); });
    auto coupled = make_periodic_operator(SSTOmegaVariable::RHO_LOG_OMEGA, 10.0);
    coupled->set_log_omega_gradient_source(SSTLogOmegaGradientSource::BROKEN);
    NavierStokesWeakFormulation laminar(1.4, 1.0e-3, 0.72, 5.0);
    const auto space = mesh->get_dg_space();

    double difference = 0.0;
    double reference = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 mean("w7_mean", state[e].extent(0), 4);
        for (int i = 0; i < static_cast<int>(state[e].extent(0)); ++i) {
            for (int v = 0; v < 4; ++v) {
                mean(i, v) = state[e](i, v);
            }
        }
        const auto& element = mesh->get_element_data(e);
        const auto expected_volume = laminar.volume_residual(e, mean, element, space);
        const auto expected_viscous = laminar.viscous_volume_residual(e, mean, element, space);
        const auto actual = coupled->volume_residual(e, state[e], element, space);
        for (int i = 0; i < static_cast<int>(actual.extent(0)); ++i) {
            for (int v = 0; v < 4; ++v) {
                const double expected = expected_volume(i, v) + expected_viscous(i, v);
                difference = std::max(difference, std::abs(actual(i, v) - expected));
                reference = std::max(reference, std::abs(expected));
            }
        }
    }

    EXPECT_GT(reference, 1.0e-8);
    EXPECT_LT(difference / reference, 1.0e-8);
}

// W7b item 2: the steady MMS has dU/dt = 0 identically, and the explicit pseudo-time march reaches
// the discrete steady state, whose error does not depend on the pseudo-time step (no temporal
// error), unlike the time-accurate W7 runs above.
TEST(SSTManufacturedSolutionTest, SteadyMmsHasNoTimeDerivative) {
    SSTManufacturedParameters parameters;
    parameters.steady = true;
    const SSTManufacturedSolution solution(parameters);
    const auto terms = solution.terms(Vec2{0.3, 0.6}, 0.7);
    for (int c = 0; c < 6; ++c) {
        EXPECT_EQ(terms.time_derivative[c], 0.0);
    }
    const auto u0 = solution.conserved(Vec2{0.3, 0.6}, 0.0);
    const auto u1 = solution.conserved(Vec2{0.3, 0.6}, 0.7);
    for (int c = 0; c < 6; ++c) {
        EXPECT_EQ(u0[c], u1[c]);
    }
}

TEST(SSTManufacturedSolutionTest, SteadyMarchConvergesAndItsErrorIsIndependentOfPseudoTimeStep) {
    SSTManufacturedSteadyOptions options;
    options.solution.which = SSTManufacturedCase::K_ONLY;
    options.solution.wall_offset = 0.3;
    options.cells_per_side = 4;
    options.order = 1;
    options.distortion = 0.08;
    const auto a = run_sst_manufactured_steady(options);
    options.cfl = 0.4;
    const auto b = run_sst_manufactured_steady(options);

    EXPECT_TRUE(a.converged);
    EXPECT_TRUE(b.converged);
    EXPECT_LE(a.normalised_residual, 1.0e-10);
    EXPECT_GT(b.errors.n_steps, a.errors.n_steps);
    // Same discrete steady state whatever the pseudo-time step.
    EXPECT_NEAR(a.errors.l2_error_k, b.errors.l2_error_k, 1.0e-8 * a.errors.l2_error_k);
    // It is not the projection: the discrete solution error exceeds the best approximation.
    EXPECT_GT(a.errors.l2_error[4], a.errors.l2_projection_error[4]);
    // Frozen columns stay at the projection (up to the round-off of the SSPRK3 convex combination).
    EXPECT_NEAR(a.errors.l2_error[0], a.errors.l2_projection_error[0], 1.0e-14);
    EXPECT_NEAR(a.errors.l2_error[5], a.errors.l2_projection_error[5], 1.0e-14);
}
