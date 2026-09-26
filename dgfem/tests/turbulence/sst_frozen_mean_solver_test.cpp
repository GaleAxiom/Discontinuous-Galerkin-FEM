#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_frozen_mean_solver.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <algorithm>
#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {
std::shared_ptr<DGMesh> make_mesh() {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1));
    return mesh;
}

SSTFrozenMeanTransport::MeanField mean_field() {
    return [](const Vec2&) {
        return SSTFrozenMeanTransportFields{1.0, Vec2{0.0, 0.0}, 1.0e-3, 0.1, 0.0, 0.0};
    };
}

SSTFrozenMeanSolver::State constant_state(const std::shared_ptr<DGMesh>& mesh) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    SSTFrozenMeanSolver::State state(mesh->get_n_elements());
    for (DView2& element : state) {
        element = DView2("sst_solver_state", n_basis, 2);
        element(0, 0) = 0.04;
        element(0, 1) = 2.0;
    }
    return state;
}

SSTFrozenMeanSolver::BoundaryProvider matching_boundary() {
    return [](int, int) {
        SSTFrozenMeanBoundaryData boundary;
        boundary.k_value = [](const Vec2&) { return 0.04; };
        boundary.omega_value = [](const Vec2&) { return 2.0; };
        return boundary;
    };
}
}  // namespace

TEST(SSTFrozenMeanSolverTest, ComputesMassInvertedSourceRhsForBothVariables) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    const auto rhs = solver.compute_rhs(constant_state(mesh));

    ASSERT_EQ(rhs.size(), static_cast<size_t>(mesh->get_n_elements()));
    EXPECT_LT(rhs[0](0, 0), 0.0);
    EXPECT_LT(rhs[0](0, 1), 0.0);
}

TEST(SSTFrozenMeanSolverTest, SourceOnlyRhsMatchesFrozenMeanEvaluator) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field(), matching_boundary());
    const auto rhs = solver.compute_rhs(constant_state(mesh));

    SSTFrozenMeanState state;
    state.density = 1.0;
    state.turbulent_kinetic_energy = 0.04;
    state.specific_dissipation_rate = 2.0;
    state.molecular_viscosity = 1.0e-3;
    state.wall_distance = 0.1;
    state.strain_rate = 0.0;
    state.vorticity = 0.0;
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);

    EXPECT_NEAR(rhs[0](0, 0), evaluation.sources.source_k() / state.density, 1e-12);
    EXPECT_NEAR(rhs[0](0, 1), evaluation.sources.source_omega() / state.density, 1e-12);
}

TEST(SSTFrozenMeanSolverTest, SSPRKAdvanceRetainsPositiveTurbulenceState) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    const auto state = constant_state(mesh);
    const auto advanced = solver.advance(state, std::vector<double>(state.size(), 1.0e-3));

    for (const DView2& element : advanced) {
        EXPECT_GT(element(0, 0), 0.0);
        EXPECT_GT(element(0, 1), 0.0);
    }
}

TEST(SSTFrozenMeanSolverTest, PointImplicitAdvanceRetainsPositiveTurbulenceState) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    const auto state = constant_state(mesh);
    const auto advanced =
        solver.advance_point_implicit(state, std::vector<double>(state.size(), 1.0));

    for (const DView2& element : advanced) {
        EXPECT_GT(element(0, 0), 0.0);
        EXPECT_GT(element(0, 1), 0.0);
    }
}

namespace {
// Largest alpha keeping omega(x) + alpha*delta_omega(x) >= 0.5 omega(x) (the solver's
// fraction-to-boundary margin) at the points of one basis table, for a constant base omega0 and
// an increment only in basis mode `mode`.
double omega_alpha_bound(const DView2& phi, int mode, double omega0_value, double delta) {
    double alpha = 1.0;
    for (int q = 0; q < static_cast<int>(phi.extent(0)); ++q) {
        const double change = delta * phi(q, mode);
        if (change < 0.0) {
            alpha = std::min(alpha, 0.5 * omega0_value / -change);
        }
    }
    return alpha;
}
}  // namespace

// W3a item 4: the step fraction must keep omega admissible at the face-quadrature traces too
// (the transport evaluates the closure there), not only at volume quadrature points.
TEST(SSTFrozenMeanSolverTest, MaxAdmissibleStepChecksOmegaFaceTraces) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    const auto state = constant_state(mesh);
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    // omega0 = omega coefficient 0 times the (constant) mode-0 basis value.
    const double omega0_value = 2.0 * space->get_volume_basis_values()(0, 0);
    const double delta_mode1 = -50.0;
    SSTFrozenMeanSolver::State delta(state.size());
    for (DView2& element : delta) {
        element = DView2("delta", n_basis, 2);
        element(1, 1) = delta_mode1;
    }
    const double alpha_volume =
        omega_alpha_bound(space->get_volume_basis_values(), 1, omega0_value, delta_mode1);
    double alpha_all = alpha_volume;
    for (const DView2& phi_face : space->get_face_basis_values()) {
        alpha_all = std::min(alpha_all, omega_alpha_bound(phi_face, 1, omega0_value, delta_mode1));
    }
    ASSERT_LT(alpha_all, 0.9 * alpha_volume);  // the face traces are the binding constraint

    const double alpha = solver.max_admissible_step(state, delta);
    EXPECT_NEAR(alpha, alpha_all, 1e-9);
}

// D7: a (slightly) negative k is never rejected by the frozen-mean solver; the closure clips it
// (k_bar = max(k,0)) and counts it. omega admissibility is unchanged.
TEST(SSTFrozenMeanSolverTest, NegativeKIsAcceptedClippedAndCounted) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    auto state = constant_state(mesh);
    for (DView2& element : state) {
        element(0, 0) = -1.0e-6;
    }
    SSTFrozenMeanSolver::State delta(state.size());
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    for (DView2& element : delta) {
        element = DView2("delta", n_basis, 2);
        element(0, 0) = -1.0;  // drives k further negative: must not limit the step
    }
    ASSERT_NO_THROW(static_cast<void>(solver.max_admissible_step(state, delta)));
    EXPECT_DOUBLE_EQ(solver.max_admissible_step(state, delta), 1.0);

    solver.reset_step_control_stats();
    SSTFrozenMeanSolver::State advanced;
    ASSERT_NO_THROW(advanced = solver.advance(state, std::vector<double>(state.size(), 1.0e-3)));
    for (const DView2& element : advanced) {
        EXPECT_TRUE(std::isfinite(element(0, 0)));
        EXPECT_GT(element(0, 1), 0.0);
    }
    const auto& stats = solver.step_control_stats();
    EXPECT_EQ(stats.steps, 1);
    EXPECT_GT(stats.closure_evaluations, 0);
    EXPECT_GT(stats.k_clipped, 0);
    EXPECT_LE(stats.k_clipped, stats.closure_evaluations);
}

// W3a item 5: step-fraction (alpha < 1) and production-limiter activations are counted.
TEST(SSTFrozenMeanSolverTest, StepControlStatsCountLimiterAndStepFraction) {
    auto mesh = make_mesh();
    // Strong shear: P/(beta* rho k omega) >> 20, so the k production limiter is active.
    SSTFrozenMeanSolver solver(mesh, [](const Vec2&) {
        return SSTFrozenMeanTransportFields{1.0, Vec2{0.0, 0.0}, 1.0e-3, 0.1, 50.0, 0.0};
    });
    const auto state = constant_state(mesh);
    static_cast<void>(solver.advance(state, std::vector<double>(state.size(), 1.0e-4)));
    auto stats = solver.step_control_stats();
    EXPECT_EQ(stats.steps, 1);
    EXPECT_GT(stats.production_limited, 0);
    EXPECT_EQ(stats.k_clipped, 0);
    EXPECT_EQ(stats.step_fraction_limited, 0);
    EXPECT_DOUBLE_EQ(stats.min_step_fraction, 1.0);

    // A huge dt makes the omega destruction overshoot: SSPRK3 must scale a stage (alpha < 1).
    static_cast<void>(solver.advance(state, std::vector<double>(state.size(), 10.0)));
    stats = solver.step_control_stats();
    EXPECT_EQ(stats.steps, 2);
    EXPECT_GT(stats.step_fraction_limited, 0);
    EXPECT_LT(stats.min_step_fraction, 1.0);
    EXPECT_GE(stats.step_fraction_evaluations, stats.step_fraction_limited);

    solver.reset_step_control_stats();
    stats = solver.step_control_stats();
    EXPECT_EQ(stats.steps, 0);
    EXPECT_EQ(stats.closure_evaluations, 0);
    EXPECT_EQ(stats.step_fraction_limited, 0);
}
