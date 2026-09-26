/**
 * @file compressible_transient_regression_test.cpp
 * @brief Regression tests for confirmed correctness bugs in CompressibleDGSolverBase's
 * time-accurate / pseudo-transient drivers (realizability limiter pressure, final-time
 * overshoot, SSPRK3 admissibility rejection, unconverged-Newton handling).
 */

#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>

#include <memory>
#include <vector>

#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;

namespace {

constexpr double kGamma = 1.4;

// Re-exports the protected diagnostics under test.
class ExposedEulerSolver : public EulerDGSolver {
public:
    using CompressibleDGSolverBase::compute_max_physical_step;
    using EulerDGSolver::EulerDGSolver;
};

std::shared_ptr<DGMesh> make_p1_mesh() {
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);
    return mesh;
}

// Monomial basis: phi_0 == 1, so mode 0 alone is a spatially constant field.
std::vector<DView2> constant_state(const std::shared_ptr<DGMesh>& mesh, const Vec4& value) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    std::vector<DView2> u(mesh->get_n_elements());
    for (auto& elem : u) {
        elem = DView2("u", n_basis, 4);
        for (int v = 0; v < 4; ++v) {
            elem(0, v) = value[v];
        }
    }
    return u;
}

}  // namespace

// T1: the pressure inside compute_max_physical_step used E - rho*(0.5*rho|u|^2), counting rho
// twice. For a dense, fast flow (rho=2, |u|=2, p=1) that "pressure" is negative, no alpha passes
// the fraction-to-boundary test, and the limiter returns alpha=0 -- freezing SSPRK3.
TEST(CompressibleMaxPhysicalStepTest, DenseFastFlowWithTinyIncrementIsFullyAdmissible) {
    auto mesh = make_p1_mesh();
    ExposedEulerSolver solver(mesh, kGamma);

    const Vec4 conserved = primitive_to_conserved(Vec4{2.0, 2.0, 0.0, 1.0}, kGamma);
    auto u = constant_state(mesh, conserved);
    auto delta = constant_state(mesh, Vec4{1e-3 * conserved[0], 1e-3 * conserved[1],
                                           1e-3 * conserved[2], 1e-3 * conserved[3]});

    EXPECT_DOUBLE_EQ(solver.compute_max_physical_step(u, delta), 1.0)
        << "A 0.1% increment of a physically valid state (rho=2, u=2, p=1) must be admissible";
}

TEST(CompressibleMaxPhysicalStepTest, EnergyDecrementIsLimitedByFractionToBoundaryOnPressure) {
    // Removing internal energy only: p_new = p - alpha*(gamma-1)*|dE|. With dE = -p/(gamma-1),
    // p_new = p*(1-alpha) >= 0.5*p  <=>  alpha <= 0.5 (exactly, for the correct pressure).
    auto mesh = make_p1_mesh();
    ExposedEulerSolver solver(mesh, kGamma);

    const double p = 1.0;
    const Vec4 conserved = primitive_to_conserved(Vec4{2.0, 2.0, 0.0, p}, kGamma);
    auto u = constant_state(mesh, conserved);
    auto delta = constant_state(mesh, Vec4{0.0, 0.0, 0.0, -p / (kGamma - 1.0)});

    EXPECT_NEAR(solver.compute_max_physical_step(u, delta), 0.5, 1e-8);
}

namespace {

// Uniform flow on a fully periodic 4x4 quad mesh: an exact steady solution, so any dt is
// stable and only the step bookkeeping is being tested.
std::shared_ptr<DGMesh> make_periodic_quad_mesh(int order = 1) {
    auto mesh = MeshSetup::create_standard_mesh(false, order, 0.25, 4, 0.0, 1.0, 0.0, 1.0);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");
    return mesh;
}

DynVec uniform_conserved(const Vec2& /*x*/) {
    const Vec4 U = primitive_to_conserved(Vec4{1.0, 0.1, 0.0, 1.0}, kGamma);
    return DynVec{U[0], U[1], U[2], U[3]};
}

}  // namespace

// T2: `while (t < T) t += dt` never clipped the last step, so T=1, dt=0.3 ended at t=1.2.
TEST(CompressibleRunTimeIntegrationTest, LastStepIsClippedToLandExactlyOnFinalTime) {
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    auto frames = solver.solve(uniform_conserved, /*T_final=*/1.0, /*dt=*/0.3, /*save_every=*/100);
    ASSERT_FALSE(frames.empty());
    EXPECT_EQ(solver.telemetry().steps_completed, 4);
    EXPECT_DOUBLE_EQ(solver.step_control_stats().final_time, 1.0);
    MeshCreator::finalize_gmsh();
}

TEST(CompressibleRunTimeIntegrationTest, RoundoffInAccumulatedTimeDoesNotAddASliverStep) {
    // 10 * 0.1 accumulates to 0.9999999999999999 < 1.0 in floating point.
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    auto frames = solver.solve(uniform_conserved, /*T_final=*/1.0, /*dt=*/0.1, /*save_every=*/100);
    ASSERT_FALSE(frames.empty());
    EXPECT_EQ(solver.telemetry().steps_completed, 10);
    EXPECT_NEAR(solver.step_control_stats().final_time, 1.0, 1e-12);
    MeshCreator::finalize_gmsh();
}
