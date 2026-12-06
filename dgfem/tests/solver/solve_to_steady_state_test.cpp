/**
 * @file solve_to_steady_state_test.cpp
 * @brief Dedicated coverage for CompressibleDGSolverBase::solve_to_steady_state -- the
 * pseudo-transient (local-time-stepping) driver used by every steady RANS/laminar example in
 * this codebase. An audit found this had zero coverage in dgfem/tests/solver: the only test
 * that touches it (channel_flow_diagnostics_test.cpp) calls it with max_steps=0 purely to reach
 * the projected initial condition, never actually exercising a real pseudo-transient step,
 * convergence detection, the residual callback, or the fast-math-safe divergence check that
 * is otherwise only reachable via steady_state solves in the examples (not ctest).
 */

#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/solver/dg_solver.hpp>

#include <algorithm>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;

namespace {

void set_all_far_field(const std::shared_ptr<DGMesh>& mesh, const Vec4& primitive_state) {
    auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive_state);
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, bc);
    }
}

}  // namespace

TEST(SolveToSteadyStateTest, ConvergesToMatchingFarFieldStateWithoutDiverging) {
    // A spatially uniform state whose boundary condition matches it exactly is the physical
    // equilibrium of the steady Euler equations (see EulerWeakFormulationTest.
    // FreestreamPreservationHasZeroTotalElementResidual in weak_form_test.cpp for the raw
    // per-face residual identity this relies on). solve_to_steady_state's own residual_norm is
    // a separately-normalized quantity (per the "normalized per-var residuals" log line, scaled
    // against the first few steps' magnitude, not a raw physical residual), so this test doesn't
    // assert a specific starting value -- instead it asserts the actual, solver-level behavior
    // that matters: the pseudo-transient iteration actually converges below residual_tol well
    // before exhausting max_steps, the residual decreases monotonically overall, and the
    // resulting state stays at the physically correct equilibrium (the far-field state itself)
    // rather than drifting to something else or diverging.
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    const double gamma = 1.4;
    Vec4 uniform_primitive{1.0, 0.5, -0.25, 1.0};
    Vec4 uniform_conserved = primitive_to_conserved(uniform_primitive, gamma);
    set_all_far_field(mesh, uniform_primitive);

    EulerDGSolver solver(mesh, gamma);
    auto ic = [uniform_conserved](const Vec2&) -> DynVec {
        return DynVec{uniform_conserved[0], uniform_conserved[1], uniform_conserved[2],
                      uniform_conserved[3]};
    };

    std::vector<double> residual_history;
    solver.set_residual_callback([&](int, double residual_norm, const std::vector<double>&) {
        residual_history.push_back(residual_norm);
    });

    constexpr int max_steps = 500;
    constexpr double residual_tol = 1e-9;
    auto frames = solver.solve_to_steady_state(ic, max_steps, residual_tol,
                                               /*save_every=*/1, /*target_cfl=*/0.5);
    ASSERT_FALSE(frames.empty());
    ASSERT_FALSE(residual_history.empty());

    EXPECT_LT(static_cast<int>(residual_history.size()), max_steps)
        << "Should converge below residual_tol well before exhausting max_steps for a benign, "
           "far-field-matched uniform flow";
    EXPECT_LT(residual_history.back(), residual_tol)
        << "The loop's own stopping criterion should hold at the last recorded step";
    // With an exact mass inverse (W10: invert_dense now LU-factors before inverting) the L2
    // projection of the uniform state is exact for this non-diagonal monomial mass matrix, so the
    // free stream is preserved from step 0: the residual starts at round-off and never grows.
    // (Previously the wrong inverse perturbed the projection, and the test only checked that this
    // artificial residual decreased.)
    EXPECT_LT(residual_history.front(), residual_tol)
        << "free-stream preservation: the projected uniform state must already be steady";
    for (double r : residual_history) {
        EXPECT_LE(r, std::max(residual_history.front(), residual_tol))
            << "residual must not grow for an exactly preserved free stream";
    }

    const DView2& final_state = frames.back();
    int n_basis = space->get_basis()->get_n_basis();
    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        for (int v = 0; v < 4; ++v) {
            EXPECT_NEAR(final_state(elem, v), uniform_conserved[v], 1e-12)
                << "mode-0 coefficient should converge to the far-field state (elem=" << elem
                << ", var=" << v << ")";
            for (int i = 1; i < n_basis; ++i) {
                EXPECT_NEAR(final_state(elem, i * 4 + v), 0.0, 1e-12)
                    << "higher modes should converge to zero for a uniform equilibrium state";
            }
        }
    }
}

TEST(SolveToSteadyStateTest, ResidualCallbackFiresOncePerPseudoStepWithFiniteValues) {
    // With a residual_tol that can never be reached (0.0 exactly, and a mildly perturbed,
    // non-steady initial condition so the residual is genuinely nonzero at step 0), the solver
    // must run every one of max_steps pseudo-steps -- letting us assert the callback fires
    // exactly that many times, with strictly increasing step indices and finite residual norms.
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    const double gamma = 1.4;
    Vec4 far_field_primitive{1.0, 0.3, 0.0, 1.0};
    set_all_far_field(mesh, far_field_primitive);

    EulerDGSolver solver(mesh, gamma);
    // A slightly different, spatially-varying IC (not the far-field state) so the residual is
    // genuinely nonzero and the solver has real work to do every step.
    auto ic = [gamma](const Vec2& x) -> DynVec {
        Vec4 primitive{1.0 + 0.05 * x[1], 0.3, 0.0, 1.0};
        Vec4 conserved = primitive_to_conserved(primitive, gamma);
        return DynVec{conserved[0], conserved[1], conserved[2], conserved[3]};
    };

    std::vector<int> steps_seen;
    std::vector<double> residuals_seen;
    solver.set_residual_callback(
        [&](int step, double residual_norm, const std::vector<double>& per_var) {
            steps_seen.push_back(step);
            residuals_seen.push_back(residual_norm);
            EXPECT_EQ(per_var.size(), 4u);
        });

    constexpr int max_steps = 25;
    auto frames = solver.solve_to_steady_state(ic, max_steps, /*residual_tol=*/0.0,
                                               /*save_every=*/1000, /*target_cfl=*/0.3);
    ASSERT_FALSE(frames.empty());

    EXPECT_EQ(static_cast<int>(steps_seen.size()), max_steps)
        << "residual_tol=0.0 can never be satisfied, so every pseudo-step should fire the "
           "callback and the loop should run exactly max_steps times";
    for (size_t i = 0; i < steps_seen.size(); ++i) {
        EXPECT_EQ(steps_seen[i], static_cast<int>(i)) << "step indices should be 0..max_steps-1";
        EXPECT_TRUE(std::isfinite(residuals_seen[i])) << "residual at step " << i;
    }
}

TEST(SolveToSteadyStateTest, ThrowsRuntimeErrorOnNonFiniteResidual) {
    // Mirrors NavierStokesWeakFormulationTest.DetectsDivergenceFromNonFiniteState (the
    // time-accurate solve() path), but for the separate pseudo-transient solve_to_steady_state
    // path and its own fast-math-safe is_finite_strict guard (see compressible_solver_stepping.
    // cpp) -- that check is otherwise only exercised by steady-state examples, never by ctest.
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    const double gamma = 1.4;
    set_all_far_field(mesh, Vec4{1.0, 0.0, 0.0, 1.0});  // primitive; E = 2.5

    EulerDGSolver solver(mesh, gamma);
    // Zero density with nonzero momentum drives conserved_to_primitive's rho_inv = 1/0 = Inf.
    auto bad_ic = [](const Vec2&) -> DynVec { return DynVec{0.0, 1.0, 0.0, 2.5}; };

    EXPECT_THROW(solver.solve_to_steady_state(bad_ic, /*max_steps=*/50, /*residual_tol=*/1e-10,
                                              /*save_every=*/1, /*target_cfl=*/0.5),
                 std::runtime_error);
}
