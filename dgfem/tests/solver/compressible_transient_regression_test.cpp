/**
 * @file compressible_transient_regression_test.cpp
 * @brief Regression tests for confirmed correctness bugs in CompressibleDGSolverBase's
 * time-accurate / pseudo-transient drivers (realizability limiter pressure, final-time
 * overshoot, SSPRK3 admissibility rejection, unconverged-Newton handling).
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/time_integration/implicit_euler_jfnk_time_integrator.hpp>
#include <dgfem/time_integration/implicit_euler_newton_time_integrator.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>
#include <optional>

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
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

namespace {

ResidualContext constant_rhs_ctx(const std::vector<DView2>& u_n, double alpha, int* hook_calls) {
    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>&) {
        std::vector<DView2> result(1, DView2("rhs", 1, 1));
        result[0](0, 0) = 1.0;
        return result;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);
    ctx.max_physical_step = [alpha, hook_calls](const std::vector<DView2>&,
                                                const std::vector<DView2>&) {
        ++*hook_calls;
        return alpha;
    };
    return ctx;
}

// Wraps SSPRK3 and rejects (converged=false, garbage state) every step whose dt exceeds a
// threshold -- a stand-in for any integrator-side rejection the solver must honour.
class RejectLargeStepIntegrator : public TimeIntegrator {
public:
    explicit RejectLargeStepIntegrator(double max_dt) : max_dt_(max_dt) {}
    [[nodiscard]] std::string get_type() const override { return "RejectLargeStep"; }
    [[nodiscard]] std::vector<DView2> step(const std::vector<DView2>& u_n,
                                           const std::vector<double>& dt,
                                           const ResidualContext& ctx) const override {
        StepDiagnostics diag;
        diag.converged = dt[0] <= max_dt_;
        last_diag_ = diag;
        if (!diag.converged) {
            std::vector<DView2> garbage(u_n.size());
            for (size_t e = 0; e < u_n.size(); ++e) {
                garbage[e] = DView2("garbage", u_n[e].extent(0), u_n[e].extent(1));
                Kokkos::deep_copy(garbage[e], std::numeric_limits<double>::quiet_NaN());
            }
            return garbage;
        }
        return inner_.step(u_n, dt, ctx);
    }
    [[nodiscard]] std::optional<StepDiagnostics> last_step_diagnostics() const override {
        return last_diag_;
    }

private:
    double max_dt_;
    SSPRK3TimeIntegrator inner_;
    mutable std::optional<StepDiagnostics> last_diag_;
};

}  // namespace

// T3: in time-accurate mode, an SSPRK3 stage whose increment the realizability limiter scales by
// alpha < 1 silently advanced the state by less than dt. It must reject the step instead.
TEST(SSPRK3AdmissibilityTest, TimeAccurateStepIsRejectedInsteadOfSilentlyShortened) {
    SSPRK3TimeIntegrator integrator;
    std::vector<DView2> u_n(1, DView2("u", 1, 1));
    u_n[0](0, 0) = 1.0;
    int hook_calls = 0;
    ResidualContext ctx = constant_rhs_ctx(u_n, /*alpha=*/0.5, &hook_calls);
    ctx.time_accurate = true;

    const auto result = integrator.step(u_n, std::vector<double>{1.0}, ctx);
    EXPECT_DOUBLE_EQ(result[0](0, 0), 1.0) << "a rejected step must leave the state unchanged";
    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_FALSE(diag->converged);
    EXPECT_EQ(diag->admissibility_limited_stages, 1);
    EXPECT_DOUBLE_EQ(diag->min_admissibility_alpha, 0.5);
    EXPECT_EQ(hook_calls, 1) << "the step is abandoned at the first limited stage";
}

TEST(SSPRK3AdmissibilityTest, SteadyModeKeepsAlphaScalingAndCountsActivations) {
    SSPRK3TimeIntegrator integrator;
    std::vector<DView2> u_n(1, DView2("u", 1, 1));
    u_n[0](0, 0) = 1.0;
    int hook_calls = 0;
    ResidualContext ctx = constant_rhs_ctx(u_n, /*alpha=*/0.5, &hook_calls);

    const auto result = integrator.step(u_n, std::vector<double>{1.0}, ctx);
    EXPECT_NEAR(result[0](0, 0), 1.5, 1e-12);  // same as the alpha-scaled Shu-Osher update
    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_TRUE(diag->converged);
    EXPECT_EQ(diag->admissibility_limited_stages, 3);
}

TEST(CompressibleRunTimeIntegrationTest, RejectedStepsAreRetriedWithHalvedDt) {
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    solver.set_time_integrator(std::make_shared<RejectLargeStepIntegrator>(/*max_dt=*/0.06));
    auto frames = solver.solve(uniform_conserved, /*T_final=*/0.2, /*dt=*/0.1, /*save_every=*/100);
    EXPECT_FALSE(solver.has_diverged()) << "the rejected (NaN) trial states must be discarded";
    EXPECT_EQ(solver.telemetry().steps_completed, 4);  // 4 accepted steps of 0.05
    // dt=0.1 is rejected at t=0, 0.05, 0.1; the last step is clipped to 0.05 and accepted.
    EXPECT_EQ(solver.step_control_stats().rejected_steps, 3);
    EXPECT_DOUBLE_EQ(solver.step_control_stats().final_time, 0.2);
    const Vec4 U = primitive_to_conserved(Vec4{1.0, 0.1, 0.0, 1.0}, kGamma);
    EXPECT_NEAR(frames.back()(0, 0), U[0], 1e-10);
    MeshCreator::finalize_gmsh();
}

TEST(CompressibleRunTimeIntegrationTest,
     PersistentlyRejectedStepFlagsDivergenceAfterBoundedRetries) {
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    solver.set_time_integrator(std::make_shared<RejectLargeStepIntegrator>(/*max_dt=*/0.0));
    auto frames = solver.solve(uniform_conserved, 0.2, 0.1, 100);
    EXPECT_TRUE(solver.has_diverged());
    EXPECT_EQ(solver.telemetry().steps_completed, 0);
    EXPECT_EQ(solver.step_control_stats().rejected_steps, 11);  // 1 attempt + 10 retries
    MeshCreator::finalize_gmsh();
}

TEST(CompressibleMaxPhysicalStepTest, NonRealizableBasePointsDoNotPinAlphaToZero) {
    // p < 0 at the base state: the fraction-to-boundary bound cannot hold for any alpha > 0.
    auto mesh = make_p1_mesh();
    ExposedEulerSolver solver(mesh, kGamma);
    auto u = constant_state(mesh, Vec4{1.0, 2.0, 0.0, 1.0});  // p = 0.4*(1 - 2) < 0
    auto delta = constant_state(mesh, Vec4{1e-3, 0.0, 0.0, 1e-3});
    EXPECT_DOUBLE_EQ(solver.compute_max_physical_step(u, delta), 1.0);
}

namespace {

// Rejects (converged=false, NaN state) every other call, starting with the first -- an
// integrator whose inner solve sometimes fails but succeeds on retry.
class RejectEveryOtherCallIntegrator : public TimeIntegrator {
public:
    [[nodiscard]] std::string get_type() const override { return "RejectEveryOtherCall"; }
    [[nodiscard]] std::vector<DView2> step(const std::vector<DView2>& u_n,
                                           const std::vector<double>& dt,
                                           const ResidualContext& ctx) const override {
        StepDiagnostics diag;
        diag.converged = (calls_++ % 2) == 1;
        last_diag_ = diag;
        if (!diag.converged) {
            std::vector<DView2> garbage(u_n.size());
            for (size_t e = 0; e < u_n.size(); ++e) {
                garbage[e] = DView2("garbage", u_n[e].extent(0), u_n[e].extent(1));
                Kokkos::deep_copy(garbage[e], std::numeric_limits<double>::quiet_NaN());
            }
            return garbage;
        }
        return inner_.step(u_n, dt, ctx);
    }
    [[nodiscard]] std::optional<StepDiagnostics> last_step_diagnostics() const override {
        return last_diag_;
    }

private:
    SSPRK3TimeIntegrator inner_;
    mutable int calls_ = 0;
    mutable std::optional<StepDiagnostics> last_diag_;
};

DynVec perturbed_conserved(const Vec2& x) {
    const Vec4 U = primitive_to_conserved(
        Vec4{1.0 + 0.05 * std::sin(2.0 * M_PI * x[0]), 0.1, 0.0, 1.0}, kGamma);
    return DynVec{U[0], U[1], U[2], U[3]};
}

}  // namespace

// T4: solve_to_steady_state accepted whatever an unconverged integrator step returned.
TEST(SolveToSteadyStateStepControlTest, UnconvergedIntegratorStepIsRejectedAndRetried) {
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    solver.set_time_integrator(std::make_shared<RejectEveryOtherCallIntegrator>());
    constexpr int max_steps = 5;
    std::vector<DView2> frames;
    ASSERT_NO_THROW(frames = solver.solve_to_steady_state(perturbed_conserved, max_steps,
                                                          /*residual_tol=*/0.0,
                                                          /*save_every=*/1000, /*target_cfl=*/0.3))
        << "the NaN state of a converged=false step must be discarded, not accepted";
    EXPECT_EQ(solver.step_control_stats().rejected_steps, max_steps);
    EXPECT_TRUE(all_finite_and_bounded(frames.back(), 1e10));
    MeshCreator::finalize_gmsh();
}

TEST(SolveToSteadyStateStepControlTest, ReportsMaxStepsReachedWithoutConvergence) {
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    (void)solver.solve_to_steady_state(perturbed_conserved, /*max_steps=*/3, /*residual_tol=*/0.0,
                                       1000, 0.3);
    EXPECT_TRUE(solver.step_control_stats().reached_max_steps);
    EXPECT_FALSE(solver.step_control_stats().steady_converged);

    (void)solver.solve_to_steady_state(uniform_conserved, /*max_steps=*/50,
                                       /*residual_tol=*/1e-8, 1000, 0.3);
    EXPECT_FALSE(solver.step_control_stats().reached_max_steps);
    EXPECT_TRUE(solver.step_control_stats().steady_converged);
    MeshCreator::finalize_gmsh();
}

TEST(SolveToSteadyStateStepControlTest, PersistentlyUnconvergedNewtonThrows) {
    // max_newton_iters=0: Newton never iterates, so any non-steady state is "not converged".
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    ImplicitEulerNewtonConfig cfg;
    cfg.max_newton_iters = 0;
    solver.set_time_integrator(std::make_shared<ImplicitEulerNewtonTimeIntegrator>(cfg));
    EXPECT_THROW((void)solver.solve_to_steady_state(perturbed_conserved, 5, 0.0, 1000, 0.3),
                 std::runtime_error);
    MeshCreator::finalize_gmsh();
}

TEST(CompressibleRunTimeIntegrationTest, UnconvergedNewtonStepIsNotSilentlyAccepted) {
    auto mesh = make_periodic_quad_mesh();
    EulerDGSolver solver(mesh, kGamma);
    solver.set_verbose(false);
    ImplicitEulerNewtonConfig cfg;
    cfg.max_newton_iters = 0;
    solver.set_time_integrator(std::make_shared<ImplicitEulerNewtonTimeIntegrator>(cfg));
    (void)solver.solve(perturbed_conserved, 0.02, 0.01, 100);
    EXPECT_TRUE(solver.has_diverged());
    EXPECT_EQ(solver.telemetry().steps_completed, 0);
    MeshCreator::finalize_gmsh();
}

TEST(ImplicitEulerJFNKStepControlTest, UnconvergedGmresIsReportedInDiagnostics) {
    // Two coupled, very differently scaled modes: one GMRES iteration cannot reach 1e-14.
    ImplicitEulerJFNKConfig cfg;
    cfg.gmres_max_iters = 1;
    cfg.linear_tol = 1e-14;
    cfg.use_preconditioner = false;
    ImplicitEulerJFNKTimeIntegrator integrator(cfg);
    std::vector<DView2> u_n(1, DView2("u", 1, 2));
    u_n[0](0, 0) = 1.0;
    u_n[0](0, 1) = 1.0;
    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 2));
        R[0](0, 0) = -u[0](0, 0) - 10.0 * u[0](0, 1);
        R[0](0, 1) = -100.0 * u[0](0, 1);
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);
    (void)integrator.step(u_n, std::vector<double>{1.0}, ctx);
    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_FALSE(diag->linear_solve_converged);
}
