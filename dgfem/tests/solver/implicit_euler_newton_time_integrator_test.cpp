/**
 * @file implicit_euler_newton_time_integrator_test.cpp
 * @brief Unit tests for ImplicitEulerNewtonTimeIntegrator: pure synthetic DView2/lambda inputs,
 * no mesh/solver needed, mirroring point_implicit_time_integrator_test.cpp's style. Tests 3-4
 * specifically regression-test the failure mode (an FD probe or an accepted Newton step driving
 * a near-zero-bounded turbulence-like variable, e.g. Spalart-Allmaras's nu_tilde, unphysical)
 * that killed a prior, reverted attempt at this integrator -- see the design plan's Context.
 */

#include <cmath>
#include <dgfem/solver/implicit_euler_newton_time_integrator.hpp>

#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

std::vector<DView2> make_state(std::initializer_list<double> vals) {
    std::vector<DView2> u(1, DView2("u", 1, static_cast<int>(vals.size())));
    int v = 0;
    for (double val : vals) {
        u[0](0, v++) = val;
    }
    return u;
}

}  // namespace

TEST(ImplicitEulerNewtonTimeIntegratorTest, ReducesToSteadyStateAtAFixedPoint) {
    // G(u_n) = (u_n-u_n)/dt - R(u_n) = 0 identically when R(u)==0 -- Newton must converge in
    // zero iterations and return u_n completely unchanged, for any dt (even absurdly large).
    ImplicitEulerNewtonTimeIntegrator integrator;
    auto u_n = make_state({42.0});
    std::vector<double> dt{1e10};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = 0.0;
        (void)u;
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);

    auto result = integrator.step(u_n, dt, ctx);
    EXPECT_DOUBLE_EQ(result[0](0, 0), 42.0);
}

TEST(ImplicitEulerNewtonTimeIntegratorTest, ConvergesLinearImplicitSystemInVeryFewNewtonSteps) {
    // du/dt = -lambda*u: G is LINEAR in u, so an EXACT-Jacobian Newton method converges in
    // exactly one iteration regardless of lambda*dt. This integrator's Jacobian is finite-
    // difference, not exact, so getting all the way to a tight tolerance can legitimately need
    // one small corrective iteration beyond that theoretical count (confirmed: 2, not 1, at the
    // tight tolerance below) -- still fast/superlinear, and still unconditionally stable even at
    // lambda*dt orders of magnitude beyond any explicit stability limit, which is the actual
    // property under test.
    constexpr double lambda = 1.0e6;
    constexpr double u0 = 3.0;
    constexpr double dt_val = 1.0;  // lambda*dt = 1e6

    // Tighter tolerance than the default (newton_tol_rel=1e-4, appropriate for real RANS
    // residuals) -- this test checks near-exact convergence for a genuinely linear system, which
    // needs a correspondingly tight stopping criterion, not the production default.
    ImplicitEulerNewtonConfig cfg;
    cfg.newton_tol_rel = 1e-12;
    cfg.newton_tol_abs = 1e-10;
    ImplicitEulerNewtonTimeIntegrator integrator(cfg);
    auto u_n = make_state({u0});
    std::vector<double> dt{dt_val};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -lambda * u[0](0, 0);
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);

    auto result = integrator.step(u_n, dt, ctx);
    const double expected = u0 / (1.0 + lambda * dt_val);
    EXPECT_NEAR(result[0](0, 0), expected, 1e-6 * std::abs(expected) + 1e-12);

    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_TRUE(diag->converged);
    EXPECT_LE(diag->newton_iters, 2);
}

TEST(ImplicitEulerNewtonTimeIntegratorTest, FdProbeNeverEvaluatesResidualAtInfeasibleTurbulenceState) {
    // Core regression test: var 1 starts at a near-zero value, mimicking Spalart-Allmaras's
    // nu_tilde right at the wall BC. max_physical_step enforces var1 >= 0. rhs_func asserts
    // (via a captured flag) that it is NEVER called with var1 < 0 -- neither by the FD probe nor
    // by the line search's trial evaluations.
    ImplicitEulerNewtonTimeIntegrator integrator;
    auto u_n = make_state({1.0, 1e-14});
    std::vector<double> dt{0.1};

    bool saw_infeasible = false;
    ResidualContext ctx;
    ctx.rhs_func = [&saw_infeasible](const std::vector<DView2>& u) {
        const double v1 = u[0](0, 1);
        if (v1 < 0.0) {
            saw_infeasible = true;
        }
        std::vector<DView2> R(1, DView2("R", 1, 2));
        R[0](0, 0) = -0.5 * u[0](0, 0);
        R[0](0, 1) = -50.0 * v1;  // destruction-like term, evaluated at whatever v1 is
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);
    ctx.max_physical_step = [](const std::vector<DView2>& u, const std::vector<DView2>& delta) {
        const double v1 = u[0](0, 1);
        const double d1 = delta[0](0, 1);
        double alpha = 1.0;
        if (d1 < 0.0) {
            alpha = std::min(alpha, -v1 / d1);
        }
        return std::max(alpha, 0.0);
    };

    auto result = integrator.step(u_n, dt, ctx);
    EXPECT_FALSE(saw_infeasible);
    // Confirm the accepted state also stayed feasible (not just the probes).
    EXPECT_GE(result[0](0, 1), 0.0);
    for (int i = 0; i < static_cast<int>(result.size()); ++i) {
        for (int j = 0; j < static_cast<int>(result[i].extent(1)); ++j) {
            EXPECT_TRUE(std::isfinite(result[i](0, j)));
        }
    }
}

TEST(ImplicitEulerNewtonTimeIntegratorTest, FractionToBoundaryLimitsAnOverlargeNewtonStep) {
    // A constant (state-independent) rhs strongly negative enough that the raw, unconstrained
    // Newton update would drive u below 0; max_physical_step enforces u >= 0. Assert the
    // ACCEPTED state never goes negative and that the limiter actually engaged (alpha < 1).
    ImplicitEulerNewtonTimeIntegrator integrator;
    auto u_n = make_state({0.5});
    std::vector<double> dt{1.0};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -10.0;  // constant -- unconstrained backward-Euler step: u_n + dt*(-10) < 0
        (void)u;
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);
    ctx.max_physical_step = [](const std::vector<DView2>& u, const std::vector<DView2>& delta) {
        const double v0 = u[0](0, 0);
        const double d0 = delta[0](0, 0);
        double alpha = 1.0;
        if (d0 < 0.0) {
            alpha = std::min(alpha, -v0 / d0);
        }
        return std::max(alpha, 0.0);
    };

    auto result = integrator.step(u_n, dt, ctx);
    EXPECT_GE(result[0](0, 0), -1e-9);  // never negative (tiny slack for floating-point)

    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_LT(diag->min_line_search_alpha, 1.0);
}

TEST(ImplicitEulerNewtonTimeIntegratorTest, LineSearchRejectsAResidualIncreasingFullStep) {
    // rhs_func(u) = -cbrt(u): a classic pathological case where a full (unconstrained, alpha=1)
    // Newton step on a cube-root-shaped nonlinearity overshoots and INCREASES the residual
    // (u_new = -2*u_k analytically) -- forces the Armijo line search to backtrack.
    ImplicitEulerNewtonTimeIntegrator integrator;
    auto u_n = make_state({1.0});
    std::vector<double> dt{1.0e6};  // large dt: G(u) ~= cbrt(u), matching the classic example

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -std::cbrt(u[0](0, 0));
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);

    auto result = integrator.step(u_n, dt, ctx);
    (void)result;

    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_LT(diag->min_line_search_alpha, 1.0);
}

TEST(ImplicitEulerNewtonTimeIntegratorTest, GetTypeReturnsImplicitEulerNewton) {
    ImplicitEulerNewtonTimeIntegrator integrator;
    EXPECT_EQ(integrator.get_type(), "ImplicitEulerNewton");
}

TEST(ImplicitEulerNewtonTimeIntegratorTest, DiagnosticsPopulatedAfterStep) {
    ImplicitEulerNewtonTimeIntegrator integrator;
    EXPECT_FALSE(integrator.last_step_diagnostics().has_value());

    auto u_n = make_state({1.0});
    std::vector<double> dt{0.1};
    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -u[0](0, 0);
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);

    auto result = integrator.step(u_n, dt, ctx);
    (void)result;
    EXPECT_TRUE(integrator.last_step_diagnostics().has_value());
}
