/**
 * @file implicit_euler_newton_time_integrator_test.cpp
 * @brief Unit tests for ImplicitEulerNewtonTimeIntegrator: pure synthetic DView2/lambda inputs,
 * no mesh/solver needed, mirroring point_implicit_time_integrator_test.cpp's style. Tests 3-4
 * specifically regression-test the failure mode (an FD probe or an accepted Newton step driving
 * a near-zero-bounded turbulence-like variable, e.g. Spalart-Allmaras's nu_tilde, unphysical)
 * that killed a prior, reverted attempt at this integrator -- see the design plan's Context.
 */

#include <cmath>
#include <dgfem/time_integration/implicit_euler_newton_time_integrator.hpp>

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

TEST(ImplicitEulerNewtonTimeIntegratorTest,
     FdProbeNeverEvaluatesResidualAtInfeasibleTurbulenceState) {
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

TEST(ImplicitEulerNewtonTimeIntegratorTest, ToleranceFloorUsesReferenceFromEarlierSteps) {
    // Regression test for the tolerance-floor fix (jacobian_noise_floor_rel*g0_norm_reference_,
    // see the header's doc comment): g0_norm_reference_ must be the LARGEST ||G(u_0)|| seen
    // across EARLIER step() calls on this instance, updated AFTER (not before) each step's own
    // tol is computed. A first step establishes a large reference; a second step with a much
    // smaller residual should then converge in ZERO Newton iterations, because its own G0_norm is
    // already below the reference-scaled floor. This is IMPOSSIBLE under the old bare
    // newton_tol_rel*G0_norm formula alone: that term is, by construction, always strictly less
    // than G0_norm itself for G0_norm>0, so it can never trigger an immediate zero-iteration
    // convergence -- only the reference-scaled floor (using an EARLIER, larger step's residual)
    // can.
    constexpr double lambda = 1.0e6;
    ImplicitEulerNewtonTimeIntegrator integrator;  // default config: jacobian_noise_floor_rel=1e-7
    std::vector<double> dt{1.0};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -lambda * u[0](0, 0);
        return R;
    };

    // Step 1: G0_norm = lambda*3.0 = 3e6 -- establishes g0_norm_reference_=3e6, so
    // jacobian_noise_floor_rel*g0_norm_reference_ = 1e-7*3e6 = 0.3 for all FUTURE steps.
    auto u_n1 = make_state({3.0});
    ctx.rhs_at_u_n = ctx.rhs_func(u_n1);
    auto result1 = integrator.step(u_n1, dt, ctx);
    (void)result1;

    // Step 2: G0_norm = lambda*1e-8 = 0.01, well below the 0.3 floor from step 1, but (trivially)
    // always above newton_tol_rel*G0_norm itself (1e-4*0.01=1e-6) -- only converges in 0
    // iterations if the reference-scaled floor is actually the binding term.
    auto u_n2 = make_state({1e-8});
    ctx.rhs_at_u_n = ctx.rhs_func(u_n2);
    auto result2 = integrator.step(u_n2, dt, ctx);
    (void)result2;

    auto diag2 = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag2.has_value());
    EXPECT_TRUE(diag2->converged);
    EXPECT_EQ(diag2->newton_iters, 0);
}

TEST(ImplicitEulerNewtonTimeIntegratorTest,
     NearBoundaryDofProbesBothDirectionsForCentralDifference) {
    // Regression test for Fix 2 (central-difference near-wall Jacobian accuracy, mirroring SA's
    // nu_tilde pinned near its wall BC): when choose_feasible_eps finds neither pure +eps nor
    // -eps feasible, the Jacobian assembly must probe BOTH directions and central-difference
    // across them, not shrink to one side and discard the other's information (the pre-fix
    // behavior). Verified via EXACT expected probe values (not a magnitude heuristic, which would
    // be ambiguous against real Newton/line-search steps that this tight synthetic feasibility
    // box also constrains to a similarly tiny scale): a symmetric box forces alpha_plus=
    // alpha_minus=0.5 exactly for the nominal fd_eps_rel=1e-8 probe at u_n=1.0, so the two probed
    // values are analytically predictable to full double precision -- 1.0*(1 +- 0.5*0.99*1e-8) --
    // and essentially impossible for an unrelated (real Newton/line-search) call to coincide with.
    ImplicitEulerNewtonTimeIntegrator integrator;
    auto u_n = make_state({1.0});
    std::vector<double> dt{1.0};

    constexpr double kU0 = 1.0;
    constexpr double kFdEpsRel = 1.0e-8;  // matches Config::fd_eps_rel's default
    constexpr double kNominalEps = kFdEpsRel * kU0;
    constexpr double kBoxHalf = 0.5 * kNominalEps;
    constexpr double kExpectedEpsFwd = kNominalEps * 0.5 * 0.99;
    constexpr double kExpectedEpsBwd = -kNominalEps * 0.5 * 0.99;

    bool saw_fwd_probe = false;
    bool saw_bwd_probe = false;

    ResidualContext ctx;
    ctx.rhs_func = [&](const std::vector<DView2>& u) {
        const double val = u[0](0, 0);
        if (std::abs(val - (kU0 + kExpectedEpsFwd)) < 1e-15) {
            saw_fwd_probe = true;
        }
        if (std::abs(val - (kU0 + kExpectedEpsBwd)) < 1e-15) {
            saw_bwd_probe = true;
        }
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -0.5 * val;
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);
    ctx.max_physical_step = [](const std::vector<DView2>& u, const std::vector<DView2>& delta) {
        const double v0 = u[0](0, 0);
        const double d0 = delta[0](0, 0);
        if (d0 == 0.0) {
            return 1.0;
        }
        // Symmetric box [kU0-kBoxHalf, kU0+kBoxHalf] -- tighter than the nominal FD eps on both
        // sides, forcing choose_feasible_eps's central branch for probes near kU0.
        const double room = (d0 > 0.0) ? (kU0 + kBoxHalf - v0) : (kU0 - kBoxHalf - v0);
        const double alpha = room / d0;
        return std::max(0.0, std::min(1.0, alpha));
    };

    auto result = integrator.step(u_n, dt, ctx);
    (void)result;
    EXPECT_TRUE(saw_fwd_probe);
    EXPECT_TRUE(saw_bwd_probe);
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
