/**
 * @file point_implicit_time_integrator_test.cpp
 * @brief Unit tests for PointImplicitTimeIntegrator (point-implicit SSP-RK3): pure synthetic
 * DView2/lambda inputs, no mesh/solver needed, mirroring local_stability_rate_test.cpp's style.
 */

#include <cmath>
#include <dgfem/time_integration/point_implicit_time_integrator.hpp>

#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

// One element, one basis mode, n_vars variables -- enough to isolate per-variable behavior
// without any mesh/quadrature machinery.
std::vector<DView2> make_state(std::initializer_list<double> vals) {
    std::vector<DView2> u(1, DView2("u", 1, static_cast<int>(vals.size())));
    int v = 0;
    for (double val : vals) {
        u[0](0, v++) = val;
    }
    return u;
}

}  // namespace

TEST(PointImplicitTimeIntegratorTest, MatchesSSPRK3ExactlyWhenJacobianHookIsAbsent) {
    // Property 1 from the class doc comment: with no Jacobian info, every stage's correction
    // factor is exactly 1, so the whole scheme must reduce byte-for-byte to plain SSP-RK3 -- even
    // for a genuinely STATE-DEPENDENT (not just constant) rhs_func, where the multi-stage
    // structure actually matters.
    PointImplicitTimeIntegrator point_implicit;
    SSPRK3TimeIntegrator ssp_rk3;
    auto u_n = make_state({2.0, -1.5});
    std::vector<double> dt{0.1};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 2));
        R[0](0, 0) = -0.7 * u[0](0, 0) + 3.0;  // genuinely state-dependent
        R[0](0, 1) = 0.2 * u[0](0, 1) * u[0](0, 1);
        return R;
    };
    // source_jacobian_diag_func left unset (nullptr).
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);  // mandatory (ResidualContext's doc comment)

    auto result_pi = point_implicit.step(u_n, dt, ctx);
    auto result_ssp = ssp_rk3.step(u_n, dt, ctx);
    EXPECT_NEAR(result_pi[0](0, 0), result_ssp[0](0, 0), 1e-14);
    EXPECT_NEAR(result_pi[0](0, 1), result_ssp[0](0, 1), 1e-14);
}

TEST(PointImplicitTimeIntegratorTest, MatchesSSPRK3ExactlyWhenJacobianHookReturnsAllZero) {
    PointImplicitTimeIntegrator point_implicit;
    SSPRK3TimeIntegrator ssp_rk3;
    auto u_n = make_state({2.0});
    std::vector<double> dt{0.1};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -0.3 * u[0](0, 0) * u[0](0, 0);
        return R;
    };
    ctx.source_jacobian_diag_func = [](const std::vector<DView2>& u) {
        std::vector<DynVec> J(1, DynVec(1));  // zero-initialized
        (void)u;
        return J;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);  // mandatory (ResidualContext's doc comment)

    auto result_pi = point_implicit.step(u_n, dt, ctx);
    auto result_ssp = ssp_rk3.step(u_n, dt, ctx);
    EXPECT_NEAR(result_pi[0](0, 0), result_ssp[0](0, 0), 1e-14);
}

TEST(PointImplicitTimeIntegratorTest, ExactNoOpAtFixedPointForArbitraryDtAndJacobianQuality) {
    PointImplicitTimeIntegrator integrator;
    auto u_n = make_state({42.0});
    std::vector<double> dt{1e10};  // arbitrarily large dt

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = 0.0;  // a true fixed point: R(u) == 0 identically, at every stage's input.
        (void)u;
        return R;
    };
    ctx.source_jacobian_diag_func = [](const std::vector<DView2>& u) {
        std::vector<DynVec> J(1, DynVec(1));
        J[0][0] = -1e6;  // arbitrary, large-magnitude Jacobian
        (void)u;
        return J;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);  // mandatory (ResidualContext's doc comment)

    auto result = integrator.step(u_n, dt, ctx);
    EXPECT_NEAR(result[0](0, 0), 42.0, 1e-9);
}

TEST(PointImplicitTimeIntegratorTest,
     LinearStiffSourceMatchesClosedFormThreeStageDecayAndStaysBoundedAtLargeLambdaDt) {
    // Synthetic ODE du/dt = -lambda*u, exact (state-independent) Jacobian J = -lambda at every
    // stage. Each stage is prev + dt_i*R/denom_i where prev is the plain Shu-Osher blend (NOT
    // itself divided by denom_i -- only the dt_i*R term is), so the closed form is:
    //   u1 = u0/(1+lambda*dt)                                            [dt_1 = dt]
    //   u2 = 0.75*u0 + u1*(0.25 - lambda*dt_2/(1+lambda*dt_2))           [dt_2 = dt/4]
    //   u3 = (1/3)*u0 + u2*((2/3) - lambda*dt_3/(1+lambda*dt_3))         [dt_3 = (2/3)*dt]
    constexpr double lambda = 1000.0;
    constexpr double u0 = 3.0;
    constexpr double dt_val = 0.1;  // lambda*dt = 100 >> 1

    PointImplicitTimeIntegrator integrator;
    auto u_n = make_state({u0});
    std::vector<double> dt{dt_val};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -lambda * u[0](0, 0);
        return R;
    };
    ctx.source_jacobian_diag_func = [](const std::vector<DView2>& u) {
        std::vector<DynVec> J(1, DynVec(1));
        J[0][0] = -lambda;
        (void)u;
        return J;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);  // mandatory (ResidualContext's doc comment)

    auto result = integrator.step(u_n, dt, ctx);

    const double dt2 = dt_val / 4.0;
    const double dt3 = (2.0 / 3.0) * dt_val;
    const double u1 = u0 / (1.0 + lambda * dt_val);
    const double u2 = 0.75 * u0 + u1 * (0.25 - lambda * dt2 / (1.0 + lambda * dt2));
    const double expected =
        (1.0 / 3.0) * u0 + u2 * ((2.0 / 3.0) - lambda * dt3 / (1.0 + lambda * dt3));
    EXPECT_NEAR(result[0](0, 0), expected, 1e-9);

    // Bounded, sign-preserving (0 < u_new < u0) -- unlike forward Euler (or plain SSP-RK3) at the
    // same lambda*dt, which would go strongly negative/oscillate.
    EXPECT_GT(result[0](0, 0), 0.0);
    EXPECT_LT(result[0](0, 0), u0);
}

TEST(PointImplicitTimeIntegratorTest, NonStiffAndStiffVariablesAreIndependentWithinSameElement) {
    // var0: non-stiff, constant residual (J=0 everywhere) -- must match plain SSP-RK3's own
    // exact result for a state-independent constant rhs, u_n + dt*R (see
    // SSPRK3WithUniformDtMatchesHandComputedForwardEulerFirstStage in local_stability_rate_test.cpp
    // for why a CONSTANT rhs collapses every RK3 stage to the same linear combination).
    // var1: stiff linear ODE, same closed form as the single-variable test above.
    constexpr double lambda = 500.0;
    constexpr double dt_val = 0.05;
    PointImplicitTimeIntegrator integrator;
    auto u_n = make_state({10.0, 4.0});
    std::vector<double> dt{dt_val};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 2));
        R[0](0, 0) = 2.0;  // constant, state-independent
        R[0](0, 1) = -lambda * u[0](0, 1);
        return R;
    };
    ctx.source_jacobian_diag_func = [](const std::vector<DView2>& u) {
        std::vector<DynVec> J(1, DynVec(2));
        J[0][0] = 0.0;
        J[0][1] = -lambda;
        (void)u;
        return J;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);  // mandatory (ResidualContext's doc comment)

    auto result = integrator.step(u_n, dt, ctx);
    EXPECT_NEAR(result[0](0, 0), 10.0 + dt_val * 2.0, 1e-12);

    constexpr double u0 = 4.0;
    const double dt2 = dt_val / 4.0;
    const double dt3 = (2.0 / 3.0) * dt_val;
    const double u1 = u0 / (1.0 + lambda * dt_val);
    const double u2 = 0.75 * u0 + u1 * (0.25 - lambda * dt2 / (1.0 + lambda * dt2));
    const double expected_var1 =
        (1.0 / 3.0) * u0 + u2 * ((2.0 / 3.0) - lambda * dt3 / (1.0 + lambda * dt3));
    EXPECT_NEAR(result[0](0, 1), expected_var1, 1e-9);
}

TEST(PointImplicitTimeIntegratorTest, LimiterFuncAppliedAfterEachOfTheThreeStages) {
    // Matches SSPRK3TimeIntegrator's own convention: the limiter runs after EVERY stage, not just
    // once at the end.
    PointImplicitTimeIntegrator integrator;
    auto u_n = make_state({1.0});
    std::vector<double> dt{0.1};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = 10.0;
        (void)u;
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);  // mandatory (ResidualContext's doc comment)
    int limiter_calls = 0;
    ctx.limiter_func = [&limiter_calls](const std::vector<DView2>& u) {
        ++limiter_calls;
        return u;  // identity -- this test only checks call count, not the transform.
    };

    auto result = integrator.step(u_n, dt, ctx);
    (void)result;
    EXPECT_EQ(limiter_calls, 3);
}

TEST(PointImplicitTimeIntegratorTest, GetTypeReturnsPointImplicit) {
    PointImplicitTimeIntegrator integrator;
    EXPECT_EQ(integrator.get_type(), "PointImplicit");
}
