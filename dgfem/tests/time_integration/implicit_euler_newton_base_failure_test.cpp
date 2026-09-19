/**
 * @file implicit_euler_newton_base_failure_test.cpp
 * @brief Failure-path coverage for ImplicitEulerNewtonBase::step() -- the driver shared by
 * ImplicitEulerNewtonTimeIntegrator (colored FD Jacobian) and ImplicitEulerJFNKTimeIntegrator
 * (matrix-free GMRES). An audit found that neither max_newton_iters exhaustion nor line-search
 * failure (the two ways step() can report converged=false) were exercised by any existing test
 * -- every existing test only reaches the "converged=true" path. Both failure modes are tested
 * here against BOTH derived integrators (not just one), since a bug in the shared base logic
 * that both integrators happen to hit identically wouldn't be caught by testing only one.
 */

#include <cmath>
#include <dgfem/time_integration/implicit_euler_jfnk_time_integrator.hpp>
#include <dgfem/time_integration/implicit_euler_newton_time_integrator.hpp>

#include <string>
#include <type_traits>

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

// du/dt = -u^3: strongly nonlinear, so a single Newton iteration from a starting point that
// isn't already near the root should not reach the (default) newton_tol_rel=1e-4 stopping
// criterion -- used to force max_newton_iters exhaustion deterministically.
ResidualContext make_cubic_decay_ctx(const std::vector<DView2>& u_n) {
    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        const double val = u[0](0, 0);
        R[0](0, 0) = -val * val * val;
        return R;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);
    return ctx;
}

}  // namespace

template <typename Integrator>
class NewtonBaseFailureTest : public ::testing::Test {};

using IntegratorTypes =
    ::testing::Types<ImplicitEulerNewtonTimeIntegrator, ImplicitEulerJFNKTimeIntegrator>;

class NewtonBaseFailureTestNames {
public:
    template <typename T>
    static std::string GetName(int) {
        if constexpr (std::is_same_v<T, ImplicitEulerNewtonTimeIntegrator>) {
            return "Colored";
        } else {
            return "JFNK";
        }
    }
};

TYPED_TEST_SUITE(NewtonBaseFailureTest, IntegratorTypes, NewtonBaseFailureTestNames);

TYPED_TEST(NewtonBaseFailureTest, ReportsNotConvergedWhenMaxNewtonItersIsExhausted) {
    typename TypeParam::Config cfg;
    cfg.max_newton_iters = 1;
    TypeParam integrator(cfg);

    auto u_n = make_state({5.0});
    std::vector<double> dt{1.0};
    ResidualContext ctx = make_cubic_decay_ctx(u_n);

    auto result = integrator.step(u_n, dt, ctx);
    ASSERT_TRUE(std::isfinite(result[0](0, 0)));

    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_FALSE(diag->converged)
        << "A single Newton iteration on a strongly nonlinear residual from a starting point "
           "far from the root should not satisfy the tolerance -- max_newton_iters=1 should be "
           "exhausted without converging";
    EXPECT_EQ(diag->newton_iters, 1);
}

TYPED_TEST(NewtonBaseFailureTest, ReportsNotConvergedWhenLineSearchCannotAcceptAnyStep) {
    // ctx.max_physical_step returns a value strictly below ls_alpha_min (default 1e-4): the
    // line-search's `while (alpha >= ls_alpha_min)` loop never executes even once (alpha starts
    // at alpha_max, already below the threshold), so no trial step is ever accepted --
    // deterministically exercising the "line_search_failed = true" path in
    // ImplicitEulerNewtonBase::step(), independent of the Newton direction's own quality.
    TypeParam integrator;
    auto u_n = make_state({5.0});
    std::vector<double> dt{1.0};
    ResidualContext ctx = make_cubic_decay_ctx(u_n);
    ctx.max_physical_step = [](const std::vector<DView2>&, const std::vector<DView2>&) {
        return 1.0e-6;  // well below the default ls_alpha_min = 1.0e-4
    };

    auto result = integrator.step(u_n, dt, ctx);
    ASSERT_TRUE(std::isfinite(result[0](0, 0)));
    // With every trial step rejected by the realizability limiter before the line search even
    // starts, the state must be returned completely unchanged (delta is computed but never
    // applied), unlike the max-iters case above where at least one accepted step may occur.
    EXPECT_DOUBLE_EQ(result[0](0, 0), 5.0);

    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_FALSE(diag->converged)
        << "No trial step can be accepted when max_physical_step is pinned below ls_alpha_min, "
           "so the line search must fail and converged must stay false";
    EXPECT_EQ(diag->newton_iters, 0)
        << "Line-search failure breaks out of the outer Newton loop on its first iteration";
}
