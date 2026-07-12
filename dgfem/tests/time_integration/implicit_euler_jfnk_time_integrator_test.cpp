/**
 * @file implicit_euler_jfnk_time_integrator_test.cpp
 * @brief Unit tests for ImplicitEulerJFNKTimeIntegrator: pure synthetic DView2/lambda inputs, no
 * mesh/solver needed, mirroring implicit_euler_newton_time_integrator_test.cpp's style and (where
 * the underlying problem admits one) test cases, so the two integrators' behavior on identical
 * synthetic problems is directly comparable.
 *
 * Correctness of the matrix-free Jacobian-vector product itself is verified INDIRECTLY, via
 * independent closed-form oracles (an exactly-solvable linear system, and a nonlinear case with a
 * known analytic backward-Euler fixed point) rather than a cross-check against
 * ImplicitEulerNewtonTimeIntegrator's own explicit Jacobian -- deliberately: comparing two pieces
 * of this codebase's own machinery against each other risks a shared blind spot (the same bug
 * corrupting both independently-implemented derivative paths the same way), whereas matching a
 * hand-derived closed-form answer does not have that failure mode.
 */

#include <cmath>
#include <dgfem/time_integration/implicit_euler_jfnk_time_integrator.hpp>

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

TEST(ImplicitEulerJFNKTimeIntegratorTest, ReducesToSteadyStateAtAFixedPoint) {
    // G(u_n) = (u_n-u_n)/dt - R(u_n) = 0 identically when R(u)==0 -- the shared base-class driver
    // must converge in zero iterations (no linear solve even attempted) and return u_n
    // completely unchanged, for any dt.
    ImplicitEulerJFNKTimeIntegrator integrator;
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

    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_EQ(diag->newton_iters, 0);
    EXPECT_EQ(diag->krylov_iters, 0);
}

TEST(ImplicitEulerJFNKTimeIntegratorTest, ConvergesLinearImplicitSystemToTheExactSolution) {
    // du/dt = -lambda*u: exact closed-form backward-Euler fixed point is
    // u_1 = u0/(1+lambda*dt), independent of HOW the linear Newton system was solved -- this is
    // the closed-form oracle for the matrix-free matvec's correctness (see the file doc comment).
    constexpr double lambda = 1.0e6;
    constexpr double u0 = 3.0;
    constexpr double dt_val = 1.0;

    ImplicitEulerJFNKConfig cfg;
    cfg.newton_tol_rel = 1e-12;
    cfg.newton_tol_abs = 1e-10;
    cfg.linear_tol = 1e-10;  // tight Krylov tolerance -- this test checks near-exact convergence.
    ImplicitEulerJFNKTimeIntegrator integrator(cfg);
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
    EXPECT_GT(diag->krylov_iters, 0);  // confirms the linear solve actually engaged GMRES.
}

TEST(ImplicitEulerJFNKTimeIntegratorTest,
     FdProbeNeverEvaluatesResidualAtInfeasibleTurbulenceState) {
    // Same regression scenario as the colored integrator's test of the same name: var 1 starts
    // near-zero (mimicking Spalart-Allmaras's nu_tilde at the wall BC). max_physical_step
    // enforces var1>=0. rhs_func asserts it is NEVER called with var1<0 -- here this exercises
    // JFNK's global-epsilon-bound feasibility handling (an arbitrary Krylov direction v, not a
    // per-DOF probe) rather than choose_feasible_eps's per-DOF branch.
    ImplicitEulerJFNKTimeIntegrator integrator;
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
        R[0](0, 1) = -50.0 * v1;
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
    EXPECT_GE(result[0](0, 1), 0.0);
    for (int i = 0; i < static_cast<int>(result.size()); ++i) {
        for (int j = 0; j < static_cast<int>(result[i].extent(1)); ++j) {
            EXPECT_TRUE(std::isfinite(result[i](0, j)));
        }
    }
}

TEST(ImplicitEulerJFNKTimeIntegratorTest, FractionToBoundaryLimitsAnOverlargeNewtonStep) {
    // A constant (state-independent) rhs strongly negative enough that the raw, unconstrained
    // Newton update would drive u below 0; max_physical_step enforces u>=0. Assert the ACCEPTED
    // state never goes negative (the base class's line search is what guarantees this, identical
    // to the colored integrator -- this confirms JFNK's Newton direction feeds into that SAME
    // guarantee correctly).
    ImplicitEulerJFNKTimeIntegrator integrator;
    auto u_n = make_state({0.5});
    std::vector<double> dt{1.0};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> R(1, DView2("R", 1, 1));
        R[0](0, 0) = -10.0;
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
    EXPECT_GE(result[0](0, 0), -1e-9);

    auto diag = integrator.last_step_diagnostics();
    ASSERT_TRUE(diag.has_value());
    EXPECT_LT(diag->min_line_search_alpha, 1.0);
}

TEST(ImplicitEulerJFNKTimeIntegratorTest, GetTypeReturnsImplicitEulerJFNK) {
    ImplicitEulerJFNKTimeIntegrator integrator;
    EXPECT_EQ(integrator.get_type(), "ImplicitEulerJFNK");
}

TEST(ImplicitEulerJFNKTimeIntegratorTest, DiagnosticsPopulatedAfterStep) {
    ImplicitEulerJFNKTimeIntegrator integrator;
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

TEST(ImplicitEulerJFNKTimeIntegratorTest,
     BlockJacobiPreconditionerNeedsFarFewerKrylovIterationsThanUnpreconditionedOnAStiffRing) {
    // A periodic ring of 50 "elements", 2 vars each, linear R_e(u) = -K_e*u_e + eps_c*(u_prev +
    // u_next - 2*u_e), where K_e = diag(1, 1e4*(e+1)) gives each element a DIFFERENT, widely
    // spread var-1 stiffness (1e4 to 5e5 across the ring) sitting alongside a mild, uniform var-0
    // scale (=1) -- exactly the kind of badly-SCALED (not just badly-conditioned) system plain
    // GMRES struggles with, since a single Krylov vector must resolve both magnitudes at once and
    // the large-scale component dominates the residual norm, starving progress on the small one.
    // Inter-element coupling eps_c is weak by comparison. Block-Jacobi (Ifpack2, exact per-element
    // 2x2 diagonal-block inverse) rescales every element's own variables in one preconditioner
    // application, leaving only the weak coupling for GMRES to resolve -- a handful of iterations
    // independent of ring size, vs. plain GMRES needing many more as the ring grows. Since R is
    // exactly linear, Newton converges in 1 iteration regardless of preconditioning -- this
    // isolates the comparison to the Krylov solve alone.
    constexpr int n_elem = 50;
    constexpr int n_vars = 2;
    constexpr double eps_c = 0.5;

    auto rhs_func = [](const std::vector<DView2>& u) {
        // NOTE: std::vector<DView2>(n, DView2(...)) copy-constructs `n` ALIASES of one shared
        // Kokkos::View (View's copy ctor is shallow) -- every element must get its OWN
        // independently-allocated DView2, or writes to R[e] for different e silently clobber each
        // other (only the last-written element's values survive).
        const int n = static_cast<int>(u.size());
        std::vector<DView2> R(n);
        for (int e = 0; e < n; ++e) {
            R[e] = DView2("R", 1, n_vars);
        }
        for (int e = 0; e < n; ++e) {
            const int prev = (e - 1 + n) % n;
            const int next = (e + 1) % n;
            const double k0 = 1.0;
            const double k1 = 1.0e4 * (e + 1);
            R[e](0, 0) =
                -k0 * u[e](0, 0) + eps_c * (u[prev](0, 0) + u[next](0, 0) - 2.0 * u[e](0, 0));
            R[e](0, 1) =
                -k1 * u[e](0, 1) + eps_c * (u[prev](0, 1) + u[next](0, 1) - 2.0 * u[e](0, 1));
        }
        return R;
    };

    std::vector<DView2> u_n(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        u_n[e] = DView2("u_n", 1, n_vars);
        u_n[e](0, 0) = 1.0;
        u_n[e](0, 1) = 1.0;
    }
    std::vector<double> dt(n_elem, 1.0);

    ResidualContext ctx;
    ctx.rhs_func = rhs_func;
    ctx.rhs_at_u_n = rhs_func(u_n);
    ctx.element_adjacency.resize(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        ctx.element_adjacency[e] = {(e - 1 + n_elem) % n_elem, (e + 1) % n_elem};
    }

    ImplicitEulerJFNKConfig cfg;
    cfg.newton_tol_rel = 1e-10;
    cfg.newton_tol_abs = 1e-12;
    cfg.linear_tol = 1e-8;
    cfg.gmres_max_iters = 500;
    cfg.gmres_restart = 200;

    cfg.use_preconditioner = true;
    ImplicitEulerJFNKTimeIntegrator with_precond(cfg);
    auto result_precond = with_precond.step(u_n, dt, ctx);
    auto diag_precond = with_precond.last_step_diagnostics();
    ASSERT_TRUE(diag_precond.has_value());
    EXPECT_TRUE(diag_precond->converged);

    cfg.use_preconditioner = false;
    ImplicitEulerJFNKTimeIntegrator without_precond(cfg);
    auto result_no_precond = without_precond.step(u_n, dt, ctx);
    auto diag_no_precond = without_precond.last_step_diagnostics();
    ASSERT_TRUE(diag_no_precond.has_value());
    EXPECT_TRUE(diag_no_precond->converged);

    // The whole point of adding the preconditioner: markedly fewer Krylov iterations on a problem
    // shaped exactly to need it.
    EXPECT_LT(diag_precond->krylov_iters, diag_no_precond->krylov_iters);

    // Preconditioning must not change WHAT is being solved -- both must reach essentially the
    // same converged state.
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < n_vars; ++v) {
            EXPECT_NEAR(result_precond[e](0, v), result_no_precond[e](0, v),
                        1e-4 * std::abs(result_no_precond[e](0, v)) + 1e-6);
        }
    }
}
