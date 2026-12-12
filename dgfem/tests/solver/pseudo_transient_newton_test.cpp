/**
 * @file pseudo_transient_newton_test.cpp
 * @brief W5b pseudo-transient continuation (PTC) Newton solver on synthetic element systems with
 * known Newton behaviour: the SER CFL law, the local (per-element) trust region, symbolic
 * factorisation reuse, KLU2 vs ILU(k)-GMRES, and step rejection.
 */

#include <cmath>
#include <cstring>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/time_integration/colored_fd_jacobian.hpp>

#include <algorithm>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

using State = std::vector<DView2>;

/** n_elem elements, one basis function, n_vars variables, periodic chain adjacency. */
std::vector<std::vector<int>> chain(int n_elem) {
    std::vector<std::vector<int>> adjacency(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        adjacency[e] = {(e + n_elem - 1) % n_elem, (e + 1) % n_elem};
    }
    return adjacency;
}

State make_state(int n_elem, int n_vars, const std::function<double(int, int)>& value) {
    State state(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        state[e] = DView2("ptc_state", 1, n_vars);
        for (int v = 0; v < n_vars; ++v) {
            state[e](0, v) = value(e, v);
        }
    }
    return state;
}

/** L(u) = -a (u - 1) + c (u_{e-1} + u_{e+1} - 2 u_e): linear, steady state u = 1. */
PseudoTransientProblem linear_problem(int n_elem, double a, double c) {
    PseudoTransientProblem problem;
    problem.rhs = [n_elem, a, c](const State& u) {
        State out =
            make_state(n_elem, static_cast<int>(u[0].extent(1)), [](int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            const int l = (e + n_elem - 1) % n_elem;
            const int r = (e + 1) % n_elem;
            for (int v = 0; v < static_cast<int>(u[e].extent(1)); ++v) {
                out[e](0, v) =
                    -a * (u[e](0, v) - 1.0) + c * (u[l](0, v) + u[r](0, v) - 2.0 * u[e](0, v));
            }
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    return problem;
}

}  // namespace

TEST(PseudoTransientNewtonTest, CflFollowsTheSwitchedEvolutionRelaxationLaw) {
    // Uncoupled linear L = -(u - 1) with rate 1: one Newton step at dt = CFL reduces every
    // residual by exactly 1/(1 + CFL), so SER gives CFL_{n+1} = CFL_n (1 + CFL_n), capped x10.
    const int n_elem = 6;
    const auto problem = linear_problem(n_elem, 1.0, 0.0);
    const State u0 = make_state(n_elem, 2, [](int e, int v) { return 2.0 + 0.1 * e + v; });
    PseudoTransientConfig config;
    config.cfl_initial = 1.0;
    config.cfl_growth_max = 10.0;
    config.criterion.relative_tol = 1.0e-12;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    const std::vector<double> expected{1.0, 2.0, 6.0, 42.0, 420.0};
    ASSERT_GE(r.history.size(), expected.size() + 1);
    for (size_t n = 0; n < expected.size(); ++n) {
        EXPECT_NEAR(r.history[n + 1].cfl, expected[n], 1.0e-5 * expected[n]) << "step " << n + 1;
        const double ratio =
            r.history[n + 1].residual.normalized_rms / r.history[n].residual.normalized_rms;
        EXPECT_NEAR(ratio, 1.0 / (1.0 + expected[n]), 1.0e-6) << "step " << n + 1;
    }
    EXPECT_EQ(r.rejected_steps, 0);
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < 2; ++v) {
            EXPECT_NEAR(r.state[e](0, v), 1.0, 1.0e-10);
        }
    }
}

TEST(PseudoTransientNewtonTest, ReusesTheSymbolicFactorizationAcrossJacobianRefreshes) {
    const int n_elem = 8;
    const auto problem = linear_problem(n_elem, 1.0, 0.5);
    const State u0 = make_state(n_elem, 3, [](int e, int v) { return std::sin(e + 2.0 * v); });
    for (PTCLinearSolver method :
         {PTCLinearSolver::KLU2, PTCLinearSolver::GMRES_ILU, PTCLinearSolver::GMRES_BLOCK_ILU}) {
        PseudoTransientConfig config;
        config.linear_solver = method;
        config.jacobian_max_age = 2;
        config.criterion.relative_tol = 1.0e-11;
        const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
        ASSERT_TRUE(r.converged) << r.stop_reason;
        EXPECT_GT(r.jacobian_refreshes, 1);
        EXPECT_EQ(r.symbolic_factorizations, 1);
        EXPECT_GE(r.numeric_factorizations, r.steps);
        EXPECT_GE(r.orders_dropped, 11.0);
        // Jacobian age 2: refreshes on steps 1, 3, 5, ... (the problem is linear, so a stale J
        // is exact and never triggers the ratio-based refresh).
        EXPECT_EQ(r.jacobian_refreshes, (r.steps + 1) / 2);
        if (method != PTCLinearSolver::KLU2) {
            EXPECT_GT(r.linear_iterations, 0);
        }
        for (int e = 0; e < n_elem; ++e) {
            for (int v = 0; v < 3; ++v) {
                EXPECT_NEAR(r.state[e](0, v), 1.0, 1.0e-9);
            }
        }
    }
}

TEST(PseudoTransientNewtonTest, JfnkWithLaggedKluPreconditionerConverges) {
    // W26: matrix-free GMRES, preconditioner (coloured-FD J + KLU2) lagged 3 steps. The problem
    // is linear, so the lagged preconditioner is exact up to its frozen shift and GMRES needs
    // few iterations; inexact Newton (tol 1e-2) still drops the residual 11 orders.
    const int n_elem = 8;
    const auto problem = linear_problem(n_elem, 1.0, 0.5);
    const State u0 = make_state(n_elem, 3, [](int e, int v) { return std::sin(e + 2.0 * v); });
    PseudoTransientConfig config;
    config.linear_solver = PTCLinearSolver::JFNK;
    config.jfnk_precond_age = 3;
    config.jfnk_refresh_iters = 1000;
    config.max_steps = 100;
    config.criterion.relative_tol = 1.0e-11;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_GE(r.orders_dropped, 11.0);
    EXPECT_GT(r.linear_iterations, 0);
    EXPECT_EQ(r.symbolic_factorizations, 1);
    // Lagged: one numeric factorisation per preconditioner refresh, not per step.
    EXPECT_EQ(r.numeric_factorizations, r.jacobian_refreshes);
    EXPECT_EQ(r.jacobian_refreshes, (r.steps + 2) / 3);
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < 3; ++v) {
            EXPECT_NEAR(r.state[e](0, v), 1.0, 1.0e-9);
        }
    }
}

TEST(PseudoTransientNewtonTest, JfnkWithLaggedBlockIluOrLinePreconditionerConverges) {
    // W28: same lagged coloured-FD preconditioner as the KLU2 JFNK test, factorised as
    // element-block ILU(0) or line block Jacobi instead of KLU2 (no KLU2 symbolic phase).
    const int n_elem = 8;
    const auto problem = linear_problem(n_elem, 1.0, 0.5);
    const State u0 = make_state(n_elem, 3, [](int e, int v) { return std::sin(e + 2.0 * v); });
    for (PTCJfnkPreconditioner prec :
         {PTCJfnkPreconditioner::BLOCK_ILU, PTCJfnkPreconditioner::LINE}) {
        PseudoTransientConfig config;
        config.linear_solver = PTCLinearSolver::JFNK;
        config.jfnk_preconditioner = prec;
        config.jfnk_precond_age = 3;
        config.jfnk_refresh_iters = 1000;
        config.max_steps = 100;
        config.criterion.relative_tol = 1.0e-11;
        const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
        ASSERT_TRUE(r.converged) << r.stop_reason;
        EXPECT_GE(r.orders_dropped, 11.0);
        EXPECT_GT(r.linear_iterations, 0);
        EXPECT_EQ(r.symbolic_factorizations, 1);
        EXPECT_EQ(r.numeric_factorizations, r.jacobian_refreshes);
        EXPECT_EQ(r.jacobian_refreshes, (r.steps + 2) / 3);
        for (int e = 0; e < n_elem; ++e) {
            for (int v = 0; v < 3; ++v) {
                EXPECT_NEAR(r.state[e](0, v), 1.0, 1.0e-9);
            }
        }
    }
}

TEST(PseudoTransientNewtonTest, MdfOrderedBlockIluIsExactOnAShuffledStronglyCoupledChain) {
    // Open chain whose element numbering is shuffled (as on an unstructured mesh), with strong
    // neighbour coupling c >> a (an anisotropic boundary-layer line). Natural-order block ILU(0)
    // eliminates interior chain elements with two live neighbours and discards O(c) fill; the
    // MDF order (Persson & Peraire 2008) eliminates from the chain ends, discards nothing, so
    // the ILU is the exact LU and every GMRES solve takes one iteration.
    const int n_elem = 12;
    const std::vector<int> loc = {7, 2, 10, 0, 5, 11, 3, 8, 1, 6, 9, 4};  // chain position
    std::vector<int> at(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        at[loc[e]] = e;
    }
    const double a = 1.0;
    const double c = 1.0e3;
    PseudoTransientProblem problem;
    problem.rhs = [n_elem, loc, at, a, c](const State& u) {
        State out = make_state(n_elem, 2, [](int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            for (int v = 0; v < 2; ++v) {
                double r = -a * (u[e](0, v) - 1.0);
                for (int d : {-1, 1}) {
                    const int q = loc[e] + d;
                    if (q >= 0 && q < n_elem) {
                        r += c * (u[at[q]](0, v) - u[e](0, v));
                    }
                }
                out[e](0, v) = r;
            }
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency.resize(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        for (int d : {-1, 1}) {
            const int q = loc[e] + d;
            if (q >= 0 && q < n_elem) {
                problem.adjacency[e].push_back(at[q]);
            }
        }
    }
    const State u0 = make_state(n_elem, 2, [](int e, int v) { return std::sin(e + 2.0 * v); });
    auto run = [&](PTCLinearSolver solver, PTCBlockIluOrdering ordering, int age) {
        PseudoTransientConfig config;
        config.linear_solver = solver;
        config.block_ilu_ordering = ordering;
        config.block_ilu_reorder_age = age;
        config.cfl_initial = 1.0e3;
        config.max_steps = 100;
        config.criterion.relative_tol = 1.0e-11;
        return PseudoTransientNewtonSolver(config).solve(problem, u0);
    };
    const auto klu = run(PTCLinearSolver::KLU2, PTCBlockIluOrdering::NATURAL, 1);
    const auto natural = run(PTCLinearSolver::GMRES_BLOCK_ILU, PTCBlockIluOrdering::NATURAL, 1);
    const auto mdf = run(PTCLinearSolver::GMRES_BLOCK_ILU, PTCBlockIluOrdering::MDF, 1);
    const auto mdf_once = run(PTCLinearSolver::GMRES_BLOCK_ILU, PTCBlockIluOrdering::MDF, 0);
    for (const auto* r : {&klu, &natural, &mdf, &mdf_once}) {
        ASSERT_TRUE(r->converged) << r->stop_reason;
        for (int e = 0; e < n_elem; ++e) {
            for (int v = 0; v < 2; ++v) {
                EXPECT_NEAR(r->state[e](0, v), klu.state[e](0, v), 1.0e-9);
            }
        }
    }
    EXPECT_LT(mdf.linear_iterations, natural.linear_iterations);
    EXPECT_LE(mdf.linear_iterations, 2 * (mdf.steps + mdf.rejected_steps));
    EXPECT_EQ(mdf_once.linear_iterations, mdf.linear_iterations);
}

TEST(PseudoTransientNewtonTest, TwoLevelCoarseCorrectionMatchesKluWithFewerIterations) {
    // Periodic ring, Q1-like element with 4 modes x 2 variables. The constant mode (m = 0) is
    // strongly coupled between neighbours (c0 >> a), the higher modes weakly; natural block
    // ILU(0) on a ring discards the wrap-around fill. The coarse correction on mode 0 (level 0)
    // resolves the stiff mean coupling exactly; level 1 ({0, 1, p+1, p+2} = all 4 modes at
    // p = 1) makes A0 = A, so every GMRES solve converges in one iteration.
    const int n_elem = 16;
    const int n_basis = 4;
    const int n_vars = 2;
    const double a = 1.0;
    const double b = 0.3;
    const std::vector<double> cm = {1.0e3, 2.0, 1.0, 0.5};
    auto state = [&](const std::function<double(int, int, int)>& f) {
        State s(n_elem);
        for (int e = 0; e < n_elem; ++e) {
            s[e] = DView2("ptc_state", n_basis, n_vars);
            for (int m = 0; m < n_basis; ++m) {
                for (int v = 0; v < n_vars; ++v) {
                    s[e](m, v) = f(e, m, v);
                }
            }
        }
        return s;
    };
    PseudoTransientProblem problem;
    problem.rhs = [&, state](const State& u) {
        State out = state([](int, int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            const int l = (e + n_elem - 1) % n_elem;
            const int r = (e + 1) % n_elem;
            for (int m = 0; m < n_basis; ++m) {
                for (int v = 0; v < n_vars; ++v) {
                    out[e](m, v) = -a * (u[e](m, v) - 1.0) +
                                   b * (u[e]((m + 1) % n_basis, (v + 1) % n_vars) - 1.0) +
                                   cm[m] * (u[l](m, v) + u[r](m, v) - 2.0 * u[e](m, v));
                }
            }
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    const State u0 = state([](int e, int m, int v) { return std::sin(e + 2.0 * v + 0.7 * m); });
    auto run = [&](PTCLinearSolver solver, int coarse_level) {
        PseudoTransientConfig config;
        config.linear_solver = solver;
        config.jfnk_preconditioner = PTCJfnkPreconditioner::BLOCK_ILU;
        config.block_ilu_coarse_level = coarse_level;
        config.cfl_initial = 1.0e3;
        config.max_steps = 100;
        config.criterion.relative_tol = 1.0e-11;
        return PseudoTransientNewtonSolver(config).solve(problem, u0);
    };
    const auto klu = run(PTCLinearSolver::KLU2, -1);
    const auto ilu = run(PTCLinearSolver::GMRES_BLOCK_ILU, -1);
    const auto two0 = run(PTCLinearSolver::GMRES_BLOCK_ILU, 0);
    const auto two1 = run(PTCLinearSolver::GMRES_BLOCK_ILU, 1);
    const auto jfnk0 = run(PTCLinearSolver::JFNK, 0);
    for (const auto* r : {&klu, &ilu, &two0, &two1, &jfnk0}) {
        ASSERT_TRUE(r->converged) << r->stop_reason;
        for (int e = 0; e < n_elem; ++e) {
            for (int m = 0; m < n_basis; ++m) {
                for (int v = 0; v < n_vars; ++v) {
                    EXPECT_NEAR(r->state[e](m, v), klu.state[e](m, v), 1.0e-9);
                }
            }
        }
    }
    EXPECT_GT(ilu.linear_iterations, 0);
    EXPECT_LE(two0.linear_iterations, ilu.linear_iterations);
    EXPECT_LE(two1.linear_iterations, two0.linear_iterations);
    EXPECT_LE(two1.linear_iterations, 2 * (two1.steps + two1.rejected_steps));
    EXPECT_GT(jfnk0.linear_iterations, 0);
}

TEST(PseudoTransientNewtonTest, PMultigridMatchesKluWithNoMoreIterationsThanBlockIlu) {
    // Periodic ring, p = 2 tensor element (9 modes) x 2 variables. The constant mode (m = 0) is
    // strongly coupled between neighbours; natural block ILU(0) on the ring discards the
    // wrap-around fill. The p-multigrid V-cycle (q = 2, 1, 0) resolves the stiff mean coupling
    // on the q = 0 level (GMRES coarse solve => flexible outer GMRES). The fixed-sweep coarse
    // variant (linear, plain GMRES) and JFNK + p-multigrid must converge to the KLU2 solution.
    const int n_elem = 16;
    const int n_basis = 9;
    const int n_vars = 2;
    const double a = 1.0;
    const double b = 0.3;
    const std::vector<double> cm = {1.0e3, 2.0, 1.0, 0.5, 2.0, 1.0, 0.5, 0.25, 0.1};
    auto state = [&](const std::function<double(int, int, int)>& f) {
        State s(n_elem);
        for (int e = 0; e < n_elem; ++e) {
            s[e] = DView2("ptc_state", n_basis, n_vars);
            for (int m = 0; m < n_basis; ++m) {
                for (int v = 0; v < n_vars; ++v) {
                    s[e](m, v) = f(e, m, v);
                }
            }
        }
        return s;
    };
    PseudoTransientProblem problem;
    problem.rhs = [&, state](const State& u) {
        State out = state([](int, int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            const int l = (e + n_elem - 1) % n_elem;
            const int r = (e + 1) % n_elem;
            for (int m = 0; m < n_basis; ++m) {
                for (int v = 0; v < n_vars; ++v) {
                    out[e](m, v) = -a * (u[e](m, v) - 1.0) +
                                   b * (u[e]((m + 1) % n_basis, (v + 1) % n_vars) - 1.0) +
                                   cm[m] * (u[l](m, v) + u[r](m, v) - 2.0 * u[e](m, v));
                }
            }
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    const State u0 = state([](int e, int m, int v) { return std::sin(e + 2.0 * v + 0.7 * m); });
    auto run = [&](PTCLinearSolver solver, bool pmg, int coarse_iters) {
        PseudoTransientConfig config;
        config.linear_solver = solver;
        config.jfnk_preconditioner = PTCJfnkPreconditioner::BLOCK_ILU;
        config.block_ilu_ordering = PTCBlockIluOrdering::MDF;
        config.pmg = pmg;
        config.pmg_coarse_gmres_iters = coarse_iters;
        config.pmg_coarse_tol = 1.0e-6;
        config.cfl_initial = 1.0e3;
        config.max_steps = 100;
        config.criterion.relative_tol = 1.0e-11;
        return PseudoTransientNewtonSolver(config).solve(problem, u0);
    };
    const auto klu = run(PTCLinearSolver::KLU2, false, 0);
    const auto ilu = run(PTCLinearSolver::GMRES_BLOCK_ILU, false, 0);
    const auto pmg = run(PTCLinearSolver::GMRES_BLOCK_ILU, true, 50);
    const auto pmg_sweeps = run(PTCLinearSolver::GMRES_BLOCK_ILU, true, 0);
    const auto jfnk_pmg = run(PTCLinearSolver::JFNK, true, 50);
    for (const auto* r : {&klu, &ilu, &pmg, &pmg_sweeps, &jfnk_pmg}) {
        ASSERT_TRUE(r->converged) << r->stop_reason;
        for (int e = 0; e < n_elem; ++e) {
            for (int m = 0; m < n_basis; ++m) {
                for (int v = 0; v < n_vars; ++v) {
                    EXPECT_NEAR(r->state[e](m, v), klu.state[e](m, v), 1.0e-9);
                }
            }
        }
    }
    EXPECT_GT(ilu.linear_iterations, 0);
    EXPECT_GT(pmg.linear_iterations, 0);
    EXPECT_LE(pmg.linear_iterations, ilu.linear_iterations);
    EXPECT_GT(jfnk_pmg.linear_iterations, 0);
}

TEST(PseudoTransientNewtonTest, LocalTrustRegionCutsOnlyTheOffendingElement) {
    // Element 0 starts 50 away from the steady state, the others 1e-2 away. The admissible
    // update is |alpha delta| <= 1 per element. With only the global bound every update is
    // scaled by the worst element (alpha ~ 1/50), so the easy elements crawl; the local trust
    // region cuts element 0's pseudo-time step only and the others take full Newton steps.
    // Element 0 itself needs ~50 unit moves either way.
    const int n_elem = 9;
    auto problem = linear_problem(n_elem, 1.0, 0.0);
    const State u0 =
        make_state(n_elem, 1, [](int e, int) { return e == 0 ? 51.0 : 1.0 + 1.0e-2 * e; });
    auto element_fraction = [n_elem](const State&, const State& delta) {
        std::vector<double> alpha(n_elem, 1.0);
        for (int e = 0; e < n_elem; ++e) {
            const double size = std::abs(delta[e](0, 0));
            alpha[e] = size > 1.0 ? 1.0 / size : 1.0;
        }
        return alpha;
    };
    problem.max_step = [element_fraction](const State& u, const State& delta) {
        const auto alpha = element_fraction(u, delta);
        return *std::min_element(alpha.begin(), alpha.end());
    };
    PseudoTransientConfig config;
    config.cfl_initial = 10.0;
    config.criterion.relative_tol = 1.0e-10;
    config.max_steps = 5;

    const PseudoTransientResult global = PseudoTransientNewtonSolver(config).solve(problem, u0);
    problem.element_max_step = element_fraction;
    const PseudoTransientResult local = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_EQ(global.steps, 5);
    ASSERT_EQ(local.steps, 5);
    int limited = 0;
    for (const auto& row : local.history) {
        limited += row.locally_limited_elements;
        EXPECT_DOUBLE_EQ(row.step_fraction, 1.0);  // the global safeguard never had to act
    }
    EXPECT_GT(limited, 0);
    double easy_global = 0.0;
    double easy_local = 0.0;
    for (int e = 1; e < n_elem; ++e) {
        easy_global = std::max(easy_global, std::abs(global.state[e](0, 0) - 1.0));
        easy_local = std::max(easy_local, std::abs(local.state[e](0, 0) - 1.0));
    }
    EXPECT_GT(easy_global, 1.0e-2);  // still ~90% of the initial 0.08 after 5 scaled steps
    EXPECT_LT(easy_local, 1.0e-6);
    // Both keep element 0 inside the trust region (<= 1 per step).
    EXPECT_GE(local.state[0](0, 0), 51.0 - 5.0 - 1e-12);
    EXPECT_GE(global.state[0](0, 0), 51.0 - 5.0 - 1e-12);

    // Run to convergence with the local region.
    config.max_steps = 400;
    const PseudoTransientResult full = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(full.converged) << full.stop_reason;
    EXPECT_NEAR(full.state[0](0, 0), 1.0, 1.0e-9);
}

TEST(PseudoTransientNewtonTest, RejectsAnOvershootingStepAndCutsTheCfl) {
    // L = -(exp(u) - e): a pure Newton step from u = -5 overshoots to u ~ 400.
    const int n_elem = 4;
    PseudoTransientProblem problem;
    problem.rhs = [n_elem](const State& u) {
        State out = make_state(n_elem, 1, [](int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            if (u[e](0, 0) > 50.0) {
                throw std::runtime_error("non-physical state");
            }
            out[e](0, 0) = -(std::exp(u[e](0, 0)) - std::exp(1.0));
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    const State u0 = make_state(n_elem, 1, [](int, int) { return -5.0; });
    PseudoTransientConfig config;
    config.cfl_initial = 1.0e6;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_GT(r.rejected_steps, 0);
    EXPECT_LT(r.history[1].cfl, config.cfl_initial);
    for (int e = 0; e < n_elem; ++e) {
        EXPECT_NEAR(r.state[e](0, 0), 1.0, 1.0e-9);
    }
}

TEST(PseudoTransientNewtonTest, SlowlyDecayingResidualStillRampsTheCfl) {
    // Stiffness far below the stability rate (a = 1e-2, rate 1): one step at CFL c reduces the
    // residual by 1/(1 + 0.01 c) only, so pure SER grows the CFL by ~1% per step and needs
    // hundreds of steps (the graded NS MMS stalled like this at CFL0 = 1: 100 steps, rel 0.7).
    // After a clean step the CFL grows at least x cfl_min_growth = 2.
    const int n_elem = 5;
    const auto problem = linear_problem(n_elem, 1.0e-2, 0.0);
    const State u0 = make_state(n_elem, 1, [](int e, int) { return 2.0 + e; });
    PseudoTransientConfig config;
    config.criterion.relative_tol = 1.0e-10;
    config.max_steps = 60;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_LT(r.steps, 30);
    EXPECT_NEAR(r.history[2].cfl, 2.0, 1e-12);
    EXPECT_NEAR(r.history[3].cfl, 4.0, 1e-12);

    config.cfl_min_growth = 1.0;  // pure SER (the pre-fix behaviour)
    const PseudoTransientResult ser = PseudoTransientNewtonSolver(config).solve(problem, u0);
    EXPECT_FALSE(ser.converged);
}

TEST(PseudoTransientNewtonTest, ObserverSeesTheInitialAndEveryAcceptedState) {
    const int n_elem = 4;
    auto problem = linear_problem(n_elem, 1.0, 0.0);
    std::vector<int> steps;
    std::vector<double> first_values;
    problem.on_accepted_step = [&](int step, const State& state) {
        steps.push_back(step);
        first_values.push_back(state[0](0, 0));
    };
    const State u0 = make_state(n_elem, 1, [](int, int) { return 3.0; });
    PseudoTransientConfig config;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged);
    ASSERT_EQ(static_cast<int>(steps.size()), r.steps + 1);
    for (int n = 0; n <= r.steps; ++n) {
        EXPECT_EQ(steps[n], n);
    }
    EXPECT_DOUBLE_EQ(first_values.front(), 3.0);
    EXPECT_DOUBLE_EQ(first_values.back(), r.state[0](0, 0));
}

namespace {

/** L = -(u - 1) + noise: the noise changes on every evaluation (a residual floor of size q). */
PseudoTransientProblem noisy_problem(int n_elem, double q) {
    PseudoTransientProblem problem = linear_problem(n_elem, 1.0, 0.0);
    auto base = problem.rhs;
    auto calls = std::make_shared<long long>(0);
    problem.rhs = [base, calls, q](const State& u) {
        State out = base(u);
        ++*calls;
        for (size_t e = 0; e < out.size(); ++e) {
            out[e](0, 0) += q * std::sin(1.0e3 * static_cast<double>(*calls) + 7.0 * e);
        }
        return out;
    };
    return problem;
}

PseudoTransientConfig fixed_cfl_config(double cfl) {
    PseudoTransientConfig config;
    config.cfl_initial = cfl;
    config.cfl_max = cfl;
    config.cfl_min = std::min(cfl, 1.0e-3);
    config.cfl_growth_max = 1.0;
    config.cfl_min_growth = 1.0;
    config.criterion.relative_tol = 1.0e-14;
    config.max_steps = 80;
    return config;
}

}  // namespace

TEST(PseudoTransientNewtonTest, ExitStatusConvergedIsTheOnlyConvergedStatus) {
    const auto problem = linear_problem(4, 1.0, 0.0);
    const State u0 = make_state(4, 1, [](int e, int) { return 2.0 + e; });
    PseudoTransientConfig config;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    EXPECT_EQ(r.status, PTCStatus::CONVERGED);
    EXPECT_EQ(r.stop_reason, "converged");
    EXPECT_TRUE(r.converged);
    EXPECT_FALSE(r.floor_reached);
}

TEST(PseudoTransientNewtonTest, ExitStatusFloorReachedAtARoundOffFloor) {
    // Floor 1e-12 on an O(1) initial residual; tolerance 1e-14 is unreachable. Newton-regime
    // CFL (cfl = cfl_max): stops after the stagnation window as "floor", NOT converged.
    const PseudoTransientConfig config = fixed_cfl_config(1.0);
    const State u0 = make_state(4, 1, [](int e, int) { return 2.0 + e; });
    const PseudoTransientResult r =
        PseudoTransientNewtonSolver(config).solve(noisy_problem(4, 1.0e-12), u0);
    EXPECT_EQ(r.status, PTCStatus::FLOOR_REACHED);
    EXPECT_EQ(r.stop_reason, "floor");
    EXPECT_FALSE(r.converged);
    EXPECT_TRUE(r.floor_reached);
    EXPECT_LT(r.steps, 70);
    EXPECT_LT(r.history.back().residual.max_relative, 1.0e-10);
}

TEST(PseudoTransientNewtonTest, ExitStatusStagnatedAboveTheFloorThreshold) {
    const PseudoTransientConfig config = fixed_cfl_config(1.0);
    const State u0 = make_state(4, 1, [](int e, int) { return 2.0 + e; });
    const PseudoTransientResult r =
        PseudoTransientNewtonSolver(config).solve(noisy_problem(4, 1.0e-3), u0);
    EXPECT_EQ(r.status, PTCStatus::STAGNATED);
    EXPECT_EQ(r.stop_reason, "stagnated");
    EXPECT_FALSE(r.converged);
    EXPECT_FALSE(r.floor_reached);
}

TEST(PseudoTransientNewtonTest, NoStagnationStopOutsideTheNewtonRegimeGivesMaxSteps) {
    // Same plateau, but the CFL (1) stays below stagnation_cfl_fraction x cfl_max (0.1 x 1e8):
    // a plateau there is the pseudo-transient itself, so the solve runs to max_steps.
    PseudoTransientConfig config = fixed_cfl_config(1.0);
    config.cfl_max = 1.0e8;
    config.max_steps = 40;
    const State u0 = make_state(4, 1, [](int e, int) { return 2.0 + e; });
    const PseudoTransientResult r =
        PseudoTransientNewtonSolver(config).solve(noisy_problem(4, 1.0e-3), u0);
    EXPECT_EQ(r.status, PTCStatus::MAX_STEPS);
    EXPECT_EQ(r.stop_reason, "max_steps");
    EXPECT_EQ(r.steps, 40);
    EXPECT_FALSE(r.converged);
}

TEST(PseudoTransientNewtonTest, ExitStatusTimeLimit) {
    const auto problem = linear_problem(4, 1.0e-2, 0.0);
    const State u0 = make_state(4, 1, [](int e, int) { return 2.0 + e; });
    PseudoTransientConfig config;
    config.time_limit_seconds = 1.0e-12;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    EXPECT_EQ(r.status, PTCStatus::TIME_LIMIT);
    EXPECT_FALSE(r.converged);
}

TEST(PseudoTransientNewtonTest, MinStepFractionRejectsAndExhaustsIntoRejectionsStatus) {
    // Every update is admissible only to 1e-4 < min_step_fraction (1e-3): each attempt is
    // rejected, the CFL is cut, and after max_rejections_per_step the solve stops.
    auto problem = linear_problem(4, 1.0, 0.0);
    problem.max_step = [](const State&, const State&) { return 1.0e-4; };
    const State u0 = make_state(4, 1, [](int e, int) { return 2.0 + e; });
    PseudoTransientConfig config;
    config.max_rejections_per_step = 3;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    EXPECT_EQ(r.status, PTCStatus::REJECTIONS);
    EXPECT_EQ(r.stop_reason, "rejections");
    EXPECT_EQ(r.rejected_steps, 4);
    EXPECT_EQ(r.steps, 0);
    EXPECT_FALSE(r.converged);
}

TEST(PseudoTransientNewtonTest, MinStepFractionRejectionRecoversAtASmallerCfl) {
    // Updates larger than 10 are admissible only to 1e-4 (rejected); smaller ones fully.
    auto problem = linear_problem(4, 1.0, 0.0);
    problem.max_step = [](const State&, const State& delta) {
        for (const auto& d : delta) {
            if (std::abs(d(0, 0)) > 10.0) {
                return 1.0e-4;
            }
        }
        return 1.0;
    };
    const State u0 = make_state(4, 1, [](int e, int) { return 101.0 + e; });
    PseudoTransientConfig config;
    config.cfl_initial = 1.0e6;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_GT(r.history[1].rejections, 0);
    EXPECT_LT(r.history[1].cfl, config.cfl_initial);
}

TEST(PseudoTransientNewtonTest, ResidualGrowthRejectsAFiniteOvershoot) {
    // L = -(exp(u) - e): Newton from u = -5 at CFL 1e6 overshoots to u ~ 397, where the residual
    // is finite (~1e172) but grew by >> max_residual_growth: rejected, CFL cut, then converges.
    const int n_elem = 4;
    PseudoTransientProblem problem;
    problem.rhs = [n_elem](const State& u) {
        State out = make_state(n_elem, 1, [](int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            out[e](0, 0) = -(std::exp(u[e](0, 0)) - std::exp(1.0));
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    const State u0 = make_state(n_elem, 1, [](int, int) { return -5.0; });
    PseudoTransientConfig config;
    config.cfl_initial = 1.0e6;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_GT(r.history[1].rejections, 0);
    EXPECT_LT(r.history[1].cfl, config.cfl_initial);
    for (const auto& row : r.history) {
        EXPECT_LT(row.residual.total_l2, 1.0e3);  // no accepted step carries the overshoot
    }
}

TEST(PseudoTransientNewtonTest, SlowStaleJacobianStepTriggersARefresh) {
    // L = -(exp(u) - e) from u = 0.5 with a Jacobian that never ages out (max_age 100): the
    // chord iteration with J(0.5) contracts by |1 - e/e^0.5| ~ 0.65 > jacobian_refresh_ratio
    // (0.5) per step, so a stale step refreshes J. With the ratio rule disabled J is never
    // refreshed after the first assembly.
    const int n_elem = 3;
    PseudoTransientProblem problem;
    problem.rhs = [n_elem](const State& u) {
        State out = make_state(n_elem, 1, [](int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            out[e](0, 0) = -(std::exp(u[e](0, 0)) - std::exp(1.0));
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    const State u0 = make_state(n_elem, 1, [](int, int) { return 0.5; });
    PseudoTransientConfig config;
    config.cfl_initial = 1.0e8;
    config.jacobian_max_age = 100;
    config.max_steps = 300;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult with_rule = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(with_rule.converged) << with_rule.stop_reason;
    EXPECT_GT(with_rule.jacobian_refreshes, 1);
    config.jacobian_refresh_ratio = 1.0e30;
    const PseudoTransientResult no_rule = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(no_rule.converged) << no_rule.stop_reason;
    EXPECT_EQ(no_rule.jacobian_refreshes, 1);
    EXPECT_GT(no_rule.steps, with_rule.steps);
}

TEST(PseudoTransientNewtonTest, RejectionWithAStaleJacobianRefreshesIt) {
    // Linear problem, J never ages out and the ratio rule is off: J is assembled once, EXCEPT
    // that the rejected attempt on step 2 (stale J, age 1) refreshes it before the retry.
    auto problem = linear_problem(4, 1.0, 0.0);
    auto calls = std::make_shared<int>(0);
    problem.max_step = [calls](const State&, const State&) { return ++*calls == 2 ? 1.0e-4 : 1.0; };
    problem.fd_feasibility = [](const State&, const State&) { return 1.0; };  // FD probes
    const State u0 = make_state(4, 1, [](int e, int) { return 2.0 + e; });
    PseudoTransientConfig config;
    config.jacobian_max_age = 100;
    config.jacobian_refresh_ratio = 1.0e30;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_EQ(r.rejected_steps, 1);
    EXPECT_EQ(r.history[2].rejections, 1);
    EXPECT_EQ(r.jacobian_refreshes, 2);
    EXPECT_TRUE(r.history[1].jacobian_refreshed);
    EXPECT_TRUE(r.history[2].jacobian_refreshed);
    EXPECT_FALSE(r.history[3].jacobian_refreshed);
}

TEST(PseudoTransientNewtonTest, ConfigValidationRejectsInvalidParameters) {
    int index = 0;
    auto invalid = [&index](const std::function<void(PseudoTransientConfig&)>& edit) {
        PseudoTransientConfig config;
        edit(config);
        EXPECT_THROW(PseudoTransientNewtonSolver{config}, std::invalid_argument)
            << "case " << index;
        ++index;
    };
    invalid([](auto& c) { c.cfl_min_growth = 0.5; });
    invalid([](auto& c) { c.cfl_min_growth = 20.0; });  // > cfl_growth_max
    invalid([](auto& c) { c.local_trust_attempts = -1; });
    invalid([](auto& c) { c.max_residual_growth = 0.5; });
    invalid([](auto& c) { c.stagnation_window = 1; });
    invalid([](auto& c) { c.stagnation_improvement = 1.0; });
    invalid([](auto& c) { c.stagnation_cfl_fraction = 1.5; });
    invalid([](auto& c) { c.floor_max_relative = 0.0; });
    invalid([](auto& c) { c.block_ilu_coarse_level = 2; });
    invalid([](auto& c) { c.pmg_pre_smooth = -1; });
    invalid([](auto& c) {
        c.pmg_pre_smooth = 0;
        c.pmg_post_smooth = 0;
    });
    invalid([](auto& c) { c.pmg_coarse_gmres_iters = -1; });
    invalid([](auto& c) { c.pmg_coarse_tol = 0.0; });
    PseudoTransientConfig ok;
    ok.stagnation_window = 0;  // disabled
    EXPECT_NO_THROW(PseudoTransientNewtonSolver{ok});
}

TEST(PseudoTransientNewtonTest, MassMatricesAndEquationScalesDefineTheNorms) {
    // Two variables of very different magnitude; unit mass matrices of different sizes.
    const int n_elem = 2;
    auto problem = linear_problem(n_elem, 1.0, 0.0);
    for (double h : {1.0, 1.0e-2}) {
        DView2 m("m", 1, 1);
        m(0, 0) = h;
        problem.mass_matrices.push_back(m);
    }
    problem.equation_scales = [](const State&) { return std::vector<double>{1.0, 1.0e3}; };
    const State u0 = make_state(n_elem, 2, [](int e, int v) { return (v == 0 ? 2.0 : 1.0e3) + e; });
    PseudoTransientConfig config;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged);
    ASSERT_EQ(r.equation_scales.size(), 2U);
    EXPECT_DOUBLE_EQ(r.equation_scales[1], 1.0e3);
    // r_0 = sqrt(1 * 1^2 + 1e-2 * 2^2) at u0 (L = -(u - 1)).
    EXPECT_NEAR(r.history[0].residual.per_equation[0], std::sqrt(1.0 + 4.0e-2), 1e-12);
    const double r1 = r.history[0].residual.per_equation[1];
    EXPECT_NEAR(r.history[0].residual.scaled_l2,
                std::hypot(r.history[0].residual.per_equation[0], r1 / 1.0e3), 1e-12);
}

TEST(PseudoTransientNewtonTest, ContinuationDataRepeatsTheUninterruptedSolveBitForBit) {
    // Restart contract (sst_channel solver.restart_in/out): a solve of 2N steps and two solves of
    // N steps, the second started from the first's state with cfl_initial = next_cfl,
    // initial_trust = trust, criterion.equation_scales = equation_scales and
    // criterion.preset_reference = reference, take identical steps (age 1). The local trust
    // region is active, so the carried trust factors matter.
    const int n_elem = 9;
    auto problem = linear_problem(n_elem, 1.0, 0.3);
    const State u0 = make_state(n_elem, 2, [](int e, int v) {
        return (e == 0 ? 51.0 : 1.0 + 1.0e-2 * e) * (v == 0 ? 1.0 : 1.0e-3);
    });
    problem.element_max_step = [n_elem](const State&, const State& delta) {
        std::vector<double> alpha(n_elem, 1.0);
        for (int e = 0; e < n_elem; ++e) {
            const double size = std::abs(delta[e](0, 0));
            alpha[e] = size > 1.0 ? 1.0 / size : 1.0;
        }
        return alpha;
    };
    problem.max_step = [](const State&, const State&) { return 1.0; };
    problem.equation_scales = [](const State& u) {
        std::vector<double> s(2, 0.0);
        for (const auto& e : u) {
            s[0] = std::max(s[0], std::abs(e(0, 0)));
            s[1] = std::max(s[1], std::abs(e(0, 1)));
        }
        return s;
    };
    PseudoTransientConfig config;
    config.cfl_initial = 10.0;
    config.criterion.relative_tol = 1.0e-14;
    config.stagnation_window = 0;
    const int n = 6;
    config.max_steps = 2 * n;
    const PseudoTransientResult full = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_EQ(full.steps, 2 * n) << full.stop_reason;

    config.max_steps = n;
    const PseudoTransientResult first = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_EQ(first.steps, n);
    int limited = 0;
    for (const auto& row : first.history) {
        limited += row.locally_limited_elements;
    }
    ASSERT_GT(limited, 0);
    ASSERT_LT(*std::min_element(first.trust.begin(), first.trust.end()), 1.0);
    PseudoTransientConfig next = config;
    next.cfl_initial = first.next_cfl;
    next.initial_trust = first.trust;
    next.criterion.equation_scales = first.equation_scales;
    next.criterion.preset_reference = first.reference;
    const PseudoTransientResult second =
        PseudoTransientNewtonSolver(next).solve(problem, first.state);
    ASSERT_EQ(second.steps, n);
    for (int k = 0; k <= n; ++k) {
        const auto& a = full.history[n + k];
        const auto& b = second.history[k];
        if (k > 0) {
            EXPECT_EQ(a.cfl, b.cfl) << "step " << n + k;
        }
        EXPECT_EQ(a.residual.max_relative, b.residual.max_relative) << "step " << n + k;
        EXPECT_EQ(a.residual.scaled_l2, b.residual.scaled_l2) << "step " << n + k;
    }
    EXPECT_EQ(full.next_cfl, second.next_cfl);
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < 2; ++v) {
            EXPECT_EQ(full.state[e](0, v), second.state[e](0, v)) << e << "," << v;
        }
    }

    // Without the continuation data the second segment differs (the test is not vacuous).
    PseudoTransientConfig cold = config;
    const PseudoTransientResult restarted =
        PseudoTransientNewtonSolver(cold).solve(problem, first.state);
    EXPECT_NE(restarted.history[1].cfl, full.history[n + 1].cfl);
}

// W18: slow-growth tolerance keeps the CFL growing through a slowly rising residual on clean
// steps only; off by default (plain SER cut).
TEST(PseudoTransientCflGrowthTest, SlowResidualRiseGrowsTheCflOnlyWhenEnabledAndClean) {
    PseudoTransientConfig config;
    EXPECT_NEAR(pseudo_transient_cfl_growth(config, 1.02, 1.0, 0), 1.0 / 1.02, 1e-14);
    EXPECT_DOUBLE_EQ(pseudo_transient_cfl_growth(config, 0.5, 1.0, 0), 2.0);
    config.slow_growth_tolerance = 0.05;
    EXPECT_DOUBLE_EQ(pseudo_transient_cfl_growth(config, 1.02, 1.0, 0), 1.2);
    EXPECT_NEAR(pseudo_transient_cfl_growth(config, 1.10, 1.0, 0), 1.0 / 1.10, 1e-14);
    EXPECT_NEAR(pseudo_transient_cfl_growth(config, 1.02, 1.0, 3), 1.0 / 1.02, 1e-14);
    EXPECT_LE(pseudo_transient_cfl_growth(config, 1.02, 0.5, 0), 0.5);
}

// W23: cumulative residual-growth guard is on by default (x1e3 of the best accepted residual)
// and validated (0 = off, otherwise >= 1).
TEST(PseudoTransientCflGrowthTest, CumulativeGrowthGuardDefaultsAndValidation) {
    PseudoTransientConfig config;
    EXPECT_DOUBLE_EQ(config.max_cumulative_growth, 1.0e3);
    config.max_cumulative_growth = 0.5;
    EXPECT_THROW((void)PseudoTransientNewtonSolver(config), std::invalid_argument);
    config.max_cumulative_growth = 0.0;
    EXPECT_NO_THROW((void)PseudoTransientNewtonSolver(config));
}

// W32b: constrained PTC is off by default; its options alone change nothing (bit-identical).
TEST(PseudoTransientConstrainedTest, OffByDefaultLeavesTheSolveBitIdentical) {
    const int n_elem = 8;
    const auto problem = linear_problem(n_elem, 1.0, 0.5);
    const State u0 = make_state(n_elem, 3, [](int e, int v) { return std::sin(e + 2.0 * v); });
    PseudoTransientConfig base;
    base.criterion.relative_tol = 1.0e-11;
    EXPECT_FALSE(base.constrained);
    PseudoTransientConfig tweaked = base;
    tweaked.max_relative_change = 1.0e-3;
    tweaked.limited_variables = {1};
    tweaked.line_search_max_halvings = 1;
    tweaked.line_search_min_fraction = 0.9;
    tweaked.cfl_increase = 7.0;
    tweaked.cfl_decrease = 0.5;
    const PseudoTransientResult a = PseudoTransientNewtonSolver(base).solve(problem, u0);
    const PseudoTransientResult b = PseudoTransientNewtonSolver(tweaked).solve(problem, u0);
    ASSERT_TRUE(a.converged) << a.stop_reason;
    ASSERT_EQ(a.history.size(), b.history.size());
    for (size_t n = 0; n < a.history.size(); ++n) {
        EXPECT_EQ(a.history[n].cfl, b.history[n].cfl);
        EXPECT_EQ(a.history[n].residual.scaled_l2, b.history[n].residual.scaled_l2);
        EXPECT_EQ(b.history[n].max_admissible, 1.0);
        EXPECT_EQ(b.history[n].line_search_halvings, 0);
    }
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < 3; ++v) {
            EXPECT_EQ(a.state[e](0, v), b.state[e](0, v));
        }
    }
    PseudoTransientConfig bad = base;
    bad.constrained = true;
    bad.newton_iters_per_step = 2;
    EXPECT_THROW((void)PseudoTransientNewtonSolver(bad), std::invalid_argument);
    bad.newton_iters_per_step = 1;
    bad.cfl_decrease = 1.0;
    EXPECT_THROW((void)PseudoTransientNewtonSolver(bad), std::invalid_argument);
}

namespace {

/** L(u) = -log|u| per element (one variable that must stay positive; root u = 1, and a
 * spurious root u = -1 on the non-physical side). Newton on log u from u = 10 overshoots to
 * u = 10 (1 - ln 10) ~ -13. */
PseudoTransientProblem log_problem(int n_elem) {
    PseudoTransientProblem problem;
    problem.rhs = [n_elem](const State& u) {
        State out = make_state(n_elem, 1, [](int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            out[e](0, 0) = -std::log(std::abs(u[e](0, 0)));
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    return problem;
}

}  // namespace

TEST(PseudoTransientConstrainedTest, RelativeChangeLimiterKeepsAPositiveVariablePositive) {
    const int n_elem = 4;
    const State u0 = make_state(n_elem, 1, [](int, int) { return 10.0; });
    auto min_seen = std::make_shared<double>(std::numeric_limits<double>::infinity());
    PseudoTransientProblem problem = log_problem(n_elem);
    problem.on_accepted_step = [min_seen](int, const State& u) {
        for (const auto& block : u) {
            *min_seen = std::min(*min_seen, block(0, 0));
        }
    };
    PseudoTransientConfig config;
    config.cfl_initial = 1.0e6;
    config.max_steps = 3;
    // Unconstrained: the first (huge-CFL) Newton step lands at u < 0 and is accepted.
    const PseudoTransientResult free = PseudoTransientNewtonSolver(config).solve(problem, u0);
    EXPECT_GE(free.steps, 1);
    EXPECT_LT(*min_seen, 0.0);

    // Constrained: |du| <= 0.2 |u| per step; u stays positive and converges to 1.
    *min_seen = std::numeric_limits<double>::infinity();
    config.constrained = true;
    config.max_steps = 80;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_GT(*min_seen, 0.0);
    EXPECT_EQ(r.rejected_steps, 0);
    EXPECT_LT(r.history[1].max_admissible, 0.1);  // 0.2 * 10 / (10 ln 10) ~ 0.087
    EXPECT_DOUBLE_EQ(r.history[1].step_fraction, r.history[1].max_admissible);
    EXPECT_DOUBLE_EQ(r.history[2].cfl, config.cfl_initial);  // limited step: CFL unchanged
    EXPECT_DOUBLE_EQ(r.history.back().step_fraction, 1.0);
    for (int e = 0; e < n_elem; ++e) {
        EXPECT_NEAR(r.state[e](0, 0), 1.0, 1.0e-9);
    }
}

TEST(PseudoTransientConstrainedTest, LineSearchRejectionCutsTheCflByCflDecrease) {
    const int n_elem = 4;
    PseudoTransientProblem problem = linear_problem(n_elem, 1.0, 0.0);
    auto calls = std::make_shared<int>(0);
    // First trial: admissible fraction below line_search_min_fraction -> rejected.
    problem.max_admissible_fraction = [calls](const State&, const State&) {
        return ++*calls == 1 ? 0.01 : 1.0;
    };
    const State u0 = make_state(n_elem, 2, [](int e, int v) { return 2.0 + 0.1 * e + v; });
    PseudoTransientConfig config;
    config.constrained = true;
    config.cfl_initial = 10.0;
    config.cfl_decrease = 0.25;  // distinct from cfl_cut_on_reject (0.1)
    config.cfl_increase = 3.0;
    config.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    EXPECT_EQ(r.rejected_steps, 1);
    EXPECT_EQ(r.history[1].rejections, 1);
    EXPECT_DOUBLE_EQ(r.history[1].cfl, 2.5);
    EXPECT_DOUBLE_EQ(r.history[1].step_fraction, 1.0);
    if (r.history.size() > 2) {
        EXPECT_DOUBLE_EQ(r.history[2].cfl, 7.5);  // full step: CFL *= cfl_increase
    }
}

TEST(PseudoTransientConstrainedTest, RelativeChangeFractionHonoursLimitedVariables) {
    const State u = make_state(2, 2, [](int e, int v) { return v == 0 ? 1.0 : 10.0 * (e + 1); });
    const State du = make_state(2, 2, [](int, int v) { return v == 0 ? -1.0 : -4.0; });
    EXPECT_DOUBLE_EQ(relative_change_fraction(u, du, 0.2, {}), 0.2);   // variable 0
    EXPECT_DOUBLE_EQ(relative_change_fraction(u, du, 0.2, {1}), 0.5);  // 0.2 * 10 / 4
    EXPECT_DOUBLE_EQ(relative_change_fraction(u, du, 0.5, {1}), 1.0);  // capped at 1
    EXPECT_THROW((void)relative_change_fraction(u, du, 0.2, {2}), std::invalid_argument);
}

TEST(PseudoTransientNewtonTest, GmresBlockOperatorMatchesCrsBlockIlu) {
    const int n_elem = 8;
    const auto problem = linear_problem(n_elem, 1.0, 0.5);
    const State u0 = make_state(n_elem, 3, [](int e, int v) { return std::sin(e + 2.0 * v); });
    for (PTCBlockIluOrdering ordering : {PTCBlockIluOrdering::NATURAL, PTCBlockIluOrdering::MDF}) {
        auto run = [&](bool use_block_op) {
            PseudoTransientConfig config;
            config.linear_solver = PTCLinearSolver::GMRES_BLOCK_ILU;
            config.block_ilu_ordering = ordering;
            config.gmres_block_operator = use_block_op;
            config.jacobian_max_age = 2;
            config.criterion.relative_tol = 1.0e-11;
            return PseudoTransientNewtonSolver(config).solve(problem, u0);
        };
        const PseudoTransientResult crs = run(false);
        const PseudoTransientResult block = run(true);
        ASSERT_TRUE(crs.converged) << crs.stop_reason;
        ASSERT_TRUE(block.converged) << block.stop_reason;
        EXPECT_EQ(block.steps, crs.steps);
        EXPECT_EQ(block.linear_iterations, crs.linear_iterations);
        EXPECT_EQ(block.symbolic_factorizations, 1);
        EXPECT_EQ(block.numeric_factorizations, crs.numeric_factorizations);
        for (int e = 0; e < n_elem; ++e) {
            for (int v = 0; v < 3; ++v) {
                EXPECT_NEAR(block.state[e](0, v), crs.state[e](0, v), 1.0e-11);
            }
        }
    }
}

TEST(BlockILU0Test, WavefrontApplyIsBitwiseIdenticalToSerial) {
    // 12x12 structured quad mesh (144 elements, max wavefront width = 12..23 >= parallel threshold
    // 16 on 16x16), n_basis=4, n_vars=6 (n_local=24, matching P1 SST). Use 18x18 (324 elements) so
    // multiple forward/backward DAG levels exceed kParallelLevelThreshold=16 under OpenMP.
    constexpr int nx = 18;
    constexpr int ny = 18;
    constexpr int n_elem = nx * ny;
    std::vector<std::vector<int>> adjacency(n_elem);
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            const int e = iy * nx + ix;
            if (ix > 0)
                adjacency[e].push_back(e - 1);
            if (ix + 1 < nx)
                adjacency[e].push_back(e + 1);
            if (iy > 0)
                adjacency[e].push_back(e - nx);
            if (iy + 1 < ny)
                adjacency[e].push_back(e + nx);
        }
    }
    ElementBlockJacobian jac(adjacency, /*n_basis=*/4, /*n_vars=*/6);
    const int n_local = jac.n_local();
    const int n_dofs = jac.n_dofs();
    for (int e = 0; e < n_elem; ++e) {
        const auto& cols = jac.column_elements(e);
        for (size_t s = 0; s < cols.size(); ++s) {
            for (int r = 0; r < n_local; ++r) {
                for (int k = 0; k < n_local; ++k) {
                    double v =
                        0.05 * std::sin(0.31 * (e + 1) + 0.73 * (s + 1) + 0.17 * r - 0.23 * k);
                    if (s == 0 && r == k) {
                        v -= 6.0;  // diagonally dominant A = diag(shift) - J
                    }
                    jac.at(e, static_cast<int>(s), r, k) = v;
                }
            }
        }
    }
    std::vector<double> shift(static_cast<size_t>(n_dofs));
    std::vector<double> rhs(static_cast<size_t>(n_dofs));
    for (int i = 0; i < n_dofs; ++i) {
        shift[static_cast<size_t>(i)] = 2.0 + 0.01 * (i % 17);
        rhs[static_cast<size_t>(i)] = std::cos(0.13 * i + 0.4);
    }
    for (PTCBlockIluOrdering ordering : {PTCBlockIluOrdering::NATURAL, PTCBlockIluOrdering::MDF}) {
        std::vector<double> parallel_out;
        std::vector<double> serial_out;
        ptc_detail::compare_block_ilu0_apply(jac, shift, rhs, ordering, parallel_out, serial_out);
        ASSERT_EQ(parallel_out.size(), static_cast<size_t>(n_dofs));
        ASSERT_EQ(serial_out.size(), static_cast<size_t>(n_dofs));
        for (int i = 0; i < n_dofs; ++i) {
            EXPECT_EQ(std::memcmp(&parallel_out[static_cast<size_t>(i)],
                                  &serial_out[static_cast<size_t>(i)], sizeof(double)),
                      0)
                << "ordering=" << static_cast<int>(ordering) << " dof=" << i;
        }
    }
}

TEST(PseudoTransientNewtonTest, EisenstatWalkerReducesGmresItersAndMatchesSolution) {
    // 16x16 coupled nonlinear 2D diffusion-reaction system with anisotropic x/y coupling so
    // block-ILU(0) GMRES takes several iterations per step and EW saves Krylov work cleanly.
    constexpr int nx = 16;
    constexpr int ny = 16;
    constexpr int n_elem = nx * ny;
    constexpr int n_vars = 2;
    std::vector<std::vector<int>> adj(n_elem);
    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            const int e = iy * nx + ix;
            if (ix > 0)
                adj[e].push_back(e - 1);
            if (ix + 1 < nx)
                adj[e].push_back(e + 1);
            if (iy > 0)
                adj[e].push_back(e - nx);
            if (iy + 1 < ny)
                adj[e].push_back(e + nx);
        }
    }

    PseudoTransientProblem problem;
    problem.adjacency = adj;
    problem.stability_rates = [](const State&) { return std::vector<double>(n_elem, 20.0); };
    problem.rhs = [&](const State& u) {
        State r = make_state(n_elem, n_vars, [](int, int) { return 0.0; });
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                const int e = iy * nx + ix;
                const double u0 = u[e](0, 0);
                const double u1 = u[e](0, 1);
                double lap0 = 0.0;
                double lap1 = 0.0;
                const double dx_w = 1.0;
                const double dy_w = 25.0;
                auto add_nb = [&](int nb, double w) {
                    lap0 += w * (u[nb](0, 0) - u0);
                    lap1 += w * (u[nb](0, 1) - u1);
                };
                if (ix > 0)
                    add_nb(e - 1, dx_w);
                else {
                    lap0 += dx_w * (1.0 - u0);
                    lap1 += dx_w * (0.5 - u1);
                }
                if (ix + 1 < nx)
                    add_nb(e + 1, dx_w);
                else {
                    lap0 += dx_w * (1.2 - u0);
                    lap1 += dx_w * (0.4 - u1);
                }
                if (iy > 0)
                    add_nb(e - nx, dy_w);
                else {
                    lap0 += dy_w * (0.8 - u0);
                    lap1 += dy_w * (0.6 - u1);
                }
                if (iy + 1 < ny)
                    add_nb(e + nx, dy_w);
                else {
                    lap0 += dy_w * (1.1 - u0);
                    lap1 += dy_w * (0.3 - u1);
                }
                // Mild cubic nonlinearity + cross-variable coupling
                r[e](0, 0) = lap0 - 0.5 * (u0 - 1.0) * (u0 - 1.0) * (u0 - 1.0) + 0.2 * (u1 - 0.5);
                r[e](0, 1) = lap1 - 0.4 * (u1 - 0.5) * (u1 - 0.5) * (u1 - 0.5) - 0.2 * (u0 - 1.0);
            }
        }
        return r;
    };

    const State u0 = make_state(n_elem, n_vars, [](int e, int v) {
        return v == 0 ? (0.3 + 0.002 * (e % 16)) : (1.1 - 0.002 * (e / 16));
    });

    PseudoTransientConfig fixed_cfg;
    fixed_cfg.linear_solver = PTCLinearSolver::GMRES_BLOCK_ILU;
    fixed_cfg.gmres_block_operator = true;
    fixed_cfg.gmres_tol = 1.0e-6;
    fixed_cfg.gmres_max_iters = 200;
    fixed_cfg.gmres_restart = 60;
    fixed_cfg.cfl_initial = 5.0;
    fixed_cfg.cfl_max = 1.0e8;
    fixed_cfg.max_steps = 40;
    fixed_cfg.criterion.relative_tol = 1.0e-10;

    const PseudoTransientResult fixed = PseudoTransientNewtonSolver(fixed_cfg).solve(problem, u0);
    ASSERT_TRUE(fixed.converged) << fixed.stop_reason;

    // Default-off invariance: changing EW parameters while gmres_adaptive_tol = false is bitwise
    // identical.
    PseudoTransientConfig off_cfg = fixed_cfg;
    off_cfg.gmres_adaptive_tol = false;
    off_cfg.gmres_ew_eta_max = 0.25;
    off_cfg.gmres_ew_gamma = 0.5;
    off_cfg.gmres_ew_alpha = 1.8;
    const PseudoTransientResult off = PseudoTransientNewtonSolver(off_cfg).solve(problem, u0);
    ASSERT_TRUE(off.converged);
    EXPECT_EQ(off.steps, fixed.steps);
    EXPECT_EQ(off.linear_iterations, fixed.linear_iterations);
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < n_vars; ++v) {
            EXPECT_EQ(std::memcmp(&off.state[e](0, v), &fixed.state[e](0, v), sizeof(double)), 0);
        }
    }

    PseudoTransientConfig ew_cfg = fixed_cfg;
    ew_cfg.gmres_adaptive_tol = true;
    ew_cfg.gmres_ew_eta_max = 1.0e-1;
    ew_cfg.gmres_ew_gamma = 0.9;
    ew_cfg.gmres_ew_alpha = 1.5;
    const PseudoTransientResult ew = PseudoTransientNewtonSolver(ew_cfg).solve(problem, u0);
    ASSERT_TRUE(ew.converged) << ew.stop_reason;
    EXPECT_LT(ew.linear_iterations, fixed.linear_iterations);
    ASSERT_GE(ew.history.size(), 3u);
    EXPECT_DOUBLE_EQ(ew.history[1].gmres_tol, ew_cfg.gmres_ew_eta_max);
    EXPECT_LT(ew.history.back().gmres_tol, ew.history[1].gmres_tol);
    // Final convergence phase tightens monotonically.
    const size_t n_hist = ew.history.size();
    EXPECT_LE(ew.history[n_hist - 1].gmres_tol, ew.history[n_hist - 2].gmres_tol);
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < n_vars; ++v) {
            EXPECT_NEAR(ew.state[e](0, v), fixed.state[e](0, v), 1.0e-9);
        }
    }

    // Parameter validation when gmres_adaptive_tol is enabled.
    PseudoTransientConfig bad = ew_cfg;
    bad.gmres_ew_eta_max = 1.0;
    EXPECT_THROW((void)PseudoTransientNewtonSolver(bad), std::invalid_argument);
    bad = ew_cfg;
    bad.gmres_ew_alpha = 1.0;
    EXPECT_THROW((void)PseudoTransientNewtonSolver(bad), std::invalid_argument);
    bad = ew_cfg;
    bad.gmres_ew_min_tol = 0.5;  // > eta_max
    EXPECT_THROW((void)PseudoTransientNewtonSolver(bad), std::invalid_argument);
}

TEST(BlockILU0Test, LapackInvertMatchesGaussJordanToMachinePrecision) {
    for (int n : {24, 54}) {
        std::vector<double> a(static_cast<size_t>(n) * n, 0.0);
        for (int r = 0; r < n; ++r) {
            for (int c = 0; c < n; ++c) {
                double v = 0.08 * std::sin(0.29 * (r + 1) + 0.61 * (c + 1));
                if (r == c) {
                    v += 5.0;
                }
                a[static_cast<size_t>(r) * n + c] = v;
            }
        }
        const double err = ptc_detail::compare_block_ilu0_invert_error(n, a);
        EXPECT_LT(err, 1.0e-13) << "n=" << n;
    }
}

TEST(PseudoTransientNewtonTest, CflGatedJacobianReuseCutsLowCflRefreshesAndRefreshesAboveCeiling) {
    const int n_elem = 8;
    const auto problem = linear_problem(n_elem, 1.0, 0.35);
    const State u0 = make_state(n_elem, 3, [](int e, int v) { return 0.5 + std::sin(e + v); });

    // Default (jacobian_reuse_max_cfl = 0.0) leaves max_age = 1 and max_age = 2 bitwise unchanged.
    PseudoTransientConfig base_cfg;
    base_cfg.cfl_initial = 1.0;
    base_cfg.cfl_growth_max = 2.0;
    base_cfg.jacobian_max_age = 1;
    base_cfg.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult base = PseudoTransientNewtonSolver(base_cfg).solve(problem, u0);
    ASSERT_TRUE(base.converged) << base.stop_reason;

    PseudoTransientConfig off_cfg = base_cfg;
    off_cfg.jacobian_reuse_max_cfl = 0.0;
    const PseudoTransientResult off = PseudoTransientNewtonSolver(off_cfg).solve(problem, u0);
    ASSERT_TRUE(off.converged);
    EXPECT_EQ(off.steps, base.steps);
    EXPECT_EQ(off.jacobian_refreshes, base.jacobian_refreshes);
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < 3; ++v) {
            EXPECT_EQ(std::memcmp(&off.state[e](0, v), &base.state[e](0, v), sizeof(double)), 0);
        }
    }

    // CFL-gated reuse: reuse J while CFL <= 10, force fresh J above CFL > 10.
    PseudoTransientConfig gated_cfg = base_cfg;
    gated_cfg.jacobian_max_age = 2;
    gated_cfg.jacobian_reuse_max_cfl = 10.0;
    const PseudoTransientResult gated = PseudoTransientNewtonSolver(gated_cfg).solve(problem, u0);
    ASSERT_TRUE(gated.converged) << gated.stop_reason;
    EXPECT_LT(gated.jacobian_refreshes, base.jacobian_refreshes);
    bool saw_reuse_low_cfl = false;
    bool saw_high_cfl = false;
    for (size_t i = 1; i < gated.history.size(); ++i) {
        const auto& row = gated.history[i];
        if (!row.jacobian_refreshed) {
            saw_reuse_low_cfl = true;
            EXPECT_LE(row.cfl, gated_cfg.jacobian_reuse_max_cfl);
        }
        if (row.cfl > gated_cfg.jacobian_reuse_max_cfl) {
            saw_high_cfl = true;
            EXPECT_TRUE(row.jacobian_refreshed) << "step=" << row.step << " cfl=" << row.cfl;
        }
    }
    EXPECT_TRUE(saw_reuse_low_cfl);
    EXPECT_TRUE(saw_high_cfl);
    for (int e = 0; e < n_elem; ++e) {
        for (int v = 0; v < 3; ++v) {
            EXPECT_NEAR(gated.state[e](0, v), base.state[e](0, v), 1.0e-9);
        }
    }

    PseudoTransientConfig bad = gated_cfg;
    bad.jacobian_reuse_max_cfl = -1.0;
    EXPECT_THROW((void)PseudoTransientNewtonSolver(bad), std::invalid_argument);
    bad.jacobian_reuse_max_cfl = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW((void)PseudoTransientNewtonSolver(bad), std::invalid_argument);
}

TEST(PseudoTransientNewtonTest, CflGatedStaleJacobianFailureRetriesFreshAtSameCfl) {
    // Nonlinear 1-var problem: L(u) = -(u^3 - 1), root u = 1. Start at u0 = 3.0.
    // On step 1 (CFL = 1), J = -27 -> u1 ~ 2.07. On step 2 (CFL = 2), reusing the stale
    // J(u0) = -27 underestimates step or with a steep slope flip triggers a stale-J failure;
    // inject a max_step that rejects only when the step size differs from the fresh-J direction
    // (specifically, a steep slope change where stale J violates max_residual_growth).
    const int n_elem = 2;
    PseudoTransientProblem problem;
    problem.rhs = [n_elem](const State& u) {
        State out = make_state(n_elem, 1, [](int, int) { return 0.0; });
        for (int e = 0; e < n_elem; ++e) {
            const double x = u[e](0, 0);
            // Smooth slope change around x = 0.5: steep for x > 0.5, gentler for x < 0.5,
            // plus a sharp curvature jump so stale J at x0 = 2.0 overshoots badly on step 2.
            out[e](0, 0) = -(std::exp(2.0 * (x - 1.0)) - 1.0);
        }
        return out;
    };
    problem.stability_rates = [n_elem](const State&) { return std::vector<double>(n_elem, 1.0); };
    problem.adjacency = chain(n_elem);
    int step2_calls = 0;
    // Reject the first trial (the stale-J trial) on step 2 via max_step = 0, then allow the
    // fresh-J retry; verify step 2 accepts at the EXACT same CFL with 0 rejections!
    problem.max_step = [&step2_calls](const State& u, const State& /*du*/) -> double {
        if (u[0](0, 0) < 2.9) {
            ++step2_calls;
            if (step2_calls == 1) {
                return 0.0;  // reject stale-J trial
            }
        }
        return 1.0;
    };

    const State u0 = make_state(n_elem, 1, [](int, int) { return 3.0; });
    PseudoTransientConfig cfg;
    cfg.cfl_initial = 1.0;
    cfg.cfl_growth_max = 2.0;
    cfg.jacobian_max_age = 2;
    cfg.jacobian_reuse_max_cfl = 100.0;
    cfg.criterion.relative_tol = 1.0e-10;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(cfg).solve(problem, u0);
    ASSERT_TRUE(r.converged) << r.stop_reason;
    ASSERT_GE(r.history.size(), 3u);
    EXPECT_GE(step2_calls, 2);
    // Step 2 attempted stale-J (rejected by max_step=0), refreshed J, and accepted at the SAME
    // ramped CFL (> step 1's CFL = 1.0) with 0 CFL-cutting rejections!
    EXPECT_GT(r.history[2].cfl, r.history[1].cfl);
    EXPECT_TRUE(r.history[2].jacobian_refreshed);
    EXPECT_EQ(r.history[2].rejections, 0);
}
