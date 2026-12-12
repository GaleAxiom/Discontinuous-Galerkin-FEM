#include <cmath>
#include <cstring>
#include <dgfem/time_integration/colored_fd_jacobian.hpp>

#include <algorithm>
#include <functional>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

std::vector<DView2> make_state(const std::vector<double>& values) {
    std::vector<DView2> state;
    state.reserve(values.size());
    for (double value : values) {
        DView2 element("colored_fd_state", 1, 1);
        element(0, 0) = value;
        state.push_back(element);
    }
    return state;
}

}  // namespace

TEST(ColoredFDJacobianTest, DistanceTwoColoringRecoversSingleHopBlockJacobian) {
    const std::vector<std::vector<int>> adjacency{{1}, {0, 2}, {1, 3}, {2}};
    const ElementColoring coloring = make_distance2_coloring(adjacency);
    ASSERT_EQ(coloring.color.size(), adjacency.size());
    EXPECT_NE(coloring.color[0], coloring.color[1]);
    EXPECT_NE(coloring.color[0], coloring.color[2]);
    EXPECT_EQ(coloring.color[0], coloring.color[3]);

    const std::vector<double> values{1.0, 2.0, 3.0, 4.0};
    const auto state = make_state(values);
    const auto flatten = [](const std::vector<DView2>& input) {
        std::vector<double> result(input.size());
        for (size_t e = 0; e < input.size(); ++e) {
            result[e] = input[e](0, 0);
        }
        return result;
    };
    const FlatResidualFunction residual = [](const std::vector<double>& x) {
        std::vector<double> result(x.size());
        for (size_t e = 0; e < x.size(); ++e) {
            result[e] = 2.0 * x[e];
            if (e > 0) {
                result[e] += 3.0 * x[e - 1];
            }
            if (e + 1 < x.size()) {
                result[e] += 5.0 * x[e + 1];
            }
        }
        return result;
    };

    const std::vector<double> f0 = residual(values);
    newton_detail::StateVector scratch_pert;
    newton_detail::StateVector scratch_delta;
    int last_delta_dof = -1;
    newton_detail::NewtonScratch scratch{scratch_pert, scratch_delta, last_delta_dof};
    ElementBlockJacobian jacobian(adjacency, 1, 1);
    const FDJacobianStats stats =
        assemble_colored_fd_jacobian(flatten(state), state, f0, residual, coloring, adjacency, {},
                                     FDJacobianOptions{}, scratch, jacobian);

    EXPECT_EQ(stats.n_colors, 3);
    EXPECT_EQ(stats.residual_evaluations, 3);
    EXPECT_EQ(stats.central_corrections, 0);
    const auto rows = jacobian.to_rows(1.0e-12);
    // The colored FD step is relative (1e-8); residual values around 10--30 incur roughly
    // 1e-7 cancellation noise in the recovered derivative.
    constexpr double fd_roundoff_tolerance = 1.0e-6;
    EXPECT_NEAR(rows.at(0).at(0), 2.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(0).at(1), 5.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(1).at(0), 3.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(1).at(1), 2.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(1).at(2), 5.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(2).at(1), 3.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(2).at(2), 2.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(2).at(3), 5.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(3).at(2), 3.0, fd_roundoff_tolerance);
    EXPECT_NEAR(rows.at(3).at(3), 2.0, fd_roundoff_tolerance);
}

namespace {

// Relative-change predicate: largest alpha <= 1 with |alpha du| <= 0.5 |u| per coefficient of
// variable 0. Element-local, equals 1 for a zero delta.
double element_fraction(const DView2& u, const DView2& du) {
    double alpha = 1.0;
    for (int i = 0; i < static_cast<int>(u.extent(0)); ++i) {
        const double d = std::abs(du(i, 0));
        if (d > 0.0) {
            alpha = std::min(alpha, 0.5 * std::abs(u(i, 0)) / d);
        }
    }
    return alpha;
}

}  // namespace

// Regression (W33 review): a full-state predicate that rejects anything but the full state (like
// SSTCoupledSolver's validate_state) must keep working -- the one-element fast path is opt-in --
// and the opt-in element predicate must give the same perturbations as the full-state one.
TEST(ColoredFDJacobianTest, ChooseFeasibleEpsFullStateAndElementPredicatesAgree) {
    constexpr int n_elem = 3;
    constexpr int n_basis = 2;
    constexpr int n_vars = 2;
    std::vector<DView2> state;
    const double values[n_elem][n_basis][n_vars] = {
        {{1.3, -0.4}, {0.7, 2.1}}, {{1.0e-12, 0.9}, {-0.8, 0.2}}, {{2.5, -1.1}, {-3.0e-13, 0.6}}};
    for (int e = 0; e < n_elem; ++e) {
        DView2 block("feas_state", n_basis, n_vars);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                block(i, v) = values[e][i][v];
            }
        }
        state.push_back(block);
    }
    const std::function<double(const std::vector<DView2>&, const std::vector<DView2>&)> full_state =
        [](const std::vector<DView2>& u, const std::vector<DView2>& du) {
            if (u.size() != static_cast<size_t>(n_elem) || du.size() != u.size()) {
                throw std::invalid_argument("full-state predicate called on a sub-state");
            }
            double alpha = 1.0;
            for (size_t e = 0; e < u.size(); ++e) {
                alpha = std::min(alpha, element_fraction(u[e], du[e]));
            }
            return alpha;
        };
    const ElementStepFractionFunction element = element_fraction;

    newton_detail::StateVector scratch_pert;
    newton_detail::StateVector scratch_delta;
    int last_delta_dof = -1;
    newton_detail::NewtonScratch scratch{scratch_pert, scratch_delta, last_delta_dof};
    constexpr double eps = 1.0e-8;
    int central = 0;
    for (int j = 0; j < n_elem * n_basis * n_vars; ++j) {
        newton_detail::FeasibleEps full;
        ASSERT_NO_THROW(full = newton_detail::choose_feasible_eps(state, n_elem, n_basis, n_vars, j,
                                                                  eps, full_state, scratch));
        // Expected (pre-W33 behaviour): +eps unless the relative bound is hit on both sides.
        const int e = j / (n_basis * n_vars);
        const int i = (j % (n_basis * n_vars)) / n_vars;
        const int v = j % n_vars;
        const double bound = 0.5 * std::abs(values[e][i][v]);
        if (v == 0 && bound < eps) {
            const double alpha = bound / eps;
            EXPECT_TRUE(full.central) << j;
            EXPECT_DOUBLE_EQ(full.eps_fwd, eps * alpha * 0.99) << j;
            EXPECT_DOUBLE_EQ(full.eps_bwd, -eps * alpha * 0.99) << j;
            ++central;
        } else {
            EXPECT_FALSE(full.central) << j;
            EXPECT_DOUBLE_EQ(full.eps_fwd, eps) << j;
            EXPECT_DOUBLE_EQ(full.eps_bwd, 0.0) << j;
        }
        // Element predicate set: the full-state one must not be consulted at all.
        const std::function<double(const std::vector<DView2>&, const std::vector<DView2>&)>
            must_not_call = [](const std::vector<DView2>&, const std::vector<DView2>&) -> double {
            throw std::logic_error("full-state predicate used despite element predicate");
        };
        newton_detail::FeasibleEps fast;
        ASSERT_NO_THROW(fast = newton_detail::choose_feasible_eps(state, n_elem, n_basis, n_vars, j,
                                                                  eps, must_not_call, scratch,
                                                                  element));
        EXPECT_EQ(fast.central, full.central) << j;
        EXPECT_DOUBLE_EQ(fast.eps_fwd, full.eps_fwd) << j;
        EXPECT_DOUBLE_EQ(fast.eps_bwd, full.eps_bwd) << j;
    }
    EXPECT_EQ(central, 2);
}

TEST(ColoredFDJacobianTest, ElementLocalVariableFloorResolvesMultiScaleDerivatives) {
    // Variable 0 spans 5 orders of magnitude across elements (e=0: 3e-9, e=1: 1e-4), and the
    // residual F(u) = ln(u) has curvature scale O(u) -- mimicking SST F1's 1/k sensitivity near
    // k_inf ~ 3e-9. With a global floor 1e-4, the probe eps=1e-12 is ~3e-4 of u in e=0, causing
    // huge O(1) derivative error; element_local_variable_floor scales e=0's probe to 3e-17 and
    // recovers dF/du = 1/u to < 1e-6 relative error in both elements.
    const std::vector<std::vector<int>> adjacency{{1}, {0}};
    const int n_elem = 2;
    const int n_basis = 1;
    const int n_vars = 1;
    const std::vector<double> u_flat{3.0e-9, 1.0e-4};
    std::vector<DView2> u_state(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        u_state[e] = DView2("u", n_basis, n_vars);
        u_state[e](0, 0) = u_flat[static_cast<size_t>(e)];
    }
    const FlatResidualFunction F = [](const std::vector<double>& x) {
        std::vector<double> y(x.size());
        for (size_t i = 0; i < x.size(); ++i) {
            y[i] = std::log(x[i]);
        }
        return y;
    };
    const std::vector<double> F0 = F(u_flat);
    const ElementColoring coloring = make_distance2_coloring(adjacency);
    newton_detail::StateVector pert, delta;
    int last = -1;
    newton_detail::NewtonScratch scratch{pert, delta, last};

    FDJacobianOptions opts{1.0e-8};
    opts.variable_floor = {1.0e-4};
    opts.element_local_variable_floor = true;
    ElementBlockJacobian jac(adjacency, n_basis, n_vars);
    (void)assemble_colored_fd_jacobian(u_flat, u_state, F0, F, coloring, adjacency, nullptr, opts,
                                       scratch, jac);
    for (int e = 0; e < n_elem; ++e) {
        const double exact = 1.0 / u_flat[static_cast<size_t>(e)];
        const double got = jac.at(e, 0, 0, 0);
        EXPECT_NEAR(got, exact, 1.0e-6 * exact) << "elem=" << e;
    }
}

TEST(ShiftedBlockJacobianOperatorTest, MatchesCrsMatrixApplyAndHandlesAlphaBetaAndErrors) {
    const std::vector<std::vector<int>> adjacency{{1}, {0, 2}, {1, 3}, {2}};
    constexpr int n_basis = 2;
    constexpr int n_vars = 3;
    ElementBlockJacobian jac(adjacency, n_basis, n_vars);
    const int n_local = jac.n_local();
    const int n_dofs = jac.n_dofs();
    for (int e = 0; e < jac.n_elements(); ++e) {
        for (size_t s = 0; s < jac.column_elements(e).size(); ++s) {
            for (int r = 0; r < n_local; ++r) {
                for (int k = 0; k < n_local; ++k) {
                    jac.at(e, static_cast<int>(s), r, k) =
                        std::sin(0.7 * (e + 1) + 0.3 * (s + 1) + 0.13 * r - 0.19 * k);
                }
            }
        }
    }
    std::vector<double> shift(static_cast<size_t>(n_dofs));
    for (int i = 0; i < n_dofs; ++i) {
        shift[static_cast<size_t>(i)] = 2.5 + 0.1 * i;
    }

    auto crs = jac.make_crs_pattern();
    jac.fill_shifted_negative(*crs, shift);
    auto map = crs->getRowMap();
    ShiftedBlockJacobianOperator block_op(map, jac);

    // Calling apply() before update() throws due to unset shift.
    TpetraMultiVector X(map, 2);
    TpetraMultiVector Y_block(map, 2);
    TpetraMultiVector Y_crs(map, 2);
    {
        auto xv = X.getLocalViewHost(Tpetra::Access::OverwriteAll);
        for (int i = 0; i < n_dofs; ++i) {
            xv(i, 0) = std::cos(0.4 * i + 0.2);
            xv(i, 1) = std::sin(0.9 * i - 0.5);
        }
    }
    EXPECT_THROW(block_op.apply(X, Y_block), std::invalid_argument);

    block_op.update(jac, shift);
    EXPECT_THROW(block_op.apply(X, Y_block, Teuchos::TRANS), std::invalid_argument);

    // Plain apply (alpha = 1, beta = 0) across multiple columns.
    crs->apply(X, Y_crs);
    block_op.apply(X, Y_block);
    {
        auto yb = Y_block.getLocalViewHost(Tpetra::Access::ReadOnly);
        auto yc = Y_crs.getLocalViewHost(Tpetra::Access::ReadOnly);
        for (int col = 0; col < 2; ++col) {
            for (int i = 0; i < n_dofs; ++i) {
                EXPECT_NEAR(yb(i, col), yc(i, col), 1.0e-13 * (1.0 + std::abs(yc(i, col))))
                    << "col=" << col << " i=" << i;
            }
        }
    }

    // General apply (alpha != 1, beta != 0) with updated shift.
    for (int i = 0; i < n_dofs; ++i) {
        shift[static_cast<size_t>(i)] += 3.0;
    }
    jac.fill_shifted_negative(*crs, shift);
    block_op.update(jac, shift);
    {
        auto yb = Y_block.getLocalViewHost(Tpetra::Access::OverwriteAll);
        auto yc = Y_crs.getLocalViewHost(Tpetra::Access::OverwriteAll);
        for (int i = 0; i < n_dofs; ++i) {
            yb(i, 0) = yc(i, 0) = 0.5 * i - 1.0;
            yb(i, 1) = yc(i, 1) = -0.25 * i + 2.0;
        }
    }
    crs->apply(X, Y_crs, Teuchos::NO_TRANS, -1.5, 0.75);
    block_op.apply(X, Y_block, Teuchos::NO_TRANS, -1.5, 0.75);
    {
        auto yb = Y_block.getLocalViewHost(Tpetra::Access::ReadOnly);
        auto yc = Y_crs.getLocalViewHost(Tpetra::Access::ReadOnly);
        for (int col = 0; col < 2; ++col) {
            for (int i = 0; i < n_dofs; ++i) {
                EXPECT_NEAR(yb(i, col), yc(i, col), 1.0e-13 * (1.0 + std::abs(yc(i, col))))
                    << "col=" << col << " i=" << i;
            }
        }
    }

    // In-place aliased apply (X and Y are the same MultiVector) must match out-of-place bitwise.
    block_op.apply(X, Y_block);
    TpetraMultiVector X_inplace(X, Teuchos::Copy);
    block_op.apply(X_inplace, X_inplace);
    {
        auto yb = Y_block.getLocalViewHost(Tpetra::Access::ReadOnly);
        auto yi = X_inplace.getLocalViewHost(Tpetra::Access::ReadOnly);
        for (int col = 0; col < 2; ++col) {
            for (int i = 0; i < n_dofs; ++i) {
                const double a = yi(i, col);
                const double b = yb(i, col);
                EXPECT_EQ(std::memcmp(&a, &b, sizeof(double)), 0) << "col=" << col << " i=" << i;
            }
        }
    }

    // Empty multivector (0 columns) is a safe no-op.
    TpetraMultiVector X_empty(map, 0);
    TpetraMultiVector Y_empty(map, 0);
    EXPECT_NO_THROW(block_op.apply(X_empty, Y_empty));
}

TEST(KokkosMathStrictFiniteTest, BranchlessIsFiniteStrictHandlesAllIeee754EdgeCases) {
    EXPECT_TRUE(is_finite_strict(0.0));
    EXPECT_TRUE(is_finite_strict(-0.0));
    EXPECT_TRUE(is_finite_strict(1.0));
    EXPECT_TRUE(is_finite_strict(-42.5));
    EXPECT_TRUE(is_finite_strict(std::numeric_limits<double>::min()));
    EXPECT_TRUE(is_finite_strict(-std::numeric_limits<double>::min()));
    EXPECT_TRUE(is_finite_strict(std::numeric_limits<double>::denorm_min()));
    EXPECT_TRUE(is_finite_strict(-std::numeric_limits<double>::denorm_min()));
    EXPECT_TRUE(is_finite_strict(std::numeric_limits<double>::max()));
    EXPECT_TRUE(is_finite_strict(std::numeric_limits<double>::lowest()));

    EXPECT_FALSE(is_finite_strict(std::numeric_limits<double>::infinity()));
    EXPECT_FALSE(is_finite_strict(-std::numeric_limits<double>::infinity()));
    EXPECT_FALSE(is_finite_strict(std::numeric_limits<double>::quiet_NaN()));
    EXPECT_FALSE(is_finite_strict(-std::numeric_limits<double>::quiet_NaN()));
    EXPECT_FALSE(is_finite_strict(std::numeric_limits<double>::signaling_NaN()));
}
