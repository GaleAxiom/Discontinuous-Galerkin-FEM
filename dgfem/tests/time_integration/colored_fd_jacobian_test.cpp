#include <cmath>
#include <dgfem/time_integration/colored_fd_jacobian.hpp>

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
