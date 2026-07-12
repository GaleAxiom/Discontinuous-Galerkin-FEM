/**
 * @file convergence_analysis_test.cpp
 * @brief Unit tests for compute_observed_orders (Stage 1 of the laminar-to-turbulent
 * methodology): pure synthetic data, no mesh/solver.
 */

#include <cmath>
#include <dgfem/diagnostics/convergence_analysis.hpp>

#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

TEST(ConvergenceAnalysisTest, RecoversExactSecondOrderFromSyntheticSequence) {
    // error = C*h^2 (decreasing as h shrinks) at h = {0.1, 0.05, 0.025, 0.0125} (successive
    // halving, coarse-to-fine order).
    std::vector<double> h{0.1, 0.05, 0.025, 0.0125};
    std::vector<double> error;
    for (double hi : h) {
        error.push_back(hi * hi);
    }
    auto rates = compute_observed_orders(h, error);
    ASSERT_EQ(rates.size(), 3u);
    for (double r : rates) {
        EXPECT_NEAR(r, 2.0, 1e-9);
    }
}

TEST(ConvergenceAnalysisTest, RecoversExactFirstOrderFromSyntheticSequence) {
    std::vector<double> h{0.1, 0.05, 0.025};
    std::vector<double> error{0.1, 0.05, 0.025};
    auto rates = compute_observed_orders(h, error);
    ASSERT_EQ(rates.size(), 2u);
    for (double r : rates) {
        EXPECT_NEAR(r, 1.0, 1e-9);
    }
}

TEST(ConvergenceAnalysisTest, DetectsIncreasingRateForSuperlinearPRefinementLikeSequence) {
    // error decaying faster than any fixed polynomial rate (~exponential in p), as expected for
    // smooth-solution p-refinement -- the observed "rate" between adjacent orders should itself
    // increase, unlike h-refinement's constant rate. p INCREASES with refinement here (natural
    // p=1,2,3,4 listing), unlike h which decreases -- exercises the abs() direction-independence.
    std::vector<double> p{1.0, 2.0, 3.0, 4.0};
    std::vector<double> error{1e-1, 1e-3, 1e-6, 1e-10};
    auto rates = compute_observed_orders(p, error);
    ASSERT_EQ(rates.size(), 3u);
    for (double r : rates) {
        EXPECT_GT(r, 0.0);
    }
    EXPECT_GT(rates[1], rates[0]);
    EXPECT_GT(rates[2], rates[1]);
}

TEST(ConvergenceAnalysisTest, ThrowsOnMismatchedLengths) {
    std::vector<double> h{0.1, 0.05};
    std::vector<double> error{1.0};
    EXPECT_THROW(
        {
            auto r = compute_observed_orders(h, error);
            (void)r;
        },
        std::invalid_argument);
}

TEST(ConvergenceAnalysisTest, ThrowsOnTooFewPoints) {
    std::vector<double> h{0.1};
    std::vector<double> error{1.0};
    EXPECT_THROW(
        {
            auto r = compute_observed_orders(h, error);
            (void)r;
        },
        std::invalid_argument);
}

TEST(ConvergenceAnalysisTest, ThrowsOnNonPositiveError) {
    std::vector<double> h{0.1, 0.05};
    std::vector<double> error{1.0, 0.0};
    EXPECT_THROW(
        {
            auto r = compute_observed_orders(h, error);
            (void)r;
        },
        std::invalid_argument);
}

TEST(ConvergenceAnalysisTest, ThrowsOnDuplicateAdjacentParam) {
    std::vector<double> h{0.1, 0.1};
    std::vector<double> error{1.0, 0.5};
    EXPECT_THROW(
        {
            auto r = compute_observed_orders(h, error);
            (void)r;
        },
        std::invalid_argument);
}
