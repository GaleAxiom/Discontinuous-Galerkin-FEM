/**
 * @file dns_reference_data_test.cpp
 * @brief Unit tests for the embedded MKM1999 DNS reference table and its interpolation helpers
 * (Phase 1 of the turbulence-validation-methodology plan).
 */

#include <cmath>
#include <dgfem/diagnostics/dns_reference_data.hpp>

#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

TEST(DnsReferenceDataTest, Chan180TableIsMonotonicInYPlus) {
    const auto& table = mkm1999_chan180_table();
    ASSERT_GT(table.size(), 2u);
    for (std::size_t i = 1; i < table.size(); ++i) {
        EXPECT_GT(table[i].y_plus, table[i - 1].y_plus) << "row " << i;
    }
}

TEST(DnsReferenceDataTest, Chan180TableUPlusIsMonotonicallyIncreasing) {
    const auto& table = mkm1999_chan180_table();
    for (std::size_t i = 1; i < table.size(); ++i) {
        EXPECT_GT(table[i].u_plus, table[i - 1].u_plus) << "row " << i;
    }
}

TEST(DnsReferenceDataTest, NearWallPointsFollowViscousSublayerLawUPlusEqualsYPlus) {
    // Deep in the viscous sublayer (y+ <~ 4), U+ ~ y+ to within a couple percent -- a standard
    // sanity check that the transcribed table is physically sane, not a typo-laden copy. The
    // sublayer law is only asymptotic as y+->0; by y+~4.3 the DNS table already departs from it
    // by ~2.7%, so the cutoff is kept tight rather than loosening the tolerance to paper over it.
    const auto& table = mkm1999_chan180_table();
    int checked = 0;
    for (const auto& row : table) {
        if (row.y_plus <= 0.0 || row.y_plus > 4.0) {
            continue;
        }
        const double rel_error = std::abs(row.u_plus - row.y_plus) / row.y_plus;
        EXPECT_LT(rel_error, 0.02) << "y_plus=" << row.y_plus << " u_plus=" << row.u_plus;
        ++checked;
    }
    EXPECT_GT(checked, 0);
}

TEST(DnsReferenceDataTest, ActualReTauIsReportedNotSilentlyRoundedTo180) {
    EXPECT_NEAR(mkm1999_actual_re_tau_180(), 178.12, 1e-9);
}

TEST(DnsReferenceDataTest, SelectNearestTableReturnsChan180AndItsActualReTau) {
    const auto selected = select_nearest_mkm1999_table(300.0);
    ASSERT_NE(selected.table, nullptr);
    EXPECT_EQ(selected.table, &mkm1999_chan180_table());
    EXPECT_NEAR(selected.actual_re_tau, 178.12, 1e-9);
}

TEST(DnsReferenceDataTest, InterpolationIsExactAtTabulatedPoints) {
    const auto& table = mkm1999_chan180_table();
    for (std::size_t i = 0; i < table.size(); i += 7) {
        const auto result = interpolate_dns_u_plus(table, table[i].y_plus);
        EXPECT_FALSE(result.extrapolated) << "row " << i;
        EXPECT_NEAR(result.u_plus, table[i].u_plus, 1e-9) << "row " << i;
    }
}

TEST(DnsReferenceDataTest, InterpolationBetweenPointsIsLinearAndBracketed) {
    const auto& table = mkm1999_chan180_table();
    // Pick two adjacent rows away from the very steep near-wall region and check the midpoint.
    const std::size_t i = table.size() / 2;
    const double y_mid = 0.5 * (table[i].y_plus + table[i + 1].y_plus);
    const auto result = interpolate_dns_u_plus(table, y_mid);
    EXPECT_FALSE(result.extrapolated);
    EXPECT_GT(result.u_plus, std::min(table[i].u_plus, table[i + 1].u_plus));
    EXPECT_LT(result.u_plus, std::max(table[i].u_plus, table[i + 1].u_plus));
}

TEST(DnsReferenceDataTest, ExtrapolationBelowRangeIsFlagged) {
    const auto& table = mkm1999_chan180_table();
    const auto result = interpolate_dns_u_plus(table, table.front().y_plus - 1.0);
    EXPECT_TRUE(result.extrapolated);
    // Still returns the boundary value rather than garbage, so callers that ignore the flag
    // don't silently get nonsense.
    EXPECT_NEAR(result.u_plus, table.front().u_plus, 1e-9);
}

TEST(DnsReferenceDataTest, ExtrapolationAboveRangeIsFlagged) {
    const auto& table = mkm1999_chan180_table();
    const auto result = interpolate_dns_u_plus(table, table.back().y_plus + 50.0);
    EXPECT_TRUE(result.extrapolated);
    EXPECT_NEAR(result.u_plus, table.back().u_plus, 1e-9);
}

TEST(DnsReferenceDataTest, ExactBoundaryPointsAreNotFlaggedAsExtrapolated) {
    const auto& table = mkm1999_chan180_table();
    EXPECT_FALSE(interpolate_dns_u_plus(table, table.front().y_plus).extrapolated);
    EXPECT_FALSE(interpolate_dns_u_plus(table, table.back().y_plus).extrapolated);
}
