/**
 * @file flat_plate_diagnostics_test.cpp
 * @brief Pure helpers of the sst_flat_plate example: clustering ratio, cf correlation, C_D.
 */

#include <cmath>
#include <dgfem/diagnostics/flat_plate_diagnostics.hpp>

#include <vector>

#include <gtest/gtest.h>

using namespace dgfem::flat_plate;

TEST(FlatPlateDiagnostics, GeometricRatioRoundTrip) {
    for (const double ratio : {0.8, 1.05, 1.3, 1.62}) {
        const double first = geometric_first_cell(1.0, 25, ratio);
        EXPECT_NEAR(geometric_ratio_for_first_cell(1.0, 25, first), ratio, 1.0e-10 * ratio);
    }
    EXPECT_NEAR(geometric_ratio_for_first_cell(2.0, 10, 0.2), 1.0, 1.0e-10);
    EXPECT_THROW((void)geometric_ratio_for_first_cell(1.0, 25, 2.0), std::invalid_argument);
}

TEST(FlatPlateDiagnostics, CorrelationAndWallUnits) {
    // 0.0592 Re^-0.2 at Re_x = 4.85e6 (x = 0.97, Re = 5e6/length) is ~0.00272.
    EXPECT_NEAR(cf_correlation(4.85e6), 0.0592 * std::pow(4.85e6, -0.2), 1.0e-15);
    EXPECT_NEAR(cf_correlation(4.85e6), 0.00272, 2.0e-5);
    const double h = first_cell_height_for_y_plus(1.0, 5.0e6, 0.0027);
    EXPECT_NEAR(h * 5.0e6 * std::sqrt(0.5 * 0.0027), 1.0, 1.0e-12);
}

TEST(FlatPlateDiagnostics, DragOfAnalyticShearIsExactForFaceAverages) {
    // cf(x) = 0.0592 (Re x)^-0.2 on (0, 2]: (1/2) int_0^2 cf dx = 0.0592 Re^-0.2 2^-0.2 / 0.8.
    const double re = 5.0e6;
    const double exact = 0.0592 * std::pow(re, -0.2) * std::pow(2.0, -0.2) / 0.8;
    // Graded faces (clustered at x = 0, like the mesh): face averages make the sum exact.
    for (const int n : {7, 50}) {
        std::vector<WallSample> samples;
        for (int i = 0; i < n; ++i) {
            const double a = 2.0 * std::pow(static_cast<double>(i) / n, 2.0);
            const double b = 2.0 * std::pow(static_cast<double>(i + 1) / n, 2.0);
            // Exact face average of cf over [a, b].
            const double average = 0.0592 * std::pow(re, -0.2) *
                                   (std::pow(b, 0.8) - std::pow(a, 0.8)) / (0.8 * (b - a));
            samples.push_back({0.5 * (a + b), b - a, average});
        }
        EXPECT_NEAR(drag_coefficient(samples), exact, 1.0e-12 * exact);
    }
    // Linear interpolation between face centres is exact for a linear cf.
    const std::vector<WallSample> linear{{1.5, 1.0, 3.0}, {0.5, 1.0, 1.0}};
    EXPECT_NEAR(interpolate_cf(linear, 0.97), 1.0 + 2.0 * 0.47, 1.0e-14);
    EXPECT_NEAR(interpolate_cf(linear, 0.1), 1.0, 1.0e-14);  // clamped
}
