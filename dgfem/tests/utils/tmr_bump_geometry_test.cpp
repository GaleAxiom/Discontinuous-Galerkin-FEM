#include <cmath>
#include <dgfem/utils/tmr_bump_geometry.hpp>

#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem::tmr_bump;

TEST(TmrBumpGeometry, HeightIsZeroOutsideAndPeaksAtCentre) {
    EXPECT_EQ(bump_height(-1.0), 0.0);
    EXPECT_EQ(bump_height(0.0), 0.0);
    EXPECT_EQ(bump_height(1.5), 0.0);
    EXPECT_NEAR(bump_height(0.3), 0.0, 1.0e-16);
    EXPECT_NEAR(bump_height(1.2), 0.0, 1.0e-16);
    // Crest at pi x/0.9 - pi/3 = pi/2, i.e. x = 0.75, height 0.05.
    EXPECT_NEAR(bump_height(0.75), 0.05, 1.0e-15);
    EXPECT_NEAR(bump_height(0.6), bump_height(0.9), 1.0e-15);  // symmetric about x = 0.75
}

TEST(TmrBumpGeometry, GeometricRatioReproducesLengthAndFirstCell) {
    const double length = 5.0;
    const double first = 1.0e-5;
    const int n = 25;
    const double r = geometric_ratio(length, first, n);
    double sum = 0.0;
    double cell = first;
    for (int i = 0; i < n; ++i) {
        sum += cell;
        cell *= r;
    }
    EXPECT_NEAR(sum, length, 1.0e-9 * length);
    EXPECT_GT(r, 1.0);
    EXPECT_DOUBLE_EQ(geometric_ratio(1.0, 0.25, 4), 1.0);
    EXPECT_THROW((void)geometric_ratio(1.0, 0.5, 4), std::invalid_argument);
}
