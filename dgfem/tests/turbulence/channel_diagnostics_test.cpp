/**
 * @file channel_diagnostics_test.cpp
 * @brief Channel driver diagnostics: skin friction, wall omega, total-shear identity.
 */

#include <cmath>
#include <dgfem/diagnostics/channel_diagnostics.hpp>

#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem;

TEST(ChannelDiagnosticsTest, SkinFrictionUsesBulkDensityNotWallDensity) {
    const double tau_w = 0.8;
    const double rho_b = 0.5;
    const double rho_w = 2.0;
    const double u_b = 3.0;
    // Reference: cf = tau_w / (0.5 rho_b U_b^2).
    EXPECT_NEAR(channel::skin_friction(tau_w, rho_b, u_b), tau_w / (0.5 * rho_b * u_b * u_b),
                1e-15);
    EXPECT_NEAR(channel::skin_friction(tau_w, rho_b, u_b) /
                    channel::skin_friction(tau_w, rho_w, u_b),
                rho_w / rho_b, 1e-14);
    EXPECT_THROW(static_cast<void>(channel::skin_friction(tau_w, 0.0, u_b)), std::invalid_argument);
}
