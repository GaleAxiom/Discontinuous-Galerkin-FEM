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

TEST(ChannelDiagnosticsTest, WallOmegaUsesKinematicViscosityAtWallDensity) {
    const double mu = 1.0 / 180.0;
    const double tau_w = 1.0;
    const double dplus = 0.1;
    // rho_w = 1: nu = mu, u_tau = 1, so Delta_d1 = 0.1 mu.
    const double d1 = dplus * mu;
    EXPECT_NEAR(channel::wall_omega(mu, 1.0, tau_w, dplus), sst_wall_omega(mu, d1), 1e-9);
    // rho_w = 2: nu = mu/2, u_tau = sqrt(tau_w/2), Delta_d1 = dplus nu/u_tau.
    const double rho_w = 2.0;
    const double nu = mu / rho_w;
    const double d1_w = dplus * nu / std::sqrt(tau_w / rho_w);
    const double expected = 60.0 * nu / (0.075 * d1_w * d1_w);
    EXPECT_NEAR(channel::wall_omega(mu, rho_w, tau_w, dplus) / expected, 1.0, 1e-12);
    // Passing mu instead of nu at the same Delta_d1 would be wrong by exactly rho_w.
    EXPECT_NEAR(sst_wall_omega(mu, d1_w) / sst_wall_omega(nu, d1_w), rho_w, 1e-12);
    EXPECT_GT(std::abs(channel::wall_omega(mu, rho_w, tau_w, dplus) - sst_wall_omega(mu, d1_w)),
              1e-3 * expected);
}
