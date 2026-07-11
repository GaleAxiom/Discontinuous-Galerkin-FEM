/**
 * @file spalart_allmaras_model_test.cpp
 * @brief Unit tests for the pure Spalart-Allmaras model math (spalart_allmaras_model.hpp), with
 * hand-derived expected values -- verified before any of this is wired into the weak
 * formulation's residual assembly, mirroring k_omega_sst_model_test.cpp's exact methodology.
 */

#include <cmath>
#include <dgfem/weak_forms/spalart_allmaras_model.hpp>

#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

TEST(SpalartAllmarasModelTest, Cw1MatchesHandDerivedValue) {
    SAModelConstants c;
    // cw1 = 0.1355/0.41^2 + 1.622/(2/3) = 0.80606781678... + 2.433 = 3.23906781678...
    EXPECT_NEAR(sa_cw1(c), 3.2390678168, 1e-9);
}

TEST(SpalartAllmarasModelTest, ChiIsSimpleRatio) {
    EXPECT_NEAR(sa_chi(0.002, 0.001), 2.0, 1e-12);
    EXPECT_NEAR(sa_chi(0.0, 0.001), 0.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, Fv1MatchesHandDerivedValueAndSaturatesToOne) {
    // fv1(1, 7.1) = 1/(1+7.1^3) = 1/358.911.
    EXPECT_NEAR(sa_fv1(1.0, 7.1), 1.0 / 358.911, 1e-9);
    EXPECT_NEAR(sa_fv1(0.0, 7.1), 0.0, 1e-12);
    // Large chi -> fv1 saturates to 1.
    EXPECT_GT(sa_fv1(1000.0, 7.1), 0.999);
}

TEST(SpalartAllmarasModelTest, Fv2IsOneAtChiZeroAndMatchesHandDerivedValue) {
    // chi=0 -> fv1=0 -> fv2 = 1 - 0/(1+0) = 1 exactly.
    EXPECT_NEAR(sa_fv2(0.0, 0.0), 1.0, 1e-12);
    // chi=1, fv1=1/358.911: fv2 = 1 - 1/(1+1/358.911).
    const double fv1 = 1.0 / 358.911;
    EXPECT_NEAR(sa_fv2(1.0, fv1), 1.0 - 1.0 / (1.0 + fv1), 1e-12);
}

TEST(SpalartAllmarasModelTest, VorticityMagnitudeMatchesHandDerivedValues) {
    EXPECT_NEAR(sa_vorticity_magnitude(2.0, 0.0), 2.0, 1e-12);
    EXPECT_NEAR(sa_vorticity_magnitude(0.0, 3.0), 3.0, 1e-12);
    EXPECT_NEAR(sa_vorticity_magnitude(1.0, 4.0), 3.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, EddyViscosityIsSimpleProductAndFloorsNegativeNuTilde) {
    EXPECT_NEAR(sa_eddy_viscosity(1.0, 2.0, 0.5), 1.0, 1e-12);
    EXPECT_NEAR(sa_eddy_viscosity(1.0, -5.0, 0.5), 0.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, SBarMatchesHandDerivedValue) {
    // S_bar = nu_tilde/(karman^2*d^2)*fv2 = 1/(0.41^2*1)*1 = 1/0.1681.
    EXPECT_NEAR(sa_s_bar(1.0, 1.0, 1.0, 0.41), 1.0 / 0.1681, 1e-9);
}

TEST(SpalartAllmarasModelTest, SHatOrdinaryBranchIsPlainSum) {
    // s_bar=1 >= -0.7*1=-0.7 -> ordinary branch: S_hat = Omega + s_bar = 1+1 = 2.
    EXPECT_NEAR(sa_s_hat(1.0, 1.0), 2.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, SHatRegularizedBranchMatchesHandDerivedValue) {
    // Omega=1, s_bar=-1 < -0.7*1=-0.7 -> regularized branch.
    // numerator = 1*(0.49*1 + 0.9*(-1)) = 0.49-0.9 = -0.41
    // denominator = (0.9-1.4)*1 - (-1) = -0.5+1 = 0.5
    // S_hat = 1 + (-0.41/0.5) = 1 - 0.82 = 0.18
    EXPECT_NEAR(sa_s_hat(1.0, -1.0), 0.18, 1e-9);
    // The whole point of the regularization: S_hat must stay positive/bounded away from 0 even
    // for a strongly negative s_bar, unlike the naive Omega+s_bar formula (which would go very
    // negative here).
    EXPECT_GT(sa_s_hat(1.0, -1.0), 0.0);
}

TEST(SpalartAllmarasModelTest, RGuardsAgainstNonPositiveSHat) {
    EXPECT_NEAR(sa_r(1.0, 0.0, 1.0, 0.41), 10.0, 1e-12);
    EXPECT_NEAR(sa_r(1.0, -1.0, 1.0, 0.41), 10.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, RMatchesHandDerivedValueAndCapsAtTen) {
    // r = min(nu_tilde/(s_hat*karman^2*d^2), 10) = min(1/(1*0.1681*1), 10) = min(5.9488..., 10).
    EXPECT_NEAR(sa_r(1.0, 1.0, 1.0, 0.41), 1.0 / 0.1681, 1e-9);
    // Large nu_tilde/small s_hat -> caps at exactly 10.
    EXPECT_NEAR(sa_r(1000.0, 1.0, 1.0, 0.41), 10.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, GIsOneAtREqualsOneRegardlessOfCw2) {
    // r=1 -> r^6-r=0 -> g=r=1 exactly, for ANY cw2 -- a clean identity check.
    EXPECT_NEAR(sa_g(1.0, 0.3), 1.0, 1e-12);
    EXPECT_NEAR(sa_g(1.0, 0.9), 1.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, GMatchesHandDerivedValueAwayFromOne) {
    // r=2, cw2=0.3: r^6=64, g = 2 + 0.3*(64-2) = 2+18.6 = 20.6.
    EXPECT_NEAR(sa_g(2.0, 0.3), 20.6, 1e-9);
}

TEST(SpalartAllmarasModelTest, FwIsOneAtGEqualsOneRegardlessOfCw3) {
    // g=1 -> g^6=1 -> fw = 1*[(1+cw3^6)/(1+cw3^6)]^(1/6) = 1 exactly, for ANY cw3 -- the classical
    // SA equilibrium identity fw(g=1)=1.
    EXPECT_NEAR(sa_fw(1.0, 2.0), 1.0, 1e-9);
    EXPECT_NEAR(sa_fw(1.0, 5.0), 1.0, 1e-9);
}

TEST(SpalartAllmarasModelTest, FwMatchesHandDerivedValueAwayFromOne) {
    // g=20.6, cw3=2: g^6 = 20.6^6, cw3^6=64.
    const double g = 20.6;
    const double g6 = std::pow(g, 6);
    const double expected = g * std::pow((1.0 + 64.0) / (g6 + 64.0), 1.0 / 6.0);
    EXPECT_NEAR(sa_fw(g, 2.0), expected, 1e-9);
    // fw should saturate close to its asymptotic value ((1+cw3^6))^(1/6) / g^... actually just
    // check it stays bounded and positive for a large g (the destruction damping function's
    // well-known saturation behavior).
    EXPECT_GT(sa_fw(g, 2.0), 0.0);
}

TEST(SpalartAllmarasModelTest, ProductionMatchesHandDerivedValueAndFloorsNegativeNuTilde) {
    // P = cb1*S_hat*nu_tilde = 0.1355*2*3 = 0.813.
    EXPECT_NEAR(sa_production(0.1355, 2.0, 3.0), 0.813, 1e-9);
    EXPECT_NEAR(sa_production(0.1355, 2.0, -3.0), 0.0, 1e-12);
}

TEST(SpalartAllmarasModelTest, DestructionMatchesHandDerivedValue) {
    // D = cw1*fw*(nu_tilde/d)^2 = 3.239*1*(2/1)^2 = 3.239*4 = 12.956.
    EXPECT_NEAR(sa_destruction(3.239, 1.0, 2.0, 1.0), 12.956, 1e-9);
    // Negative nu_tilde floored to 0 before squaring -- destruction stays non-negative.
    EXPECT_NEAR(sa_destruction(3.239, 1.0, -2.0, 1.0), 0.0, 1e-12);
}
