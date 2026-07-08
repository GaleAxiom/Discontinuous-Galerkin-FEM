/**
 * @file k_omega_sst_model_test.cpp
 * @brief Unit tests for the pure Menter k-omega SST model math (k_omega_sst_model.hpp), with
 * hand-derived expected values -- verified before any of this is wired into the weak
 * formulation's residual assembly, per this codebase's established TDD methodology.
 */

#include <cmath>
#include <dgfem/weak_forms/k_omega_sst_model.hpp>

#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

TEST(KOmegaSSTModelTest, Gamma1Gamma2MatchHandComputedValues) {
    SSTModelConstants c;
    // gamma1 = 0.075/0.09 - 0.5*0.41^2/sqrt(0.09) = 0.8333333333 - 0.2801666667 = 0.5531666667
    EXPECT_NEAR(sst_gamma1(c), 0.5531666667, 1e-9);
    // gamma2 = 0.0828/0.09 - 0.856*0.41^2/sqrt(0.09) = 0.92 - 0.4796453333 = 0.4403546667
    EXPECT_NEAR(sst_gamma2(c), 0.4403546667, 1e-9);
}

TEST(KOmegaSSTModelTest, BlendReducesToEndpointsAndMidpoint) {
    EXPECT_DOUBLE_EQ(sst_blend(1.0, 5.0, 10.0), 5.0);
    EXPECT_DOUBLE_EQ(sst_blend(0.0, 5.0, 10.0), 10.0);
    EXPECT_DOUBLE_EQ(sst_blend(0.5, 5.0, 10.0), 7.5);
}

TEST(KOmegaSSTModelTest, StrainRateMagnitudePureShearAndPureExtension) {
    // Pure shear du/dy=2, rest 0: S_xy=1, S=sqrt(2*(0+0+2*1))=sqrt(4)=2.
    EXPECT_NEAR(sst_strain_rate_magnitude(0.0, 2.0, 0.0, 0.0), 2.0, 1e-12);
    // Pure extension du/dx=3, dv/dy=-3, rest 0: S_xx=3,S_yy=-3,S_xy=0, S=sqrt(2*(9+9))=sqrt(36)=6.
    EXPECT_NEAR(sst_strain_rate_magnitude(3.0, 0.0, 0.0, -3.0), 6.0, 1e-12);
}

TEST(KOmegaSSTModelTest, CrossDiffusionFloorsAtSmallPositiveValueWhenNegative) {
    // rho=1, omega=2, grad_k.grad_omega=1, sigma_omega2=0.856: CD = 2*1*0.856*1/2 = 0.856.
    EXPECT_NEAR(sst_cross_diffusion(1.0, 2.0, 1.0, 0.856), 0.856, 1e-12);
    // Negative dot product must floor at 1e-10, not go negative (Menter's documented treatment).
    EXPECT_NEAR(sst_cross_diffusion(1.0, 2.0, -1.0, 0.856), 1e-10, 1e-15);
}

TEST(KOmegaSSTModelTest, F1SaturatesToZeroFarFromWallAndOneAtWall) {
    SSTModelConstants c;
    // Far field: huge wall distance, tiny k, floor cross-diffusion -- every term ->0, F1->0.
    double f1_far = sst_f1(/*rho=*/1.0, /*mu=*/1e-3, /*k=*/1e-6, /*omega=*/1.0,
                           /*wall_distance=*/1e6, /*cross_diffusion=*/1e-10, c);
    EXPECT_LT(f1_far, 1e-6);

    // At the wall: tiny wall distance with realistic near-wall k/omega -- every term blows up,
    // F1 saturates to 1.
    double f1_wall = sst_f1(/*rho=*/1.0, /*mu=*/1e-3, /*k=*/1.0, /*omega=*/1000.0,
                            /*wall_distance=*/1e-6, /*cross_diffusion=*/1.0, c);
    EXPECT_GT(f1_wall, 1.0 - 1e-9);
}

TEST(KOmegaSSTModelTest, F1MatchesHandDerivedIntermediateArgument) {
    // Constructed so arg1 == 1.0 exactly: rho=1, mu=1e-3, omega=1, y=1, k=0.0081 (sqrt_k=0.09).
    // term1 = 0.09/(0.09*1*1) = 1.0 exactly; term2 = 500e-3/(1*1) = 0.5 -> arg1_a = 1.0.
    // cross_diffusion=0.02 -> term3 = 4*1*0.856*0.0081/0.02 = 1.38672 > 1.0, so arg1 = 1.0.
    SSTModelConstants c;
    double f1 = sst_f1(1.0, 1e-3, 0.0081, 1.0, 1.0, 0.02, c);
    EXPECT_NEAR(f1, std::tanh(1.0), 1e-12);
}

TEST(KOmegaSSTModelTest, F2MatchesHandDerivedIntermediateArgument) {
    // k=0 zeroes term1; rho=1, mu=1e-3, omega=1, y=1 -> term2 = 500e-3/(1*1) = 0.5 = arg2.
    SSTModelConstants c;
    double f2 = sst_f2(1.0, 1e-3, 0.0, 1.0, 1.0, c);
    EXPECT_NEAR(f2, std::tanh(0.25), 1e-12);
}

TEST(KOmegaSSTModelTest, EddyViscositySelectsWhicheverDenominatorTermIsLarger) {
    // a1*omega dominates: a1*omega=0.31*10=3.1 > strain_rate*f2=0.1*1=0.1.
    // mu_t = rho*a1*k/(a1*omega) = 1*0.31*1/3.1 = 0.1 exactly.
    EXPECT_NEAR(sst_eddy_viscosity(1.0, 1.0, 10.0, 0.1, 1.0, 0.31), 0.1, 1e-12);

    // strain_rate*f2 dominates: strain_rate*f2=100*1=100 > a1*omega=0.31*0.01=0.0031.
    // mu_t = 1*0.31*1/100 = 0.0031.
    EXPECT_NEAR(sst_eddy_viscosity(1.0, 1.0, 0.01, 100.0, 1.0, 0.31), 0.0031, 1e-12);
}

TEST(KOmegaSSTModelTest, ProductionIsLimitedInStagnationRegionsButNotOtherwise) {
    // Below the limiter: mu_t=0.1, S=2 -> P_k=0.1*4=0.4; limit=10*0.09*1*1*10=9.0 -> unclamped.
    EXPECT_NEAR(sst_production(0.1, 2.0, 0.09, 1.0, 1.0, 10.0), 0.4, 1e-12);

    // Above the limiter: mu_t=100, S=10 -> raw P_k=100*100=10000; limit=10*0.09*1*1*1=0.9 ->
    // clamped to the limit, not the raw (unbounded) production value.
    EXPECT_NEAR(sst_production(100.0, 10.0, 0.09, 1.0, 1.0, 1.0), 0.9, 1e-12);
}

TEST(KOmegaSSTModelTest, OmegaCrossDiffusionSourceMatchesHandComputedValue) {
    // f1=0.5, rho=1, omega=2, grad_k.grad_omega=3, sigma_omega2=0.856:
    // 2*(1-0.5)*1*0.856*3/2 = 0.5*0.856*3 = 1.284
    EXPECT_NEAR(sst_omega_cross_diffusion_source(0.5, 1.0, 2.0, 3.0, 0.856), 1.284, 1e-12);
    // f1=1.0 (fully inner/near-wall) must zero the cross-diffusion term entirely.
    EXPECT_NEAR(sst_omega_cross_diffusion_source(1.0, 1.0, 2.0, 3.0, 0.856), 0.0, 1e-12);
}
