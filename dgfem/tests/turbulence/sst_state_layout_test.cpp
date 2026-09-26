#include <dgfem/turbulence/sst_state_layout.hpp>

#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem;

TEST(SSTStateLayoutTest, PacksAndUnpacksTheDocumentedSixVariableState) {
    const SSTConservativeState expected{1.2, 0.6, -0.3, 3.5, 0.12, 2.4};
    const DynVec packed = SSTStateLayout::pack(expected);
    const SSTConservativeState actual = SSTStateLayout::unpack(packed);

    EXPECT_EQ(packed.size(), SSTStateLayout::N_VARIABLES);
    EXPECT_DOUBLE_EQ(actual.density, expected.density);
    EXPECT_DOUBLE_EQ(actual.momentum_x, expected.momentum_x);
    EXPECT_DOUBLE_EQ(actual.momentum_y, expected.momentum_y);
    EXPECT_DOUBLE_EQ(actual.mean_total_energy, expected.mean_total_energy);
    EXPECT_DOUBLE_EQ(actual.density_turbulent_kinetic_energy,
                     expected.density_turbulent_kinetic_energy);
    EXPECT_DOUBLE_EQ(actual.density_specific_dissipation_rate,
                     expected.density_specific_dissipation_rate);
}

TEST(SSTStateLayoutTest, ConvertsTurbulenceVariablesAndPressureWithoutChangingMeanEnergy) {
    const SSTConservativeState state{2.0, 2.0, 0.0, 5.0, 0.4, 3.0};
    EXPECT_DOUBLE_EQ(SSTStateLayout::turbulent_kinetic_energy(state), 0.2);
    EXPECT_DOUBLE_EQ(SSTStateLayout::specific_dissipation_rate(state), 1.5);
    EXPECT_NEAR(SSTStateLayout::pressure(state), 1.6, 1e-14);
    EXPECT_TRUE(SSTStateLayout::is_admissible(state));
}

TEST(SSTStateLayoutTest, RejectsWrongWidthAndNonAdmissibleStates) {
    EXPECT_THROW(SSTStateLayout::unpack(DynVec(4)), std::invalid_argument);

    // Zero pressure (rho E = 0 at rest) is rejected.
    SSTConservativeState state{1.0, 0.0, 0.0, 0.0, 0.1, 1.0};
    EXPECT_FALSE(SSTStateLayout::is_admissible(state));
    EXPECT_THROW(SSTStateLayout::validate(state), std::invalid_argument);

    state = {1.0, 0.0, 0.0, 0.1, 1.0, -1.0};
    EXPECT_FALSE(SSTStateLayout::is_admissible(state));

    state = {1.0, 0.0, 0.0, 2.0, std::numeric_limits<double>::infinity(), 1.0};
    EXPECT_FALSE(SSTStateLayout::is_admissible(state));
}

TEST(SSTStateLayoutTest, ExtendsAValidatedMeanStateWithPositiveTurbulenceVariables) {
    const Vec4 mean{1.0, 0.5, -0.25, 3.0};
    const auto state = SSTStateLayout::from_mean_state(mean, 0.04, 2.0);
    EXPECT_DOUBLE_EQ(state.density_turbulent_kinetic_energy, 0.04);
    EXPECT_DOUBLE_EQ(state.density_specific_dissipation_rate, 2.0);
    EXPECT_DOUBLE_EQ(state.mean_total_energy, mean[3]);
    EXPECT_TRUE(SSTStateLayout::is_admissible(state));
}

// D7 (Bassi): the sign of k is handled inside the closure by k_bar = max(k, 0); the state layout
// must no longer reject rho k <= 0 (spec L7). Only a non-finite k is rejected.
TEST(SSTStateLayoutTest, D7AcceptsZeroAndSlightlyNegativeTurbulentKineticEnergy) {
    for (const double rho_k : {0.0, -1.0e-6}) {
        const SSTConservativeState state{1.0, 0.2, 0.0, 2.0, rho_k, 1.0};
        EXPECT_TRUE(SSTStateLayout::is_admissible(state)) << rho_k;
        EXPECT_NO_THROW(SSTStateLayout::validate(state)) << rho_k;
    }
    const SSTConservativeState nan_k{1.0, 0.2, 0.0, 2.0, std::numeric_limits<double>::quiet_NaN(),
                                     1.0};
    EXPECT_FALSE(SSTStateLayout::is_admissible(nan_k));
}
