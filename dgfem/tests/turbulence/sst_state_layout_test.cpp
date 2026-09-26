#include <cmath>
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

// W4 (spec L7): on the rho*log_omega path column 5 only has to give a finite log_omega at most
// log_omega_max(omega_ref) = ln(DBL_MAX/omega_ref) - 10; any sign is admissible.
TEST(SSTStateLayoutTest, LogOmegaPathAcceptsAnyFiniteLogOmegaBelowTheOverflowBound) {
    const auto log_path = SSTOmegaVariable::RHO_LOG_OMEGA;
    const double omega_ref = 2.0;
    EXPECT_NEAR(SSTStateLayout::log_omega_max(omega_ref),
                std::log(std::numeric_limits<double>::max() / omega_ref) - 10.0, 1e-12);
    for (const double log_omega : {-40.0, -1.0, 0.0, 5.0, 690.0}) {
        const SSTConservativeState state{2.0, 0.2, 0.0, 3.0, -1.0e-6, 2.0 * log_omega};
        EXPECT_TRUE(SSTStateLayout::is_admissible(state, log_path, omega_ref)) << log_omega;
        EXPECT_NO_THROW(SSTStateLayout::validate(state, log_path, omega_ref));
    }
    const SSTConservativeState too_large{1.0, 0.0, 0.0, 3.0, 0.1, 700.0};
    EXPECT_FALSE(SSTStateLayout::is_admissible(too_large, log_path, 1.0));
    EXPECT_THROW(SSTStateLayout::validate(too_large, log_path, 1.0), std::invalid_argument);
    // The rho*omega path still requires rho*omega > 0.
    const SSTConservativeState negative{1.0, 0.0, 0.0, 3.0, 0.1, -1.0};
    EXPECT_TRUE(SSTStateLayout::is_admissible(negative, log_path, 1.0));
    EXPECT_FALSE(SSTStateLayout::is_admissible(negative, SSTOmegaVariable::RHO_OMEGA, 1.0));

    const Vec4 mean{2.0, 0.5, -0.25, 3.0};
    const auto state = SSTStateLayout::from_mean_state(mean, 0.04, 8.0, log_path, omega_ref);
    EXPECT_DOUBLE_EQ(state.density_specific_dissipation_rate, 2.0 * std::log(4.0));
    EXPECT_DOUBLE_EQ(SSTStateLayout::log_specific_dissipation_rate(state), std::log(4.0));
    EXPECT_NEAR(SSTStateLayout::specific_dissipation_rate(state, log_path, omega_ref), 8.0, 1e-14);
}
