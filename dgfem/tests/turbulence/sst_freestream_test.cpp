#include <cmath>
#include <dgfem/turbulence/sst_freestream.hpp>

#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {
// TMR flat plate: M = 0.2, Re = 5e6 per unit length, T = 540 R; nondimensionalised with
// rho_inf = 1, a_inf = 1, so U = 0.2 and mu = rho U L/Re = 4e-8 for L = 1.
SSTFreestreamReference flat_plate_reference() {
    SSTFreestreamReference reference;
    reference.density = 1.0;
    reference.velocity = 0.2;
    reference.sound_speed = 1.0;
    reference.molecular_viscosity = 0.2 / 5.0e6;
    reference.length = 1.0;
    return reference;
}
}  // namespace

// D3: TMR SST page guidance, U/L < omega < 10 U/L and 1e-5 U^2/Re_L < k < 0.1 U^2/Re_L, gives
// mu_t/mu = rho k/(omega mu) = k_factor/omega_factor.
TEST(SSTFreestreamTest, TmrGuidanceValuesAndRatio) {
    const auto reference = flat_plate_reference();
    const double re_l =
        reference.density * reference.velocity * reference.length / reference.molecular_viscosity;
    ASSERT_NEAR(re_l, 5.0e6, 1e-6);
    const auto values = sst_freestream_from_tmr_guidance(reference, 5.0, 5.0e-3);
    EXPECT_NEAR(values.omega, 5.0 * 0.2 / 1.0, 1e-15);
    EXPECT_NEAR(values.k, 5.0e-3 * 0.2 * 0.2 / re_l, 1e-22);
    EXPECT_NEAR(values.mu_t_over_mu, 1.0e-3, 1e-15);
    EXPECT_NEAR(values.mu_t_over_mu,
                reference.density * values.k / (values.omega * reference.molecular_viscosity),
                1e-15);
    EXPECT_TRUE(values.guidance.omega_in_range);
    EXPECT_TRUE(values.guidance.k_in_range);
    EXPECT_TRUE(values.guidance.mu_t_ratio_in_range);
    EXPECT_TRUE(values.guidance.all());

    const auto defaults = sst_freestream_from_tmr_guidance(reference);
    EXPECT_TRUE(defaults.guidance.all());

    EXPECT_THROW(static_cast<void>(sst_freestream_from_tmr_guidance(reference, 0.5, 5.0e-3)),
                 std::invalid_argument);
    EXPECT_THROW(static_cast<void>(sst_freestream_from_tmr_guidance(reference, 5.0, 1.0)),
                 std::invalid_argument);
}

// D3: per-case values are accepted even outside the page's range. TMR flat plate:
// k = 9e-9 a^2, omega = 1e-6 rho a^2/mu -> mu_t/mu = 0.009; that omega is outside U/L..10U/L.
TEST(SSTFreestreamTest, TmrFlatPlatePerCaseValues) {
    const auto reference = flat_plate_reference();
    const auto values = sst_tmr_flat_plate_freestream(reference);
    EXPECT_NEAR(values.k, 9.0e-9, 1e-24);
    EXPECT_NEAR(values.omega, 1.0e-6 / reference.molecular_viscosity, 1e-6);
    EXPECT_NEAR(values.mu_t_over_mu, 0.009, 1e-15);
    EXPECT_FALSE(values.guidance.omega_in_range);
    EXPECT_TRUE(values.guidance.mu_t_ratio_in_range);
    EXPECT_FALSE(values.guidance.all());

    const auto same = sst_freestream_from_values(reference, values.k, values.omega);
    EXPECT_DOUBLE_EQ(same.mu_t_over_mu, values.mu_t_over_mu);
    EXPECT_THROW(static_cast<void>(sst_freestream_from_values(reference, -1.0, 1.0)),
                 std::invalid_argument);
    EXPECT_THROW(static_cast<void>(sst_freestream_from_values(reference, 1.0, 0.0)),
                 std::invalid_argument);
}

// The helper's mu_t/mu matches the closure's own mu_t at the free-stream state (Omega = 0, so
// mu_t = rho a1 k / (a1 omega) = rho k/omega).
TEST(SSTFreestreamTest, RatioMatchesTheClosureEddyViscosity) {
    const auto reference = flat_plate_reference();
    const auto values = sst_tmr_flat_plate_freestream(reference);
    SSTFrozenMeanState state;
    state.density = reference.density;
    state.turbulent_kinetic_energy = values.k;
    state.specific_dissipation_rate = values.omega;
    state.molecular_viscosity = reference.molecular_viscosity;
    state.wall_distance = 1.0;
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);
    EXPECT_NEAR(evaluation.coefficients.turbulent_viscosity / reference.molecular_viscosity,
                values.mu_t_over_mu, 1e-12);
}
