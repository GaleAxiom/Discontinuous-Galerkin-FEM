/**
 * @file sa_variants_test.cpp
 * @brief SA-comp variant of the SA-neg model (NASA TMR spalart.html,
 *        section "SA-comp").
 */

#include <cmath>
#include <dgfem/turbulence/sa_neg_model.hpp>

#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

SANegPointInput base_input(double vel_grad_sq, double a2) {
    SANegPointInput in{1.2, 3.0e-4, 1.8e-5, 250.0, 0.01, {0.1, -0.2}, {0.05, 0.3}};
    in.velocity_gradient_sq = vel_grad_sq;
    in.sound_speed_sq = a2;
    return in;
}

SANegModel comp_model() {
    SANegVariants v;
    v.compressibility_correction = true;
    return SANegModel(SANegConstants{}, false, v);
}

TEST(SAVariants, DefaultsAreOff) {
    const SANegModel model;
    EXPECT_FALSE(model.variants().compressibility_correction);
    EXPECT_DOUBLE_EQ(model.constants().c5, 3.5);
    // Off: velocity-gradient / sound-speed inputs are ignored (bit-identical output).
    const auto a = model.evaluate(base_input(0.0, 0.0));
    const auto b = model.evaluate(base_input(1.0e6, 1.0));
    EXPECT_EQ(a.source, b.source);
    EXPECT_EQ(a.destruction, b.destruction);
    EXPECT_EQ(b.compressibility_destruction, 0.0);
}

TEST(SAVariants, CompZeroForUniformFlow) {
    const auto off = SANegModel{}.evaluate(base_input(0.0, 340.0 * 340.0));
    const auto on = comp_model().evaluate(base_input(0.0, 340.0 * 340.0));
    EXPECT_EQ(on.compressibility_destruction, 0.0);
    EXPECT_DOUBLE_EQ(on.source, off.source);
    EXPECT_DOUBLE_EQ(on.destruction, off.destruction);
}

TEST(SAVariants, CompMatchesHandFormula) {
    const double grad_sq = 4.0e4, a2 = 300.0 * 300.0;
    const auto in = base_input(grad_sq, a2);
    const auto off = SANegModel{}.evaluate(in);
    const auto on = comp_model().evaluate(in);
    const double expected = 3.5 * in.rho * in.nu_tilde * in.nu_tilde * grad_sq / a2;
    EXPECT_NEAR(on.compressibility_destruction, expected, 1e-14 * std::abs(expected));
    EXPECT_NEAR(off.source - on.source, expected, 1e-12 * std::abs(off.source) + 1e-20);
    EXPECT_NEAR(on.destruction - off.destruction, expected,
                1e-12 * std::abs(off.destruction) + 1e-20);
    EXPECT_DOUBLE_EQ(on.production, off.production);
    EXPECT_DOUBLE_EQ(on.mu_t, off.mu_t);
}

TEST(SAVariants, CompRequiresPositiveSoundSpeed) {
    EXPECT_THROW((void)comp_model().evaluate(base_input(1.0, 0.0)), std::invalid_argument);
}
