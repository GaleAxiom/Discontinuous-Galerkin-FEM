#include <cmath>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>

#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {
SSTFrozenMeanState reference_state() {
    SSTFrozenMeanState state;
    state.density = 1.0;
    state.turbulent_kinetic_energy = 0.04;
    state.specific_dissipation_rate = 2.0;
    state.molecular_viscosity = 1.0e-3;
    state.wall_distance = 0.1;
    state.strain_rate = 4.0;
    state.vorticity = 3.0;
    state.grad_turbulent_kinetic_energy = Vec2{0.5, 0.0};
    state.grad_specific_dissipation_rate = Vec2{0.25, 0.0};
    return state;
}
}  // namespace

TEST(SSTFrozenMeanModelTest, EvaluatesFiniteBlendedCoefficientsAndSources) {
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(reference_state());

    EXPECT_GE(evaluation.coefficients.F1, 0.0);
    EXPECT_LE(evaluation.coefficients.F1, 1.0);
    EXPECT_GE(evaluation.coefficients.F2, 0.0);
    EXPECT_LE(evaluation.coefficients.F2, 1.0);
    EXPECT_GT(evaluation.coefficients.turbulent_viscosity, 0.0);
    EXPECT_GT(evaluation.coefficients.diffusion_k, 0.0);
    EXPECT_GT(evaluation.coefficients.diffusion_omega, 0.0);
    EXPECT_TRUE(std::isfinite(evaluation.sources.source_k()));
    EXPECT_TRUE(std::isfinite(evaluation.sources.source_omega()));
}

TEST(SSTFrozenMeanModelTest, ProductionLimiterBoundsKProduction) {
    auto state = reference_state();
    state.strain_rate = 1.0e6;
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);
    const double cap = 10.0 * SSTFrozenMeanModel::beta_star() * state.density *
                       state.turbulent_kinetic_energy * state.specific_dissipation_rate;
    EXPECT_NEAR(evaluation.sources.production_k, cap, 1e-14);
    EXPECT_GT(evaluation.production_k_raw, evaluation.sources.production_k);
}

TEST(SSTFrozenMeanModelTest, ZeroGradientsRemoveCrossDiffusion) {
    auto state = reference_state();
    state.grad_turbulent_kinetic_energy = Vec2{0.0, 0.0};
    state.grad_specific_dissipation_rate = Vec2{0.0, 0.0};
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);
    EXPECT_NEAR(evaluation.sources.cross_diffusion_omega, 0.0, 1e-14);
    EXPECT_GT(evaluation.sources.destruction_k, 0.0);
    EXPECT_GT(evaluation.sources.destruction_omega, 0.0);
}

TEST(SSTFrozenMeanModelTest, RejectsNonAdmissibleInputs) {
    auto state = reference_state();
    state.turbulent_kinetic_energy = 0.0;
    EXPECT_THROW(SSTFrozenMeanModel{}.evaluate(state), std::invalid_argument);

    state = reference_state();
    state.wall_distance = -1.0;
    EXPECT_THROW(SSTFrozenMeanModel{}.evaluate(state), std::invalid_argument);

    state = reference_state();
    state.strain_rate = -1.0;
    EXPECT_THROW(SSTFrozenMeanModel{}.evaluate(state), std::invalid_argument);

    state = reference_state();
    state.specific_dissipation_rate = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(SSTFrozenMeanModel{}.evaluate(state), std::invalid_argument);
}

// TMR SST (Menter 1994): gamma_{1,2} = beta_{1,2}/beta* - sigma_omega_{1,2} kappa^2/sqrt(beta*),
// computed, not the rounded 5/9 and 0.44 of other SST variants.
TEST(SSTFrozenMeanModelTest, TmrSstConstantsArePinned) {
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::beta_star(), 0.09);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::a1(), 0.31);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::sigma_k_inner(), 0.85);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::sigma_k_outer(), 1.0);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::sigma_omega_inner(), 0.5);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::sigma_omega_outer(), 0.856);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::beta_inner(), 0.075);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::beta_outer(), 0.0828);
    EXPECT_DOUBLE_EQ(SSTFrozenMeanModel::sigma_omega2(), 0.856);

    const double kappa = 0.41;
    const double gamma1 = 0.075 / 0.09 - 0.5 * kappa * kappa / std::sqrt(0.09);
    const double gamma2 = 0.0828 / 0.09 - 0.856 * kappa * kappa / std::sqrt(0.09);
    EXPECT_NEAR(SSTFrozenMeanModel::gamma_inner(), gamma1, 1e-14);
    EXPECT_NEAR(SSTFrozenMeanModel::gamma_outer(), gamma2, 1e-14);
    // Literal values from the TMR SST page (gamma1 ~ 0.5532, gamma2 ~ 0.44035).
    EXPECT_NEAR(SSTFrozenMeanModel::gamma_inner(), 0.5531666667, 1e-9);
    EXPECT_NEAR(SSTFrozenMeanModel::gamma_outer(), 0.4403546667, 1e-9);
}

TEST(SSTFrozenMeanModelTest, BlendedGammaUsesComputedInnerAndOuterValues) {
    // Near a wall (small d, large omega) F1 -> 1: gamma must be the computed gamma_1.
    auto state = reference_state();
    state.wall_distance = 1.0e-4;
    state.specific_dissipation_rate = 1.0e4;
    auto evaluation = SSTFrozenMeanModel{}.evaluate(state);
    ASSERT_NEAR(evaluation.coefficients.F1, 1.0, 1e-12);
    EXPECT_NEAR(evaluation.coefficients.gamma, 0.5531666667, 1e-9);

    // Far from walls with zero cross-diffusion and small k: F1 -> 0, gamma -> gamma_2.
    state = reference_state();
    state.wall_distance = 1.0e3;
    state.turbulent_kinetic_energy = 1.0e-6;
    state.grad_turbulent_kinetic_energy = Vec2{0.0, 0.0};
    evaluation = SSTFrozenMeanModel{}.evaluate(state);
    ASSERT_NEAR(evaluation.coefficients.F1, 0.0, 1e-12);
    EXPECT_NEAR(evaluation.coefficients.gamma, 0.4403546667, 1e-9);
}
