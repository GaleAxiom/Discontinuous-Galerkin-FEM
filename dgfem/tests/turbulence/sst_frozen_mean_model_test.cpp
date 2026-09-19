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
