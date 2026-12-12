#include <cmath>
#include <cstring>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>

#include <algorithm>
#include <array>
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
    const double cap = 20.0 * SSTFrozenMeanModel::beta_star() * state.density *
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
    state.turbulent_kinetic_energy = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(SSTFrozenMeanModel{}.evaluate(state), std::invalid_argument);

    state = reference_state();
    state.specific_dissipation_rate = 0.0;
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

namespace {
// Strain rate (sqrt(S_ij S_ij)) that makes the raw production P = 2 mu_t S_ij S_ij equal to
// ratio * beta* rho k omega for the given state (mu_t does not depend on the strain rate).
double strain_for_production_ratio(SSTFrozenMeanState state, double ratio) {
    state.strain_rate = 1.0;
    const double mu_t = SSTFrozenMeanModel{}.evaluate(state).coefficients.turbulent_viscosity;
    const double target = ratio * SSTFrozenMeanModel::beta_star() * state.density *
                          state.turbulent_kinetic_energy * state.specific_dissipation_rate;
    return std::sqrt(target / (2.0 * mu_t));
}
}  // namespace

// TMR SST: P_k = min(P, 20 beta* rho omega k). A production 15x the destruction is below the
// TMR cap (it was clipped by the SST-2003 factor 10).
TEST(SSTFrozenMeanModelTest, ProductionBelowTwentyBetaStarIsNotLimited) {
    auto state = reference_state();
    state.strain_rate = strain_for_production_ratio(state, 15.0);
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);
    const double destruction = SSTFrozenMeanModel::beta_star() * state.density *
                               state.turbulent_kinetic_energy * state.specific_dissipation_rate;
    ASSERT_NEAR(evaluation.production_k_raw / destruction, 15.0, 1e-10);
    EXPECT_DOUBLE_EQ(evaluation.sources.production_k, evaluation.production_k_raw);
}

TEST(SSTFrozenMeanModelTest, ProductionAboveTwentyBetaStarIsCappedInKEquation) {
    auto state = reference_state();
    state.strain_rate = strain_for_production_ratio(state, 25.0);
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);
    const double destruction = SSTFrozenMeanModel::beta_star() * state.density *
                               state.turbulent_kinetic_energy * state.specific_dissipation_rate;
    EXPECT_NEAR(evaluation.sources.production_k, 20.0 * destruction, 1e-14);
    EXPECT_NEAR(evaluation.production_k_raw, 25.0 * destruction, 1e-12);
}

// TMR SST: the omega production is (gamma/nu_t) P with the UNLIMITED P, also when the k
// production is capped.
TEST(SSTFrozenMeanModelTest, OmegaProductionUsesUnlimitedProduction) {
    for (double ratio : {5.0, 15.0, 25.0, 1.0e4}) {
        auto state = reference_state();
        state.strain_rate = strain_for_production_ratio(state, ratio);
        const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);
        const auto& c = evaluation.coefficients;
        const double expected =
            c.gamma * state.density / c.turbulent_viscosity * evaluation.production_k_raw;
        EXPECT_NEAR(evaluation.sources.production_omega, expected, 1e-12 * std::abs(expected))
            << "ratio " << ratio;
    }
}

// D1: exact TMR SST production P = tau_ij du_i/dx_j with
// tau_ij = mu_t (2 S_ij - 2/3 div u delta_ij) - 2/3 rho k delta_ij, i.e.
// P = 2 mu_t S_ij S_ij - 2/3 mu_t (div u)^2 - 2/3 rho k div u  (strain_rate = sqrt(S_ij S_ij)).
TEST(SSTFrozenMeanModelTest, SstProductionIncludesDilatationTerms) {
    const SSTFrozenMeanModel model;
    EXPECT_EQ(model.production_form(), SSTProductionForm::STRESS);
    EXPECT_STREQ(model.variant_name(), "SST");
    for (double divergence : {-0.7, 0.0, 0.7}) {
        auto state = reference_state();
        state.velocity_divergence = divergence;
        const auto evaluation = model.evaluate(state);
        const double mu_t = evaluation.coefficients.turbulent_viscosity;
        const double S = state.strain_rate;
        const double expected =
            2.0 * mu_t * S * S - 2.0 / 3.0 * mu_t * divergence * divergence -
            2.0 / 3.0 * state.density * state.turbulent_kinetic_energy * divergence;
        EXPECT_NEAR(evaluation.production_k_raw, expected, 1e-14) << "div u = " << divergence;
        EXPECT_NEAR(evaluation.sources.production_omega,
                    evaluation.coefficients.gamma * state.density / mu_t * expected,
                    1e-12 * std::abs(evaluation.sources.production_omega))
            << "div u = " << divergence;
    }
}

// D1: SST-Vm (the TMR flat-plate reference variant) uses P = mu_t Omega^2 and ignores the strain
// and dilatation; the limiter still caps it in the k equation only.
TEST(SSTFrozenMeanModelTest, SstVmUsesVorticityProduction) {
    const SSTFrozenMeanModel model(SSTProductionForm::VORTICITY);
    EXPECT_EQ(model.production_form(), SSTProductionForm::VORTICITY);
    EXPECT_STREQ(model.variant_name(), "SST-Vm");
    auto state = reference_state();
    state.velocity_divergence = 0.7;
    const auto evaluation = model.evaluate(state);
    const double mu_t = evaluation.coefficients.turbulent_viscosity;
    const double Omega = state.vorticity;
    EXPECT_NEAR(evaluation.production_k_raw, mu_t * Omega * Omega, 1e-14);
    EXPECT_NEAR(evaluation.sources.production_omega,
                evaluation.coefficients.gamma * state.density * Omega * Omega, 1e-12);

    state.vorticity = 1.0e3;
    const auto limited = model.evaluate(state);
    const double cap = 20.0 * SSTFrozenMeanModel::beta_star() * state.density *
                       state.turbulent_kinetic_energy * state.specific_dissipation_rate;
    EXPECT_GT(limited.production_k_raw, cap);
    EXPECT_NEAR(limited.sources.production_k, cap, 1e-14);
    EXPECT_NEAR(limited.sources.production_omega,
                limited.coefficients.gamma * state.density * 1.0e6, 1e-6);
}

// In pure 2D shear (S_ij S_ij = Omega^2/2, div u = 0) both production forms coincide.
TEST(SSTFrozenMeanModelTest, ProductionFormsAgreeInPureShear) {
    auto state = reference_state();
    state.vorticity = 3.0;
    state.strain_rate = 3.0 / std::sqrt(2.0);
    const auto sst = SSTFrozenMeanModel(SSTProductionForm::STRESS).evaluate(state);
    const auto vm = SSTFrozenMeanModel(SSTProductionForm::VORTICITY).evaluate(state);
    EXPECT_NEAR(sst.production_k_raw, vm.production_k_raw, 1e-14);
    EXPECT_NEAR(sst.sources.source_omega(), vm.sources.source_omega(), 1e-12);
    EXPECT_STREQ(sst_variant_name(SSTProductionForm::STRESS), "SST");
    EXPECT_STREQ(sst_variant_name(SSTProductionForm::VORTICITY), "SST-Vm");
}

// D7 (Bassi et al.): k_bar = max(k, 0) inside the closure (mu_t, every source, F1/F2, the
// limiter); a slightly negative k is accepted, never rejected, and the clip is counted.
TEST(SSTFrozenMeanModelTest, NegativeKIsClippedInsideTheClosureAndCounted) {
    const SSTFrozenMeanModel model;
    auto state = reference_state();
    state.velocity_divergence = 0.4;
    state.turbulent_kinetic_energy = -1.0e-6;
    SSTFrozenMeanEvaluation clipped;
    ASSERT_NO_THROW(clipped = model.evaluate(state));
    EXPECT_TRUE(clipped.k_clipped);
    EXPECT_EQ(clipped.coefficients.turbulent_viscosity, 0.0);
    EXPECT_EQ(clipped.sources.destruction_k, 0.0);
    EXPECT_EQ(clipped.production_k_raw, 0.0);
    EXPECT_EQ(clipped.sources.production_k, 0.0);
    EXPECT_TRUE(std::isfinite(clipped.coefficients.F1));
    EXPECT_TRUE(std::isfinite(clipped.coefficients.F2));
    EXPECT_TRUE(std::isfinite(clipped.sources.source_omega()));
    EXPECT_DOUBLE_EQ(clipped.coefficients.diffusion_k, state.molecular_viscosity);
    EXPECT_DOUBLE_EQ(clipped.coefficients.diffusion_omega, state.molecular_viscosity);

    // The omega production gamma rho P/mu_t has a finite k -> 0+ limit (k cancels); the clipped
    // state must give that limit, not 0/0.
    state.turbulent_kinetic_energy = 1.0e-14;
    const auto limit = model.evaluate(state);
    EXPECT_FALSE(limit.k_clipped);
    EXPECT_NEAR(clipped.sources.production_omega, limit.sources.production_omega,
                1e-8 * std::abs(limit.sources.production_omega));
    EXPECT_NEAR(clipped.sources.source_omega(), limit.sources.source_omega(),
                1e-8 * std::abs(limit.sources.source_omega()));

    const auto counts = model.activation_counts();
    EXPECT_EQ(counts.evaluations, 2);
    EXPECT_EQ(counts.k_clipped, 1);
    EXPECT_EQ(counts.production_limited, 0);
}

TEST(SSTFrozenMeanModelTest, CountsProductionLimiterActivationsAndResets) {
    const SSTFrozenMeanModel model;
    auto state = reference_state();
    state.strain_rate = strain_for_production_ratio(state, 25.0);
    const auto limited = model.evaluate(state);
    EXPECT_TRUE(limited.production_limited);
    state.strain_rate = strain_for_production_ratio(state, 5.0);
    EXPECT_FALSE(model.evaluate(state).production_limited);
    auto counts = model.activation_counts();
    EXPECT_EQ(counts.evaluations, 2);
    EXPECT_EQ(counts.production_limited, 1);
    EXPECT_EQ(counts.k_clipped, 0);

    // Copies share the counters (a solver copies its model into the transport operator).
    const SSTFrozenMeanModel copy = model;
    static_cast<void>(copy.evaluate(state));
    EXPECT_EQ(model.activation_counts().evaluations, 3);
    model.reset_activation_counts();
    counts = model.activation_counts();
    EXPECT_EQ(counts.evaluations, 0);
    EXPECT_EQ(counts.production_limited, 0);
}

// W14: the smoothed D7 clip equals the hard clip away from k = 0, stays positive and
// differentiable through k = 0, and still counts k < 0 activations.
TEST(SSTFrozenMeanModelTest, SmoothKClipMatchesHardClipAwayFromZeroAndIsDifferentiable) {
    SSTFrozenMeanModel hard;
    SSTFrozenMeanModel smooth;
    const double eps = 1.0e-6;
    smooth.set_k_clip_smoothing(eps);
    EXPECT_THROW(smooth.set_k_clip_smoothing(-1.0), std::invalid_argument);
    auto state = reference_state();
    state.velocity_divergence = 0.4;
    const double k_ref = state.turbulent_kinetic_energy;
    ASSERT_GT(k_ref, 1e4 * eps);
    const auto a = hard.evaluate(state);
    const auto b = smooth.evaluate(state);
    EXPECT_NEAR(b.coefficients.turbulent_viscosity, a.coefficients.turbulent_viscosity,
                1e-9 * std::abs(a.coefficients.turbulent_viscosity));
    EXPECT_NEAR(b.sources.source_k(), a.sources.source_k(), 1e-9 * std::abs(a.sources.source_k()));

    // Far below zero: effectively clipped to 0, still counted.
    state.turbulent_kinetic_energy = -1e3 * eps;
    const auto neg = smooth.evaluate(state);
    EXPECT_TRUE(neg.k_clipped);
    EXPECT_GE(neg.coefficients.turbulent_viscosity, 0.0);
    EXPECT_LT(neg.coefficients.turbulent_viscosity, 1e-6 * a.coefficients.turbulent_viscosity);

    // Through k = 0: mu_t(k) is continuous and its one-sided slopes agree (no kink).
    auto mu_t = [&](double k) {
        auto s = state;
        s.turbulent_kinetic_energy = k;
        return smooth.evaluate(s).coefficients.turbulent_viscosity;
    };
    const double h = 1e-3 * eps;
    const double left = (mu_t(0.0) - mu_t(-h)) / h;
    const double right = (mu_t(h) - mu_t(0.0)) / h;
    EXPECT_GT(mu_t(0.0), 0.0);
    EXPECT_NEAR(left, right, 1e-2 * std::abs(right));
}

// W14c: smoothing the closure max/min switches leaves the model unchanged away from the switches
// (relative change ~ delta^2), and makes mu_t differentiable across the mu_t-limiter switch.
TEST(SSTFrozenMeanModelTest, SwitchSmoothingIsExactAwayFromSwitchesAndSmoothAcrossThem) {
    SSTFrozenMeanModel exact;
    SSTFrozenMeanModel smooth;
    const double delta = 1.0e-3;
    smooth.set_switch_smoothing(delta);
    EXPECT_THROW(smooth.set_switch_smoothing(-1.0), std::invalid_argument);
    auto state = reference_state();
    state.velocity_divergence = 0.4;
    const auto a = exact.evaluate(state);
    const auto b = smooth.evaluate(state);
    EXPECT_NEAR(b.coefficients.turbulent_viscosity, a.coefficients.turbulent_viscosity,
                1e-3 * std::abs(a.coefficients.turbulent_viscosity));

    // Sweep the vorticity across the mu_t limiter switch Omega F2 = a1 omega: mu_t(Omega) must
    // have matching one-sided slopes everywhere with smoothing (no kink), not with the exact max.
    auto mu_t = [&](const SSTFrozenMeanModel& m, double vort) {
        auto s = state;
        s.vorticity = vort;
        return m.evaluate(s).coefficients.turbulent_viscosity;
    };
    const double omega = state.specific_dissipation_rate;
    const double F2 = exact.evaluate(state).coefficients.F2;
    const double switch_vort = 0.31 * omega / F2;
    const double h = 1e-6 * switch_vort;
    auto kink = [&](const SSTFrozenMeanModel& m) {
        const double left = (mu_t(m, switch_vort) - mu_t(m, switch_vort - h)) / h;
        const double right = (mu_t(m, switch_vort + h) - mu_t(m, switch_vort)) / h;
        return std::abs(left - right) / std::max(std::abs(left), std::abs(right) + 1e-300);
    };
    EXPECT_LT(kink(smooth), 1e-2);
    EXPECT_GT(kink(exact), 0.1);
}

// W14c fix: at the CD_kw floor (grad k . grad omega <= 0) arg1's CD branch is ~1e20, so the
// outer smooth min must return the inner branch to O(delta^2). Before the fix the min width was
// relative to the huge branch and the naive form cancelled, giving arg1 ~ -3e12 and F1 = 1
// instead of ~0.909.
TEST(SSTFrozenMeanModelTest, SwitchSmoothingKeepsF1AtTheCrossDiffusionFloor) {
    SSTFrozenMeanState state;
    state.density = 1.0;
    state.turbulent_kinetic_energy = 0.04;
    state.specific_dissipation_rate = 2.0;
    state.molecular_viscosity = 1.0e-3;
    state.wall_distance = 1.0;
    state.strain_rate = 4.0;
    state.vorticity = 3.0;
    state.grad_turbulent_kinetic_energy = Vec2{0.5, 0.0};
    state.grad_specific_dissipation_rate = Vec2{-0.25, 0.0};  // grad k . grad omega < 0

    SSTFrozenMeanModel exact;
    SSTFrozenMeanModel smooth;
    smooth.set_switch_smoothing(1.0e-3);
    const auto a = exact.evaluate(state);
    const auto b = smooth.evaluate(state);

    // The floor is active and F1 sits in its sensitive range (not saturated at 1).
    EXPECT_NE(a.switch_mask & 64u, 0u);
    EXPECT_DOUBLE_EQ(a.cross_diffusion_kw, 1.0e-20);
    const double omega = state.specific_dissipation_rate;
    const double d = state.wall_distance;
    const double arg1 = std::max(
        std::sqrt(state.turbulent_kinetic_energy) / (SSTFrozenMeanModel::beta_star() * omega * d),
        500.0 * state.molecular_viscosity / (state.density * d * d * omega));
    EXPECT_DOUBLE_EQ(a.coefficients.F1, std::tanh(std::pow(arg1, 4.0)));
    EXPECT_GT(a.coefficients.F1, 0.5);
    EXPECT_LT(a.coefficients.F1, 0.99);

    EXPECT_TRUE(std::isfinite(b.coefficients.F1));
    EXPECT_NEAR(b.coefficients.F1, a.coefficients.F1, 1e-6 * a.coefficients.F1);
}

// switch_smoothing = 0 (the default, exact TMR max/min) is bit-identical to a model that never
// had smoothing set, including after toggling it on and back off.
TEST(SSTFrozenMeanModelTest, ZeroSwitchSmoothingIsBitIdenticalToDefault) {
    SSTFrozenMeanModel reference;
    SSTFrozenMeanModel toggled;
    EXPECT_EQ(reference.switch_smoothing(), 0.0);
    toggled.set_switch_smoothing(1.0e-3);
    toggled.set_switch_smoothing(0.0);
    auto floor_state = reference_state();
    floor_state.grad_specific_dissipation_rate = Vec2{-0.25, 0.0};
    auto limited_state = reference_state();
    limited_state.strain_rate = 1.0e6;
    limited_state.vorticity = 1.0e3;
    for (const auto& state : {reference_state(), floor_state, limited_state}) {
        const auto a = reference.evaluate(state);
        const auto b = toggled.evaluate(state);
        EXPECT_EQ(a.coefficients.F1, b.coefficients.F1);
        EXPECT_EQ(a.coefficients.F2, b.coefficients.F2);
        EXPECT_EQ(a.coefficients.turbulent_viscosity, b.coefficients.turbulent_viscosity);
        EXPECT_EQ(a.coefficients.diffusion_k, b.coefficients.diffusion_k);
        EXPECT_EQ(a.coefficients.diffusion_omega, b.coefficients.diffusion_omega);
        EXPECT_EQ(a.sources.production_k, b.sources.production_k);
        EXPECT_EQ(a.sources.production_omega, b.sources.production_omega);
        EXPECT_EQ(a.sources.destruction_omega, b.sources.destruction_omega);
        EXPECT_EQ(a.sources.cross_diffusion_omega, b.sources.cross_diffusion_omega);
        EXPECT_EQ(a.switch_mask, b.switch_mask);
    }
}

// W52 sst.negative_k = sa_neg_style: k_plus(k) = s(k)^2, s = sqrt(delta) q(k/delta) on
// (0, delta) with q(t) = 5/2 t^2 - 3/2 t^3. Analytic C^1 check at both junctions:
//   k = 0:     s = q(0) = 0, ds/dk = q'(0)/sqrt(delta) = 0 (left: 0, 0);
//   k = delta: s = sqrt(delta) q(1) = sqrt(delta), ds/dk = q'(1)/sqrt(delta) = 1/(2 sqrt(delta))
//              = d sqrt(k)/dk at delta; k_plus = delta q(1)^2 = delta, dk_plus/dk = 2 q(1) q'(1)
//              = 1.
TEST(SSTFrozenMeanModelTest, SaNegKPlusIsC1AnalyticallyAndNumerically) {
    const auto q = [](double t) { return 2.5 * t * t - 1.5 * t * t * t; };
    const auto dq = [](double t) { return 5.0 * t - 4.5 * t * t; };
    EXPECT_EQ(q(0.0), 0.0);
    EXPECT_EQ(dq(0.0), 0.0);
    EXPECT_EQ(q(1.0), 1.0);
    EXPECT_EQ(dq(1.0), 0.5);                 // = d sqrt(t)/dt at t = 1
    EXPECT_EQ(2.0 * q(1.0) * dq(1.0), 1.0);  // dk_plus/dk at k = delta
    EXPECT_EQ(2.0 * q(0.0) * dq(0.0), 0.0);  // dk_plus/dk at k = 0

    const double delta = 9.0e-12;  // 1e-3 k_inf of the flat plate
    using M = SSTFrozenMeanModel;
    // Values at and around the junctions.
    EXPECT_EQ(M::smooth_k_plus(0.0, delta), 0.0);
    EXPECT_EQ(M::smooth_k_plus(-1.0, delta), 0.0);
    EXPECT_EQ(M::smooth_k_plus(delta, delta), delta);
    EXPECT_EQ(M::smooth_k_plus(3.0 * delta, delta), 3.0 * delta);  // exactly k above delta
    EXPECT_NEAR(M::smooth_k_plus(delta * (1.0 - 1e-12), delta), delta, 1e-11 * delta);
    EXPECT_NEAR(M::smooth_sqrt_k_plus(delta * (1.0 - 1e-12), delta), std::sqrt(delta),
                1e-11 * std::sqrt(delta));
    // One-sided slopes agree at both junctions (k_plus and s = sqrt(k_plus)).
    const double h = 1e-7 * delta;
    for (double k0 : {0.0, delta}) {
        const double left_k = (M::smooth_k_plus(k0, delta) - M::smooth_k_plus(k0 - h, delta)) / h;
        const double right_k = (M::smooth_k_plus(k0 + h, delta) - M::smooth_k_plus(k0, delta)) / h;
        EXPECT_NEAR(left_k, right_k, 1e-5) << "k0=" << k0;
        const double left_s =
            (M::smooth_sqrt_k_plus(k0, delta) - M::smooth_sqrt_k_plus(k0 - h, delta)) / h;
        const double right_s =
            (M::smooth_sqrt_k_plus(k0 + h, delta) - M::smooth_sqrt_k_plus(k0, delta)) / h;
        EXPECT_NEAR(left_s * std::sqrt(delta), right_s * std::sqrt(delta), 1e-5) << "k0=" << k0;
    }
    // Analytic derivative matches central differences; 0 <= k_plus <= k, monotone, and
    // |ds/dk| sqrt(delta) <= max q' = 25/18 (bounded, unlike d sqrt(k)/dk at 0).
    double previous = 0.0;
    for (int i = 1; i < 200; ++i) {
        const double k = delta * i / 200.0;
        const double hk = 1e-6 * delta;
        const double fd =
            (M::smooth_k_plus(k + hk, delta) - M::smooth_k_plus(k - hk, delta)) / (2.0 * hk);
        EXPECT_NEAR(M::smooth_k_plus_derivative(k, delta), fd, 1e-6) << "k/delta=" << k / delta;
        const double kp = M::smooth_k_plus(k, delta);
        EXPECT_GE(kp, previous);
        EXPECT_LE(kp, k * (1.0 + 1e-15));
        previous = kp;
        const double ds =
            (M::smooth_sqrt_k_plus(k + hk, delta) - M::smooth_sqrt_k_plus(k - hk, delta)) /
            (2.0 * hk);
        EXPECT_LE(ds * std::sqrt(delta), 25.0 / 18.0 + 1e-6);
    }
    EXPECT_EQ(M::smooth_k_plus_derivative(-delta, delta), 0.0);
    EXPECT_EQ(M::smooth_k_plus_derivative(2.0 * delta, delta), 1.0);
}

// W52: the option is validated and parsed; CLIP (the default) keeps the D7 k_bar derivative.
TEST(SSTFrozenMeanModelTest, NegativeKOptionParsingAndDefaults) {
    EXPECT_EQ(parse_sst_negative_k("clip"), SSTNegativeK::CLIP);
    EXPECT_EQ(parse_sst_negative_k("sa_neg_style"), SSTNegativeK::SA_NEG_STYLE);
    EXPECT_THROW(static_cast<void>(parse_sst_negative_k("neg")), std::invalid_argument);
    SSTFrozenMeanModel model;
    EXPECT_EQ(model.negative_k(), SSTNegativeK::CLIP);
    EXPECT_THROW(model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, 0.0), std::invalid_argument);
    EXPECT_THROW(model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, -1.0), std::invalid_argument);
    EXPECT_EQ(model.closure_k_derivative(1e-3), 1.0);
    EXPECT_EQ(model.closure_k_derivative(-1e-3), 0.0);
    model.set_k_clip_smoothing(1e-3);
    EXPECT_EQ(model.closure_k_derivative(0.0), 0.5);
    model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, 1e-2);
    EXPECT_EQ(model.closure_k_derivative(0.0), 0.0);
    EXPECT_EQ(model.closure_k_derivative(2e-2), 1.0);
}

namespace {
SSTLogOmegaState log_state(double k) {
    SSTLogOmegaState s;
    s.density = 1.1;
    s.turbulent_kinetic_energy = k;
    s.log_omega = std::log(50.0);
    s.omega_ref = 1.0;
    s.molecular_viscosity = 1.0e-3;
    s.wall_distance = 0.02;
    s.strain_xy = 1.5;
    s.vorticity = 3.0;
    s.grad_turbulent_kinetic_energy = Vec2{0.3, -0.2};
    s.grad_log_omega = Vec2{-1.0, 0.5};
    return s;
}
}  // namespace

// W52: for k >= k_delta, sa_neg_style is bit-identical to the default closure (both closures,
// both production forms); destruction included, since k_plus = k there.
TEST(SSTFrozenMeanModelTest, SaNegStyleIsBitIdenticalToClipForKAboveDelta) {
    for (SSTProductionForm form : {SSTProductionForm::STRESS, SSTProductionForm::VORTICITY}) {
        SSTFrozenMeanModel clip(form);
        SSTFrozenMeanModel neg(form);
        neg.set_negative_k(SSTNegativeK::SA_NEG_STYLE, 1e-4);
        for (double k : {1e-4, 2e-4, 0.04, 3.0}) {
            auto state = reference_state();
            state.velocity_divergence = 0.3;
            state.turbulent_kinetic_energy = k;
            const auto a = clip.evaluate(state);
            const auto b = neg.evaluate(state);
            EXPECT_EQ(a.coefficients.F1, b.coefficients.F1);
            EXPECT_EQ(a.coefficients.F2, b.coefficients.F2);
            EXPECT_EQ(a.coefficients.turbulent_viscosity, b.coefficients.turbulent_viscosity);
            EXPECT_EQ(a.sources.production_k, b.sources.production_k);
            EXPECT_EQ(a.sources.destruction_k, b.sources.destruction_k);
            EXPECT_EQ(a.sources.source_omega(), b.sources.source_omega());
            const auto la = clip.evaluate_log_omega(log_state(k));
            const auto lb = neg.evaluate_log_omega(log_state(k));
            EXPECT_EQ(la.sources.total(), lb.sources.total());
            EXPECT_EQ(la.closure.sources.source_k(), lb.closure.sources.source_k());
            EXPECT_EQ(la.closure.coefficients.diffusion_k, lb.closure.coefficients.diffusion_k);
        }
    }
}

// W52: k < 0 with sa_neg_style: P = 0, mu_t = 0 (diffusion_k = mu > 0), destruction linear in
// the raw k and restoring (source_k = -beta* rho omega k > 0), omega production independent of k.
TEST(SSTFrozenMeanModelTest, SaNegStyleNegativeKIsLinearAndRestoring) {
    SSTFrozenMeanModel model(SSTProductionForm::VORTICITY);
    const double delta = 1e-6;
    model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, delta);
    for (double k : {-1e-9, -1e-6, -0.04}) {
        const auto e = model.evaluate_log_omega(log_state(k));
        const double rho = 1.1;
        EXPECT_TRUE(e.closure.k_clipped);
        EXPECT_EQ(e.closure.k_closure, 0.0);
        EXPECT_EQ(e.closure.coefficients.turbulent_viscosity, 0.0);
        EXPECT_EQ(e.closure.coefficients.diffusion_k, 1.0e-3);
        EXPECT_EQ(e.closure.sources.production_k, 0.0);
        EXPECT_DOUBLE_EQ(e.closure.sources.destruction_k,
                         SSTFrozenMeanModel::beta_star() * rho * k * e.omega_r);
        EXPECT_GT(e.closure.sources.source_k(), 0.0);
        // Omega production gamma rho Omega^2: no k (only gamma(F1) could vary; F1 = 1 here).
        const auto pos = model.evaluate_log_omega(log_state(1e-6 * delta));
        EXPECT_DOUBLE_EQ(e.closure.sources.production_omega / e.closure.coefficients.gamma,
                         pos.closure.sources.production_omega / pos.closure.coefficients.gamma);
    }
    // Linear: source_k(2k) = 2 source_k(k) for k < 0.
    const double s1 = model.evaluate_log_omega(log_state(-1e-5)).closure.sources.source_k();
    const double s2 = model.evaluate_log_omega(log_state(-2e-5)).closure.sources.source_k();
    EXPECT_NEAR(s2, 2.0 * s1, 1e-14 * std::abs(s2));
    // The default CLIP closure instead has zero destruction for k < 0 (no restoring force).
    const SSTFrozenMeanModel clip(SSTProductionForm::VORTICITY);
    EXPECT_EQ(clip.evaluate_log_omega(log_state(-1e-5)).closure.sources.source_k(), 0.0);
}

// W52: the full closure (mu_t, source_k, F1, the log-omega source) is C^1 through k = 0 and
// k = k_delta with sa_neg_style: one-sided difference quotients agree.
TEST(SSTFrozenMeanModelTest, SaNegStyleClosureIsC1ThroughZeroAndDelta) {
    SSTFrozenMeanModel model(SSTProductionForm::VORTICITY);
    const double delta = 1e-4;
    model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, delta);
    const auto eval = [&](double k) { return model.evaluate_log_omega(log_state(k)); };
    const std::array<double (*)(const SSTLogOmegaEvaluation&), 4> quantities = {
        [](const SSTLogOmegaEvaluation& e) { return e.closure.coefficients.turbulent_viscosity; },
        [](const SSTLogOmegaEvaluation& e) { return e.closure.sources.source_k(); },
        [](const SSTLogOmegaEvaluation& e) { return e.closure.coefficients.F1; },
        [](const SSTLogOmegaEvaluation& e) { return e.sources.total(); }};
    const double h = 1e-6 * delta;
    for (double k0 : {0.0, delta}) {
        for (std::size_t i = 0; i < quantities.size(); ++i) {
            const auto f = quantities[i];
            const double f0 = f(eval(k0));
            const double left = (f0 - f(eval(k0 - h))) / h;
            const double right = (f(eval(k0 + h)) - f0) / h;
            const double scale = std::max({std::abs(left), std::abs(right), 1e-12});
            EXPECT_NEAR(left, right, 1e-4 * scale) << "k0=" << k0 << " quantity " << i;
        }
    }
}

// W52: arg1's CD branch uses the floored k_cd (C^1, >= delta/2, = k for k >= delta), so a
// near-wall k <= 0 point keeps F1 = 1 (inner coefficients) instead of the k_plus == 0 artefact
// F1 = 0; the analytic C^1 conditions r(0) = 1/2, r'(0) = 0, r(1) = 1, r'(1) = 1 hold.
TEST(SSTFrozenMeanModelTest, SaNegStyleCrossDiffusionFloorKeepsWallF1) {
    using M = SSTFrozenMeanModel;
    const auto r = [](double t) { return 0.5 * (1.0 + t * t); };
    EXPECT_EQ(r(0.0), 0.5);
    EXPECT_EQ(r(1.0), 1.0);  // r'(t) = t: r'(0) = 0, r'(1) = 1
    const double delta = 9.0e-12;
    EXPECT_EQ(M::smooth_k_cd(-1.0, delta), 0.5 * delta);
    EXPECT_EQ(M::smooth_k_cd(0.0, delta), 0.5 * delta);
    EXPECT_EQ(M::smooth_k_cd(delta, delta), delta);
    EXPECT_EQ(M::smooth_k_cd(5.0 * delta, delta), 5.0 * delta);
    const double h = 1e-7 * delta;
    for (double k0 : {0.0, delta}) {
        const double left = (M::smooth_k_cd(k0, delta) - M::smooth_k_cd(k0 - h, delta)) / h;
        const double right = (M::smooth_k_cd(k0 + h, delta) - M::smooth_k_cd(k0, delta)) / h;
        EXPECT_NEAR(left, right, 1e-5) << "k0=" << k0;
    }
    for (int i = 0; i <= 100; ++i) {
        const double k = delta * (i / 50.0 - 0.5);
        EXPECT_GE(M::smooth_k_cd(k, delta), std::max(k, 0.5 * delta));
    }

    // Near-wall point of the flat plate (nondimensional): d = 1e-6, mu = 4e-8, omega = 1e6,
    // grad k . grad ln(omega) < 0 (CD_kw at its 1e-20 floor), k < 0.
    SSTLogOmegaState s;
    s.density = 1.0;
    s.turbulent_kinetic_energy = -1e-9;
    s.log_omega = std::log(1e6);
    s.omega_ref = 1.0;
    s.molecular_viscosity = 4e-8;
    s.wall_distance = 1e-6;
    s.strain_xy = 1e3;
    s.vorticity = 2e3;
    s.grad_turbulent_kinetic_energy = Vec2{0.0, 1e-3};
    s.grad_log_omega = Vec2{0.0, -1e5};
    SSTFrozenMeanModel neg(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::OFF);
    neg.set_negative_k(SSTNegativeK::SA_NEG_STYLE, delta);
    const SSTFrozenMeanModel hard(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::OFF);
    for (double k : {-1e-6, -1e-9, 0.0, 0.5 * delta, delta, 1e-10}) {
        s.turbulent_kinetic_energy = k;
        EXPECT_NEAR(neg.evaluate_log_omega(s).closure.coefficients.F1, 1.0, 1e-12) << "k=" << k;
    }
    // The hard clip (k_bar = 0) shows the artefact this floor removes.
    s.turbulent_kinetic_energy = -1e-9;
    EXPECT_EQ(hard.evaluate_log_omega(s).closure.coefficients.F1, 0.0);
}

// W52: F1 of sa_neg_style near k = 0 with an ORDINARY positive CD_kw (the floored k_cd does not
// pin F1 to 1 there, unlike the CD_kw = 1e-20 floor case above): F1 is continuous through k = 0
// and k = k_delta, finite and in [0, 1], and constant for k <= 0, equal to
// tanh(min(500 nu/(d^2 omega), 4 rho sigma_w2 (delta/2)/(CD_kw d^2))^4).
TEST(SSTFrozenMeanModelTest, SaNegStyleF1NearZeroKWithOrdinaryCrossDiffusion) {
    const double delta = 1.0e-6;
    SSTFrozenMeanModel model(SSTProductionForm::VORTICITY);
    model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, delta);
    auto state = [](double k) {
        SSTLogOmegaState s = log_state(k);
        s.grad_log_omega = Vec2{1.0, 0.5};  // grad k . grad omega > 0: CD_kw well above 1e-20
        return s;
    };
    const auto f1 = [&](double k) { return model.evaluate_log_omega(state(k)).closure; };
    const auto at_zero = f1(0.0);
    ASSERT_GT(at_zero.cross_diffusion_kw, 1.0e-3);
    const double rho = 1.1;
    const double d = 0.02;
    const double omega = 50.0;
    const double nu = 1.0e-3 / rho;
    const double visc = 500.0 * nu / (d * d * omega);
    const double branch = 4.0 * rho * SSTFrozenMeanModel::sigma_omega2() * (0.5 * delta) /
                          (at_zero.cross_diffusion_kw * d * d);
    const double expected = std::tanh(std::pow(std::min(visc, branch), 4.0));
    EXPECT_NEAR(at_zero.coefficients.F1, expected, 1e-14);
    EXPECT_LT(at_zero.coefficients.F1, 0.5);  // not pinned to 1 (small delta, CD_kw > 0)
    for (double k : {-1.0, -1e-3, -delta, -1e-12}) {
        EXPECT_EQ(f1(k).coefficients.F1, at_zero.coefficients.F1) << "k=" << k;
    }
    // Sweep: bounds, no NaN, no jumps.
    double previous = at_zero.coefficients.F1;
    double max_jump = 0.0;
    const int n_steps = 5000;
    for (int i = -50; i <= n_steps; ++i) {
        const double k = 0.1 * delta * i;
        const double value = f1(k).coefficients.F1;
        ASSERT_TRUE(std::isfinite(value)) << "k=" << k;
        EXPECT_GE(value, 0.0);
        EXPECT_LE(value, 1.0);
        max_jump = std::max(max_jump, std::abs(value - previous));
        previous = value;
    }
    EXPECT_LT(max_jump, 0.05);
    EXPECT_GT(previous, 0.9);  // the large-k end (k = 500 delta) is back to F1 -> 1
    const double h = 1e-9 * delta;
    for (double k0 : {0.0, delta}) {
        EXPECT_NEAR(f1(k0 - h).coefficients.F1, f1(k0 + h).coefficients.F1, 1e-8) << "k0=" << k0;
    }
}

TEST(SSTFrozenMeanModelTest, EvaluateFaceCoefficientsMatchesFullEvaluationBitwise) {
    for (SSTNegativeK neg_mode : {SSTNegativeK::CLIP, SSTNegativeK::SA_NEG_STYLE}) {
        for (SSTRealizabilityLimiter real_mode :
             {SSTRealizabilityLimiter::ON, SSTRealizabilityLimiter::OFF}) {
            for (double sw : {0.0, 1.0e-3}) {
                SSTFrozenMeanModel model(SSTProductionForm::VORTICITY);
                model.set_realizability(real_mode);
                model.set_switch_smoothing(sw);
                if (neg_mode == SSTNegativeK::SA_NEG_STYLE) {
                    model.set_negative_k(neg_mode, 1.0e-4);
                }
                for (double k_val : {-2.0e-4, 5.0e-5, 0.02}) {
                    SSTLogOmegaState ls;
                    ls.density = 1.15;
                    ls.turbulent_kinetic_energy = k_val;
                    ls.log_omega = 3.2;
                    ls.omega_ref = 1.5;
                    ls.molecular_viscosity = 1.0e-4;
                    ls.wall_distance = 0.015;
                    ls.strain_xx = 12.0;
                    ls.strain_yy = -10.0;
                    ls.strain_xy = 45.0;
                    ls.vorticity = 90.0;
                    ls.grad_turbulent_kinetic_energy = {0.3, -1.2};
                    ls.grad_log_omega = {-2.5, 4.1};

                    const auto full_log = model.evaluate_log_omega(ls);
                    const auto face_log = model.evaluate_face_coefficients_log_omega(
                        ls.density, ls.turbulent_kinetic_energy, ls.log_omega, ls.omega_ref,
                        ls.molecular_viscosity, ls.wall_distance, ls.strain_xx, ls.strain_yy,
                        ls.strain_xy, ls.vorticity, ls.grad_turbulent_kinetic_energy,
                        ls.grad_log_omega);
                    EXPECT_EQ(std::memcmp(&face_log.omega, &full_log.omega, sizeof(double)), 0);
                    EXPECT_EQ(std::memcmp(&face_log.omega_r, &full_log.omega_r, sizeof(double)), 0);
                    EXPECT_EQ(std::memcmp(&face_log.turbulent_viscosity,
                                          &full_log.closure.coefficients.turbulent_viscosity,
                                          sizeof(double)),
                              0);
                    EXPECT_EQ(std::memcmp(&face_log.diffusion_k,
                                          &full_log.closure.coefficients.diffusion_k,
                                          sizeof(double)),
                              0);
                    EXPECT_EQ(std::memcmp(&face_log.diffusion_omega,
                                          &full_log.closure.coefficients.diffusion_omega,
                                          sizeof(double)),
                              0);

                    SSTFrozenMeanState fs;
                    fs.density = ls.density;
                    fs.turbulent_kinetic_energy = k_val;
                    fs.specific_dissipation_rate = full_log.omega;
                    fs.molecular_viscosity = ls.molecular_viscosity;
                    fs.wall_distance = ls.wall_distance;
                    fs.strain_rate = 50.0;
                    fs.vorticity = ls.vorticity;
                    fs.velocity_divergence = 2.0;
                    fs.grad_turbulent_kinetic_energy = ls.grad_turbulent_kinetic_energy;
                    fs.grad_specific_dissipation_rate = {15.0, -30.0};
                    const auto full = model.evaluate(fs);
                    const auto face = model.evaluate_face_coefficients(
                        fs.density, fs.turbulent_kinetic_energy, fs.specific_dissipation_rate,
                        fs.molecular_viscosity, fs.wall_distance, fs.vorticity,
                        fs.grad_turbulent_kinetic_energy, fs.grad_specific_dissipation_rate);
                    EXPECT_EQ(std::memcmp(&face.turbulent_viscosity,
                                          &full.coefficients.turbulent_viscosity, sizeof(double)),
                              0);
                    EXPECT_EQ(std::memcmp(&face.diffusion_k, &full.coefficients.diffusion_k,
                                          sizeof(double)),
                              0);
                    EXPECT_EQ(std::memcmp(&face.diffusion_omega, &full.coefficients.diffusion_omega,
                                          sizeof(double)),
                              0);
                }
            }
        }
    }
}
