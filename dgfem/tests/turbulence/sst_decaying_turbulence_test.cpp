/**
 * @file sst_decaying_turbulence_test.cpp
 * @brief Decaying homogeneous turbulence: coupled SST k/omega decay against the analytic ODE.
 *
 * Uniform periodic state with (u, v) = (0.3, 0.1): production, diffusion and cross diffusion
 * vanish, so omega(t) = omega0/(1 + beta omega0 t) and k(t) = k0 (1 + beta omega0 t)^(-beta* /
 * beta). Coarse (2x2 P1) mesh and short step ladders keep the test fast; the example
 * examples/turbulence/sst_decaying_turbulence.cpp runs the full-size study.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/diagnostics/sst_decaying_turbulence.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>

#include <algorithm>
#include <stdexcept>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

constexpr double kTFinal = 1.0;  // beta* omega0 t_final = 9
// Uniformity is preserved only to round-off: one step leaves ~1e-13 deviations (M^{-1}-amplified
// cancellation of O(1) volume and face terms), which then saturate near 4e-12 for the mean state
// and ~1e-12 relative for omega. An explicit instability (dt above the stability limit) grows
// them by orders of magnitude per step, so 1e-10 separates the two regimes cleanly.
constexpr double kUniformTolerance = 1.0e-10;

void reset_gmsh() {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
}

SSTDecayingTurbulenceParameters
parameters(double wall_distance, double expected_F1,
           SSTOmegaVariable variable = SSTOmegaVariable::RHO_OMEGA) {
    SSTDecayingTurbulenceParameters prm;
    prm.omega_variable = variable;
    prm.dx = 0.5;
    prm.order = 1;
    prm.k0 = 0.01;  // mu_t = 1e-4: keeps dt = 0.02 inside the explicit stability limit
    prm.wall_distance = wall_distance;
    prm.expected_F1 = expected_F1;
    return prm;
}

double max_mean_state_deviation(const std::vector<SSTDecaySample>& samples) {
    double worst = 0.0;
    for (const auto& s : samples) {
        worst = std::max({worst, s.rho_max_deviation, s.u_max_deviation, s.v_max_deviation,
                          s.p_max_deviation, std::abs(s.rho_mean_drift), std::abs(s.u_mean_drift),
                          std::abs(s.v_mean_drift), std::abs(s.p_mean_drift)});
    }
    return worst;
}

void expect_decay_matches(double wall_distance, double expected_F1,
                          SSTOmegaVariable variable = SSTOmegaVariable::RHO_OMEGA) {
    reset_gmsh();
    const SSTDecayingTurbulenceCase decay(parameters(wall_distance, expected_F1, variable));
    decay.solver().reset_step_control_stats();
    // dt = 0.02: beta omega0 dt <= 0.17. Measured SSPRK3 relative errors at this dt: final
    // ~2e-4 (k) / ~9e-5 (omega), run-wide peak ~4e-4 (the 64x-scaled dt = 0.005 example peak).
    // 1e-3 leaves ~2.5x margin while still rejecting a wrong coefficient (beta1 vs beta2 alone
    // changes k(t_final) by ~14%).
    const auto samples = decay.run(SSTDecayIntegrator::SSPRK3, kTFinal, 50, 5);
    for (const auto& s : samples) {
        EXPECT_NEAR(s.k_rel_error, 0.0, 1.0e-3) << "t = " << s.t;
        EXPECT_NEAR(s.omega_rel_error, 0.0, 1.0e-3) << "t = " << s.t;
        EXPECT_NEAR(s.F1_min, expected_F1, 1.0e-10) << "t = " << s.t;
        EXPECT_NEAR(s.F1_max, expected_F1, 1.0e-10) << "t = " << s.t;
        // Production is evaluated from round-off gradients (~1e-12). The exact TMR SST
        // production P = 2 mu_t S_ij S_ij - 2/3 mu_t div^2 - 2/3 rho k div (W3a) is LINEAR in
        // div u through its -2/3 rho k div term, so P ~ 1e-12 x (rho k omega) rather than the
        // ~1e-26 of the former quadratic-only 2 mu_t S^2; compare it with the destruction
        // beta* rho k omega (measured ratio ~1e-12).
        EXPECT_LT(s.production_k_max,
                  1.0e-10 * SSTFrozenMeanModel::beta_star() * s.k_mean * s.omega_mean)
            << "t = " << s.t;
        EXPECT_LT(s.k_max_deviation, kUniformTolerance * s.k_mean) << "t = " << s.t;
        EXPECT_LT(s.omega_max_deviation, kUniformTolerance * s.omega_mean) << "t = " << s.t;
    }
    EXPECT_LT(max_mean_state_deviation(samples), kUniformTolerance);
    // O4: the realizability limiter must stay inactive in this verification case (S = 0).
    EXPECT_EQ(decay.solver().step_control_stats().omega_realizability_clipped, 0);
    EXPECT_GT(decay.solver().step_control_stats().closure_evaluations, 0);
    std::printf("[decay d=%g %s] SSPRK3 final rel err k %.3e omega %.3e; point-implicit follows\n",
                wall_distance, sst_omega_variable_name(variable), samples.back().k_rel_error,
                samples.back().omega_rel_error);
    // The decay is strong, so the check is not trivially satisfied by a frozen state.
    EXPECT_LT(samples.back().k_mean, 0.1 * samples.front().k_mean);

    const auto implicit_samples =
        decay.run(SSTDecayIntegrator::PointImplicitSSPRK3, kTFinal, 50, 50);
    // Point-implicit SSPRK3 is first order (the 1/(1 - dt J) factor is an O(dt) perturbation of
    // every stage); measured final-time errors at dt = 0.02: k -1.8e-2/-3.2e-2, omega
    // +5.1e-2/+5.3e-2 (inner/outer), hence the 0.1 bound.
    EXPECT_NEAR(implicit_samples.back().k_rel_error, 0.0, 0.1);
    EXPECT_NEAR(implicit_samples.back().omega_rel_error, 0.0, 0.1);
    EXPECT_LT(max_mean_state_deviation(implicit_samples), kUniformTolerance);
    std::printf("[decay d=%g] point-implicit final rel err k %.3e omega %.3e; mean-state dev "
                "%.2e\n",
                wall_distance, implicit_samples.back().k_rel_error,
                implicit_samples.back().omega_rel_error, max_mean_state_deviation(samples));
}

}  // namespace

TEST(SSTDecayingTurbulenceTest, InnerBlendingMatchesAnalyticDecay) {
    expect_decay_matches(1.0e-3, 1.0);
}

TEST(SSTDecayingTurbulenceTest, OuterBlendingMatchesAnalyticDecay) {
    expect_decay_matches(1.0e3, 0.0);
}

namespace {

void expect_third_order(SSTOmegaVariable variable) {
    reset_gmsh();
    const SSTDecayingTurbulenceCase decay(parameters(1.0e3, 0.0, variable));
    std::vector<double> k_errors;
    std::vector<double> omega_errors;
    for (int n : {50, 100, 200}) {
        const auto samples = decay.run(SSTDecayIntegrator::SSPRK3, kTFinal, n, n);
        k_errors.push_back(std::abs(samples.back().k_rel_error));
        omega_errors.push_back(std::abs(samples.back().omega_rel_error));
    }
    for (size_t i = 1; i < k_errors.size(); ++i) {
        EXPECT_GT(std::log2(k_errors[i - 1] / k_errors[i]), 2.7);
        EXPECT_GT(std::log2(omega_errors[i - 1] / omega_errors[i]), 2.7);
        std::printf("[decay order %s] k %.3f omega %.3f (errors %.3e -> %.3e)\n",
                    sst_omega_variable_name(variable), std::log2(k_errors[i - 1] / k_errors[i]),
                    std::log2(omega_errors[i - 1] / omega_errors[i]), omega_errors[i - 1],
                    omega_errors[i]);
    }
}

}  // namespace

TEST(SSTDecayingTurbulenceTest, SSPRK3IsThirdOrderInTime) {
    expect_third_order(SSTOmegaVariable::RHO_OMEGA);
}

// T1 (spec L9): the same decay on the rho*log_omega path, d log_omega/dt = -beta omega_ref
// e^{log_omega}, with omega decoded as omega_ref e^{log_omega}; both blendings, SSPRK3 and the
// point-implicit path (L8 diagonal), realizability counter 0.
TEST(SSTDecayingTurbulenceTest, LogOmegaInnerBlendingMatchesAnalyticDecay) {
    expect_decay_matches(1.0e-3, 1.0, SSTOmegaVariable::RHO_LOG_OMEGA);
}

TEST(SSTDecayingTurbulenceTest, LogOmegaOuterBlendingMatchesAnalyticDecay) {
    expect_decay_matches(1.0e3, 0.0, SSTOmegaVariable::RHO_LOG_OMEGA);
}

TEST(SSTDecayingTurbulenceTest, LogOmegaSSPRK3IsThirdOrderInTime) {
    expect_third_order(SSTOmegaVariable::RHO_LOG_OMEGA);
}

// W5b item 5: the solver's stable-step estimate (SSTCoupledSolver::max_stable_dt, cfl = 0.8)
// never exceeds the measured explicit SSPRK3 limit, i.e. measured dt_crit / estimate >= 1
// (sst_stability_study, output/verification/sst_stability/after_w5b: min ratio over the 20
// (dx, p, k0) cases). Here: run 200 SSPRK3 steps AT the estimate from a 1e-10 relative
// perturbation of the uniform state (the study's stability test) and require that the
// perturbation neither grows past 100x nor is still growing at the end (dev(200) <= 2 dev(100)).
TEST(SSTDecayingTurbulenceTest, SolverStableStepEstimateIsStable) {
    reset_gmsh();
    struct Case {
        int order;
        double k0;
        double dx = 0.25;
    };
    // Returns true when the perturbation stays bounded over 200 steps at dt_factor * estimate.
    auto stable_at = [](const SSTDecayingTurbulenceCase& decay, double dt_factor) {
        const auto& prm = decay.parameters();
        SSTCoupledSolver::State state = decay.initial_state();
        const double speed = std::hypot(prm.velocity_x, prm.velocity_y);
        const std::vector<double> scales{prm.density,          prm.density * 0.3,
                                         prm.density * 0.1,    prm.pressure / (prm.gamma - 1.0),
                                         prm.density * prm.k0, prm.density};
        for (int e = 0; e < static_cast<int>(state.size()); ++e) {
            for (int i = 0; i < static_cast<int>(state[e].extent(0)); ++i) {
                for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                    state[e](i, v) +=
                        1.0e-10 * scales[v] * std::sin(12.9898 * e + 78.233 * i + 37.719 * v + 0.5);
                }
            }
        }
        auto deviation = [&](const SSTDecaySample& s) {
            return std::max({s.rho_max_deviation / prm.density, s.u_max_deviation / speed,
                             s.v_max_deviation / speed, s.p_max_deviation / prm.pressure,
                             s.k_max_deviation / s.k_mean, s.omega_max_deviation / s.omega_mean});
        };
        const double dt = dt_factor * decay.solver().max_stable_dt(decay.initial_state());
        const std::vector<double> dts(state.size(), dt);
        const double dev0 = deviation(decay.sample(state, 0.0));
        double dev_half = dev0;
        double dev = dev0;
        try {
            for (int step = 1; step <= 200; ++step) {
                state = decay.solver().advance(state, dts);
                dev = deviation(decay.sample(state, step * dt));
                if (!std::isfinite(dev) || dev > 100.0 * dev0) {
                    return false;
                }
                if (step == 100) {
                    dev_half = dev;
                }
            }
        } catch (const std::exception&) {
            return false;
        }
        return dev <= 2.0 * dev_half;
    };
    // The last case is the study's tightest one (dx = 0.125, p = 2, k0 = 1e-8: measured
    // dt_crit / estimate = 1.066).
    for (const Case c : {Case{1, 1.0e-8}, Case{1, 0.1}, Case{1, 1.0}, Case{1, 10.0}, Case{2, 0.1},
                         Case{2, 1.0}, Case{2, 1.0e-8, 0.125}}) {
        SSTDecayingTurbulenceParameters prm;
        prm.omega_variable = SSTOmegaVariable::RHO_LOG_OMEGA;
        prm.dx = c.dx;
        prm.order = c.order;
        prm.k0 = c.k0;
        const SSTDecayingTurbulenceCase decay(prm);
        EXPECT_TRUE(stable_at(decay, 1.0)) << "p=" << c.order << " k0=" << c.k0 << " dx=" << c.dx;
        // Control: the harness detects instability 1.6x above the estimate (measured
        // dt_crit / estimate is 1.07-1.44 over the study).
        EXPECT_FALSE(stable_at(decay, 1.6)) << "p=" << c.order << " k0=" << c.k0 << " dx=" << c.dx;
    }
}
