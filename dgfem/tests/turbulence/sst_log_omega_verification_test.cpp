/**
 * @file sst_log_omega_verification_test.cpp
 * @brief W4 spec L9: T4 near-wall exact solution (both O8 variants) and T3 log-omega vs
 *        rho*omega equivalence. The example sst_logomega_verification runs the full studies.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/diagnostics/sst_log_omega_verification.hpp>

#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

struct Ladder {
    std::vector<SSTNearWallResult> runs;
    [[nodiscard]] double rate(size_t i) const {  // between runs i-1 and i
        return std::log(runs[i - 1].l2_error_log_omega / runs[i].l2_error_log_omega) /
               std::log(runs[i - 1].h1 / runs[i].h1);
    }
};

Ladder near_wall_ladder(int order, bool force_F1_one, const std::vector<int>& cells,
                        SSTLogOmegaGradientSource source = SSTLogOmegaGradientSource::BR2_LIFTED) {
    Ladder ladder;
    for (int n : cells) {
        SSTNearWallParameters prm;
        prm.n_cells = n;
        prm.order = order;
        prm.force_F1_one = force_F1_one;
        prm.gradient_source = source;
        ladder.runs.push_back(run_sst_near_wall(prm));
        const auto& r = ladder.runs.back();
        std::printf("[T4 %s p=%d N=%2d %s] h1/y0 = %6.3f  L2(lw) = %.3e%s  wall deficit %.2e  "
                    "|R| %.1e -> %.1e (%d Newton)\n",
                    force_F1_one ? "F1=1 beta1" : "F1=0 beta2", order, n,
                    source == SSTLogOmegaGradientSource::BR2_LIFTED ? "BR2" : "broken", r.h1 / r.y0,
                    r.l2_error_log_omega,
                    ladder.runs.size() > 1
                        ? (" rate " + std::to_string(ladder.rate(ladder.runs.size() - 1))).c_str()
                        : "",
                    r.wall_trace_deficit, r.initial_residual, r.final_residual,
                    r.newton_iterations);
    }
    return ladder;
}

void expect_near_wall(bool force_F1_one) {
    for (const auto& [order, min_rate] : std::vector<std::pair<int, double>>{{1, 1.8}, {2, 2.7}}) {
        const Ladder ladder = near_wall_ladder(order, force_F1_one, {2, 4, 8, 16, 32, 64});
        for (const auto& r : ladder.runs) {
            EXPECT_TRUE(r.converged) << "p=" << order << " N=" << r.n_cells;
            // O8: literal F1 = 0 (k = 0 gives arg1 = 0) or the forced F1 = 1.
            EXPECT_EQ(r.F1_min, force_F1_one ? 1.0 : 0.0);
            EXPECT_EQ(r.F1_max, force_F1_one ? 1.0 : 0.0);
        }
        // h1 > y0 (N = 2, 4): the steep log profile is under-resolved; errors must still fall.
        EXPECT_GT(ladder.runs[0].h1, ladder.runs[0].y0);
        EXPECT_GT(ladder.runs[1].h1, ladder.runs[1].y0);
        EXPECT_LT(ladder.runs[1].l2_error_log_omega, ladder.runs[0].l2_error_log_omega);
        // h1 < y0: approaching p + 1 (the last pair, h1/y0 = 0.12 -> 0.06).
        EXPECT_LT(ladder.runs.back().h1, 0.1 * ladder.runs.back().y0);
        EXPECT_GT(ladder.rate(ladder.runs.size() - 1), min_rate) << "p=" << order;
        // The weakly imposed wall value converges to omega_wall (spec L6 deficit diagnostic).
        EXPECT_LT(std::abs(ladder.runs.back().wall_trace_deficit), 1e-3);
    }
}

}  // namespace

// T4, literal model: k = 0 -> F1 = 0 -> beta2, omega = 6 nu/(beta2 (y + y0)^2).
TEST(SSTLogOmegaVerificationTest, T4NearWallExactSolutionLiteralF1ZeroBeta2) {
    expect_near_wall(false);
}

// T4 with the O8 test hook F1 = 1 -> beta1, y0 = Delta_d1/sqrt(10) (the D6 wall value).
TEST(SSTLogOmegaVerificationTest, T4NearWallExactSolutionForcedF1OneBeta1) {
    expect_near_wall(true);
}

// O1 evidence: with the broken gradient in Gamma |grad lw|^2 the log path loses an order at
// p = 2 (rate -> 2, like an adjoint-inconsistent discretization), with the BR2-lifted gradient it
// recovers p + 1 (measured 2.83 at N = 32 -> 64, the rho*omega path gives 2.84 there).
TEST(SSTLogOmegaVerificationTest, O1BrokenGradientLosesAnOrderAtP2AndBR2RecoversIt) {
    const Ladder broken = near_wall_ladder(2, false, {32, 64}, SSTLogOmegaGradientSource::BROKEN);
    const Ladder lifted = near_wall_ladder(2, false, {32, 64});
    EXPECT_LT(broken.rate(1), 2.3);
    EXPECT_GT(lifted.rate(1), 2.7);
    EXPECT_LT(lifted.runs.back().l2_error_log_omega, 0.5 * broken.runs.back().l2_error_log_omega);
}

namespace {

std::vector<SSTEquivalenceResult> equivalence_ladder(SSTEquivalenceCase which, int order,
                                                     const std::vector<int>& cells) {
    std::vector<SSTEquivalenceResult> runs;
    for (int n : cells) {
        SSTEquivalenceParameters prm;
        prm.which = which;
        prm.order = order;
        prm.n_cells = n;
        runs.push_back(run_sst_equivalence(prm));
        const auto& r = runs.back();
        std::printf("[T3 %s p=%d N=%2d] steps %4d |w_log - w_rw| = %.3e |k_log - k_rw| = %.3e "
                    "err(log) = %.3e err(rho*omega) = %.3e realizability %lld\n",
                    which == SSTEquivalenceCase::FULL ? "full" : "advection-decay", order, n,
                    r.n_steps, r.omega_difference, r.k_difference, r.omega_error_log,
                    r.omega_error_rho_omega, static_cast<long long>(r.realizability_activations));
        EXPECT_EQ(r.realizability_activations, 0);
    }
    return runs;
}

double rate(double coarse, double fine) {
    return std::log2(coarse / fine);
}

}  // namespace

// T3, exact solution (k = 0, advection + omega decay): both paths converge to the exact solution
// at ~p + 1 and their difference decreases at ~p + 1 (the continuous problems are identical).
TEST(SSTLogOmegaVerificationTest, T3EquivalenceAdvectionDecayP1) {
    const auto runs = equivalence_ladder(SSTEquivalenceCase::ADVECTION_DECAY, 1, {4, 8, 16});
    // Measured (N 8 -> 16): difference 1.96, errors 1.94 (log) / 1.92 (rho*omega).
    EXPECT_GT(rate(runs[1].omega_difference, runs[2].omega_difference), 1.9);
    EXPECT_GT(rate(runs[1].omega_error_log, runs[2].omega_error_log), 1.85);
    EXPECT_GT(rate(runs[1].omega_error_rho_omega, runs[2].omega_error_rho_omega), 1.85);
}

TEST(SSTLogOmegaVerificationTest, T3EquivalenceAdvectionDecayP2) {
    const auto runs = equivalence_ladder(SSTEquivalenceCase::ADVECTION_DECAY, 2, {4, 8, 16});
    // Measured (N 8 -> 16): difference 3.15, errors 3.16 / 3.16.
    EXPECT_GT(rate(runs[1].omega_difference, runs[2].omega_difference), 3.0);
    EXPECT_GT(rate(runs[1].omega_error_log, runs[2].omega_error_log), 3.0);
    EXPECT_GT(rate(runs[1].omega_error_rho_omega, runs[2].omega_error_rho_omega), 3.0);
}

// T3, full transport (k, mu_t ~ 10 mu, diffusion, cross diffusion, Gamma |grad lw|^2 with BR2):
// no exact solution, the log-vs-rho*omega difference must decrease at ~p + 1.
TEST(SSTLogOmegaVerificationTest, T3EquivalenceFullTransportP1) {
    const auto runs = equivalence_ladder(SSTEquivalenceCase::FULL, 1, {4, 8, 16});
    // Measured: omega difference rates 1.78, 2.32; k difference 1.22, 2.06.
    EXPECT_GT(rate(runs[1].omega_difference, runs[2].omega_difference), 2.0);
    EXPECT_GT(rate(runs[1].k_difference, runs[2].k_difference), 1.9);
}

TEST(SSTLogOmegaVerificationTest, T3EquivalenceFullTransportP2) {
    const auto runs = equivalence_ladder(SSTEquivalenceCase::FULL, 2, {4, 8});
    // Measured (N 4 -> 8, pre-asymptotic): omega difference 2.91, k difference 3.42; the
    // example reaches N = 16 (see output/verification/sst_logomega/equivalence).
    EXPECT_GT(rate(runs[0].omega_difference, runs[1].omega_difference), 2.8);
    EXPECT_GT(rate(runs[0].k_difference, runs[1].k_difference), 2.8);
}
