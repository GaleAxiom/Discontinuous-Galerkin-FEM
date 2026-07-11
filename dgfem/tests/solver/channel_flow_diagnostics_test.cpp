/**
 * @file channel_flow_diagnostics_test.cpp
 * @brief Unit tests for the channel-flow validation diagnostics (Phase 2 of the turbulence-
 * validation-methodology plan). Pure-math tests with synthetic data -- no DGMesh/solver -- except
 * for compute_total_stress_linearity, which needs a NavierStokesWeakFormulation instance for its
 * mu_t hook (a plain NavierStokesWeakFormulation can be constructed with no mesh at all, mu_t
 * defaults to 0), and extract_channel_profile's own dedicated test below, which needs a real
 * DGMesh/solve to exercise its DG-gradient reconstruction (ChannelProfilePoint::dudy).
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/channel_flow_diagnostics.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/solver/dns_reference_data.hpp>
#include <dgfem/weak_forms/k_omega_sst_weak_formulation.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>
#include <dgfem/weak_forms/spalart_allmaras_weak_formulation.hpp>

#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;
using namespace testing;

namespace {

std::vector<ChannelProfilePoint> make_laminar_profile(double force_x, double mu, double height,
                                                      int n_points) {
    std::vector<ChannelProfilePoint> profile;
    for (int i = 0; i < n_points; ++i) {
        double y = height * (i + 0.5) / n_points;  // cell-centered, matches DG centroid sampling
        ChannelProfilePoint pt;
        pt.elem_id = i;
        pt.y = y;
        pt.rho = 1.0;
        pt.u = force_x / (2.0 * mu) * y * (height - y);
        pt.dudy = force_x / (2.0 * mu) * (height - 2.0 * y);  // exact derivative of the parabola
        pt.k = 0.0;
        pt.omega = 0.0;
        profile.push_back(pt);
    }
    return profile;
}

}  // namespace

// --- extract_channel_profile's DG-gradient reconstruction (ChannelProfilePoint::dudy) ---

TEST(ChannelFlowDiagnosticsTest, ExtractChannelProfileRecoversExactDGGradientForLinearField) {
    // u(y) = y exactly (rho=1 everywhere, so rho*u = y): an order-1 basis represents this
    // exactly, and project_initial_condition is a genuine L2/Galerkin projection -- so the
    // projected field IS this function to floating-point precision, not an approximation of it.
    // The DG solution's own reconstructed gradient must therefore recover du/dy = 1 exactly,
    // unlike the old cross-cell finite difference (which would have had real, nonzero O(h^2)
    // truncation error even on this simple a field, since h here -- the two triangles' vertical
    // extent -- is not infinitesimal).
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1);
    mesh->initialize_dg_space(space, 4);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(1.4, 1.0e-3, 0.72, 1.0);
    NavierStokesDGSolver solver(mesh, weak_form);

    auto ic = [](const Vec2& x) -> DynVec { return DynVec{1.0, x[1], 0.0, 1.0}; };
    // max_steps=0: solve_to_steady_state saves the projected IC as its very first frame (before
    // any time stepping), so frame 0 is exactly project_initial_condition's untouched output --
    // the only public way to reach that projection (project_initial_condition/flatten_frames are
    // both protected/private on CompressibleDGSolverBase).
    auto frames = solver.solve_to_steady_state(ic, /*max_steps=*/0, /*residual_tol=*/0.0,
                                               /*save_every=*/1, /*target_cfl=*/0.5);
    ASSERT_FALSE(frames.empty());
    DView2 sol = frames[0];

    auto profile = extract_channel_profile(mesh, sol, 4);
    ASSERT_EQ(profile.size(), 2u);
    for (const auto& p : profile) {
        EXPECT_NEAR(p.dudy, 1.0, 1e-9);
    }
}

// --- classify_residual_decay ---

TEST(ChannelFlowDiagnosticsTest, ClassifiesExactExponentialDecayAsExponential) {
    std::vector<double> history;
    for (int step = 1; step <= 200; ++step) {
        history.push_back(1.0 * std::exp(-0.05 * step));
    }
    auto result = classify_residual_decay(history);
    EXPECT_EQ(result.decay_class, ResidualDecayClass::Exponential);
    EXPECT_GT(result.r2_exponential_fit, 0.999);
    EXPECT_LT(result.exponential_slope, 0.0);
}

TEST(ChannelFlowDiagnosticsTest, ClassifiesExactPowerLawDecayAsPowerLaw) {
    std::vector<double> history;
    for (int step = 1; step <= 200; ++step) {
        history.push_back(100.0 * std::pow(static_cast<double>(step), -0.6));
    }
    auto result = classify_residual_decay(history);
    EXPECT_EQ(result.decay_class, ResidualDecayClass::PowerLaw);
    EXPECT_GT(result.r2_power_law_fit, 0.999);
    EXPECT_LT(result.power_law_slope, 0.0);
}

TEST(ChannelFlowDiagnosticsTest, ClassifiesFlatNoisyPlateauAsStalled) {
    std::vector<double> history;
    // Deterministic pseudo-noise (no std::rand -- keep the test reproducible) around a flat mean.
    for (int step = 1; step <= 200; ++step) {
        double noise = 0.01 * std::sin(0.7 * step) + 0.005 * std::sin(3.3 * step + 1.0);
        history.push_back(1.0 + noise);
    }
    auto result = classify_residual_decay(history);
    EXPECT_EQ(result.decay_class, ResidualDecayClass::Stalled);
}

TEST(ChannelFlowDiagnosticsTest, ClassifiesTooFewPointsAsInsufficientData) {
    std::vector<double> history{1.0, 0.5};
    auto result = classify_residual_decay(history);
    EXPECT_EQ(result.decay_class, ResidualDecayClass::InsufficientData);
}

TEST(ChannelFlowDiagnosticsTest, IgnoresNonPositiveResidualsWithoutCrashing) {
    std::vector<double> history{1.0, 0.5, 0.0, -0.1, 0.25, 0.125, 0.0625, 0.03125, 0.015625};
    ResidualDecayClassification result;
    EXPECT_NO_THROW({ result = classify_residual_decay(history); });
    (void)result;
}

// --- compute_total_stress_linearity ---

TEST(ChannelFlowDiagnosticsTest, RecoversExactLinearityForAnalyticLaminarProfile) {
    constexpr double force_x = 0.0012;
    constexpr double mu = 1.0e-3;
    constexpr double height = 1.0;
    constexpr double delta = height / 2.0;
    const double tau_wall = force_x * delta;

    auto profile = make_laminar_profile(force_x, mu, height, 80);
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(1.4, mu, 0.72, 1.0);

    auto result = compute_total_stress_linearity(profile, weak_form, tau_wall, delta);
    EXPECT_GT(result.n_points_checked, 0);
    // dudy is now the exact analytic derivative (see make_laminar_profile), not a finite
    // difference -- the discrete linearity check should recover the exact parabola to
    // floating-point precision.
    EXPECT_LT(result.max_rel_deviation, 1e-10);
}

TEST(ChannelFlowDiagnosticsTest, DetectsAPerturbedNonLinearStressProfile) {
    constexpr double force_x = 0.0012;
    constexpr double mu = 1.0e-3;
    constexpr double height = 1.0;
    constexpr double delta = height / 2.0;
    const double tau_wall = force_x * delta;

    auto profile = make_laminar_profile(force_x, mu, height, 80);
    // Deliberately perturb the near-wall velocities (and their exact derivative) so du/dy no
    // longer matches the exact parabola's linear-stress shape.
    for (auto& p : profile) {
        if (p.y < delta) {
            p.u += 0.5 * tau_wall / mu * p.y * p.y;
            p.dudy += tau_wall / mu * p.y;
        }
    }
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(1.4, mu, 0.72, 1.0);

    auto result = compute_total_stress_linearity(profile, weak_form, tau_wall, delta);
    EXPECT_GT(result.n_points_checked, 0);
    EXPECT_GT(result.max_rel_deviation, 0.05);
}

TEST(ChannelFlowDiagnosticsTest, ZeroTauWallOrTooFewPointsIsHandledGracefully) {
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(1.4, 1.0e-3, 0.72, 1.0);
    auto profile = make_laminar_profile(0.0012, 1.0e-3, 1.0, 80);
    auto result_zero_tau = compute_total_stress_linearity(profile, weak_form, 0.0, 0.5);
    EXPECT_EQ(result_zero_tau.n_points_checked, 0);

    std::vector<ChannelProfilePoint> tiny_profile{profile[0], profile[1]};
    auto result_tiny = compute_total_stress_linearity(tiny_profile, weak_form, 1e-4, 0.5);
    EXPECT_EQ(result_tiny.n_points_checked, 0);
}

// --- compare_profile_to_analytic_laminar ---

TEST(ChannelFlowDiagnosticsTest, RecoversExactAnalyticMatchForNoiselessLaminarProfile) {
    constexpr double force_x = 0.0012;
    constexpr double mu = 1.0e-3;
    constexpr double height = 1.0;
    auto profile = make_laminar_profile(force_x, mu, height, 80);

    auto result = compare_profile_to_analytic_laminar(profile, force_x, mu, height);
    EXPECT_NEAR(result.max_rel_error, 0.0, 1e-9);
    EXPECT_NEAR(result.u_max_ratio, 1.0, 1e-9);
}

TEST(ChannelFlowDiagnosticsTest, DetectsADeviatingProfile) {
    constexpr double force_x = 0.0012;
    constexpr double mu = 1.0e-3;
    constexpr double height = 1.0;
    auto profile = make_laminar_profile(force_x, mu, height, 80);
    for (auto& p : profile) {
        p.u *= 0.8;  // uniform 20% under-shoot, as if the solve stalled short of steady state.
    }

    auto result = compare_profile_to_analytic_laminar(profile, force_x, mu, height);
    EXPECT_NEAR(result.max_rel_error, 0.2, 1e-6);
    EXPECT_NEAR(result.u_max_ratio, 0.8, 1e-6);
}

TEST(ChannelFlowDiagnosticsTest, CellAverageCorrectionIsExactForTheQuadraticPoiseuilleSolution) {
    // u''(y) = -force_x/mu identically for the Poiseuille parabola, so the TRUE cell average over
    // a cell of height h centered at y_c is EXACTLY u(y_c) - force_x*h^2/(24*mu) -- not just an
    // asymptotic approximation, since u is exactly quadratic (no O(h^4) remainder). Build a
    // profile whose "u" is this exact cell average (as a real DG solve's mode-0 coefficient would
    // be, not the bare pointwise centroid value) and confirm passing cell_height recovers ~0
    // error, while omitting it (the default) shows the O(h^2) averaging artifact.
    constexpr double force_x = 0.0012;
    constexpr double mu = 1.0e-3;
    constexpr double height = 1.0;
    constexpr int n_points = 10;  // deliberately coarse so the O(h^2) artifact is large/visible.
    const double h = height / n_points;
    const double correction = (force_x * h * h) / (24.0 * mu);

    auto profile = make_laminar_profile(force_x, mu, height, n_points);
    for (auto& p : profile) {
        p.u -= correction;  // pointwise -> exact cell average.
    }

    auto with_correction = compare_profile_to_analytic_laminar(profile, force_x, mu, height, h);
    EXPECT_NEAR(with_correction.max_rel_error, 0.0, 1e-9);

    auto without_correction = compare_profile_to_analytic_laminar(profile, force_x, mu, height);
    EXPECT_GT(without_correction.max_rel_error, 1e-4);  // the O(h^2) artifact, uncorrected.
}

// --- compare_profile_to_dns ---

namespace {
// Builds a bottom-half-only profile (y in (0, delta]) sampled directly FROM the embedded DNS
// table itself (converted from wall units back to physical y via the given u_tau/mu), so an
// exact-DNS-match comparison should report ~0 error -- a synthetic-but-not-arbitrary check that
// the interpolation/comparison plumbing itself is correct, independent of any actual solve.
std::vector<ChannelProfilePoint> make_profile_from_dns_table(double u_tau, double mu) {
    std::vector<ChannelProfilePoint> profile;
    const auto& table = mkm1999_chan180_table();
    int elem_id = 0;
    for (const auto& row : table) {
        if (row.y_plus <= 0.0) {
            continue;
        }
        ChannelProfilePoint pt;
        pt.elem_id = elem_id++;
        pt.y = row.y_plus * mu / u_tau;
        pt.rho = 1.0;
        pt.u = row.u_plus * u_tau;
        profile.push_back(pt);
    }
    return profile;
}
}  // namespace

TEST(ChannelFlowDiagnosticsTest, ExactDnsMatchReportsNearZeroErrorAndPasses) {
    constexpr double mu = 1.0e-4;
    constexpr double u_tau = 0.018;  // arbitrary but physically reasonable friction velocity
    constexpr double delta = 1.0;    // large enough to include the whole table's y-range
    auto profile = make_profile_from_dns_table(u_tau, mu);

    auto result = compare_profile_to_dns(profile, u_tau, mu, delta, 180.0);
    EXPECT_NEAR(result.dns_actual_re_tau, 178.12, 1e-9);
    EXPECT_LT(result.sublayer_max_rel_error, 1e-6);
    EXPECT_LT(result.log_outer_max_rel_error, 1e-6);
    EXPECT_TRUE(result.pass_sublayer);
    EXPECT_TRUE(result.pass_log_outer);
    EXPECT_GT(result.n_points_compared, 0);
}

TEST(ChannelFlowDiagnosticsTest, ScaledDownProfileFailsDnsComparison) {
    constexpr double mu = 1.0e-4;
    constexpr double u_tau = 0.018;
    constexpr double delta = 1.0;
    auto profile = make_profile_from_dns_table(u_tau, mu);
    for (auto& p : profile) {
        p.u *= 0.8;  // uniform 20% under-shoot -- like the under-converged Re_tau=300 finding.
    }

    auto result = compare_profile_to_dns(profile, u_tau, mu, delta, 180.0);
    EXPECT_GT(result.log_outer_max_rel_error, 0.05);
    EXPECT_FALSE(result.pass_log_outer);
}

TEST(ChannelFlowDiagnosticsTest, ZeroUTauIsHandledGracefully) {
    auto profile = make_profile_from_dns_table(0.018, 1.0e-4);
    auto result = compare_profile_to_dns(profile, 0.0, 1.0e-4, 1.0, 180.0);
    EXPECT_EQ(result.n_points_compared, 0);
}

// --- compute_turbulence_structure_diagnostics ---

namespace {
// Closed-form log-law-equilibrium k-omega SST profile (the same formulas used as ICs in
// turbulent_channel_flow_example.cpp/pipe_gt1_turbulent_example.cpp): u from the log law,
// k = u_tau^2/sqrt(beta_star) (constant equilibrium value), omega from the equilibrium relation
// u_tau/(sqrt(beta_star)*karman*y). Used to validate the checker's arithmetic against known
// closed-form equilibrium values, independent of any actual solve.
std::vector<ChannelProfilePoint> make_equilibrium_profile(double u_tau, double mu, double delta,
                                                          int n_points) {
    constexpr double beta_star = 0.09;
    constexpr double karman = 0.41;
    constexpr double b_log = 5.2;
    const double k0 = u_tau * u_tau / std::sqrt(beta_star);

    std::vector<ChannelProfilePoint> profile;
    for (int i = 0; i < n_points; ++i) {
        double y = delta * (i + 0.5) / n_points;
        double y_plus = y * u_tau / mu;
        double u_plus = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
        // Exact derivative of u_plus's own piecewise definition: d(u_tau*y_plus)/dy = u_tau^2/mu
        // in the linear sublayer branch, d(u_tau*ln(y_plus)/karman)/dy = u_tau/(karman*y) in the
        // log branch (b_log's derivative is 0).
        double dudy = (y_plus < 11.0) ? (u_tau * u_tau / mu) : (u_tau / (karman * y));
        ChannelProfilePoint pt;
        pt.elem_id = i;
        pt.y = y;
        pt.rho = 1.0;
        pt.u = u_tau * u_plus;
        pt.dudy = dudy;
        pt.k = k0;
        pt.omega = u_tau / (std::sqrt(beta_star) * karman * y);
        profile.push_back(pt);
    }
    return profile;
}
}  // namespace

TEST(ChannelFlowDiagnosticsTest, EquilibriumProfileRecoversExpectedTurbulenceStructure) {
    constexpr double mu = 1.0e-4;
    constexpr double delta = 0.5;
    constexpr double target_re_tau = 180.0;
    const double u_tau = target_re_tau * mu / delta;

    auto profile = make_equilibrium_profile(u_tau, mu, delta, 200);
    std::vector<double> wall_distance(profile.size());
    for (const auto& p : profile) {
        wall_distance[p.elem_id] = p.y;
    }
    auto weak_form = std::make_shared<KOmegaSSTWeakFormulation>(1.4, mu, 0.72, 1.0, wall_distance);

    auto result = compute_turbulence_structure_diagnostics(profile, weak_form, u_tau, delta);

    // k+ peak should recover the constant equilibrium value k0/u_tau^2 = 1/sqrt(beta_star) ~ 3.33
    // (this synthetic profile has UNIFORM k, so "peak" is just that constant, unlike a real solve
    // where k+ genuinely peaks near y+~15-18).
    EXPECT_NEAR(result.k_plus_peak, 1.0 / std::sqrt(0.09), 0.05);

    // Wilcox near-wall omega asymptote: by construction (this profile's omega already IS the
    // equilibrium formula omega = u_tau/(sqrt(beta_star)*karman*y), which for small y coincides
    // with the Wilcox asymptote's functional form up to O(1) prefactor differences), expect the
    // checker to at least find near-wall points and report a finite, positive ratio.
    EXPECT_GT(result.n_wilcox_points, 0);
    EXPECT_GT(result.omega_wilcox_ratio_mean, 0.0);

    // Bradshaw ratio: analytically, unclipped SST mu_t=rho*k/omega gives
    // mu_t*du/dy/(rho*k) = du/dy/omega = (u_tau/(karman*y)) / (u_tau/(sqrt(beta_star)*karman*y))
    // = sqrt(beta_star) exactly, PROVIDED the SST eddy-viscosity limiter (F2/a1) is inactive at
    // the sampled log-layer points -- true away from the wall, which 30<=y+<=100 satisfies here.
    EXPECT_GT(result.n_bradshaw_points, 0);
    EXPECT_NEAR(result.bradshaw_ratio_mean, std::sqrt(0.09), 0.15);

    // No mu_t/mu pathology on a smooth, physically-sane synthetic profile.
    EXPECT_FALSE(result.mu_t_has_negative_or_absurd_value);
    EXPECT_GT(result.mu_t_over_mu_max, 0.0);
    EXPECT_LT(result.mu_t_over_mu_max, 1.0e6);
}

TEST(ChannelFlowDiagnosticsTest, TurbulenceStructureDiagnosticsHandlesDegenerateInputGracefully) {
    auto weak_form = std::make_shared<KOmegaSSTWeakFormulation>(1.4, 1.0e-4, 0.72, 1.0,
                                                                std::vector<double>{1.0, 1.0});
    std::vector<ChannelProfilePoint> tiny_profile{ChannelProfilePoint{}, ChannelProfilePoint{}};
    auto result = compute_turbulence_structure_diagnostics(tiny_profile, weak_form, 0.0, 0.5);
    EXPECT_EQ(result.n_wilcox_points, 0);
    EXPECT_EQ(result.n_bradshaw_points, 0);
}

// --- compute_sa_turbulence_diagnostics ---

TEST(ChannelFlowDiagnosticsTest, SATurbulenceDiagnosticsRecoverPositiveMuTWithNoAbsurdSpike) {
    // A smooth synthetic profile with p.k (reinterpreted as nu_tilde -- see ChannelProfilePoint's
    // doc comment) constant and positive across the bottom half: confirms the checker correctly
    // threads elem_id/rho/nu_tilde into compute_turbulent_viscosity_diagnostic (which, for a real
    // SpalartAllmarasWeakFormulation instance, now correctly returns a nonzero mu_t -- see
    // spalart_allmaras_weak_formulation_test.cpp's dedicated regression test for that
    // compatibility fix) and reports a sane, non-absurd mu_t/mu ratio.
    constexpr double mu = 1.0e-4;
    constexpr double delta = 0.5;
    constexpr double nu_tilde0 = 1.0e-4;  // chi=1 -- same value used in local_stability_rate_test

    std::vector<ChannelProfilePoint> profile;
    for (int i = 0; i < 20; ++i) {
        ChannelProfilePoint pt;
        pt.elem_id = i;
        pt.y = delta * (i + 0.5) / 20;
        pt.rho = 1.0;
        pt.u = 1.0 + 0.01 * i;  // mild, smooth gradient so dudy is well-defined and nonzero
        pt.dudy = 0.01 / (delta / 20.0);  // exact derivative: du/di=0.01, dy/di=delta/20
        pt.k = nu_tilde0;                 // reinterpreted as nu_tilde
        pt.omega = 0.0;
        profile.push_back(pt);
    }

    std::vector<double> wall_distance(profile.size(), 1.0);
    auto weak_form =
        std::make_shared<SpalartAllmarasWeakFormulation>(1.4, mu, 0.72, 1.0, wall_distance);
    auto result = compute_sa_turbulence_diagnostics(profile, weak_form, delta);

    EXPECT_GT(result.n_points_checked, 0);
    EXPECT_GT(result.mu_t_over_mu_max, 0.0);
    EXPECT_LT(result.mu_t_over_mu_max, 1.0e6);
    EXPECT_FALSE(result.mu_t_has_negative_or_absurd_value);
}

TEST(ChannelFlowDiagnosticsTest, SATurbulenceDiagnosticsHandlesDegenerateInputGracefully) {
    auto weak_form = std::make_shared<SpalartAllmarasWeakFormulation>(
        1.4, 1.0e-4, 0.72, 1.0, std::vector<double>{1.0, 1.0});
    std::vector<ChannelProfilePoint> tiny_profile{ChannelProfilePoint{}, ChannelProfilePoint{}};
    auto result = compute_sa_turbulence_diagnostics(tiny_profile, weak_form, 0.5);
    EXPECT_EQ(result.n_points_checked, 0);
}
