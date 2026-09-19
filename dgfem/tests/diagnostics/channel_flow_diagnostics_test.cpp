/**
 * @file channel_flow_diagnostics_test.cpp
 * @brief Unit tests for the channel-flow validation diagnostics. Pure-math tests with synthetic
 * data -- no DGMesh/solver -- except
 * for compute_total_stress_linearity, which needs a NavierStokesWeakFormulation instance for its
 * mu_t hook (a plain NavierStokesWeakFormulation can be constructed with no mesh at all, mu_t
 * defaults to 0), and extract_channel_profile's own dedicated test below, which needs a real
 * DGMesh/solve to exercise its DG-gradient reconstruction (ChannelProfilePoint::dudy).
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/channel_flow_diagnostics.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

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
