/**
 * @file channel_flow_diagnostics.hpp
 * @brief Reusable validation diagnostics for periodic body-forced laminar channel-flow examples.
 * The module covers flux-based wall shear, total-stress linearity, analytic Poiseuille comparison,
 * and residual-decay classification.
 *
 * Depends on DGMesh and NavierStokesWeakFormulation; this is the reusable logic used by the
 * laminar channel examples and tests.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"
#include <memory>
#include <vector>

namespace dgfem {

class DGMesh;
class NavierStokesWeakFormulation;

/// One wall-to-centerline profile sample: an element's centroid, density, streamwise velocity,
/// and DG-reconstructed wall-normal velocity gradient.
///
/// dudy: the streamwise velocity's wall-normal derivative AT THIS CELL, used by every diagnostic
/// below that needs it (compute_total_stress_linearity). extract_channel_profile computes this from the DG
/// solution's OWN polynomial gradient (the cell-quadrature-weighted average of d(rho*u)/dy and
/// d(rho)/dy via the quotient rule, using the same dphi_dx_vol machinery
/// NavierStokesWeakFormulation::compute_primitive_gradients uses internally for the real viscous
/// flux) -- NOT a finite difference across neighboring cells' averaged u values. That FD approach
/// (this field's predecessor) stacked two compounding O(h^2) error sources at exactly the point
/// they're both largest (the near-wall region, high curvature): the cell-average-vs-pointwise
/// bias and the FD stencil's own truncation error. Callers that build a ChannelProfilePoint by
/// hand (tests, synthetic profiles) must set this field themselves; it defaults to zero.
struct ChannelProfilePoint {
    int elem_id{-1};
    double y{};
    double rho{};
    double u{};
    double dudy{};
};

/**
 * @brief Extracts one profile point per element (its centroid y and primitive state), sorted
 * wall-to-centerline (ascending y). The solver state is the four conserved Navier--Stokes
 * variables, so n_vars must be 4.
 */
[[nodiscard]] std::vector<ChannelProfilePoint>
extract_channel_profile(const std::shared_ptr<DGMesh>& mesh, const DView2& sol, int n_vars);

/**
 * @brief Wall shear stress, both the naive one-sided estimate (kept only for comparison/logging)
 * and the flux-based ground truth: the actual discrete wall drag the SIPG/Rusanov scheme applies,
 * summed over every NO_SLIP_WALL boundary face via
 * NavierStokesWeakFormulation::compute_wall_momentum_flux_diagnostic (viscous consistency+
 * penalty) and boundary_face_residual's mode-0 x-momentum row (inviscid Rusanov wall
 * dissipation) -- see turbulent_channel_flow_example.cpp's extended comment on this exact
 * mechanism, which this function generalizes out of that file's main().
 *
 * At a true discrete steady state this must equal tau_wall_expected = force_x*delta (an exact
 * discrete momentum-conservation identity, independent of any residual-normalization choice) --
 * pass_tight/pass_loose report against the plan's stated 0.1%/0.5% tolerances.
 */
struct WallShearResult {
    double tau_wall_naive{};
    double tau_wall_visc{};
    double tau_wall_inviscid{};
    double tau_wall_flux{};
    double tau_wall_expected{};
    int n_wall_faces{};
    double rel_error{};  ///< |tau_wall_flux - tau_wall_expected| / tau_wall_expected
    bool pass_tight{};   ///< rel_error < 0.1%
    bool pass_loose{};   ///< rel_error < 0.5%
};
[[nodiscard]] WallShearResult
compute_channel_wall_shear(const std::shared_ptr<DGMesh>& mesh,
                           const std::shared_ptr<NavierStokesWeakFormulation>& weak_form,
                           const DView2& sol, const std::vector<ChannelProfilePoint>& profile,
                           double force_x, double delta);

/**
 * @brief For a fully-developed, homogeneous-in-x channel flow, the molecular shear stress
 * mu*du/dy must be linear from wall (tau_wall) to centerline (0):
 * mu*du/dy = tau_wall*(1 - y/delta), y measured from the nearer wall.
 * Deviation from this line localizes exactly where the discrete stress split (molecular vs.
 * eddy-viscosity) is wrong. du/dy comes directly from each point's ChannelProfilePoint::dudy (see
 * that field's doc comment for why this replaced an earlier centered-finite-difference estimate);
 * mu_t at each point
 * comes from the plain four-variable Navier--Stokes weak form, so this check validates the
 * exactly-known laminar Poiseuille case.
 *
 * Restricted to the bottom half of the channel (y <= delta): the profile is expected symmetric
 * about the centerline, and mixing both halves into one line would double-count the same physics
 * while making a real asymmetry (e.g. residual drift) harder to see.
 */
struct StressLinearityResult {
    double max_abs_deviation{};
    double max_rel_deviation{};  ///< max_abs_deviation / tau_wall
    int n_points_checked{};
};
[[nodiscard]] StressLinearityResult
compute_total_stress_linearity(const std::vector<ChannelProfilePoint>& profile,
                               const std::shared_ptr<NavierStokesWeakFormulation>& weak_form,
                               double tau_wall, double delta);

/// Result of comparing a laminar channel profile against the exact Poiseuille parabola
/// u(y) = (force_x/(2*mu))*y*(height-y) -- the Phase 3 bootstrap's second load-bearing check.
struct AnalyticLaminarComparison {
    double max_rel_error{};
    double u_max_computed{};
    double u_max_analytic{};
    double u_max_ratio{};
};
/**
 * @brief Compares a laminar channel profile against the exact Poiseuille parabola.
 *
 * cell_height: if > 0, compares each ChannelProfilePoint::u (a CELL AVERAGE -- the mode-0
 * coefficient of an orthogonal/Legendre expansion IS the cell mean, not a pointwise nodal value)
 * against the cell-averaged analytic solution rather than the analytic solution evaluated at the
 * bare centroid. For a smooth function f, the average over a cell of height h centered at y_c is
 * f(y_c) + (h^2/24)*f''(y_c) + O(h^4) -- and since the Poiseuille parabola is exactly quadratic
 * (f''' = 0 identically), this is EXACT, not an asymptotic approximation: u''(y) =
 * -force_x/mu identically, so u_avg(y_c) = u(y_c) - (force_x*h^2)/(24*mu) exactly. Omitting this
 * correction (cell_height=0, the default -- zero behavior change for existing callers) compares a
 * cell average against a pointwise value, an O(h^2) discrepancy that has NOTHING to do with
 * solver/discretization error and will bias any h-refinement observed-order computation --
 * confirmed to matter in practice (Stage 1 of the laminar-to-turbulent methodology's
 * order-of-accuracy verification).
 */
[[nodiscard]] AnalyticLaminarComparison
compare_profile_to_analytic_laminar(const std::vector<ChannelProfilePoint>& profile, double force_x,
                                    double mu, double height, double cell_height = 0.0);

/// Which functional form best matches a residual-history's decay: Exponential (the form
/// consistent with true convergence to a fixed point -- residual eventually stops decreasing
/// because it has reached machine/discretization noise floor, not because the decay itself
/// slows), PowerLaw (decays forever without ever truly converging -- Opus's review finding on the
/// original "converged-looking" Re_tau=300 run), Stalled (not decaying at all -- diverging or
/// plateaued at a level far above the noise floor), or InsufficientData (too few usable points to
/// fit either model).
enum class ResidualDecayClass { Exponential, PowerLaw, Stalled, InsufficientData };

struct ResidualDecayClassification {
    ResidualDecayClass decay_class{ResidualDecayClass::InsufficientData};
    double r2_exponential_fit{};  ///< R^2 of ln(residual) vs. step (linear regression)
    double r2_power_law_fit{};    ///< R^2 of ln(residual) vs. ln(step) (linear regression)
    double exponential_slope{};   ///< d(ln residual)/d(step); more negative = faster decay
    double power_law_slope{};     ///< d(ln residual)/d(ln step)
};

/**
 * @brief Classifies a residual-norm history's decay character by comparing two linear-regression
 * fits in log space: ln(residual) vs. step (exponential decay is a straight line here) and
 * ln(residual) vs. ln(step) (power-law decay is a straight line here). Whichever fit has the
 * higher R^2 (and a genuinely negative slope) wins; if neither fit is convincing (both R^2 below
 * an internal threshold, or the best slope is ~0/positive), the history is classified Stalled.
 *
 * residual_history is assumed to be one value per pseudo-step, in step order, starting at step 1
 * (matching CompressibleDGSolverBase::ResidualStepCallback's per-step firing) -- callers wanting
 * to classify only the post-transient tail should pass the relevant sub-range, not the whole
 * history (the initial transient's fast drop is not representative of the asymptotic decay rate).
 */
[[nodiscard]] ResidualDecayClassification
classify_residual_decay(const std::vector<double>& residual_history);

}  // namespace dgfem
