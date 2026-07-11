/**
 * @file channel_flow_diagnostics.hpp
 * @brief Reusable validation diagnostics for periodic body-forced channel-flow examples (laminar
 * Poiseuille and k-omega SST turbulent), implementing the metric set from the turbulence-
 * validation-methodology plan: flux-based wall shear against the exact force-balance identity,
 * total-shear-stress linearity, residual-decay classification (exponential vs. power-law), and
 * (channel_flow_diagnostics.cpp's Phase 4 extension) DNS/turbulence-structure comparisons.
 *
 * Depends on DGMesh and NavierStokesWeakFormulation (unlike dns_reference_data.hpp, which is
 * pure data) -- this is the "logic" half of the two-file split described in the plan.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"
#include "dgfem/weak_forms/k_omega_sst_model.hpp"

#include <memory>
#include <vector>

namespace dgfem {

class DGMesh;
class NavierStokesWeakFormulation;

/// One wall-to-centerline profile sample: an element's centroid (y), density, streamwise
/// velocity, and (if the solve has extra transport variables) k/omega -- OR, for
/// SpalartAllmarasWeakFormulation (n_vars==5, a single extra scalar), nu_tilde stored in this
/// SAME `k` field (see compute_sa_turbulence_diagnostics, which reads it back out under that
/// name) -- there is no separate field per turbulence-model family; `k`/`omega` are simply "index
/// 4"/"index 5" of the state, named for the (numerically dominant) k-omega SST use case. elem_id
/// is kept so later diagnostics (e.g. mu_t lookup) can call back into the weak form for that
/// exact element without re-deriving it. k/omega are 0 for a plain (n_vars==4) laminar solve.
///
/// dudy: the streamwise velocity's wall-normal derivative AT THIS CELL, used by every diagnostic
/// below that needs it (compute_total_stress_linearity, compute_turbulence_structure_diagnostics,
/// compute_sa_turbulence_diagnostics). extract_channel_profile computes this from the DG
/// solution's OWN polynomial gradient (the cell-quadrature-weighted average of d(rho*u)/dy and
/// d(rho)/dy via the quotient rule, using the same dphi_dx_vol machinery
/// NavierStokesWeakFormulation::compute_primitive_gradients uses internally for the real viscous
/// flux) -- NOT a finite difference across neighboring cells' averaged u values. That FD approach
/// (this field's predecessor) stacked two compounding O(h^2) error sources at exactly the point
/// they're both largest (the near-wall sublayer, high curvature): the cell-average-vs-pointwise
/// bias (same effect as compare_profile_to_analytic_laminar's cell_height correction) and the FD
/// stencil's own truncation error. Confirmed via instrumented debug output on a converged SA
/// channel solve: FD-derived rel_dev ran ~7-8% at the first few near-wall points, decaying
/// smoothly to <0.1% by mid-channel -- the signature of truncation error, not a uniform
/// conservation defect. Callers that build a ChannelProfilePoint by hand (tests, synthetic
/// profiles) must set this field themselves; it defaults to 0, which silently reads as "zero
/// gradient" to every consumer, not "unset".
struct ChannelProfilePoint {
    int elem_id{-1};
    double y{};
    double rho{};
    double u{};
    double k{};
    double omega{};
    double dudy{};
};

/**
 * @brief Extracts one profile point per element (its centroid y and primitive state), sorted
 * wall-to-centerline (ascending y). Generalizes the copy-pasted extract_profile/Pt structs in
 * pipe_gt1_laminar_example.cpp, pipe_gt1_turbulent_example.cpp, and
 * turbulent_channel_flow_example.cpp. n_vars must be 4 (plain NS: k/omega left at 0), ==5
 * (SpalartAllmarasWeakFormulation: sol column 4 is rho*nu_tilde, stored in
 * ChannelProfilePoint::k -- see that struct's doc comment), or >= 6 (k-omega SST: sol column 4 is
 * rho*k, column 5 is rho*omega -- or rho*psi=rho*ln(omega) for KOmegaSSTLogWeakFormulation, see
 * log_omega below).
 *
 * log_omega: set true when sol was produced by KOmegaSSTLogWeakFormulation (or a subclass) --
 * column 5 is then interpreted as rho*ln(omega) and exponentiated back to the TRUE omega before
 * being stored in ChannelProfilePoint::omega, so every downstream diagnostic (which expects the
 * real omega, matching NavierStokesWeakFormulation::compute_turbulent_viscosity_diagnostic's own
 * contract) works unchanged regardless of which state representation produced the solution.
 * Default false -- zero behavior change for every existing (raw-omega) caller.
 */
[[nodiscard]] std::vector<ChannelProfilePoint>
extract_channel_profile(const std::shared_ptr<DGMesh>& mesh, const DView2& sol, int n_vars,
                        bool log_omega = false);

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
 * @brief "Right reasons" check: for a fully-developed, homogeneous-in-x channel flow, the total
 * (molecular+turbulent) shear stress (mu+mu_t)*du/dy must be EXACTLY linear from wall (tau_wall)
 * to centerline (0) -- (mu+mu_t)*du/dy = tau_wall*(1 - y/delta), y measured from the nearer wall.
 * Deviation from this line localizes exactly where the discrete stress split (molecular vs.
 * eddy-viscosity) is wrong. du/dy comes directly from each point's ChannelProfilePoint::dudy (see
 * that field's doc comment for why this replaced an earlier centered-finite-difference estimate);
 * mu_t at each point
 * comes from NavierStokesWeakFormulation::compute_turbulent_viscosity_diagnostic (0 for a plain
 * laminar weak form, so this same check also validates the exactly-known laminar Poiseuille
 * case -- the load-bearing Phase 3 bootstrap).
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

/// Which functional form best matches a residual-history's decay: Exponential (the only form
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

/**
 * @brief Compares a computed profile's U+(y+) shape against the nearest embedded MKM1999 DNS
 * table (see dns_reference_data.hpp), separately tracking the viscous-sublayer region (y+ < 5,
 * tighter tolerance -- this near-wall shape is essentially universal across Re_tau) from the
 * log/outer region (y+ >= 5, looser tolerance -- the outer region genuinely depends on Re_tau, so
 * a mismatch between the flow's target_re_tau and the DNS table's actual Re_tau, reported via
 * dns_actual_re_tau, should widen the caller's tolerance expectation rather than being treated as
 * a real discrepancy). Restricted to the bottom half of the channel (y <= delta), matching
 * compute_total_stress_linearity's symmetry argument.
 */
struct DnsProfileComparison {
    double dns_actual_re_tau{};
    double sublayer_max_rel_error{};
    double log_outer_max_rel_error{};
    int n_points_compared{};
    int n_extrapolated{};
    bool pass_sublayer{};   ///< sublayer_max_rel_error < 2%
    bool pass_log_outer{};  ///< log_outer_max_rel_error < 5%
};
[[nodiscard]] DnsProfileComparison
compare_profile_to_dns(const std::vector<ChannelProfilePoint>& profile, double u_tau, double mu,
                       double delta, double target_re_tau);

/**
 * @brief Turbulence-structure "right reasons" checks (k-omega/mu_t-dependent, only meaningful
 * for a solve with the SST transport variables -- guard with n_vars>=6 before calling), all
 * restricted to the bottom half of the channel (y <= delta):
 *   - k+ peak: max(k)/u_tau^2 and the y+ it occurs at -- classical equilibrium channel flow peaks
 *     around y+~15-18 with k+~4-5 (see dedicated unit test for the exact synthetic check).
 *   - Wilcox near-wall omega asymptote ratio: mean, over points with y+ < 5, of
 *     omega / (6*mu/(rho*constants.beta1*y^2)) -- should be ~1 if the near-wall omega treatment
 *     is behaving (the same asymptote this codebase's wall-adjacency mechanism targets).
 *   - Bradshaw/SST structure ratio: mean, over points with 30 <= y+ <= 100 (log layer), of
 *     mu_t*|du/dy| / (rho*k) -- SST's own eddy-viscosity limiter is built on this being
 *     ~sqrt(beta_star) (~0.3 for the default constants) in the log layer.
 *   - mu_t/mu outlier scan: max ratio found, and whether any point had mu_t < 0 or mu_t/mu above
 *     an absurd threshold (1e6) -- this codebase has previously seen ~1e13 mu_t/mu spikes from a
 *     realizability-clipping interaction, so this is a targeted regression check for that bug
 *     class, not a generic sanity check.
 * du/dy and strain_rate come from each point's ChannelProfilePoint::dudy, same as
 * compute_total_stress_linearity (see that field's doc comment).
 */
struct TurbulenceStructureDiagnostics {
    double k_plus_peak{};
    double k_plus_peak_y_plus{};
    int n_wilcox_points{};
    double omega_wilcox_ratio_mean{};
    int n_bradshaw_points{};
    double bradshaw_ratio_mean{};
    double mu_t_over_mu_max{};
    bool mu_t_has_negative_or_absurd_value{};
};
[[nodiscard]] TurbulenceStructureDiagnostics compute_turbulence_structure_diagnostics(
    const std::vector<ChannelProfilePoint>& profile,
    const std::shared_ptr<NavierStokesWeakFormulation>& weak_form, double u_tau, double delta,
    const SSTModelConstants& constants = SSTModelConstants());

/**
 * @brief The Spalart-Allmaras analog of TurbulenceStructureDiagnostics -- deliberately NOT the
 * same struct/function, because SA has no k+/Bradshaw/Wilcox-omega-asymptote structural
 * invariants to check (those are properties specific to the k-omega SST closure, built on having
 * two transport variables; SA has one, nu_tilde, with no equally canonical one-line algebraic
 * relation this codebase's "don't manufacture a pass/fail" ethos would let it invent one for).
 * The one "right reasons" check that DOES carry over unchanged, model-independent: mu_t/mu
 * profile sanity -- max ratio found, and whether any point had mu_t < 0 or mu_t/mu above the same
 * absurd threshold (1e6) TurbulenceStructureDiagnostics uses (this codebase's historical ~1e13
 * mu_t/mu spike bug class is a property of the DISCRETE realizability/clipping interaction, not
 * of k-omega specifically, so it's worth checking for SA too). Restricted to the bottom half of
 * the channel (y <= delta), matching every other per-profile-point check in this file.
 * ChannelProfilePoint::k is read AS nu_tilde here (see that struct's doc comment); ::omega is
 * ignored (SA has no second transport variable).
 */
struct SATurbulenceDiagnostics {
    double mu_t_over_mu_max{};
    bool mu_t_has_negative_or_absurd_value{};
    int n_points_checked{};
};
[[nodiscard]] SATurbulenceDiagnostics
compute_sa_turbulence_diagnostics(const std::vector<ChannelProfilePoint>& profile,
                                  const std::shared_ptr<NavierStokesWeakFormulation>& weak_form,
                                  double delta);

}  // namespace dgfem
