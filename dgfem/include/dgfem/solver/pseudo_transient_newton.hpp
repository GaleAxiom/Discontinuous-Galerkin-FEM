/**
 * @file pseudo_transient_newton.hpp
 * @brief Pseudo-transient continuation (PTC) Newton steady solver, generic in n_vars (W5b).
 *
 * Solves L(u) = 0 for a DG right-hand side du/dt = L(u) = M^{-1} R(u) (the solver's rhs_func) by
 * backward-Euler pseudo-time steps with a LOCAL (per-element) pseudo-time step
 *
 *     dt_e = CFL_n * f_e / rate_e(u_n),
 *
 * where rate_e is the solver's explicit stability rate (1/rate_e = local stable dt at CFL 1),
 * CFL_n the global pseudo-CFL and f_e <= 1 a per-element trust factor (below). One Newton
 * iteration per pseudo-step by default:
 *
 *     (diag(1/dt) - J) delta = L(u_n),   J = dL/du (coloured finite differences),
 *     u_{n+1} = u_n + alpha delta,  alpha = max admissible fraction (1 unless limited).
 *
 * CFL law (switched evolution relaxation, SER): after an accepted step
 *     CFL_{n+1} = CFL_n * (rhat_{n} / rhat_{n+1})^ser_exponent,
 * with the growth factor clipped to [1/cfl_growth_max, cfl_growth_max], raised to at least
 * cfl_min_growth (2) after a clean step (alpha = 1, no local limiting, ||L|| not increased: a
 * slowly decaying residual otherwise freezes the CFL near CFL0 -- seen on the graded NS MMS),
 * and CFL clipped to
 * [cfl_min, cfl_max]; rhat is the combined residual norm q = sqrt(sum_v (r_v / s_v)^2) (W5b
 * round 2): r_v is the per-equation norm of L(u) -- the physical L2 norm ||L_v||_{L2(Omega)}
 * when the problem supplies element mass matrices (so thin cells of a graded mesh do not
 * dominate, as they do in the unweighted coefficient norm), else the coefficient L2 norm -- and
 * s_v the problem's equation_scales (units of U_v, e.g. ||U_v||_{L2}), so q has units 1/time
 * and equations with different units are not mixed. (Per-equation normalisation by the INITIAL
 * residual is not used here: it is ~0 for some equations -- e.g. rho v in a start from an exact
 * velocity profile -- and made the ratio erratic.)
 * A limited step (alpha < 1) does not grow the CFL: CFL_{n+1} = CFL_n * max(alpha,
 * 1/cfl_growth_max). The STOP criterion is the normalised per-equation one (config.criterion,
 * SteadyResidualMonitor, steady_convergence.hpp), on the same r_v.
 *
 * Exit status (PseudoTransientResult::status / stop_reason):
 *  - CONVERGED ("converged"): the criterion was met. The only status with converged = true.
 *  - FLOOR_REACHED ("floor"): stagnation in the Newton regime below floor_max_relative -- the
 *    residual stopped decreasing (the best max_relative of the last stagnation_window accepted
 *    steps is not below stagnation_improvement x the best before them) while every one of those
 *    steps ran at CFL >= stagnation_cfl_fraction x cfl_max (so the pseudo-time term no longer
 *    limits the Newton step), and the best max_relative reached is <= floor_max_relative. This
 *    is the round-off / discrete floor of the residual evaluation: NOT converged to the
 *    requested tolerance; converged = false, floor_reached = true.
 *  - STAGNATED ("stagnated"): the same stagnation test with best max_relative >
 *    floor_max_relative (a genuine stall, not converged).
 *  - MAX_STEPS, TIME_LIMIT, REJECTIONS ("max_steps", "time_limit", "rejections"): not converged.
 * Stagnation is only tested in the Newton regime: at a small CFL a plateau is the
 * pseudo-transient itself and the solve continues.
 *
 * Step rejection (non-finite / non-physical trial residual, alpha < min_step_fraction, a failed
 * linear solve, or a growth of ||L(u)||_2 above max_residual_growth) cuts the CFL by
 * cfl_cut_on_reject and retries from the same state; a stale Jacobian is refreshed first.
 *
 * Local trust region: when the problem supplies element_max_step (per-element admissible
 * fraction of the update, e.g. the SST |delta log omega| <= ln 10 trust region), elements whose
 * fraction is < 1 get f_e *= 0.5 * alpha_e and the (cheap: numeric factorisation + solve only)
 * linear solve is repeated up to local_trust_attempts times, so one stiff near-wall point cuts
 * only its own pseudo-time step instead of scaling the whole update. f_e recovers by x2 per
 * accepted step. The global max_step bound is still applied afterwards as the final safeguard.
 *
 * Jacobian reuse: J = dL/du does not depend on dt, so a CFL change needs only a new numeric
 * factorisation of diag(1/dt) - J. J itself (sum over colours of one residual evaluation per
 * (basis function, variable)) is refreshed every jacobian_max_age accepted steps, after a
 * rejection with a stale J, or when an accepted step with a stale J reduced rhat by less than
 * jacobian_refresh_ratio. The CRS matrix (ElementBlockJacobian::make_crs_pattern /
 * fill_shifted_negative) is built once, and the KLU2 symbolic factorisation (or the Ifpack2
 * ILU(k) symbolic phase on the GMRES path) is computed once and reused for every refresh.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"
#include "dgfem/solver/steady_convergence.hpp"
#include "dgfem/time_integration/colored_fd_jacobian.hpp"
#include "dgfem/time_integration/time_integrator_base.hpp"

#include <functional>
#include <ostream>
#include <string>
#include <vector>

namespace dgfem {

enum class PTCLinearSolver {
    KLU2,             ///< Amesos2 KLU2 direct solve (required path)
    GMRES_ILU,        ///< Belos GMRES, right-preconditioned by Ifpack2 RILUK (ILU(k))
    GMRES_BLOCK_ILU,  ///< Belos GMRES, right-preconditioned by element-block ILU(0) (dense blocks)
    /// Belos GMRES, right-preconditioned by line-implicit block Jacobi: lines of strongly
    /// coupled elements (Mavriplis-style, built from the Jacobian block norms) solved exactly
    /// with a block Thomas algorithm, couplings between lines ignored.
    GMRES_LINE,
    /// W26: Jacobian-free Newton-Krylov. Belos GMRES on the matrix-free operator
    /// (diag(1/dt) - J) v ~ v/dt - [L(u + eps v) - L(u)]/eps (one residual evaluation per
    /// Krylov iteration, eps = sqrt(eps_mach) (1 + ||u||) / ||v||, shrunk to stay feasible),
    /// right-preconditioned by the KLU2 factorisation of diag(1/dt) - J_FD with the coloured-FD
    /// Jacobian J_FD and its factorisation LAGGED (rebuilt every jfnk_precond_age steps).
    JFNK,
};

/// Factorisation of the lagged JFNK preconditioner diag(shift) - J_FD (coloured-FD Jacobian,
/// rebuilt at the JFNK refresh steps): exact KLU2 (W26 default), element-block ILU(0) (as
/// GMRES_BLOCK_ILU) or line-implicit block Jacobi (as GMRES_LINE, ptc line_coupling_ratio).
enum class PTCJfnkPreconditioner {
    KLU2,
    BLOCK_ILU,
    LINE,
};

/// Element ordering of the block ILU(0) (GMRES_BLOCK_ILU, JFNK with BLOCK_ILU): natural mesh
/// order (default) or greedy Minimum Discarded Fill (Persson & Peraire, SIAM J. Sci. Comput.
/// 30(6), 2008, Sec. 4.2), which eliminates strongly coupled chains (e.g. wall-normal lines of
/// anisotropic boundary-layer cells) consecutively.
enum class PTCBlockIluOrdering {
    NATURAL,
    MDF,
};

struct PseudoTransientConfig {
    int max_steps = 200;
    double cfl_initial = 1.0;
    double cfl_min = 1.0e-3;
    double cfl_max = 1.0e8;
    double ser_exponent = 1.0;
    double cfl_growth_max = 10.0;
    /// Minimum growth after a clean step (alpha = 1, no local limiting, ||L|| not increased).
    double cfl_min_growth = 2.0;
    /// W18: transient tolerance. A clean step (alpha = 1, no local limiting) whose scaled
    /// residual rose by at most this fraction still grows the CFL by slow_growth_factor instead
    /// of the SER cut (for physical transients such as boundary-layer turbulence developing from
    /// a near-zero free-stream k, where ||L|| creeps up while the solution approaches steady
    /// state). 0 (default) = off: plain SER. Steps with growth above max_residual_growth are
    /// still rejected.
    double slow_growth_tolerance = 0.0;
    double slow_growth_factor = 1.2;
    double cfl_cut_on_reject = 0.1;
    /// Stagnation / floor detection (see the file comment). stagnation_window accepted steps
    /// (>= 2) at CFL >= stagnation_cfl_fraction * cfl_max ([0, 1]) without the best
    /// max_relative improving below stagnation_improvement ((0, 1)) x the previous best stop the
    /// solve as "floor" (best <= floor_max_relative, > 0) or "stagnated". window 0 disables.
    int stagnation_window = 8;
    double stagnation_improvement = 0.5;
    double stagnation_cfl_fraction = 0.1;
    double floor_max_relative = 1.0e-6;
    /// Newton (chord) iterations per pseudo-step; 1 = classic PTC.
    int newton_iters_per_step = 1;
    /// Inner stop for newton_iters_per_step > 1: ||G_k|| <= inner_newton_tol_rel ||G_0||.
    double inner_newton_tol_rel = 1.0e-2;
    /// Refresh J every this many accepted steps (1 = every step). Default 1 (W5b round 2 study,
    /// output/verification/sst_implicit/r2/channel_re100_jac*, ns_sipg_mms/w5b_r2/*_jac*):
    /// SST channel (24 el, p = 2) age 1/2/3/5 -> 23 steps 8.7 s / STAGNATED at 1.9e-4 (flat stall
    /// at CFL 1e8; fresh-J steps also make no progress; cause unconfirmed, possibly the D7 kink) /
    /// 28 steps 4.2 s / 28 steps 3.9 s; graded NS MMS p = 2 n = 8 -> 16.7 / 11.4 / 10.3 / 9.3 s, 15
    /// steps each. Reuse is up to ~2x faster, but age 2 failed on the channel, so it stays opt-in;
    /// the CRS pattern and the symbolic factorisation are reused always.
    int jacobian_max_age = 1;
    /// Optional CFL ceiling for smart Jacobian reuse when jacobian_max_age > 1 (<= 0 = disabled,
    /// preserving legacy unconditional reuse behavior bitwise). When > 0 and jacobian_max_age > 1,
    /// reusing J is allowed only while cfl <= jacobian_reuse_max_cfl, the previous step was clean
    /// (alpha == 1, loc == 0, rej == 0), contracted well (prev_ratio <= 0.85 or prev_cfl <= 50),
    /// and GMRES did not struggle (prev_lin <= max(50, gmres_max_iters / 4)). If a stale-J trial
    /// fails, J is refreshed once and retried at the same CFL before cutting CFL.
    double jacobian_reuse_max_cfl = 0.0;
    /// Also refresh after an accepted stale-J step with rhat_{n+1}/rhat_n above this.
    double jacobian_refresh_ratio = 0.5;
    /// Reject a trial step whose combined residual q (file comment) exceeds this factor times
    /// the current one (>= 1). 100 is deliberately loose: PTC transients legitimately raise q
    /// (SST channel, 24 el p = 2: accepted growth x29 at step 11, then 10 orders in 23 steps);
    /// tighter values throttle the CFL ramp -- 10: 114 steps (6 rejections, 37 s), 3: not
    /// converged in 200 steps (0.56 orders) (output/verification/sst_implicit/r2/
    /// channel_re100_growth*). A genuinely bad step is caught by the CFL cut on the next steps.
    double max_residual_growth = 100.0;
    /// W23: cumulative guard. Reject a trial step whose scaled residual exceeds this factor times
    /// the best (smallest) scaled residual accepted so far in this solve (per-step growth below
    /// max_residual_growth can otherwise compound, e.g. log-k runs accepted x1e4 in total).
    /// 0 = off. Physical transients seen so far stay below x100 of the best (flat plate ~x65).
    double max_cumulative_growth = 1.0e3;
    double min_step_fraction = 1.0e-3;
    int max_rejections_per_step = 12;
    int local_trust_attempts = 3;  ///< >= 0
    double fd_eps_rel = 1.0e-8;
    /// FD Jacobian probe floor per variable: false = max(|u_j|, 1) (legacy); true = max(|u_j|,
    /// RMS of variable v's coefficients), so small-magnitude variables (rho nu_tilde, rho k)
    /// get a relative probe (W32 jacobian_check).
    bool fd_variable_floor = false;
    /// Lower bound of the per-variable floor: probe >= fd_eps_rel*fd_floor_min, so the FD
    /// difference stays above residual round-off when the residual is large (impulsive start).
    double fd_floor_min = 1.0e-4;
    /// Element-local FD probe floor for small-magnitude multi-scale variables (see
    /// FDJacobianOptions::element_local_variable_floor). Off by default (bit-identical legacy).
    bool fd_element_local_floor = false;
    PTCLinearSolver linear_solver = PTCLinearSolver::KLU2;
    int iluk_level = 1;
    double gmres_tol = 1.0e-10;
    int gmres_max_iters = 400;
    int gmres_restart = 100;
    /// GMRES_BLOCK_ILU (one-level block ILU, no two-level coarse correction or p-multigrid):
    /// apply A = diag(shift) - J straight from the ElementBlockJacobian element blocks
    /// (ShiftedBlockJacobianOperator, Kokkos block SpMV) instead of the assembled Tpetra CRS
    /// matrix, which is then neither allocated nor filled. Same operator; the products sum in
    /// another order (~1e-16 relative per matvec), so GMRES iterates are not bitwise identical
    /// to the CRS operator. Off by default (sst_flat_plate / sa_flat_plate:
    /// solver.ptc_gmres_block_operator).
    bool gmres_block_operator = false;
    /// Belos GMRES orthogonalization manager: "" (empty = Belos default "ICGS" when
    /// gmres_block_operator is false so the legacy CRS path stays bitwise identical; "DGKS"
    /// when gmres_block_operator is true for conditional single-pass reorthogonalization),
    /// or an explicit Belos value ("ICGS", "DGKS", "IMGS").
    std::string gmres_ortho;
    /// Eisenstat-Walker (1996) Choice 2 adaptive GMRES forcing tolerance (inexact Newton).
    /// Off by default so the fixed-gmres_tol path is 100% unchanged.
    bool gmres_adaptive_tol = false;
    double gmres_ew_eta_max = 1.0e-1;
    double gmres_ew_gamma = 0.9;
    double gmres_ew_alpha = 1.5;
    /// Lower floor for adaptive GMRES tolerance; <= 0 falls back to gmres_tol.
    double gmres_ew_min_tol = 0.0;
    /// GMRES_LINE: a neighbour c joins the line of e only if ||J_ec|| >= line_coupling_ratio
    /// times the next-strongest coupling of e (and e is among c's two strongest couplings).
    double line_coupling_ratio = 2.0;
    /// JFNK (linear_solver = JFNK): rebuild the coloured-FD preconditioner Jacobian (and its
    /// KLU2 factorisation, which then also keeps the shift of that step) every this many
    /// accepted steps, after a rejection, or when GMRES needed more than jfnk_refresh_iters.
    int jfnk_precond_age = 5;
    double jfnk_tol = 1.0e-2;  ///< GMRES relative tolerance (inexact Newton)
    int jfnk_max_iters = 60;
    int jfnk_refresh_iters = 25;
    PTCJfnkPreconditioner jfnk_preconditioner = PTCJfnkPreconditioner::KLU2;
    /// Block ILU(0) element ordering (see PTCBlockIluOrdering). NATURAL is bit-identical to the
    /// pre-MDF factorisation.
    PTCBlockIluOrdering block_ilu_ordering = PTCBlockIluOrdering::NATURAL;
    /// MDF: recompute the ordering every this many block-ILU factorisations (1 = every Jacobian
    /// refresh); 0 = compute it once (first factorisation) and keep it.
    int block_ilu_reorder_age = 1;
    /// Two-level multiplicative coarse-scale correction on top of the block ILU(0) (GMRES_BLOCK_ILU
    /// and JFNK with BLOCK_ILU; Persson & Peraire, SIAM J. Sci. Comput. 30(6), 2008, Sec. 5):
    /// x = P A0^{-1} R r, then x += M_ILU^{-1} (r - A x), with R = P^T the injection of the
    /// low-order modes of the orthonormal modal basis and A0 = R A P factorised by KLU2.
    /// -1 = off (default, bit-identical), 0 = constant mode only (p = 0),
    /// 1 = tensor-degree <= 1 modes {1, x, y, xy} (Q1; tensor-Legendre quad basis only).
    int block_ilu_coarse_level = -1;
    /// Linear p-multigrid preconditioner (Fidkowski et al. JCP 2005; Diosady & Darmofal JCP
    /// 2009) for gmres_block_ilu and JFNK + block_ilu: V-cycle over the tensor orders
    /// q = p, ..., 0 (modes P_i(x) P_j(y), i, j <= q; tensor-Legendre quad basis), Galerkin
    /// level operators R_q A P_q by sub-block extraction, block-ILU(0) Richardson smoothers.
    /// Coarsest level q = 0: pmg_coarse_gmres_iters > 0 => block-ILU-preconditioned GMRES to
    /// pmg_coarse_tol (nonlinear => the outer solver switches to flexible GMRES);
    /// pmg_coarse_gmres_iters = 0 => 10 block-ILU Richardson sweeps (linear, plain GMRES).
    /// Off by default (bit-identical). Overrides block_ilu_coarse_level.
    bool pmg = false;
    int pmg_pre_smooth = 1;
    int pmg_post_smooth = 1;
    int pmg_coarse_gmres_iters = 50;
    double pmg_coarse_tol = 1.0e-2;
    /// Default: every equation's normalised residual 10 orders below its initial value.
    SteadyConvergenceCriterion criterion = [] {
        SteadyConvergenceCriterion c;
        c.relative_tol = 1.0e-10;
        return c;
    }();
    /// Optional initial per-element trust factors f_e (restart: PseudoTransientResult::trust of
    /// the previous segment; size n_elem, each in (0, 1]). Empty: all 1. Together with
    /// cfl_initial = next_cfl and criterion.equation_scales / preset_reference of the previous
    /// segment, a continued solve repeats the uninterrupted one bit for bit when
    /// jacobian_max_age = 1 (a reused Jacobian is not carried over).
    std::vector<double> initial_trust;
    /// Optional wall-clock budget (seconds, <= 0: none); the solve stops with "time_limit".
    double time_limit_seconds = 0.0;
    /// W32b: physicality-constrained PTC with line search (Ceze & Fidkowski, Comput. Fluids
    /// 2015; MIT ProjectX practice). OFF by default (bit-identical legacy path). When on, each
    /// pseudo-step: Newton update du as usual; alpha_max = min(max_step, max_admissible_fraction
    /// or the default per-variable relative-change limiter); alpha = min(1, alpha_max); then
    /// backtracking (halving, up to line_search_max_halvings) on the UNSTEADY residual
    /// G(alpha) = alpha du / dt - L(u + alpha du) (the backward-Euler system du is the Newton
    /// step of; G(0) = -L(u)) in the same scaled norm q, accepting the first alpha with
    /// q(G(alpha)) <= (1 - 1e-4 alpha) q(L(u)) (Armijo). alpha < line_search_min_fraction (or
    /// no alpha passing) rejects the step: u kept, CFL *= cfl_decrease. Accepted: CFL *=
    /// cfl_increase if alpha == 1, else unchanged; clipped to [cfl_min, cfl_max]. The SER law
    /// and the slow-growth tolerance are not used; max_residual_growth / max_cumulative_growth
    /// guards still apply (their rejections also cut by cfl_decrease). Requires
    /// newton_iters_per_step == 1.
    bool constrained = false;
    /// Default limiter: |alpha du_i| <= max_relative_change |u_i| per coefficient (row of an
    /// element block) for the variables (columns) in limited_variables (empty = all).
    double max_relative_change = 0.2;
    std::vector<int> limited_variables;
    int line_search_max_halvings = 6;
    double line_search_min_fraction = 0.05;
    double cfl_increase = 2.0;
    double cfl_decrease = 0.1;
    bool verbose = false;
};

/**
 * CFL growth factor for an accepted pseudo-step (SER law, see the file comment): ratio =
 * ||L_new|| / ||L_old|| (scaled), alpha = accepted step fraction, local_limited = elements
 * limited by the local trust region.
 */
[[nodiscard]] double pseudo_transient_cfl_growth(const PseudoTransientConfig& config, double ratio,
                                                 double alpha, int local_limited);

/**
 * Default admissible fraction of constrained PTC: min over coefficients i of the limited
 * variables (empty = all) with |u_i| > 1e-14 of max_relative_change |u_i| / |du_i|, clipped to
 * (0, 1] (1 if nothing limits).
 */
[[nodiscard]] double relative_change_fraction(const std::vector<DView2>& u,
                                              const std::vector<DView2>& du,
                                              double max_relative_change,
                                              const std::vector<int>& limited_variables);

struct PseudoTransientStep;

/// Continuation data valid after an accepted pseudo-step: what a continued solve from that
/// step's state needs (PseudoTransientConfig::cfl_initial = next_cfl, initial_trust = trust,
/// criterion.equation_scales / preset_reference); identical to PseudoTransientResult::next_cfl /
/// trust / equation_scales / reference had the solve stopped after that step. Not carried over
/// (a continued solve can then differ from the uninterrupted one): a reused Jacobian
/// (jacobian_max_age > 1) or JFNK preconditioner (jfnk_precond_age > 1), the best residual of
/// the max_cumulative_growth guard and the stagnation-window history.
struct PseudoTransientContinuation {
    double next_cfl = 0.0;
    std::vector<double> trust;
    std::vector<double> equation_scales;
    std::vector<double> reference;
};

struct PseudoTransientProblem {
    using State = std::vector<DView2>;
    /// du/dt = L(u) (mass-inverted, complete right-hand side).
    std::function<State(const State&)> rhs;
    /// Optional zero-View-alloc flat equivalent of `rhs` returning flattened L(u) directly in
    /// DOF order (e * n_basis + i) * n_vars + v. Must be cleared if a caller wraps `rhs`.
    std::function<std::vector<double>(const State&)> rhs_flat;
    /// Optional fused color-probe Jacobian callback (see ColorProbeJacobianFunction). Must be
    /// cleared if a caller wraps `rhs`.
    ColorProbeJacobianFunction color_probe_jacobian;
    /// Per-element explicit stability rate (1/time); the local stable dt at CFL 1 is 1/rate.
    std::function<std::vector<double>(const State&)> stability_rates;
    /// Optional: largest alpha in [0, 1] with u + alpha delta admissible (global).
    std::function<double(const State&, const State&)> max_step;
    /// Optional: the same per element (local trust region, see the file comment).
    std::function<std::vector<double>(const State&, const State&)> element_max_step;
    /// Optional (constrained PTC only): alpha_max in (0, 1] with u + alpha du physical. Empty:
    /// the default relative-change limiter (PseudoTransientConfig::max_relative_change).
    std::function<double(const State& u, const State& du)> max_admissible_fraction;
    /// Optional feasibility predicate for the finite-difference probes (default: max_step).
    std::function<double(const State&, const State&)> fd_feasibility;
    /// Optional element-local form of the FD feasibility predicate (opt-in fast path, see
    /// ElementStepFractionFunction / newton_detail::choose_feasible_eps): single-DOF probes then
    /// evaluate it on the perturbed element only. Must match fd_feasibility (or max_step) on
    /// single-element deltas; leave empty for predicates that need the full state.
    ElementStepFractionFunction fd_element_feasibility;
    /// Face adjacency (build_face_adjacency); required for the coloured Jacobian.
    std::vector<std::vector<int>> adjacency;
    /// Optional element mass matrices (n_basis x n_basis, one per element): residual norms are
    /// then physical L2 norms (SteadyResidualMonitor::per_equation_mass_l2).
    std::vector<DView2> mass_matrices;
    /// Optional per-equation magnitude scales of the initial state (units of U_v, positive),
    /// used when config.criterion.equation_scales is empty. Neither given: s_v = 1.
    std::function<std::vector<double>(const State&)> equation_scales;
    /// Optional observer, called with the initial state (step 0) and after every accepted
    /// pseudo-step with the new state (diagnostics only; e.g. per-step closure statistics).
    std::function<void(int step, const State& state)> on_accepted_step;
    /// Optional observer like on_accepted_step (called right after it), that also receives the
    /// step's history row (CFL, residual record, ...): live per-step output.
    std::function<void(const PseudoTransientStep& row, const State& state)> on_accepted_record;
    /// Optional checkpoint observer (periodic restart files), called right after
    /// on_accepted_record after every accepted pseudo-step (not at step 0) with the step's
    /// continuation data (PseudoTransientContinuation). Not set: nothing is assembled.
    std::function<void(int step, const State& state, const PseudoTransientContinuation& c)>
        on_checkpoint;
};

struct PseudoTransientStep {
    int step = 0;      ///< 0 = initial state
    double cfl = 0.0;  ///< CFL used to take this step (initial CFL on row 0)
    double min_dt = 0.0;
    double max_dt = 0.0;
    double step_fraction = 1.0;
    int rejections = 0;
    int locally_limited_elements = 0;
    bool jacobian_refreshed = false;
    int linear_iterations = 0;
    double gmres_tol = 0.0;              ///< GMRES forcing tolerance used on this step (0 for KLU2)
    long long residual_evaluations = 0;  ///< cumulative
    int jacobian_refreshes = 0;          ///< cumulative
    double wall_seconds = 0.0;           ///< cumulative
    SteadyResidualRecord residual;
    /// Constrained PTC: admissible fraction alpha_max that bounded the step (1 otherwise) and
    /// the number of line-search halvings (step_fraction is the accepted alpha).
    double max_admissible = 1.0;
    int line_search_halvings = 0;
};

enum class PTCStatus { CONVERGED, FLOOR_REACHED, STAGNATED, MAX_STEPS, TIME_LIMIT, REJECTIONS };

struct PseudoTransientResult {
    std::vector<DView2> state;
    /// True only for status CONVERGED (the requested criterion met).
    bool converged = false;
    /// True for status FLOOR_REACHED (stagnated at the residual floor; NOT converged).
    bool floor_reached = false;
    PTCStatus status = PTCStatus::MAX_STEPS;
    /// "converged", "floor", "stagnated", "max_steps", "time_limit" or "rejections".
    std::string stop_reason;
    /// Equation scales s_v actually used (empty: s_v = 1).
    std::vector<double> equation_scales;
    int steps = 0;
    int rejected_steps = 0;
    int jacobian_refreshes = 0;
    long long residual_evaluations = 0;
    int numeric_factorizations = 0;
    int symbolic_factorizations = 0;
    long long linear_iterations = 0;
    double wall_seconds = 0.0;
    double orders_dropped = 0.0;
    std::vector<PseudoTransientStep> history;
    /// Continuation data (restart): the CFL the next step would use, the per-element trust
    /// factors and the criterion's measured reference r_ref_v (config.initial_trust,
    /// cfl_initial, criterion.preset_reference of a continued solve).
    double next_cfl = 0.0;
    std::vector<double> trust;
    std::vector<double> reference;

    /**
     * CSV: step,cfl,min_dt,max_dt,step_fraction,rejections,local_limited,jacobian_refreshed,
     * linear_iters,residual_evals,jacobian_refreshes,wall_s,total_l2,scaled_l2,max_relative,
     * normalized_rms,r_0..r_{n-1},rhat_0..rhat_{n-1},alpha_max,line_search_halvings.
     */
    void write_csv(const std::string& path) const;
};

class PseudoTransientNewtonSolver {
public:
    using State = std::vector<DView2>;
    explicit PseudoTransientNewtonSolver(PseudoTransientConfig config = {});

    [[nodiscard]] PseudoTransientResult solve(const PseudoTransientProblem& problem,
                                              const State& initial) const;

    [[nodiscard]] const PseudoTransientConfig& config() const noexcept { return config_; }

private:
    PseudoTransientConfig config_;
    bool log_ = false;  ///< config.verbose, or the DGFEM_PTC_VERBOSE env switch (logging only)
};

/**
 * Diagnostics (Jacobian consistency checks): the coloured finite-difference Jacobian J = dL/du at
 * u, assembled exactly as PseudoTransientNewtonSolver's KLU / GMRES-ILU paths do (same distance-2
 * colouring of problem.adjacency, same feasibility predicate fd_feasibility / max_step, same
 * fd_eps_rel), returned as a flat matvec y = J x (DOF order (e * n_basis + i) * n_vars + v).
 */
[[nodiscard]] std::function<void(const std::vector<double>&, std::vector<double>&)>
ptc_fd_jacobian_matvec(const PseudoTransientProblem& problem, const std::vector<DView2>& u,
                       double fd_eps_rel, bool variable_floor = false,
                       double fd_floor_min = 1.0e-4);

/** Element mass matrices (n_basis x n_basis) from the inverse blocks a solver already holds. */
[[nodiscard]] std::vector<DView2> mass_matrices_from_inverse(const std::vector<DView2>& inverse);

/**
 * Default conserved-variable scales for PseudoTransientProblem::equation_scales: s_v =
 * ||U_v||_{L2(Omega)} (mass-weighted), except that the momentum components listed in
 * momentum_components share s = ||rho |u| ||_{L2} (so rho v ~ 0 in a shear flow is judged on
 * the momentum magnitude), and variables listed in density_scaled use ||rho||_{L2} (a variable
 * rho phi whose phi is dimensionless and may be ~0, e.g. rho ln(omega/omega_ref)). Any scale
 * still 0 is replaced by ||rho||_{L2} (variable 0) -- the problem is then documented as such.
 */
[[nodiscard]] std::vector<double>
conserved_equation_scales(const std::vector<DView2>& state, const std::vector<DView2>& mass,
                          const std::vector<int>& momentum_components,
                          const std::vector<int>& density_scaled = {});

/**
 * Diagnostic: compares the coloured FD Jacobian (as the PTC KLU/ILU path assembles it) with
 * one-sided directional differences of problem.rhs at u, for n_vectors seeded random directions
 * (each DOF scaled by max(|u_j|, RMS of its variable)) and eps in {1e-3, 1e-5, 1e-7}. Prints, per
 * eps and output variable, rel_err_J = |Jv - D+|/|D+| and kink = |D+ - D-|/|D+|. Smooth and
 * consistent: both fall ~ eps; inconsistent Jacobian: rel_err_J stays large.
 */
void ptc_report_jacobian_consistency(const PseudoTransientProblem& problem,
                                     const std::vector<DView2>& u, double fd_eps_rel,
                                     bool variable_floor, int n_vectors, std::ostream& out,
                                     double fd_floor_min = 1.0e-4);

/**
 * Diagnostic (W32): eigenvalues of J = d(problem.rhs)/du at u with the largest real part, by
 * shift-invert Arnoldi on (sigma I - J)^{-1} (coloured FD Jacobian as the PTC path assembles it,
 * KLU2 factorisation, n_krylov Arnoldi vectors, LAPACK GEEV on the Hessenberg matrix). Prints the
 * n_report rightmost Ritz values lambda = sigma - 1/mu and writes per-element amplitude of the
 * rightmost Ritz vector (elem, amplitude, per-variable amplitudes) to csv_path.
 */
void ptc_report_rightmost_eigenvalues(const PseudoTransientProblem& problem,
                                      const std::vector<DView2>& u, double fd_eps_rel,
                                      bool variable_floor, double sigma, int n_krylov, int n_report,
                                      const std::string& csv_path, std::ostream& out,
                                      double fd_floor_min = 1.0e-4);

class ElementBlockJacobian;

namespace ptc_detail {
/// Runs BlockILU0::compute + wavefront-parallel apply and strictly serial reference apply on the
/// same Jacobian/shift/rhs (for verifying bitwise thread invariance in unit tests).
void compare_block_ilu0_apply(const ElementBlockJacobian& jacobian,
                              const std::vector<double>& shift, const std::vector<double>& rhs,
                              PTCBlockIluOrdering ordering, std::vector<double>& parallel_out,
                              std::vector<double>& serial_out);

/// Returns max |inv_lapack - inv_gj| for a row-major n x n dense matrix (unit test for Rank #4).
[[nodiscard]] double compare_block_ilu0_invert_error(int n, const std::vector<double>& row_major);
}  // namespace ptc_detail

}  // namespace dgfem
