/**
 * @file time_integrator_base.hpp
 * @brief Strategy interface for advancing the compressible solver's per-element state given a
 * per-element dt and a residual (rhs) function -- independent of HOW dt was chosen (that's
 * TimestepController's job, see timestep_controller_base.hpp). SSP-RK3 (wrapping the existing
 * SSP_RK::step_rk3 formula, generalized to per-element dt) is the only EXPLICIT implementation;
 * PointImplicitTimeIntegrator (point_implicit_time_integrator.hpp) is the only implicit one.
 * This interface's purpose is to let a future scheme be added as a pure addition, with no
 * existing caller touched -- see ResidualContext below for how a scheme-specific extra need
 * (e.g. a Jacobian hook) is added without another signature break here.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <optional>

#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace dgfem {

/**
 * @brief Everything a TimeIntegrator::step() needs to advance the state, bundled so that adding
 * a scheme-specific extra hook (as PointImplicitTimeIntegrator's source_jacobian_diag_func did)
 * is a new optional field with a safe default, not another breaking change to step()'s
 * signature. Every field an integrator doesn't use is simply ignored -- e.g. SSPRK3TimeIntegrator
 * only ever reads rhs_func/limiter_func, so it is completely unaffected by whether
 * source_jacobian_diag_func is populated.
 *
 * Rejected alternatives (see the point-implicit-integrator plan for the full rationale): a
 * capability-query/dynamic-cast pattern (no precedent in this codebase's strategy-object
 * hierarchy, adds indirection for no benefit since the *solver* always statically knows what it
 * can offer) and a std::any/variant-keyed hook registry (this codebase uses plain structs with
 * named fields everywhere -- WallShearResult and StepDiagnostics -- a registry buys generality
 * at the cost of compile-time safety that isn't needed at the rate new hooks actually get added).
 */
/// Element-local step fraction: largest alpha in [0,1] with u_e + alpha du_e admissible, for ONE
/// element's coefficient block (n_basis x n_vars). Opt-in fast path for FD feasibility probes
/// (newton_detail::choose_feasible_eps): only provide it when the full-state predicate is the
/// minimum over elements of this quantity (and equals 1 for a zero delta).
using ElementStepFractionFunction = std::function<double(const DView2& u_e, const DView2& du_e)>;

/**
 * Opt-in marker: an ElementStepFractionFunction holding this wrapper (see
 * thread_safe_element_step_fraction) declares the predicate safe to call concurrently from a
 * Kokkos parallel region -- no Kokkos::View allocation, deep_copy, fence or nested dispatch, no
 * shared mutable state. assemble_colored_fd_jacobian then evaluates a colour group's probes in
 * parallel; any other ElementStepFractionFunction is called serially.
 */
struct ThreadSafeElementStepFraction {
    std::function<double(const DView2&, const DView2&)> predicate;
    double operator()(const DView2& u_e, const DView2& du_e) const { return predicate(u_e, du_e); }
};

[[nodiscard]] inline ElementStepFractionFunction
thread_safe_element_step_fraction(std::function<double(const DView2&, const DView2&)> predicate) {
    return ThreadSafeElementStepFraction{std::move(predicate)};
}

[[nodiscard]] inline bool is_thread_safe(const ElementStepFractionFunction& f) noexcept {
    return f && f.target<ThreadSafeElementStepFraction>() != nullptr;
}

struct ResidualContext {
    /// du/dt = L(u): the COMPLETE mass-matrix-inverted residual, source terms included (an
    /// operator-split stiff-source correction hook used to live directly on step() instead of
    /// here; it was removed because splitting a source term out of the RK stages integrates it
    /// with inconsistent weights, converging to a fixed point of the WRONG equations -- see
    /// compressible weak-form stability-rate rationale, and
    /// PointImplicitTimeIntegrator's doc comment for why THIS scheme's source treatment doesn't
    /// have that problem).
    std::function<std::vector<DView2>(const std::vector<DView2>&)> rhs_func;

    /// Optional post-stage/post-step projection (slope limiter). nullptr => no-op.
    std::function<std::vector<DView2>(const std::vector<DView2>&)> limiter_func;

    /// Optional: per-element diagonal linearization d(source_v)/d(u_v) of any stiff, pointwise
    /// (non-gradient) source term(s) the active weak formulation exposes -- see
    /// EulerWeakFormulation::compute_source_jacobian_diag. One DynVec of length n_vars per
    /// element; entries are <= 0 (dissipative) by contract. nullptr (default) means "no Jacobian
    /// info available" -- any integrator that wants it MUST treat a null function identically to
    /// one that returns all-zero, so this field being unset is always backward-compatible.
    std::function<std::vector<DynVec>(const std::vector<DView2>&)> source_jacobian_diag_func;

    /// Mandatory: rhs_func(u_n)'s result, computed by the caller BEFORE calling
    /// TimeIntegrator::step -- every integrator's stage-1 residual, by construction of SSP-RK3
    /// (and point-implicit SSP-RK3), is rhs_func evaluated at u_n, so the caller always has (or
    /// can cheaply produce) this value already. Residual assembly is the dominant per-step cost
    /// (confirmed via direct wall-clock profiling), so this is a HARD requirement, not an
    /// optional fast path: no integrator implementation may call rhs_func(u_n) itself for its
    /// first stage -- that would silently reintroduce the exact redundant assembly this field
    /// exists to eliminate. Every ResidualContext-building call site must set this explicitly.
    std::vector<DView2> rhs_at_u_n;

    /// Optional: given a base state u and a proposed increment delta, return the largest
    /// alpha in [0,1] such that (u + alpha*delta) stays physically realizable (rho>0 and p>0
    /// for the supported four-variable state) with a fraction-to-boundary margin, evaluated at
    /// every quadrature point -- not just at the coefficients themselves, since a DG polynomial can
    /// violate a bound strictly between nodes. nullptr (default) means "no limiter available",
    /// which must be treated as "always returns 1.0" (no limiting) by any consumer -- so every
    /// existing integrator that doesn't read this field is completely unaffected. Exists because
    /// the SOLVER (which owns quadrature/reconstruction) can evaluate this; the integrator
    /// cannot and should not duplicate that machinery. See CompressibleDGSolverBase::
    /// compute_max_physical_step for the implementation.
    std::function<double(const std::vector<DView2>& u, const std::vector<DView2>& delta)>
        max_physical_step;

    /// Optional: element-local form of max_physical_step (see ElementStepFractionFunction). When
    /// set, single-DOF FD feasibility probes evaluate it on the perturbed element only (O(1)
    /// instead of O(n_elem)); when empty they use max_physical_step on the full state. Must be
    /// consistent with max_physical_step; leave empty for predicates that need the full state.
    ElementStepFractionFunction max_physical_step_element;

    /// Optional: element_adjacency[e] lists e's direct face-neighbor element indices (periodic
    /// wraparounds included, boundary/self entries excluded) -- the same single-hop coupling the
    /// residual assembly itself uses (confirmed: interior-face residual terms only ever touch
    /// elem_L/elem_R, never a neighbor-of-neighbor). Empty (default) means "not available": any
    /// consumer must fall back to its non-colored path. Exists so an FD-Jacobian-based integrator
    /// can build a distance-2 graph coloring of elements and perturb structurally-independent
    /// DOFs simultaneously, cutting the number of full residual evaluations needed to assemble
    /// one Jacobian from O(n_dofs) down to O(n_basis*n_vars*n_colors) -- the integrator has no
    /// mesh access of its own, so the solver (which owns get_element_neighbors) populates this.
    std::vector<std::vector<int>> element_adjacency;

    /// Optional: true when the caller integrates in PHYSICAL time (every element must advance by
    /// exactly the requested dt), false (default) for pseudo-time/steady iterations. An
    /// integrator that would otherwise silently shorten the step to stay realizable (SSPRK3
    /// scaling a stage increment by max_physical_step's alpha < 1) must instead, when this is
    /// true, leave the state unchanged and report the step as not converged via
    /// last_step_diagnostics(), so the caller can reject it and retry with a smaller dt. In
    /// steady mode the alpha scaling is kept: pseudo-time accuracy is irrelevant there.
    bool time_accurate = false;
};

/// Diagnostics an integrator MAY report about its most recently completed step(), for a caller
/// (e.g. an adaptive CFL controller) that wants to react to how hard that step actually was --
/// not just whether the residual dropped. Optional and additive: TimeIntegrator::
/// last_step_diagnostics() defaults to std::nullopt, so any caller that doesn't ask for
/// diagnostics (or any integrator, like SSPRK3TimeIntegrator, that doesn't produce them) is
/// unaffected.
struct StepDiagnostics {
    // True when step()'s returned state is a valid update for the requested dt. False means the
    // caller must discard the returned state and retry (e.g. with a smaller dt): an unconverged
    // Newton solve, or (time_accurate only) an SSPRK3 stage that needed alpha < 1.
    bool converged = false;
    int newton_iters = 0;
    double min_line_search_alpha = 1.0;
    double final_linear_residual = 0.0;
    // Krylov iterations used by the most recent Newton iteration's linear solve, summed across
    // that step (0 for a direct solve, e.g. ImplicitEulerNewtonTimeIntegrator's Amesos2 klu2 --
    // it has no iterative residual/iteration count to report). Populated by
    // ImplicitEulerJFNKTimeIntegrator's Belos GMRES solve.
    int krylov_iters = 0;
    // False if any Newton iteration's iterative linear solve (JFNK's GMRES) stopped short of its
    // tolerance. Informational: an inexact Newton direction is legitimate, so acceptance is
    // decided by `converged` (the nonlinear residual test), not by this flag.
    bool linear_solve_converged = true;
    // SSPRK3 realizability limiter: number of stages whose increment max_physical_step limited
    // (alpha < 1), and the smallest such alpha (1.0 if none). In time-accurate mode the first
    // limited stage aborts the step, so admissibility_limited_stages is then at most 1.
    int admissibility_limited_stages = 0;
    double min_admissibility_alpha = 1.0;
};

class TimeIntegrator {
public:
    virtual ~TimeIntegrator() = default;
    [[nodiscard]] virtual std::string get_type() const = 0;

    // u_n: current per-element state. dt: one entry per element (uniform for global
    // time-stepping, distinct for local -- always per-element, so this interface never needs to
    // distinguish the two cases). See ResidualContext for what ctx provides.
    [[nodiscard]] virtual std::vector<DView2> step(const std::vector<DView2>& u_n,
                                                   const std::vector<double>& dt,
                                                   const ResidualContext& ctx) const = 0;

    // Diagnostics for the step() call just made, if the integrator has any to report (see
    // StepDiagnostics's doc comment). Default nullopt -- SSPRK3TimeIntegrator/
    // PointImplicitTimeIntegrator don't override this, so any caller checking it sees "no
    // diagnostics available" and falls back to its existing (pre-this-feature) behavior.
    [[nodiscard]] virtual std::optional<StepDiagnostics> last_step_diagnostics() const {
        return std::nullopt;
    }
};

class SSPRK3TimeIntegrator : public TimeIntegrator {
public:
    [[nodiscard]] std::string get_type() const override { return "SSPRK3"; }
    [[nodiscard]] std::vector<DView2> step(const std::vector<DView2>& u_n,
                                           const std::vector<double>& dt,
                                           const ResidualContext& ctx) const override;

    // Reports the realizability limiter's activity (admissibility_limited_stages /
    // min_admissibility_alpha); converged is false only for a time-accurate step rejected
    // because a stage needed alpha < 1 (see ResidualContext::time_accurate).
    [[nodiscard]] std::optional<StepDiagnostics> last_step_diagnostics() const override {
        return last_diag_;
    }

private:
    mutable std::optional<StepDiagnostics> last_diag_;
};

}  // namespace dgfem
