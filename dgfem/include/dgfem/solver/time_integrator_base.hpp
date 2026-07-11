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

#include <functional>
#include <string>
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
 * named fields everywhere -- WallShearResult, SSTModelConstants -- a registry buys generality at
 * the cost of compile-time safety that isn't needed at the rate new hooks actually get added).
 */
struct ResidualContext {
    /// du/dt = L(u): the COMPLETE mass-matrix-inverted residual, source terms included (an
    /// operator-split stiff-source correction hook used to live directly on step() instead of
    /// here; it was removed because splitting a source term out of the RK stages integrates it
    /// with inconsistent weights, converging to a fixed point of the WRONG equations -- see
    /// KOmegaSSTWeakFormulation::compute_local_stability_rate's rationale, and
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
};

class SSPRK3TimeIntegrator : public TimeIntegrator {
public:
    [[nodiscard]] std::string get_type() const override { return "SSPRK3"; }
    [[nodiscard]] std::vector<DView2> step(const std::vector<DView2>& u_n,
                                           const std::vector<double>& dt,
                                           const ResidualContext& ctx) const override;
};

}  // namespace dgfem
