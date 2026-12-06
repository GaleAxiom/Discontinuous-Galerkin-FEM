/**
 * @file sst_coupled_solver.hpp
 * @brief Standalone six-state SST solver driver.
 */

#pragma once

#include "dgfem/solver/dg_residual_assembler.hpp"
#include "dgfem/solver/pseudo_transient_newton.hpp"
#include "dgfem/time_integration/implicit_euler_newton_time_integrator.hpp"
#include "dgfem/time_integration/time_integrator_base.hpp"
#include "dgfem/turbulence/sst_admissibility.hpp"
#include "dgfem/turbulence/sst_coupled_residual.hpp"
#include "dgfem/turbulence/sst_step_control_stats.hpp"

#include <memory>
#include <vector>

namespace dgfem {

/**
 * @brief Six-state U6 driver with ordinary mass, SSPRK3, and point-implicit SSPRK3 stepping.
 *
 * The state uses SSTStateLayout's conservative ordering. This class deliberately does not derive
 * from CompressibleDGSolverBase: that legacy solver owns a four-variable Euler/Navier--Stokes
 * assembler and its reconstruction hooks, whereas the coupled U6 path has its own residual and
 * ordinary (unweighted) six-component mass handling.
 */
/**
 * Residual-scale floor for the rho k equation used by the PTC norms (W17): returns `scales`
 * with scales[DENSITY_K] = max(scales[DENSITY_K], fraction ||rho u||^2/||rho||), where the
 * momentum and density entries of `scales` are the shared momentum norm and ||rho||.
 */
[[nodiscard]] std::vector<double> floor_turbulent_kinetic_energy_scale(std::vector<double> scales,
                                                                       double fraction = 1.0e-3);

class DGSpace;

/** Zhang--Shu positivity limiter for the rho k column (W20). */
struct SSTKPositivityOptions {
    /// Relative floor: limit when min rho k < max(fraction * mean, absolute_floor).
    double floor_fraction = 1.0e-3;
    /// Absolute rho k floor (> 0); also the constant of an element whose mean is <= it.
    double absolute_floor = 1.0e-14;
};
struct SSTKPositivityReport {
    int limited_elements = 0;  ///< scaled toward the (preserved) element mean
    int reset_elements =
        0;  ///< mean <= absolute_floor: set to the constant floor (not conservative)
    double min_before = 0.0;  ///< min rho k over all volume + face quadrature points
};
/**
 * Per element, if min over volume and face quadrature points of rho k < floor = max(fraction
 * mean, absolute_floor), rho k <- mean + theta (rho k - mean), theta = (mean - floor)/(mean -
 * min): every point then has rho k >= floor and the mass-weighted mean is unchanged. The mean is
 * the exact element average (mass matrices `mass`, basis function 0 constant).
 */
SSTKPositivityReport
limit_turbulent_kinetic_energy_positivity(std::vector<DView2>& state, const DGSpace& space,
                                          const std::vector<DView2>& mass,
                                          const SSTKPositivityOptions& options);

class SSTCoupledSolver {
public:
    using State = std::vector<DView2>;

    SSTCoupledSolver(std::shared_ptr<DGMesh> mesh,
                     std::shared_ptr<SSTCoupledResidualOperator> residual_operator);

    [[nodiscard]] State compute_rhs(const State& state) const;
    [[nodiscard]] State advance(const State& state, const std::vector<double>& dt) const;
    [[nodiscard]] State advance_point_implicit(const State& state,
                                               const std::vector<double>& dt) const;
    /**
     * One backward-Euler Newton pseudo-step for the coupled six-variable state. A failed Newton
     * solve is rejected and retried with every element timestep halved, up to a bounded retry
     * count. The log-omega path also applies the W5 one-decade trust region during admissibility
     * checks; explicit and point-implicit paths retain their existing bounds.
     */
    [[nodiscard]] State
    advance_implicit(const State& state, const std::vector<double>& dt,
                     ImplicitEulerNewtonConfig config = ImplicitEulerNewtonConfig{}) const;
    [[nodiscard]] double max_admissible_step(const State& state, const State& delta) const;
    /// Finite-difference probe feasibility (W12): identical to max_admissible_step for an
    /// admissible base state, but only elements with a nonzero delta are inspected (admissibility
    /// is element-local), so a one-DOF probe costs O(1) elements instead of O(n).
    [[nodiscard]] double fd_admissible_step(const State& state, const State& delta) const;

    /**
     * Steady solve by pseudo-transient continuation (W5b, pseudo_transient_newton.hpp): local
     * pseudo-time steps cfl * local_max_stable_dt(state, cfl = 1), coloured FD Jacobian of
     * compute_rhs reused across CFL changes, KLU2 (or ILU(k)-GMRES) with a reused symbolic
     * factorisation. Admissibility: rho > 0 and p > 0 with the fraction-to-boundary margin (D7:
     * k <= 0 is never rejected). On the log-omega path the one-decade trust region
     * |delta log omega| <= ln 10 is applied PER ELEMENT (PseudoTransientProblem::element_max_step:
     * it cuts only the offending elements' pseudo-time steps) and, as the final safeguard, to the
     * whole update. Step counts and closure activations go to step_control_stats().
     */
    [[nodiscard]] PseudoTransientResult
    solve_steady(const State& initial, const PseudoTransientConfig& config = {}) const;
    /** The PseudoTransientProblem solve_steady() uses (for custom drivers/tests). */
    [[nodiscard]] PseudoTransientProblem make_pseudo_transient_problem() const;
    /// W20: enable the rho k positivity limiter as PseudoTransientProblem::post_step_projection
    /// (default off: the PTC solve is unchanged). Counts accumulate in k_limiter_report().
    void set_k_positivity_limiter(bool enabled, SSTKPositivityOptions options = {}) {
        k_limiter_enabled_ = enabled;
        k_limiter_options_ = options;
    }
    [[nodiscard]] const SSTKPositivityReport& k_limiter_last() const noexcept {
        return k_limiter_last_;
    }
    /** Per-element max_newton_admissible_step (trust region included on the log path). */
    [[nodiscard]] std::vector<double> element_newton_admissible_steps(const State& state,
                                                                      const State& delta) const;

    /**
     * Per-element explicit stability rates (1/time) from
     * SSTCoupledResidualOperator::local_stability_rate, with h_elem the shortest
     * vertex-to-vertex distance of the element.
     */
    [[nodiscard]] std::vector<double> local_stability_rates(const State& state) const;
    /** Per-element stable steps cfl / rate_e (for local time stepping); default cfl is 0.8. */
    [[nodiscard]] std::vector<double> local_max_stable_dt(const State& state,
                                                          double cfl = 0.8) const;
    /**
     * Global stable SSPRK3 step cfl / max_e rate_e. The default cfl = 0.8 is a conservative
     * calibration for the measured safety margin; pass cfl = 1 explicitly for the raw estimate.
     */
    [[nodiscard]] double max_stable_dt(const State& state, double cfl = 0.8) const;

    /**
     * Steps, step-fraction (admissibility alpha < 1) activations, and the closure's evaluation /
     * D7 k-clip / production-limiter counts (from residual_operator()->model()) since the last
     * reset_step_control_stats().
     */
    [[nodiscard]] const SSTStepControlStats& step_control_stats() const noexcept { return stats_; }
    void reset_step_control_stats() const;

    [[nodiscard]] std::shared_ptr<DGMesh> mesh() const noexcept { return mesh_; }
    [[nodiscard]] std::shared_ptr<SSTCoupledResidualOperator> residual_operator() const noexcept {
        return residual_operator_;
    }

private:
    void validate_state(const State& state, const char* name) const;
    void validate_timesteps(const State& state, const std::vector<double>& dt) const;
    [[nodiscard]] std::vector<DynVec> source_jacobian_diag(const State& state) const;
    [[nodiscard]] double max_newton_admissible_step(const State& state, const State& delta) const;

    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<SSTCoupledResidualOperator> residual_operator_;
    DGResidualAssembler assembler_;
    std::vector<DView2> mass_inverse_blocks_;
    std::vector<std::vector<int>> element_adjacency_;
    mutable SSTStepControlStats stats_;
    bool k_limiter_enabled_ = false;
    SSTKPositivityOptions k_limiter_options_;
    mutable SSTKPositivityReport k_limiter_last_;
};

}  // namespace dgfem
