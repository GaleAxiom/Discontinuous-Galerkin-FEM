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

class SSTCoupledSolver {
public:
    using State = std::vector<DView2>;

    SSTCoupledSolver(std::shared_ptr<DGMesh> mesh,
                     std::shared_ptr<SSTCoupledResidualOperator> residual_operator);

    [[nodiscard]] State compute_rhs(const State& state) const;
    /// compute_rhs via DGResidualAssembler::assemble_localized (bitwise the same result; used by
    /// make_pseudo_transient_problem's rhs so FD Jacobian probes re-evaluate locally).
    [[nodiscard]] State compute_rhs_localized(const State& state) const;
    /// Zero-View-alloc flattened equivalent of compute_rhs_localized (DOF order
    /// (e * n_basis + i) * n_vars + v) for PseudoTransientProblem::rhs_flat.
    [[nodiscard]] std::vector<double> compute_rhs_localized_flat(const State& state) const;
    /// Single-TeamPolicy fused color-probe evaluator for colored FD Jacobian assembly
    /// (PseudoTransientProblem::color_probe_jacobian). Returns false to fall back to rhs_flat.
    [[nodiscard]] bool probe_color_jacobian(const ColorProbeTopology& topo, int basis_idx,
                                            int var_idx, const State& u_state, bool verify_base,
                                            const std::vector<double>& eps_of_elem,
                                            const std::vector<double>& F0,
                                            ElementBlockJacobian& jacobian) const;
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
    /// fd_admissible_step for a single element (state_e, delta_e): the element-local FD probe
    /// predicate (PseudoTransientProblem::fd_element_feasibility), O(1) per probe.
    [[nodiscard]] double fd_element_admissible_step(const DView2& state_e,
                                                    const DView2& delta_e) const;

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
    /// The residual assembler (evaluation counters, diagnostics).
    [[nodiscard]] const DGResidualAssembler& assembler() const noexcept { return assembler_; }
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
    /// Kokkos-parallel direct M^-1 R in place (no OpenBLAS lock contention).
    [[nodiscard]] State apply_mass_inverse(State residual) const;
    /// Runs localized turbulent (+ optional laminar) assembly into persistent scratch buffers and
    /// populates `affected_out` (returns false if it fell back to full compute_rhs).
    bool assemble_localized_scratch(const State& state, bool& mean_changed_out,
                                    std::vector<int>& affected_out) const;
    mutable DView2 rhs_scratch_;
    DGResidualAssembler assembler_;
    DGResidualAssembler turb_assembler_;
    // Cached full laminar residual and mass-inverted RHS for zero-alloc localized re-evaluation.
    mutable bool base_laminar_valid_ = false;
    mutable std::uint64_t base_laminar_mesh_generation_ = 0;
    mutable std::uint64_t base_laminar_settings_generation_ = 0;
    mutable State base_laminar_state_;
    mutable State probe_state_;
    mutable State base_laminar_residual_;
    mutable State base_turb_residual_;
    mutable State base_rhs_;
    mutable std::vector<double> base_rhs_flat_;
    mutable State localized_turb_buf_;
    mutable State localized_lam_buf_;
    mutable std::vector<int> localized_turb_affected_;
    mutable std::vector<int> localized_lam_affected_;
    mutable std::vector<char> localized_turb_mark_;
    mutable std::vector<char> localized_lam_mark_;
    mutable std::vector<char> localized_union_mark_;
    // Precomputed per-color face topology and compact contiguous per-probe buffers.
    struct ColorFaceTopology {
        std::uint64_t group_hash = 0;
        std::size_t group_size = 0;
        std::vector<int> affected_group_slot;
        std::vector<int> changed_ifaces;
        std::vector<std::uint8_t> changed_iface_flags;
        std::vector<int> changed_bfaces;
        std::vector<int> iface_changed_slot;
        std::vector<int> bface_changed_slot;
    };
    mutable std::uint64_t color_face_cache_generation_ = 0;
    mutable std::vector<ColorFaceTopology> color_face_cache_;
    mutable std::vector<double> probe_lift_face_jumps_;
    mutable std::vector<double> probe_vol_turb_flat_;
    mutable std::vector<double> probe_face_turb_L_flat_;
    mutable std::vector<double> probe_face_turb_R_flat_;
    mutable std::vector<double> probe_bface_turb_flat_;
    mutable std::vector<double> probe_vol_lam_flat_;
    mutable std::vector<double> probe_face_lam_L_flat_;
    mutable std::vector<double> probe_face_lam_R_flat_;
    mutable std::vector<double> probe_bface_lam_flat_;
    mutable State probe_vol_turb_views_;
    mutable State probe_face_turb_L_views_;
    mutable State probe_face_turb_R_views_;
    mutable State probe_bface_turb_views_;
    mutable State probe_vol_lam_views_;
    mutable State probe_face_lam_L_views_;
    mutable State probe_face_lam_R_views_;
    mutable State probe_bface_lam_views_;
    std::vector<DView2> mass_inverse_blocks_;
    std::vector<std::vector<int>> element_adjacency_;
    std::vector<double> element_h_;
    mutable SSTStepControlStats stats_;
};

}  // namespace dgfem
