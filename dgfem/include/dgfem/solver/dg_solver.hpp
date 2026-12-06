/**
 * @file dg_solver.hpp
 * @brief Main DG solver classes
 */

#pragma once

#include "dgfem/connectivity/neighbor_connectivity.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/reconstruction/reconstruction_technique_base.hpp"
#include "dgfem/reconstruction/troubled_cell_indicator_base.hpp"
#include "dgfem/solver/pseudo_transient_newton.hpp"
#include "dgfem/solver/steady_convergence.hpp"
#include "dgfem/time_integration/time_integrator_base.hpp"
#include "dgfem/time_integration/timestep_controller_base.hpp"
#include "dgfem/trilinos_types.hpp"
#include "dgfem/weak_forms/weak_form.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>

#include <array>
#include <chrono>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "assembler.hpp"

namespace dgfem {

/**
 * @brief Base DG solver class
 */
class DGSolverBase {
public:
    enum class Stage : std::uint8_t {
        Setup = 0,
        Assembly,
        Solve,
        Projection,
        TimeStep,
        Output,
        Postprocess,
        Count
    };

    struct StageStats {
        double total_time{0.0};
        int count{0};
    };

    struct SolverTelemetry {
        std::array<StageStats, static_cast<std::size_t>(Stage::Count)> stages{};
        double wall_time{0.0};
        int steps_completed{0};
        int rhs_evaluations{0};
        int output_frames{0};
    };

    using StageObserver = std::function<void(Stage, const SolverTelemetry&)>;

    explicit DGSolverBase(std::shared_ptr<DGMesh> mesh, std::string solver_name = "DG Solver");
    virtual ~DGSolverBase() = default;

    // Delete copy, default move
    DGSolverBase(const DGSolverBase&) = delete;
    DGSolverBase& operator=(const DGSolverBase&) = delete;
    DGSolverBase(DGSolverBase&&) noexcept = default;
    DGSolverBase& operator=(DGSolverBase&&) noexcept = default;

    void set_solver_name(std::string name);
    [[nodiscard]] const std::string& solver_name() const noexcept;

    void set_verbose(bool verbose) noexcept;
    [[nodiscard]] bool verbose() const noexcept;

    void set_output_directory(std::filesystem::path directory);
    [[nodiscard]] const std::filesystem::path& output_directory() const noexcept;

    void add_stage_observer(StageObserver observer);

    void reset_telemetry();
    [[nodiscard]] const SolverTelemetry& telemetry() const noexcept;

    [[nodiscard]] std::shared_ptr<DGMesh> mesh() const noexcept { return mesh_; }
    [[nodiscard]] std::shared_ptr<DGSpace> space() const;
    [[nodiscard]] int total_dofs() const;

    [[nodiscard]] virtual Teuchos::RCP<const TpetraCrsMatrix> get_system_matrix() const = 0;

protected:
    void begin_stage(Stage stage) const;
    void end_stage(Stage stage) const;

    void increment_steps(int steps = 1) noexcept;
    void increment_rhs_evaluations(int rhs = 1) const noexcept;
    void increment_output_frames(int frames = 1) noexcept;

    void log(Stage stage, const std::string& message) const;
    void log(const std::string& message) const;

    [[nodiscard]] std::filesystem::path make_output_path(const std::string& stem,
                                                         const std::string& extension = "") const;

    static std::string stage_to_string(Stage stage);

    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<DGAssembler> assembler_;

private:
    using Clock = std::chrono::steady_clock;

    void notify_observers(Stage stage) const;

    std::string solver_name_;
    std::filesystem::path output_directory_;
    bool verbose_{true};

    mutable SolverTelemetry telemetry_;
    mutable std::array<bool, static_cast<std::size_t>(Stage::Count)> active_stage_flags_{};
    mutable std::array<Clock::time_point, static_cast<std::size_t>(Stage::Count)>
        stage_start_time_{};
    std::vector<StageObserver> observers_;
};

/**
 * @brief Laplace equation DG solver
 */
class LaplaceDGSolver : public DGSolverBase {
public:
    LaplaceDGSolver(std::shared_ptr<DGMesh> mesh, double penalty_parameter = 10.0);

    // Delete copy, default move
    LaplaceDGSolver(const LaplaceDGSolver&) = delete;
    LaplaceDGSolver& operator=(const LaplaceDGSolver&) = delete;
    LaplaceDGSolver(LaplaceDGSolver&&) noexcept = default;
    LaplaceDGSolver& operator=(LaplaceDGSolver&&) noexcept = default;

    /**
     * @brief Solve Laplace equation with optional source term
     */
    [[nodiscard]] DView1 solve(std::function<double(const Vec2&)> source_func = nullptr);

    [[nodiscard]] Teuchos::RCP<const TpetraCrsMatrix> get_system_matrix() const override;

    /**
     * @brief Get assembled RHS vector
     */
    [[nodiscard]] Teuchos::RCP<const TpetraMultiVector> get_rhs() const noexcept;

    /**
     * @brief Compute L2 and H1 errors against exact solution
     */
    [[nodiscard]] std::map<std::string, double>
    compute_error(std::function<double(const Vec2&)> exact_solution,
                  std::function<Vec2(const Vec2&)> exact_gradient = nullptr) const;

private:
    std::shared_ptr<LaplaceWeakFormulation> weak_form_;
};

/**
 * @brief Advection equation DG solver
 */
class AdvectionDGSolver : public DGSolverBase {
public:
    AdvectionDGSolver(std::shared_ptr<DGMesh> mesh, const Vec2& advection_velocity);

    // Delete copy, default move
    AdvectionDGSolver(const AdvectionDGSolver&) = delete;
    AdvectionDGSolver& operator=(const AdvectionDGSolver&) = delete;
    AdvectionDGSolver(AdvectionDGSolver&&) noexcept = default;
    AdvectionDGSolver& operator=(AdvectionDGSolver&&) noexcept = default;

    /**
     * @brief Solve advection equation with time stepping
     */
    [[nodiscard]] std::vector<Teuchos::RCP<TpetraMultiVector>>
    solve(std::function<double(const Vec2&)> initial_condition, double T_final, double dt,
          std::shared_ptr<BoundaryCondition> boundary_condition = nullptr, int save_every = 1);

    [[nodiscard]] Teuchos::RCP<const TpetraCrsMatrix> get_system_matrix() const override;

private:
    std::shared_ptr<AdvectionWeakFormulation> weak_form_;
    Vec2 advection_velocity_;

    // Precomputed operators for time stepping
    Teuchos::RCP<const TpetraCrsMatrix> L_operator_;    // Spatial operator
    Teuchos::RCP<const TpetraMultiVector> F_boundary_;  // Boundary forcing
    std::vector<DView2> M_inv_blocks_;                  // Mass matrix inverse blocks per element

    /**
     * @brief Precompute mass matrix inverse blocks
     */
    void compute_mass_matrix_inverse_blocks();

    /**
     * @brief Apply inverse mass matrix M^{-1} * vec (global vector, one Tpetra apply per block)
     */
    [[nodiscard]] Teuchos::RCP<TpetraMultiVector>
    apply_mass_inv(const Teuchos::RCP<const TpetraMultiVector>& vec) const;

    /**
     * @brief Project initial condition using L2 projection
     */
    [[nodiscard]] Teuchos::RCP<TpetraMultiVector>
    project_initial_condition(std::function<double(const Vec2&)> u0_func);

    /**
     * @brief Time stepping using SSP-RK3 (Strong Stability Preserving Runge-Kutta 3rd order)
     */
    [[nodiscard]] Teuchos::RCP<TpetraMultiVector>
    time_step_ssp_rk3(const Teuchos::RCP<TpetraMultiVector>& u_n, double dt) const;

    /**
     * @brief Compute RHS for time stepping: M^{-1} * (L*u + F_bc)
     */
    [[nodiscard]] Teuchos::RCP<TpetraMultiVector>
    compute_rhs(const Teuchos::RCP<TpetraMultiVector>& u) const;

    /**
     * @brief CFL number for the given dt: |advection_velocity_| * dt / h_min. Unlike the
     * compressible solvers, the advection velocity is spatially and temporally constant, so
     * this only needs the mesh's minimum element size, computed once, rather than a per-step
     * quadrature-point loop.
     */
    [[nodiscard]] double compute_cfl(double dt) const;
};

/**
 * @brief Base class for compressible flow solvers (Euler, Navier-Stokes)
 */
class CompressibleDGSolverBase : public DGSolverBase {
public:
    using StateVector = std::vector<DView2>;

    [[nodiscard]] Teuchos::RCP<const TpetraCrsMatrix> get_system_matrix() const override;

    /**
     * @brief True if the most recent solve() detected a non-finite (NaN/Inf) state and
     * aborted early. The returned frame history is then a partial run, not a completed one --
     * callers that care about correctness (as opposed to just inspecting the frames up to
     * failure) should check this rather than infer failure from frame/step counts.
     */
    [[nodiscard]] bool has_diverged() const noexcept { return diverged_; }

    /**
     * @brief Step-control outcome of the most recent solve()/solve_to_steady_state() call.
     * Reset at the start of each call.
     */
    struct StepControlStats {
        /// Simulated time actually reached by the last time-accurate solve() (equals T_final on
        /// a completed run: the last step is clipped so the run never overshoots T_final).
        double final_time = 0.0;
        /// Step attempts rejected and retried with dt/2 (any cause), and how many of them were
        /// rejected because an SSPRK3 stage needed its increment scaled by alpha < 1 to stay
        /// realizable (time-accurate mode only).
        int rejected_steps = 0;
        int admissibility_rejections = 0;
        /// Stages whose increment the realizability limiter scaled by alpha < 1 (in time-accurate
        /// mode each such stage triggers a rejection; in steady mode the scaling is accepted).
        int admissibility_limited_stages = 0;
        /// solve_to_steady_state only: whether the residual dropped below residual_tol, or the
        /// loop instead stopped because max_steps was exhausted (the returned frames are then
        /// NOT a converged steady state).
        bool steady_converged = false;
        bool reached_max_steps = false;
    };
    [[nodiscard]] const StepControlStats& step_control_stats() const noexcept {
        return step_stats_;
    }

    /**
     * @brief Enable/disable the troubled-cell-indicator + reconstruction-technique limiter,
     * applied after every RK stage.
     *
     * Scoped narrowly on purpose: it only supports order-1 quad elements (Order1QuadBasisMap's
     * mode 1 is exactly the x-linear coefficient and mode 3 is exactly the xy cross term at
     * that order) and limits in x only. That's enough for a quasi-1D shock-tube-style problem;
     * a general 2D/any-order limiter is a separate, larger undertaking. Throws
     * std::invalid_argument if the mesh/basis don't match when enabling.
     *
     * If set_reconstruction_technique() was never called, enabling lazily defaults to
     * {PerssonPeraireIndicator, WenoReconstruction} -- the literature-preferred combination
     * that replaced this project's original always-on characteristic-variable minmod (kept
     * available as MinmodReconstruction, paired with AlwaysTroubledIndicator, for
     * regression-comparison purposes; plain/TVB minmod was measured to make the Sod shock
     * tube test *less* accurate than no limiter at all -- see sod_shock_tube_test.cpp).
     *
     * Honest characterization of what this actually buys you (measured, not assumed -- see
     * sod_shock_tube_test.cpp and smooth_advection_limiter_test.cpp):
     *   - On a mild, already-well-resolved problem (the standard Sod shock tube), indicator+WENO
     *     does NOT beat plain unlimited on raw L2/max error -- unlimited is already quite
     *     accurate there. It DOES substantially suppress the unphysical density overshoot
     *     unlimited produces (Gibbs oscillation past the exact solution's true bounds), and it
     *     recovers most of the accuracy old always-on minmod loses.
     *   - Isolated from the indicator (forcing reconstruction onto every cell via
     *     AlwaysTroubledIndicator on a smooth advected density profile), WENO's smoothness-
     *     weighted blend measurably preserves a smooth extremum better than plain minmod, which
     *     has a hard cutoff at any local max/min regardless of how smooth the data actually is.
     *   - The scenario where this stops being a marginal accuracy question and becomes load-
     *     bearing: a genuinely demanding problem (Toro's "123" double-rarefaction near-vacuum
     *     test on a coarse mesh) where the unlimited solver produces non-finite output outright,
     *     while indicator+WENO survives and stays reasonably close to the exact solution. That
     *     is this limiter's real purpose -- robustness on hard problems, not a free accuracy win
     *     on easy ones.
     */
    void set_limiter_enabled(bool enabled);

    /**
     * @brief Inject the troubled-cell indicator + reconstruction technique pair used once the
     * limiter is enabled. Must be called (if at all) BEFORE set_limiter_enabled(true); if
     * never called, set_limiter_enabled(true) lazily default-constructs
     * {PerssonPeraireIndicator, WenoReconstruction} sized to this solver's actual n_vars.
     */
    void set_reconstruction_technique(std::shared_ptr<TroubledCellIndicator> indicator,
                                      std::shared_ptr<ReconstructionTechnique> technique);

    /**
     * @brief Inject the strategy used to advance the state given per-element dt(s). Defaults
     * (lazily, if never called) to SSPRK3TimeIntegrator -- bit-identical behavior to before this
     * setter existed for the time-accurate solve(...) path.
     */
    void set_time_integrator(std::shared_ptr<TimeIntegrator> integrator);

    /**
     * @brief Inject the strategy used to turn per-element stability rates into actual dt(s).
     * Only consulted by solve_to_steady_state(...) -- the time-accurate solve(...) path always
     * uses its own caller-supplied scalar dt, uniformly. Defaults (lazily, if never called) to
     * LocalTimestepController for solve_to_steady_state.
     */
    void set_timestep_controller(std::shared_ptr<TimestepController> controller);

    /**
     * @brief Optional per-step observer for solve_to_steady_state(...)'s residual history:
     * fired every pseudo-step (not throttled by save_every, which is far too coarse for a
     * genuine residual-decay analysis -- e.g. exponential-vs-power-law classification needs a
     * dense, evenly-spaced history) right after residual_norm is computed, before the existing
     * save_every-gated logging/frame-saving. Default nullptr -- zero behavior change for every
     * existing caller that doesn't opt in. Exists so external validation code (see
     * dgfem/diagnostics/channel_flow_diagnostics.hpp's classify_residual_decay) can capture the
     * history without solve_to_steady_state itself needing to know about storage/subsampling
     * policy -- that's the callback body's job.
     */
    using ResidualStepCallback = std::function<void(
        int step, double residual_norm, const std::vector<double>& residual_norm_per_var)>;
    void set_residual_callback(ResidualStepCallback callback) {
        residual_callback_ = std::move(callback);
    }

    /**
     * @brief Optional normalised steady stop criterion for solve_to_steady_state (W5b; see
     * steady_convergence.hpp for the definitions). When set, every pseudo-step records the
     * per-equation L2 norms of the assembled residual in a SteadyResidualMonitor, and the solve
     * also stops (steady_converged = true) once the criterion passes -- in addition to the
     * existing raw absolute test residual_norm < residual_tol (pass residual_tol = 0 to use the
     * criterion alone). Unset (default): behaviour is unchanged.
     */
    void set_steady_convergence_criterion(SteadyConvergenceCriterion criterion) {
        steady_criterion_ = std::move(criterion);
    }
    void clear_steady_convergence_criterion() { steady_criterion_.reset(); }
    /** Normalised residual history of the last solve_to_steady_state (empty if no criterion). */
    [[nodiscard]] const std::vector<SteadyResidualRecord>& steady_residual_history() const {
        return steady_history_;
    }

protected:
    CompressibleDGSolverBase(std::shared_ptr<DGMesh> mesh,
                             std::shared_ptr<EulerWeakFormulation> weak_form,
                             std::string solver_label);

    [[nodiscard]] StateVector assemble_residual(const StateVector& u_coeffs) const;
    void compute_mass_matrix_inverse_blocks();
    [[nodiscard]] StateVector apply_mass_inv(const StateVector& vec) const;
    [[nodiscard]] StateVector project_initial_condition(std::function<DynVec(const Vec2&)> u0_func);
    [[nodiscard]] StateVector time_step_ssp_rk3(const StateVector& u_n, double dt) const;
    [[nodiscard]] double compute_max_cfl(const StateVector& u_coeffs, double dt) const;
    // Per-element explicit-stability rate (1/dt), via the weak-form's compute_local_stability_
    // rate virtual chain -- shared by compute_max_cfl (global) and TimestepController-based
    // local time-stepping.
    [[nodiscard]] std::vector<double>
    compute_local_stability_rates(const StateVector& u_coeffs) const;
    // Per-element diagonal source-term linearization, via the weak-form's
    // compute_source_jacobian_diag virtual chain -- feeds ResidualContext::
    // source_jacobian_diag_func for PointImplicitTimeIntegrator (and any future scheme that
    // wants it). Structurally identical to compute_local_stability_rates above.
    [[nodiscard]] std::vector<DynVec>
    compute_source_jacobian_diag(const StateVector& u_coeffs) const;
    [[nodiscard]] std::vector<DView2>
    run_time_integration(std::function<DynVec(const Vec2&)> initial_condition, double T_final,
                         double dt, int save_every);
    /**
     * @brief Pseudo-transient (local-time-stepping-friendly) solve for a steady-state
     * calculation: no physical T_final, since local per-element dt gives every element a
     * different notional "time" -- stops after max_steps or once the residual L2 norm drops
     * below residual_tol, whichever comes first. Saves a frame every save_every steps (and
     * always the first/last). target_cfl is the safety factor applied to the per-element
     * stability-rate estimate (compute_local_stability_rates); the corrected rate formula
     * empirically tolerates up to ~1.3 before any sign of instability, but 1.0 is the
     * conservative default.
     */
    [[nodiscard]] std::vector<DView2>
    solve_to_steady_state(std::function<DynVec(const Vec2&)> initial_condition, int max_steps,
                          double residual_tol, int save_every = 1, double target_cfl = 1.0);
    [[nodiscard]] std::pair<double, double>
    compute_density_range(const StateVector& u_coeffs) const;

    /**
     * @brief Steady solve by pseudo-transient continuation Newton (W5b, see
     * pseudo_transient_newton.hpp): local pseudo-time steps CFL / rate_e from
     * compute_local_stability_rates, the coloured FD Jacobian of the mass-inverted residual,
     * KLU2 (or ILU(k)-GMRES) with a reused symbolic factorisation, compute_max_physical_step as
     * the admissibility bound (rho, p > 0). The stop criterion is config.criterion (normalised
     * per-equation residuals of M^{-1} R). Requires the limiter to be disabled (a limiter is a
     * non-smooth projection, see ImplicitEulerNewtonTimeIntegrator's SCOPE note).
     * steady_converged/reached_max_steps in step_control_stats() are set accordingly.
     */
    [[nodiscard]] PseudoTransientResult
    solve_to_steady_state_ptc(std::function<DynVec(const Vec2&)> initial_condition,
                              const PseudoTransientConfig& config);
    /** Flat (n_elem x n_basis*n_vars) copy of a per-element state, the frame layout. */
    [[nodiscard]] DView2 flatten_state(const StateVector& state) const;

    // Populates ResidualContext::max_physical_step (see that field's doc comment in
    // time_integrator_base.hpp): the largest alpha in [0,1] such that u + alpha*delta stays
    // physically realizable (rho >= tau*rho_base, p >= tau*p_base) for the supported
    // four-variable state at every volume quadrature point, not just at the DG
    // coefficients. Conservative bisection (not an exact root solve): pressure is quadratic in
    // alpha, so a naive single-crossing assumption could be wrong in general, but bisection here
    // only ever ACCEPTS an alpha it explicitly re-checked as feasible -- worst case it returns a
    // smaller alpha than the true supremum (extra caution), never an infeasible one.
    [[nodiscard]] double compute_max_physical_step(const StateVector& u,
                                                   const StateVector& delta) const;

    // Populates ResidualContext::element_adjacency (see that field's doc comment): the plain
    // per-element face-neighbor id list (periodic wraparounds included, -1/self entries
    // dropped), derived from neighbor_connectivity_ -- no new mesh walk beyond that, just a
    // format conversion (ElementNeighbor's classified direction is irrelevant here; an
    // FD-Jacobian coloring pass only needs "is e adjacent to e'", not which face/axis).
    // neighbor_connectivity_ is normally only built when the limiter is enabled
    // (set_limiter_enabled), so this lazily builds it on first use if still empty -- Jacobian
    // coloring needs it regardless of limiter state. Lazily fills a mutable cache (same pattern
    // as time_integrator_ below), so this stays callable from time_step_ssp_rk3's const path.
    [[nodiscard]] std::vector<std::vector<int>> build_element_adjacency_list() const;

    // Builds a ResidualContext with every field this class knows how to populate (rhs_func,
    // limiter_func, source_jacobian_diag_func, max_physical_step, element_adjacency) wired up --
    // shared by time_step_ssp_rk3 and solve_to_steady_state, which need the identical wiring but
    // differ in how/when they set the one remaining mandatory field, rhs_at_u_n (that field is
    // deliberately NOT set here: time_step_ssp_rk3 sets it once from u_n; solve_to_steady_state
    // re-sets it every pseudo-step from its own freshly-assembled residual -- see each call
    // site).
    [[nodiscard]] ResidualContext make_residual_context() const;

    std::shared_ptr<EulerWeakFormulation> weak_form_;
    double gamma_;

private:
    std::vector<DView2> M_inv_blocks_;
    std::string solver_label_;
    mutable StateVector residual_buffer_;
    bool diverged_{false};
    StepControlStats step_stats_;

    bool limiter_enabled_{false};
    mutable NeighborConnectivity neighbor_connectivity_;
    mutable std::vector<double> element_dx_;

    mutable std::shared_ptr<TimeIntegrator> time_integrator_;
    std::shared_ptr<TimestepController> timestep_controller_;
    ResidualStepCallback residual_callback_;
    std::optional<SteadyConvergenceCriterion> steady_criterion_;
    std::vector<SteadyResidualRecord> steady_history_;
    std::shared_ptr<TroubledCellIndicator> troubled_cell_indicator_;
    std::shared_ptr<ReconstructionTechnique> reconstruction_technique_;

    void build_neighbor_connectivity() const;

    [[nodiscard]] std::vector<DView2> flatten_frames(const std::vector<StateVector>& frames) const;
};

/**
 * @brief Euler equations DG solver
 */
class EulerDGSolver : public CompressibleDGSolverBase {
public:
    EulerDGSolver(std::shared_ptr<DGMesh> mesh, double gamma = 1.4);
    EulerDGSolver(std::shared_ptr<DGMesh> mesh, std::shared_ptr<EulerWeakFormulation> weak_form);

    // Delete copy, default move
    EulerDGSolver(const EulerDGSolver&) = delete;
    EulerDGSolver& operator=(const EulerDGSolver&) = delete;
    EulerDGSolver(EulerDGSolver&&) noexcept = default;
    EulerDGSolver& operator=(EulerDGSolver&&) noexcept = default;

    [[nodiscard]] std::vector<DView2> solve(std::function<DynVec(const Vec2&)> initial_condition,
                                            double T_final, double dt, int save_every = 1);

    using CompressibleDGSolverBase::flatten_state;
    using CompressibleDGSolverBase::solve_to_steady_state;
    using CompressibleDGSolverBase::solve_to_steady_state_ptc;
};

/**
 * @brief Navier-Stokes solver with independent implementation
 */
class NavierStokesDGSolver : public CompressibleDGSolverBase {
public:
    NavierStokesDGSolver(std::shared_ptr<DGMesh> mesh, double gamma = 1.4,
                         double dynamic_viscosity = 1.0e-3, double prandtl = 0.72,
                         double penalty_prefactor = 5.0);

    // Accepts any pre-built NavierStokesWeakFormulation-derived instance, mirroring
    // EulerDGSolver's (mesh, weak_form) overload above.
    NavierStokesDGSolver(std::shared_ptr<DGMesh> mesh,
                         std::shared_ptr<NavierStokesWeakFormulation> weak_form);

    // Delete copy, default move
    NavierStokesDGSolver(const NavierStokesDGSolver&) = delete;
    NavierStokesDGSolver& operator=(const NavierStokesDGSolver&) = delete;
    NavierStokesDGSolver(NavierStokesDGSolver&&) noexcept = default;
    NavierStokesDGSolver& operator=(NavierStokesDGSolver&&) noexcept = default;

    [[nodiscard]] std::vector<DView2> solve(std::function<DynVec(const Vec2&)> initial_condition,
                                            double T_final, double dt, int save_every = 1);

    using CompressibleDGSolverBase::flatten_state;
    using CompressibleDGSolverBase::solve_to_steady_state;
    using CompressibleDGSolverBase::solve_to_steady_state_ptc;
};

}  // namespace dgfem
