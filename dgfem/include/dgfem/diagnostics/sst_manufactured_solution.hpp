/**
 * @file sst_manufactured_solution.hpp
 * @brief W7 manufactured-solution (MMS) gates of the coupled six-state SST discretisation:
 *        Gate 3 (k alone, omega alone on a frozen mean flow) and Gate 5 (all six variables).
 *
 * Unsteady manufactured fields on the unit square (t >= 0), smooth and non-polynomial:
 *
 *   rho   = 1 + 0.1 sin(pi x + 0.5 + 0.8 t_m) cos(pi y + 0.25)
 *   u     = 0.5  + 0.1 cos(pi x + 0.6 t_m) sin(pi y + 0.3)
 *   v     = 0.15 + 0.1 sin(pi x + 0.2) cos(pi y - 0.5 t_m)
 *   T     = (1/gamma) (1 + 0.1 cos(pi x + 0.1 - 0.4 t_m) sin(pi y + 0.7)),  p = rho T (R = 1)
 *   k     = k0 (1 + a_k sin(pi x + 0.4 + 0.7 t_k) cos(0.8 pi y + 0.2))
 *   omega = w0 (1 + a_w cos(0.9 pi x - 0.3 + 0.5 t_w) sin(pi y + 0.9))
 *
 * with t_m, t_k, t_w = t for the evolved variables and 0 for frozen ones (Gate 3: the frozen mean
 * flow and the frozen other turbulence variable are steady), and the analytic "wall distance"
 * d = y + d0 (a notional wall at y = -d0; F1 then falls from ~1 at y = 0 to ~0 at y = 1).
 *
 * The forcing S = dU/dt + div(F_inv - F_visc) - S_model of every equation is evaluated exactly (to
 * rounding) by nested forward-mode automatic differentiation (a 3-direction dual number (x, y, t)
 * nested twice, so the flux divergence gets the second derivatives it needs) of a templated
 * implementation of the TMR SST closure written from plans/sst_model_specification.md ("Strong
 * form", "Blending and eddy viscosity", L2/L3), independent of SSTFrozenMeanModel. The mean flow
 * is the D2 convention (rho E excludes rho k, no -2/3 rho k in momentum/energy), turbulent stress
 * mu_t (2S - 2/3 div u I) and heat flux mu_t gamma/(Pr_t (gamma-1)) grad T. Column 5 is rho*omega
 * or rho*ln(omega/omega_ref) (SSTOmegaVariable); on the log path the source is the spec L2 boxed
 * equation including Gamma_omega |grad log_omega|^2.
 */

#pragma once

#include "dgfem/solver/dg_residual_operator.hpp"
#include "dgfem/turbulence/sst_coupled_residual.hpp"
#include "dgfem/turbulence/sst_coupled_solver.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cstdint>

#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace dgfem {

class DGMesh;

/** Which variables evolve: Gate 3 k alone, Gate 3 omega alone, Gate 5 all six. */
enum class SSTManufacturedCase { K_ONLY, OMEGA_ONLY, ALL };

[[nodiscard]] std::string to_string(SSTManufacturedCase which);

struct SSTManufacturedParameters {
    SSTManufacturedCase which = SSTManufacturedCase::ALL;
    SSTOmegaVariable omega_variable = kDefaultSSTOmegaVariable;
    double omega_ref = 1.0;
    double gamma = 1.4;
    double molecular_viscosity = 1.0e-3;
    double prandtl = 0.72;
    double turbulent_prandtl = 0.9;
    /// Amplitude of the density variation (rho = 1 + rho_amplitude sin(..) cos(..)). 0 makes the
    /// frozen Gate 3 density exactly representable (no inter-element density jumps).
    double rho_amplitude = 0.1;
    /// Amplitude of the velocity variation (u = 0.5 + a cos(..) sin(..), v = 0.15 + a ...). 0 gives
    /// a uniform mean flow (no strain: P_k = 0) whose projection is exact.
    double velocity_amplitude = 0.1;
    /// Diagnostic: a LINEAR mean velocity (u = 0.5 + a (0.8 x + 0.6 y - 0.7), v = 0.15 +
    /// a (0.5 x - 0.8 y + 0.15), a = velocity_amplitude): constant strain, reproduced exactly by
    /// the L2 projection on any Q_p (p >= 1) mapped-bilinear element.
    bool linear_velocity = false;
    double k0 = 0.04;
    double k_amplitude = 0.2;
    double omega0 = 5.0;
    double omega_amplitude = 0.2;
    /// d = y + wall_offset (analytic wall distance of a notional wall at y = -wall_offset).
    double wall_offset = 0.45;
    /// true: every field is evaluated at t = 0 whatever t is passed (steady manufactured solution,
    /// dU/dt = 0; used by run_sst_manufactured_steady).
    bool steady = false;
    /// TEST HOOK (negative control): the manufactured strong form omits this fraction of the
    /// log-path Gamma_omega |grad log_omega|^2 source, i.e. the forcing is built from a model with
    /// a missing term. 0 (default) = the correct model. The steady gates must detect 1.
    double test_omit_gradient_term = 0.0;
};

/** Diagnostics of the closure along the exact solution (branch margins > 1: switch inactive). */
struct SSTManufacturedClosureInfo {
    double F1 = 0.0;
    double F2 = 0.0;
    double mu_t = 0.0;
    /// max(A, B) branch of arg1/arg2: A/B with A = sqrt(k)/(beta* omega d), B = 500 nu/(d^2 omega).
    double arg_ratio = 0.0;
    /// min(max(A,B), C) branch of arg1: C / max(A, B) (> 1: C inactive).
    double cd_ratio = 0.0;
    /// mu_t denominator: a1 omega / (Omega F2) (> 1: the SST limiter is inactive).
    double viscosity_limiter_ratio = 0.0;
    /// k production limiter: 20 beta* rho omega k / P (> 1 or P <= 0: inactive).
    double production_limiter_ratio = 0.0;
    /// log-path realizability: omega / (3 lambda_max(S*)) (> 1: inactive).
    double realizability_ratio = 0.0;
};

/**
 * Terms of the strong form at one point: U (conserved, column 5 per omega_variable), dU/dt,
 * the flux divergence div(F_inv - F_visc), and the model source S_model; the manufactured forcing
 * is source() = dU/dt + div - S_model.
 */
struct SSTManufacturedTerms {
    std::array<double, 6> conserved{};
    std::array<double, 6> time_derivative{};
    std::array<double, 6> flux_divergence{};
    std::array<double, 6> model_source{};
    std::array<double, 6> forcing{};
};

/** Analytic manufactured solution and its exact forcing. */
class SSTManufacturedSolution {
public:
    explicit SSTManufacturedSolution(const SSTManufacturedParameters& parameters);

    [[nodiscard]] const SSTManufacturedParameters& parameters() const noexcept { return prm_; }

    /** Primitive fields {rho, u, v, p, k, omega} (physical omega). */
    [[nodiscard]] std::array<double, 6> primitive(const Vec2& x, double t) const;
    /** Conserved U6 with column 5 = rho*omega or rho*ln(omega/omega_ref). */
    [[nodiscard]] std::array<double, 6> conserved(const Vec2& x, double t) const;
    /** Forcing S with dU/dt + div F_inv = div F_visc + S_model + S for the exact solution. */
    [[nodiscard]] std::array<double, 6> source(const Vec2& x, double t) const;
    /** All strong-form terms (for the finite-difference cross-check). */
    [[nodiscard]] SSTManufacturedTerms terms(const Vec2& x, double t) const;
    /** Closure diagnostics of the exact solution at (x, t). */
    [[nodiscard]] SSTManufacturedClosureInfo closure_info(const Vec2& x, double t) const;
    /** Analytic wall distance y + wall_offset. */
    [[nodiscard]] double wall_distance(const Vec2& x) const noexcept {
        return x[1] + prm_.wall_offset;
    }
    /** true for the columns that evolve in this case (Gate 3: 4 or 5 only). */
    [[nodiscard]] bool evolves(int column) const noexcept;

private:
    SSTManufacturedParameters prm_;
};

/**
 * DGResidualOperator adding the manufactured forcing int phi_i S(x, t) dK to the volume residual of
 * a wrapped SSTCoupledResidualOperator (every other term delegates unchanged). The time t is
 * shared with the boundary data through the time pointer.
 */
class SSTManufacturedResidualOperator final : public DGResidualOperator {
public:
    SSTManufacturedResidualOperator(std::shared_ptr<SSTCoupledResidualOperator> base,
                                    std::shared_ptr<const SSTManufacturedSolution> solution,
                                    std::shared_ptr<double> time);

    [[nodiscard]] int get_n_vars() const noexcept override { return 6; }
    void prepare_residual(const std::vector<DView2>& state, const DGMesh& mesh) const override {
        base_->prepare_residual(state, mesh);
    }
    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& state,
                                         const ElementData& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;
    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const override {
        return base_->interior_face_residual(elem_L, elem_R, state_L, state_R, face_data_L,
                                             face_data_R, std::move(dg_space), permutation);
    }
    [[nodiscard]] DView2
    boundary_face_residual(int elem_id, int face_id, const DView2& state, const FaceData& face_data,
                           std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                           std::shared_ptr<DGSpace> dg_space) const override {
        return base_->boundary_face_residual(elem_id, face_id, state, face_data,
                                             std::move(mean_boundary), std::move(dg_space));
    }

    // Allocation-free variants (W41): delegate to the base's *_into kernels and add the forcing in
    // place (OpenMP-safe; the allocating fallback deadlocks under Kokkos::OpenMP).
    void reserve_thread_scratch(int n_basis, int n_vol_quad) const override {
        base_->reserve_thread_scratch(n_basis, n_vol_quad);
    }
    void volume_residual_into(int elem_id, const DView2& state, const ElementData& elem_data,
                              const std::shared_ptr<DGSpace>& dg_space,
                              const DView2& out) const override;
    void interior_face_residual_into(int elem_L, int elem_R, const DView2& state_L,
                                     const DView2& state_R, const FaceData& face_data_L,
                                     const FaceData& face_data_R,
                                     const std::shared_ptr<DGSpace>& dg_space,
                                     const IView1& permutation, const DView2& out_L,
                                     const DView2& out_R) const override {
        base_->interior_face_residual_into(elem_L, elem_R, state_L, state_R, face_data_L,
                                           face_data_R, dg_space, permutation, out_L, out_R);
    }
    void boundary_face_residual_into(int elem_id, int face_id, const DView2& state,
                                     const FaceData& face_data,
                                     const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
                                     const std::shared_ptr<DGSpace>& dg_space,
                                     const DView2& out) const override {
        base_->boundary_face_residual_into(elem_id, face_id, state, face_data, mean_boundary,
                                           dg_space, out);
    }

    [[nodiscard]] const std::shared_ptr<SSTCoupledResidualOperator>& base() const noexcept {
        return base_;
    }

private:
    void add_forcing(const ElementData& elem_data, const std::shared_ptr<DGSpace>& dg_space,
                     const DView2& R) const;

    std::shared_ptr<SSTCoupledResidualOperator> base_;
    std::shared_ptr<const SSTManufacturedSolution> solution_;
    std::shared_ptr<double> time_;
};

struct SSTManufacturedOptions {
    SSTManufacturedParameters solution;
    int cells_per_side = 4;
    int order = 1;
    double distortion = 0.0;  ///< make_unit_square_quad_mesh interior-vertex distortion
    double penalty_prefactor = 5.0;
    /// sst.model_velocity_gradient of the coupled operator (W9; default lifted).
    SSTModelVelocityGradient model_velocity_gradient = SSTModelVelocityGradient::LIFTED;
    double t_final = 0.5;
    /// dt = cfl * SSTCoupledSolver::max_stable_dt (of the projected initial state), additionally
    /// capped by max_dt (<= 0: no cap), rounded down to hit t_final exactly.
    double cfl = 0.5;
    double max_dt = 0.0;
    /// If non-empty: VTK of the pointwise error U_h - U (projected) plus F1 and mu_t/mu at t_final.
    std::string vtk_error_file;
};

struct SSTManufacturedResult {
    int cells_per_side = 0;
    int order = 0;
    double h = 0.0;
    int n_steps = 0;
    double dt = 0.0;
    /// ||U_h - U||_L2 per conserved column at t_final, and the same for the L2 projection of the
    /// exact solution at t_final (the best-approximation reference).
    std::array<double, 6> l2_error{};
    std::array<double, 6> l2_projection_error{};
    /// Specific scalars: ||k_h - k|| and ||phi5_h - phi5|| (phi5 = omega or ln(omega/omega_ref)).
    double l2_error_k = 0.0;
    double l2_error_phi5 = 0.0;
    /// Ranges of the exact closure at the volume quadrature points at t_final.
    double F1_min = 0.0;
    double F1_max = 0.0;
    double mu_t_ratio_min = 0.0;  ///< mu_t / mu
    double mu_t_ratio_max = 0.0;
    double arg_ratio_min = 0.0;
    double cd_ratio_min = 0.0;
    double viscosity_limiter_ratio_min = 0.0;
    double production_limiter_ratio_min = 0.0;
    double realizability_ratio_min = 0.0;
    /// Closure activation counts of the discrete run (SSTFrozenMeanModel::activation_counts()).
    std::int64_t k_clipped = 0;
    std::int64_t production_limited = 0;
    std::int64_t realizability_clipped = 0;
    std::int64_t evaluations = 0;
    double wall_seconds = 0.0;
};

/**
 * Runs one time-accurate MMS case: unit-square quad mesh, all sides FAR_FIELD with the exact
 * time-dependent primitive state, k/omega Dirichlet and inflow data exact; L2 projection of the
 * exact solution at t = 0; SSPRK3 (Shu--Osher) to t_final with the forcing and boundary data at
 * the stage times; frozen columns (Gate 3) have their right-hand side set to zero.
 */
[[nodiscard]] SSTManufacturedResult run_sst_manufactured(const SSTManufacturedOptions& options);

/**
 * Steady MMS: the manufactured solution with parameters.steady = true (forced to true) is a
 * steady solution of the forced equations; the discrete steady state U_h (R_h(U_h) = 0) is reached
 * by explicit SSPRK3 pseudo-time marching with LOCAL time steps dt_e = cfl / rate_e
 * (SSTCoupledSolver::local_max_stable_dt of the projected exact state), starting from the L2
 * projection of the exact solution. The steady state does not depend on dt, so ||U_h - U|| is a
 * purely spatial error (no temporal error at all). Frozen columns (Gate 3) keep their projected
 * exact values (their right-hand side is zeroed).
 *
 * Normalised residual: r = max over evolved columns c of ||(M^-1 R(U))_c||_L2 / ||(M^-1
 * R(U_0))_c||_L2, i.e. the reduction of the pseudo-time derivative relative to the truncation
 * residual of the projected exact solution U_0. The march stops when r <= residual_tolerance
 * (converged), or on a plateau (r <= plateau_threshold and the minimum r has not decreased by a
 * factor plateau_factor over the last plateau_checks checks; the error has then stopped changing
 * and is reported with plateau = true), or at max_steps / max_wall_seconds (not converged).
 */
/**
 * DIAGNOSTIC ONLY (W7c even-p study): gradient of the frozen mean velocity fed to the SST model
 * state (strain, vorticity) through SSTCoupledResidualOperator::
 * set_diagnostic_model_velocity_gradient. NONE: the production broken gradient. EXACT: analytic
 * grad u, grad v. LIFTED: full lifting of the projected rho, rho u, rho v (trace average on
 * interior faces, exact value on boundary faces, element mass-inverse solve), then
 * grad u = (G_rho_u - u G_rho) / rho. Computed once from the initial projection, so only valid
 * when the mean columns are frozen (Gate 3: k_only / omega_only).
 */
enum class SSTManufacturedGradOverride { NONE, EXACT, LIFTED };

struct SSTManufacturedSteadyOptions {
    SSTManufacturedParameters solution;
    /// DIAGNOSTIC ONLY; see SSTManufacturedGradOverride. Requires a frozen mean when not NONE.
    SSTManufacturedGradOverride grad_override = SSTManufacturedGradOverride::NONE;
    int cells_per_side = 4;
    int order = 1;
    double distortion = 0.0;
    double penalty_prefactor = 5.0;
    /// sst.model_velocity_gradient of the coupled operator (W9; default lifted).
    SSTModelVelocityGradient model_velocity_gradient = SSTModelVelocityGradient::LIFTED;
    double cfl = 0.8;
    double residual_tolerance = 1.0e-10;
    int max_steps = 200000;
    double max_wall_seconds = 540.0;
    int check_interval = 50;
    int plateau_checks = 40;
    double plateau_factor = 0.5;
    /// A plateau is only declared once r <= plateau_threshold: before that the residual can stay
    /// near 1e-2 for many checks while the initial transient is advected out of the domain.
    double plateau_threshold = 1.0e-6;
    /// > 0: also stop (converged, stopped_by_iteration_error) once the estimated iteration error
    /// (see SSTManufacturedSteadyResult::iteration_error_ratio) is <= this fraction of the
    /// discretisation error for 3 consecutive checks. 0 (default): residual tolerance only.
    double iteration_error_fraction = 0.0;
    /// If non-empty: VTK of the pointwise error U_h - U (projected) plus F1 and mu_t/mu.
    std::string vtk_error_file;
    /// If non-empty: CSV history (step, pseudo_time_min, residual, errors) of the march.
    std::string history_file;
};

struct SSTManufacturedSteadyResult {
    SSTManufacturedResult errors;  ///< n_steps, dt (min local), l2 errors, closure ranges
    bool converged = false;
    bool plateau = false;
    double normalised_residual = 0.0;
    std::array<double, 6> initial_residual{};  ///< ||(M^-1 R(U_0))_c||_L2
    std::array<double, 6> final_residual{};
    /// Relative change of the error of the evolved variables (max of ||k_h - k||, ||phi5_h -
    /// phi5||,
    /// ||U_h - U||_c over the evolved columns) over the last plateau_checks residual checks (how
    /// settled the reported error is).
    double error_change = 0.0;
    /**
     * Estimated iteration error relative to the discretisation error: max over evolved columns c
     * of est_c / ||U_h - U||_c with est_c = d_c rho/(1 - rho) (geometric tail of the pseudo-time
     * march), d_c = ||U^n - U^{n-check}||_c the change over the last check interval and rho the
     * largest ratio d_c(n)/d_c(n-1) over the last 3 intervals (infinite if rho >= 1).
     */
    double iteration_error_ratio = 0.0;
    bool stopped_by_iteration_error = false;
    int n_elements = 0;
    int n_dofs = 0;
};

[[nodiscard]] SSTManufacturedSteadyResult
run_sst_manufactured_steady(const SSTManufacturedSteadyOptions& options);

}  // namespace dgfem
