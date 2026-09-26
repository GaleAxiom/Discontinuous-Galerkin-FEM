/**
 * @file sst_decaying_turbulence.hpp
 * @brief Decaying homogeneous turbulence verification case for the coupled six-state SST path.
 *
 * A spatially uniform mean state (rho, u, v, p) with uniform k = k0, omega = omega0 on a fully
 * periodic rectangle. Every gradient vanishes, so production (raw and limited), diffusion,
 * cross diffusion and every face term are zero, and the stored rho*E excludes rho*k (spec
 * "State and energy convention"), so the mean state is an exact steady solution. The remaining
 * pointwise ODEs are
 *
 *   d omega/dt = -beta omega^2   ->  omega(t) = omega0 / (1 + beta omega0 t),
 *   d k/dt     = -beta* k omega  ->  k(t) = k0 (1 + beta omega0 t)^(-beta* / beta),
 *
 * with beta = F1 beta1 + (1 - F1) beta2. With zero gradients C_{D,kw} = 1e-20, so
 * arg1 = max(sqrt(k)/(beta* omega d), 500 nu/(d^2 omega)) and F1 is steered purely by the
 * constant wall distance d: small d saturates F1 -> 1 (beta1), large d gives F1 -> 0 (beta2).
 * The analytic solution assumes a constant, saturated beta; the case reports the F1 range so a
 * run can confirm that assumption instead of silently relying on it.
 *
 * On the log-omega path (W4, T1) column 5 is rho ln(omega/omega_ref) and the ODE is
 * d log_omega/dt = -beta omega_ref e^{log_omega}, with the same exact omega(t); samples decode
 * omega = omega_ref e^{log_omega} at every quadrature point.
 */

#pragma once

#include "dgfem/turbulence/sst_coupled_solver.hpp"

#include <memory>
#include <vector>

namespace dgfem {

class DGMesh;

/** Physical and discretization parameters of the decaying-turbulence case. */
struct SSTDecayingTurbulenceParameters {
    // Mean state (uniform).
    double gamma = 1.4;
    double density = 1.0;
    double velocity_x = 0.3;
    double velocity_y = 0.1;
    double pressure = 1.0 / 1.4;
    // Turbulence initial state (uniform).
    double k0 = 1.0;
    double omega0 = 100.0;
    // Closure inputs.
    double molecular_viscosity = 1.0e-3;
    double prandtl = 0.72;
    double turbulent_prandtl = 0.9;
    double penalty_prefactor = 5.0;
    /** SSTCoupledResidualOperator turbulent_flux_scale (0 drops the turbulent mean-flow stress,
     *  heat flux and their penalty; k/omega diffusion keeps the full mu_t). */
    double turbulent_flux_scale = 1.0;
    double wall_distance = 1.0e-3;  ///< Constant d(x); steers F1 (see file comment).
    /** Blending value the analytic solution assumes (1 -> beta1, 0 -> beta2). */
    double expected_F1 = 1.0;
    // Mesh: periodic [xmin,xmax] x [ymin,ymax] with target spacing dx, polynomial order p.
    double xmin = 0.0;
    double xmax = 1.0;
    double ymin = 0.0;
    double ymax = 1.0;
    double dx = 0.25;
    int order = 2;
    bool use_triangles = false;
    /// Meaning of column 5 (W4) and the log reference omega_ref.
    SSTOmegaVariable omega_variable = SSTOmegaVariable::RHO_OMEGA;
    double omega_ref = 1.0;
};

enum class SSTDecayIntegrator { SSPRK3, PointImplicitSSPRK3 };

/** Diagnostics of one DG state at one time, evaluated at all volume quadrature points. */
struct SSTDecaySample {
    double t = 0.0;
    double k_mean = 0.0;          ///< Domain mean of k = (rho k)/rho (quadrature-weighted).
    double omega_mean = 0.0;      ///< Domain mean of omega (decoded on the log path).
    double log_omega_mean = 0.0;  ///< Domain mean of ln(omega/omega_ref).
    double log_omega_exact = 0.0;
    double k_exact = 0.0;
    double omega_exact = 0.0;
    double k_rel_error = 0.0;      ///< (k_mean - k_exact)/k_exact
    double omega_rel_error = 0.0;  ///< (omega_mean - omega_exact)/omega_exact
    // max_q |f(x_q) - mean(f)| over all volume quadrature points.
    double k_max_deviation = 0.0;
    double omega_max_deviation = 0.0;
    double rho_max_deviation = 0.0;
    double u_max_deviation = 0.0;
    double v_max_deviation = 0.0;
    double p_max_deviation = 0.0;
    // Mean-state drift of the domain means from the initial values.
    double rho_mean_drift = 0.0;
    double u_mean_drift = 0.0;
    double v_mean_drift = 0.0;
    double p_mean_drift = 0.0;
    // Blending function range over all volume quadrature points (numerical gradients).
    double F1_min = 0.0;
    double F1_max = 0.0;
    double beta_min = 0.0;
    double beta_max = 0.0;
    double production_k_max = 0.0;  ///< max_q |P_k| (limited) -- must stay 0 for this case.
};

/**
 * @brief Builds the periodic mesh and coupled SST solver and advances the uniform state.
 *
 * gmsh must be initialized by the caller (the mesh is generated through MeshCreator).
 */
class SSTDecayingTurbulenceCase {
public:
    explicit SSTDecayingTurbulenceCase(const SSTDecayingTurbulenceParameters& parameters);

    [[nodiscard]] SSTCoupledSolver::State initial_state() const;
    [[nodiscard]] SSTDecaySample sample(const SSTCoupledSolver::State& state, double t) const;

    /**
     * Advances initial_state() to t_final with n_steps uniform steps and returns the samples at
     * t=0, every sample_every steps, and at t_final. The final state is returned via final_state
     * when non-null.
     */
    [[nodiscard]] std::vector<SSTDecaySample>
    run(SSTDecayIntegrator integrator, double t_final, int n_steps, int sample_every,
        SSTCoupledSolver::State* final_state = nullptr) const;

    /** beta used by the analytic solution: expected_F1 beta1 + (1 - expected_F1) beta2. */
    [[nodiscard]] double analytic_beta() const noexcept;
    [[nodiscard]] double exact_k(double t) const noexcept;
    [[nodiscard]] double exact_omega(double t) const noexcept;

    [[nodiscard]] const SSTDecayingTurbulenceParameters& parameters() const noexcept {
        return parameters_;
    }
    [[nodiscard]] std::shared_ptr<DGMesh> mesh() const noexcept { return mesh_; }
    [[nodiscard]] const SSTCoupledSolver& solver() const noexcept { return *solver_; }

private:
    SSTDecayingTurbulenceParameters parameters_;
    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<SSTCoupledResidualOperator> operator_;
    std::unique_ptr<SSTCoupledSolver> solver_;
};

}  // namespace dgfem
