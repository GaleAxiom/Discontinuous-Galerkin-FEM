/**
 * @file sst_log_omega_verification.hpp
 * @brief W4 verification cases of the log-omega path (spec L9): T4 near-wall exact solution and
 *        T3 log-omega vs rho*omega equivalence.
 *
 * T4 (near wall). A 1 x N strip [0,1] x [0,Y = 1] (x periodic), graded towards the wall y = 0 with
 * y_j = expm1(s j/N)/expm1(s) (make_unit_square_quad_mesh). Mean flow at rest (rho = 1,
 * u = 0), k = 0 (so mu_t = 0 and, literally, F1 = 0 -> beta2; or F1 forced to 1 -> beta1 with
 * the O8 test hook), wall distance d = y. The omega equation reduces to
 * 0 = d/dy(mu d omega/dy) - beta rho omega^2 with the exact solution
 * omega = 6 nu/(beta (y + y0)^2), y0 = sqrt(6 nu/(beta omega_wall)), and
 * omega_wall = sst_wall_omega(nu, Delta_d1) (D6). Weak Dirichlet data: omega_wall at y = 0, the
 * exact omega at y = Y. The steady discrete problem is solved for column 5 only (the mean flow
 * and k = 0 are exact steady states) by Newton with a coloured finite-difference Jacobian.
 *
 * T3 (equivalence). Periodic unit square, uniform mean flow, SSPRK3 for a fixed number of steps
 * with the same mesh, p and dt on both paths:
 *  - ADVECTION_DECAY: k = 0, mu -> tiny, omega0(x) smooth; exact solution along characteristics
 *    omega = omega0(x - u t)/(1 + beta2 omega0(x - u t) t) (F1 = 0 since k = 0);
 *  - FULL: smooth k0 and omega0 with mu_t = O(10 mu), diffusion and cross diffusion active
 *    (F1 ~ 0 via a large d); no exact solution, only the log-vs-rho*omega difference.
 */

#pragma once

#include "dgfem/turbulence/sst_coupled_residual.hpp"
#include "dgfem/turbulence/sst_coupled_solver.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cstdint>

#include <memory>
#include <string>
#include <vector>

namespace dgfem {

class DGMesh;

// ---------------------------------------------------------------------------------------------
// T4: near-wall exact solution
// ---------------------------------------------------------------------------------------------

struct SSTNearWallParameters {
    int n_cells = 8;         ///< wall-normal elements
    double y_stretch = 5.0;  ///< s in y = Y expm1(s eta)/expm1(s)
    int order = 2;
    double molecular_viscosity = 1.0e-3;  ///< rho = 1, so nu = mu
    /// D6 first distance; 0.01 sqrt(10) puts y0 = Delta_d1/sqrt(10) = 0.01 for beta1.
    double delta_d1 = 0.0316227766016838;
    bool force_F1_one = false;  ///< O8 test hook: beta1 instead of the literal F1 = 0 (beta2)
    SSTOmegaVariable omega_variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    double omega_ref = 1.0;
    double penalty_prefactor = 5.0;
    int max_newton_iterations = 40;
    double newton_relative_tolerance = 1.0e-11;
    /// ||R||_2 below which the solve counts as converged (FD-Jacobian round-off floor).
    double newton_absolute_tolerance = 1.0e-9;
    /// Gradient in Gamma_omega |grad lw|^2 (log path only; O1).
    SSTLogOmegaGradientSource gradient_source = SSTLogOmegaGradientSource::BR2_LIFTED;
};

struct SSTProfileSample {
    double y = 0.0;
    double log_omega = 0.0;
    double log_omega_exact = 0.0;
    double omega = 0.0;
    double omega_exact = 0.0;
};

struct SSTNearWallResult {
    int n_cells = 0;
    int order = 0;
    double h1 = 0.0;    ///< first-element height
    double beta = 0.0;  ///< beta of the exact solution
    double omega_wall = 0.0;
    double y0 = 0.0;
    double l2_error_log_omega = 0.0;       ///< ||lw_h - lw||_L2(domain)
    double l2_error_omega_relative = 0.0;  ///< ||omega_h - omega||_L2 / ||omega||_L2
    double max_error_log_omega = 0.0;      ///< over volume quadrature points
    double wall_trace_deficit = 0.0;       ///< lw_wall - lw_h(0) (spec L6 diagnostic)
    double initial_residual = 0.0;         ///< ||R|| of the projected exact solution
    double final_residual = 0.0;
    int newton_iterations = 0;
    bool converged = false;
    double F1_min = 0.0;
    double F1_max = 0.0;
    std::vector<SSTProfileSample> profile;  ///< volume quadrature points, sorted by y
    std::shared_ptr<DGMesh> mesh;
    SSTCoupledSolver::State state;
};

/** Runs the T4 near-wall case (gmsh is not needed: the strip mesh is built directly). */
[[nodiscard]] SSTNearWallResult run_sst_near_wall(const SSTNearWallParameters& parameters);

// ---------------------------------------------------------------------------------------------
// T3: log-omega vs rho*omega equivalence
// ---------------------------------------------------------------------------------------------

enum class SSTEquivalenceCase { ADVECTION_DECAY, FULL };

struct SSTEquivalenceParameters {
    SSTEquivalenceCase which = SSTEquivalenceCase::ADVECTION_DECAY;
    int n_cells = 8;  ///< per side of the periodic unit square
    int order = 1;
    double t_final = 0.25;
    /// dt = cfl * h / (2p + 1) / (|u| + c) (identical for both paths, rounded to hit t_final).
    double cfl = 0.1;
    double velocity_x = 0.5;
    double velocity_y = 0.25;
    double omega_ref = 1.0;
    /// Constant wall distance: 1e3 gives F1 ~ 0 (cross diffusion on), 1e-3 gives F1 = 1 (off).
    double wall_distance = 1.0e3;
};

struct SSTEquivalenceResult {
    int n_cells = 0;
    int order = 0;
    double h = 0.0;
    int n_steps = 0;
    double dt = 0.0;
    /// ||omega_log - omega_rho_omega||_L2 / ||omega||_L2 at t_final (and the same for k).
    double omega_difference = 0.0;
    double k_difference = 0.0;
    /// ADVECTION_DECAY only: relative L2 errors of each path against the exact solution.
    double omega_error_log = 0.0;
    double omega_error_rho_omega = 0.0;
    std::int64_t realizability_activations = 0;
};

/** Runs both paths from the same initial data (gmsh is not needed). */
[[nodiscard]] SSTEquivalenceResult run_sst_equivalence(const SSTEquivalenceParameters& parameters);

// ---------------------------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------------------------

/**
 * L2 projection onto one element of a function given at the element's volume quadrature points
 * (e.g. omega = omega_ref e^{lw} of a DG state, for VTK output).
 */
[[nodiscard]] std::vector<double> sst_project_quadrature_values(const DGMesh& mesh, int elem_id,
                                                                const std::vector<double>& values);

/**
 * Writes the six conserved fields plus projected omega and ln(omega/omega_ref) (decoded
 * according to `variable`) with VTKWriter::write_flat_matrix_solution.
 */
void sst_write_vtk_with_omega(const std::shared_ptr<DGMesh>& mesh,
                              const SSTCoupledSolver::State& state, SSTOmegaVariable variable,
                              double omega_ref, const std::string& filename,
                              int resolution_factor = 3);

}  // namespace dgfem
