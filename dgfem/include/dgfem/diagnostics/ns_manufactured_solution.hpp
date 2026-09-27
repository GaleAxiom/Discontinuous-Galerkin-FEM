/**
 * @file ns_manufactured_solution.hpp
 * @brief Steady manufactured-solution (MMS) convergence case for the laminar four-state
 * compressible Navier--Stokes discretisation.
 *
 * The exact solution is a smooth, non-polynomial primitive field (rho, u, v, T) on the unit
 * square with p = rho R T (R = 1). The forcing S = div F_inv(U) - div F_visc(U, grad U) is
 * evaluated exactly (to rounding) by forward-mode automatic differentiation of the analytic
 * fields, so the discrete steady solution converges to the manufactured one at the rate of the
 * discretisation alone. Four families are provided:
 *
 *   Box              mean flow (Mach ~0.55) with smooth perturbations; all four sides FAR_FIELD
 *                    with the exact state (Dirichlet data).
 *   HeatConduction   fluid at rest with uniform density and a smooth temperature field (the
 *                    energy equation is pure heat conduction); all sides FAR_FIELD.
 *   IsothermalWall   bottom side (y = 0) a no-slip isothermal wall at T_wall; u = v = 0 and
 *                    T = T_wall on y = 0; other sides FAR_FIELD.
 *   AdiabaticWall    bottom side a no-slip adiabatic wall; u = v = 0 and dT/dy = 0 on y = 0;
 *                    other sides FAR_FIELD.
 *
 * The steady discrete problem is solved with the pseudo-transient Newton path
 * (ImplicitEulerNewtonTimeIntegrator inside solve_to_steady_state, very large CFL), starting
 * from the L2 projection of the exact solution.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include <array>
#include <memory>
#include <string>

namespace dgfem {

class DGMesh;

enum class NSManufacturedFamily { Box, HeatConduction, IsothermalWall, AdiabaticWall };

[[nodiscard]] std::string to_string(NSManufacturedFamily family);

/** Analytic manufactured solution and its exact forcing. */
class NSManufacturedSolution {
public:
    NSManufacturedSolution(NSManufacturedFamily family, double gamma, double mu, double prandtl);

    /** Primitive state {rho, u, v, p}. */
    [[nodiscard]] Vec4 primitive(const Vec2& x) const;
    /** Conserved state {rho, rho u, rho v, rho E}. */
    [[nodiscard]] Vec4 conserved(const Vec2& x) const;
    /** Forcing S(x) with dU/dt + div F_inv = div F_visc + S satisfied by the exact solution. */
    [[nodiscard]] Vec4 source(const Vec2& x) const;
    /** Temperature T = p / rho on the wall y = 0 (IsothermalWall family). */
    [[nodiscard]] double wall_temperature() const noexcept;

    [[nodiscard]] NSManufacturedFamily family() const noexcept { return family_; }
    [[nodiscard]] double gamma() const noexcept { return gamma_; }
    [[nodiscard]] double mu() const noexcept { return mu_; }
    [[nodiscard]] double prandtl() const noexcept { return prandtl_; }

private:
    NSManufacturedFamily family_;
    double gamma_;
    double mu_;
    double prandtl_;
};

/** NavierStokesWeakFormulation plus the manufactured forcing in the volume residual. */
class NSManufacturedWeakFormulation : public NavierStokesWeakFormulation {
public:
    NSManufacturedWeakFormulation(std::shared_ptr<const NSManufacturedSolution> solution,
                                  double penalty_prefactor);

    [[nodiscard]] std::string get_type() const override { return "NSManufactured"; }

    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                         const ElementData& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;

private:
    std::shared_ptr<const NSManufacturedSolution> solution_;
};

/**
 * Structured n x n quad mesh of the unit square with boundary tags Bottom/Right/Top/Left.
 * distortion > 0 moves interior vertices by distortion * h * sin(2 pi x) sin(2 pi y) in both
 * directions (boundary vertices stay on the boundary), giving a smoothly non-affine mesh.
 * y_cells_factor = m gives n x (m n) cells (n in x, m n in y). y_stretch = beta > 0 then maps
 * y -> (exp(beta y) - 1) / (exp(beta) - 1), a smooth wall-normal grading toward y = 0 refined
 * consistently with n: the bottom-row aspect ratio dx/dy tends to m (exp(beta) - 1)/beta and the
 * top-row one to m (1 - exp(-beta))/beta (m = 4, beta = 5: limits 118 and 0.79; the measured
 * max aspect ratio is 100.5 / 106.1 / 109.0 / 111.9 at n = 4 / 6 / 8 / 12, approaching 118).
 */
[[nodiscard]] std::shared_ptr<DGMesh> make_unit_square_quad_mesh(int n, double distortion = 0.0,
                                                                 double y_stretch = 0.0,
                                                                 int y_cells_factor = 1);

struct NSManufacturedOptions {
    NSManufacturedFamily family = NSManufacturedFamily::Box;
    int cells_per_side = 4;
    int order = 1;
    double distortion = 0.0;
    double gamma = 1.4;
    double mu = 0.01;
    double prandtl = 0.72;
    double penalty_prefactor = 5.0;
    /// SIPG symmetry parameter theta (1 = SIPG, 0 = IIPG, -1 = NIPG).
    double symmetry = 1.0;
    int max_pseudo_steps = 4;
    /// Steady solve stops once the raw residual L2 norm drops below
    /// max(residual_tol_abs, residual_tol_rel x residual of the projected exact solution).
    double residual_tol_rel = 1.0e-7;
    double residual_tol_abs = 1.0e-13;
    /// The result counts as converged once the residual is below
    /// max(residual_tol_abs, residual_accept_rel x initial residual), even if the tighter target
    /// above was not reached (the FD-Jacobian Newton can stall near round-off, e.g. p = 3 at
    /// mu = 1, where a further pseudo-step is then rejected and throws). In that case the
    /// accepted pseudo-steps are replayed and their final state is used.
    double residual_accept_rel = 1.0e-5;
    double target_cfl = 1.0e8;
    /// W5b: solve with the pseudo-transient continuation Newton path
    /// (solve_to_steady_state_ptc, pseudo_transient_newton.hpp) instead of the legacy
    /// ImplicitEulerNewton pseudo-steps at target_cfl. Stop criterion: every equation's
    /// normalised residual (mass-inverted) below residual_tol_rel times its value at the
    /// projected exact solution; converged = that criterion (residual_accept_rel unused). A PTC
    /// stop at the residual floor sets floor_reached and is NOT counted as converged.
    /// CFL0 = 100 (the start is the projected exact solution).
    bool pseudo_transient = false;
    int ptc_max_steps = 100;
    int ptc_jacobian_max_age = 1;  ///< PseudoTransientConfig::jacobian_max_age
    /// Wall-normal grading beta and y-cell multiplier of make_unit_square_quad_mesh.
    double y_stretch = 0.0;
    int y_cells_factor = 1;
    /// > 0: evaluate every viscous term with the six-state SST coupled residual
    /// (SSTCoupledResidualOperator, turbulent_flux_scale = 1) at a frozen, spatially uniform eddy
    /// viscosity mu_t0 = frozen_turbulent_viscosity: rho k = mu_t0 omega0 and rho omega =
    /// omega0 rho, so that mu_t = rho k / omega = mu_t0 exactly for every mean state (F2 ~ 0
    /// through a large wall distance). The manufactured forcing then uses mu_eff = mu + mu_t0
    /// and Pr_eff = mu_eff / (mu/Pr + mu_t0/Pr_t), i.e. the exact solution solves the SST mean
    /// flow with this frozen mu_t.
    double frozen_turbulent_viscosity = 0.0;
    double frozen_omega = 50.0;
    double turbulent_prandtl = 0.9;
};

struct NSManufacturedResult {
    double h = 0.0;                 ///< 1 / cells_per_side
    double max_aspect_ratio = 1.0;  ///< largest cell edge-length ratio of the mesh
    int n_dofs = 0;                 ///< n_elements * n_basis * 4
    Vec4 l2_error{};                ///< per conserved variable, ||U_h - U_exact||_L2(Omega)
    double l2_error_total = 0.0;
    /// Primitive-variable errors: ||u_h - u||_L2 of the velocity vector and ||T_h - T||_L2. They
    /// exclude the entropy/density direction delta U ~ (1, u, v, E/rho), which carries no
    /// viscous flux and is transported by the (upwinded) inviscid part alone.
    double l2_error_velocity = 0.0;
    double l2_error_temperature = 0.0;
    bool converged = false;  ///< steady residual below the accept tolerance (see options)
    int pseudo_steps = 0;
    int jacobian_refreshes = 0;  ///< pseudo_transient only
    /// pseudo_transient only: PTC stop_reason ("converged", "floor", "stagnated", ...,
    /// "exception"); floor_reached = stagnated at the residual floor (NOT converged).
    std::string stop_reason;
    bool floor_reached = false;
    double final_max_relative = 0.0;     ///< pseudo_transient only: max_v r_v / r_ref_v
    long long residual_evaluations = 0;  ///< pseudo_transient only
    /// Residual of the projected exact solution (legacy: ||R||; pseudo_transient: the scaled
    /// physical-L2 norm of M^-1 R, sqrt(sum_v (||L_v||_{L2} / ||U_v||_{L2})^2)).
    double initial_residual = 0.0;
    double final_residual = 0.0;
    std::string failure;  ///< non-empty if the Newton path threw (errors are then NaN)
    /// Non-empty if a pseudo-step failed after the accept tolerance was reached and the accepted
    /// steps were replayed (see NSManufacturedOptions::residual_accept_rel); errors are valid.
    std::string recovered_newton_failure;
    std::shared_ptr<DGMesh> mesh;
    DView2 state;  ///< flat final state, n_elem x (n_basis * 4)
};

/** Runs one steady MMS solve and measures the L2 error of every conserved variable. */
[[nodiscard]] NSManufacturedResult run_ns_manufactured_solution(const NSManufacturedOptions& opts);

}  // namespace dgfem
