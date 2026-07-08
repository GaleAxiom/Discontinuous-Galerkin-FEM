/**
 * @file k_omega_sst_weak_formulation.hpp
 * @brief Weak formulation for compressible RANS with the Menter k-omega SST turbulence model
 * (Menter 1994/2003), built on top of NavierStokesWeakFormulation.
 */

#pragma once

#include "dgfem/weak_forms/k_omega_sst_model.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include <vector>

namespace dgfem {

/**
 * @brief Compressible RANS with the Menter k-omega SST closure. State layout is the 4 coupled
 * Euler/NS variables (rho, rho*u, rho*v, E) plus 2 passively-advected transport scalars
 * (rho*k, rho*omega) -- indices 4 and 5. Reuses NavierStokesWeakFormulation's mean-flow physics
 * entirely unchanged (the eddy-viscosity coupling into the momentum/energy viscous stress is
 * injected via the get_turbulent_viscosity() hook, not a rewrite of the viscous flux formula);
 * this class adds k/omega's own diffusive flux and production/destruction/cross-diffusion
 * source terms on top of the base class's residual.
 *
 * Wall distance is per-element (see dgfem/solver/wall_distance.hpp's build_wall_distance()),
 * computed once by the caller and passed in at construction -- this class does not compute it
 * itself, matching the plan's Phase 2/Phase 1 split.
 */
class KOmegaSSTWeakFormulation : public NavierStokesWeakFormulation {
public:
    KOmegaSSTWeakFormulation(double gamma, double dynamic_viscosity, double prandtl,
                             double penalty_prefactor, std::vector<double> wall_distance,
                             SSTModelConstants constants = SSTModelConstants());

    [[nodiscard]] std::string get_type() const override { return "KOmegaSST"; }
    [[nodiscard]] int get_n_vars() const override { return 6; }

    [[nodiscard]] DView2 viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                 const std::map<std::string, DView2>& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] std::tuple<DView2, DView2> viscous_interior_face_residual(
        int elem_L, int elem_R, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
        const std::map<std::string, DView2>& face_data_L,
        const std::map<std::string, DView2>& face_data_R, std::shared_ptr<DGSpace> dg_space,
        const IView1& permutation = IView1()) const override;

    [[nodiscard]] DView2
    viscous_boundary_face_residual(int elem_id, const DView2& u_coeffs,
                                   const std::map<std::string, DView2>& face_data,
                                   std::shared_ptr<BoundaryConditionEuler> bc,
                                   std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] const SSTModelConstants& get_constants() const noexcept { return constants_; }

protected:
    // Menter eddy viscosity mu_t = rho*a1*k / max(a1*omega, S*F2) -- overrides the base class's
    // default-0 (laminar) hook, so the mean-flow momentum/energy viscous stress/heat flux
    // automatically pick up mu_eff = mu + mu_t via NavierStokesWeakFormulation's existing
    // compute_viscous_fluxes, with zero changes to that formula.
    [[nodiscard]] double get_turbulent_viscosity(int elem_id, double rho, double k, double omega,
                                                 double strain_rate) const override;

private:
    std::vector<double> wall_distance_;
    SSTModelConstants constants_;
};

}  // namespace dgfem
