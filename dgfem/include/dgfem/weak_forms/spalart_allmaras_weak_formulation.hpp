/**
 * @file spalart_allmaras_weak_formulation.hpp
 * @brief Weak formulation for compressible RANS with the Spalart-Allmaras (SA-noft2) one-equation
 * turbulence model, built on top of NavierStokesWeakFormulation. Mirrors
 * KOmegaSSTWeakFormulation's exact class structure (see that file's own doc comments for the
 * general pattern this follows), with one transport variable (rho*nu_tilde) instead of two.
 */

#pragma once

#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"
#include "dgfem/weak_forms/spalart_allmaras_model.hpp"

#include <cmath>

#include <limits>
#include <vector>

namespace dgfem {

/**
 * @brief Compressible RANS with the Spalart-Allmaras closure. State layout is the 4 coupled
 * Euler/NS variables (rho, rho*u, rho*v, E) plus ONE passively-advected transport scalar
 * (rho*nu_tilde) -- index 4. Reuses NavierStokesWeakFormulation's mean-flow physics entirely
 * unchanged (the eddy-viscosity coupling into the momentum/energy viscous stress is injected via
 * the compute_local_mu_t() hook, not a rewrite of the viscous flux formula); this class adds
 * nu_tilde's own diffusive flux and production/destruction/gradient-squared source terms on top
 * of the base class's residual.
 *
 * Unlike k-omega SST, SA's state variable nu_tilde goes smoothly to zero at the wall (no
 * near-singular 1/y^2-type asymptote) -- there is no analog of KOmegaSSTWeakFormulation's
 * set_wall_adjacency first-cell volume-relaxation workaround here; the ordinary SIPG
 * face-penalty wall treatment (nu_tilde_bc=0.0) is expected to be sufficient on its own, which is
 * the whole structural appeal of choosing SA over k-omega SST for a DG discretization.
 *
 * Wall distance is per-element (see dgfem/diagnostics/wall_distance.hpp's build_wall_distance()),
 * computed once by the caller and passed in at construction, exactly as KOmegaSSTWeakFormulation
 * requires.
 */
class SpalartAllmarasWeakFormulation : public NavierStokesWeakFormulation {
public:
    SpalartAllmarasWeakFormulation(double gamma, double dynamic_viscosity, double prandtl,
                                   double penalty_prefactor, std::vector<double> wall_distance,
                                   SAModelConstants constants = SAModelConstants());

    [[nodiscard]] std::string get_type() const override { return "SpalartAllmaras"; }
    [[nodiscard]] int get_n_vars() const override { return 5; }

    [[nodiscard]] DView2 viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                 const ElementData& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] std::tuple<DView2, DView2>
    viscous_interior_face_residual(int elem_L, int elem_R, const DView2& u_coeffs_L,
                                   const DView2& u_coeffs_R, const FaceData& face_data_L,
                                   const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
                                   const IView1& permutation = IView1()) const override;

    [[nodiscard]] DView2
    viscous_boundary_face_residual(int elem_id, const DView2& u_coeffs, const FaceData& face_data,
                                   std::shared_ptr<BoundaryConditionEuler> bc,
                                   std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] const SAModelConstants& get_constants() const noexcept { return constants_; }

    // Inherited NS (advective + viscous/SIPG) rate PLUS: (a) an EXPLICIT extra diffusive-rate
    // term for nu_tilde's own diffusion coefficient (mu+rho*nu_tilde)/sigma -- UNLIKE k-omega
    // SST, this does NOT provably stay under the mean-flow's own viscous rate bound: with
    // sigma=2/3 < 1, this diffusivity can reach 1.5*(mu+rho*nu_tilde), and since rho*nu_tilde >=
    // mu_t always (fv1<=1), that can exceed the base class's (4/3)*(mu+mu_t) bound (1.5 > 1.333)
    // -- so it must be added explicitly, not assumed covered; (b) the destruction term's
    // linearized reaction rate 2*cw1*fw*nu_tilde/d^2 (analogous to k-omega's beta_star*omega
    // linearization -- production stays explicit/uncapped-rate here, matching how k-omega's own
    // production growth rate is folded in).
    [[nodiscard]] double compute_local_stability_rate(int elem_id, const DView2& u_coeffs_elem,
                                                      const ElementData& elem_data,
                                                      std::shared_ptr<DGSpace> dg_space,
                                                      double h_elem) const override;

    // d(source)/d(rho*nu_tilde) for the destruction term only (production stays explicit, per
    // PointImplicitTimeIntegrator's design contract -- see that class's doc comment): diag[4] =
    // -2*cw1*fw*nu_tilde/d^2, the same linearization compute_local_stability_rate's reaction-rate
    // term uses. Indices 0-3 stay 0 (no mean-flow reactive source).
    [[nodiscard]] DynVec
    compute_source_jacobian_diag(int elem_id, const DView2& u_coeffs_elem,
                                 const ElementData& elem_data,
                                 std::shared_ptr<DGSpace> dg_space) const override;

protected:
    // Menter/Spalart eddy viscosity mu_t = rho*nu_tilde*fv1 -- overrides get_turbulent_viscosity
    // (NOT compute_local_mu_t), exactly mirroring KOmegaSSTWeakFormulation's own pattern: the
    // INHERITED compute_local_mu_t already extracts index 4 as "k" (here: nu_tilde) and calls
    // this hook, so no override of it is needed. This choice is deliberate, not just following
    // precedent: NavierStokesWeakFormulation::compute_turbulent_viscosity_diagnostic (the public
    // wrapper the shared channel_flow_diagnostics.hpp module uses for its total-stress-linearity
    // check) calls get_turbulent_viscosity directly, bypassing compute_local_mu_t entirely -- an
    // earlier draft of this class overrode compute_local_mu_t instead, which would have made
    // that shared diagnostic silently read mu_t=0 for SA (the base class's inert default),
    // corrupting the total-stress-linearity check without any visible error. The "omega" and
    // "strain_rate" parameters are unused by SA's formula (ignored in the .cpp); only "k" is
    // reinterpreted as nu_tilde.
    [[nodiscard]] double get_turbulent_viscosity(int elem_id, double rho, double k, double omega,
                                                 double strain_rate) const override;

    std::vector<double> wall_distance_;
    SAModelConstants constants_;
};

}  // namespace dgfem
