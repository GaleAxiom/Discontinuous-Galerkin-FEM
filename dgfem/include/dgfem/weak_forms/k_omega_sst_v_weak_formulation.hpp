/**
 * @file k_omega_sst_v_weak_formulation.hpp
 * @brief Menter SST "Vorticity source term" variant (SST-V/SST-Vm), matching NASA's Turbulence
 * Modeling Resource exactly (https://tmbwg.github.io/turbmodels/sst.html#sst-v), built for a
 * literal, citable comparison against their 2D zero-pressure-gradient flat-plate validation case
 * (https://tmbwg.github.io/turbmodels/flatplate.html, results at
 * https://tmbwg.github.io/turbmodels/flatplate_sst.html: Cf=0.00268311 at x=0.97008, CFL3D,
 * 545x385 grid).
 */

#pragma once

#include "dgfem/weak_forms/k_omega_sst_weak_formulation.hpp"

#include <limits>

namespace dgfem {

/**
 * @brief Identical to KOmegaSSTWeakFormulation (this codebase's default, OpenFOAM-matching SST
 * revision) EXCEPT for three formula substitutions, all confirmed directly against NASA's
 * Turbulence Modeling Resource page for this exact variant:
 *   1. The eddy-viscosity limiter and k-production term use VORTICITY magnitude
 *      Omega = |dv/dx - du/dy|, not strain-rate magnitude S (sst_vorticity_magnitude).
 *   2. The k-equation's production cap is 20*beta_star*rho*k*omega, not this codebase's default
 *      10*beta_star*rho*k*omega (sst_production_v).
 *   3. The omega-equation's production term is UNCAPPED, P_omega = gamma*rho*Omega^2
 *      (sst_production_omega_v) -- not the capped, strain-rate-based sst_production_omega this
 *      codebase's default class uses to match OpenFOAM's (different, also legitimate) revision.
 *
 * Everything else is reused UNCHANGED from the base class: the near-wall omega boundary
 * condition (omega_wall = 10*(6*nu)/(beta1*y_wall^2), both as the SIPG face-penalty target and,
 * optionally via set_wall_adjacency, as a first-cell volume relaxation) is already, byte-for-
 * byte, NASA's documented SST wall BC -- no changes needed there. F1/F2 blending, cross-
 * diffusion, sigma_k/sigma_omega/gamma blending, and the destruction terms are all unchanged
 * (NASA's page states SST-V/SST-Vm "are the same as for the 'standard' version, with the
 * exception of the P term").
 *
 * compute_local_stability_rate IS overridden (unlike an earlier revision of this class, which
 * left it inherited under the reasoning "S and Omega are the same order of magnitude, so the
 * base class's bound stays safe" -- that reasoning missed a more concrete problem: the inherited
 * bound also hardcodes the base class's 10x k-production cap, not SST-V's 20x cap, so it
 * underestimated the true k-equation reaction stiffness by 2x in the capped regime. Confirmed as
 * the actual cause of a real divergence (isolated specifically to the k-equation's residual,
 * growing ~130x between two 10k-step checkpoints while every other variable stayed healthy,
 * before going non-finite) on the NASA flat-plate validation case at Re_L=5e6.
 */
class KOmegaSSTVWeakFormulation : public KOmegaSSTWeakFormulation {
public:
    using KOmegaSSTWeakFormulation::KOmegaSSTWeakFormulation;

    [[nodiscard]] std::string get_type() const override { return "KOmegaSSTV"; }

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

    [[nodiscard]] double compute_local_stability_rate(int elem_id, const DView2& u_coeffs_elem,
                                                      const ElementData& elem_data,
                                                      std::shared_ptr<DGSpace> dg_space,
                                                      double h_elem) const override;

    /**
     * @brief Sets an upper ceiling on the pointwise k value read by every source-term evaluation
     * (alongside the existing realizability FLOOR, k=max(k_raw,0), which is unconditional and
     * unaffected by this). Default: effectively no ceiling (std::numeric_limits<double>::max()),
     * zero behavior change unless a caller opts in.
     *
     * Why this exists: SST-V's k-production cap (sst_production_v, 20x, per NASA's documented
     * formula -- see this class's own header comment) makes the CAPPED source term
     * +19*beta_star*rho*omega*k -- positive and exactly linear in k. At a genuine BC-transition
     * singularity (e.g. a leading edge where the wall switches abruptly from symmetry to
     * no-slip), a transient Gibbs-type overshoot in the DG-reconstructed k can engage this cap
     * hard enough, combined with the very large near-wall omega a fine, high-Reynolds-number mesh
     * produces, that the resulting positive-eigenvalue growth outruns recovery within a handful of
     * pseudo-time steps and diverges -- confirmed (via Opus review + two targeted diagnostics: the
     * SAME geometry at a far lower Reynolds number converges cleanly with only a transient,
     * self-recovering blip in k's own residual, while the full Re_L=5e6 NASA case does not) as the
     * actual mechanism, and confirmed (also via Opus review) that NO explicit-timestep tightening
     * can stabilize it: a positive real eigenvalue's growth over a fixed pseudo-time horizon is
     * dt-independent.
     *
     * This ceiling is legitimate, not a physics change: it stays entirely inside the residual
     * (rhs_func in the SSP-RK3 sense), evaluated identically -- with identical stage weights -- at
     * every one of the three RK stages, exactly like the existing k floor and the cross-diffusion
     * clamp already do. It CANNOT reintroduce the over-destruction bug a previous, since-reverted
     * operator-split point-implicit destruction correction caused (that bug came specifically from
     * splitting a term OUT of the RK recursion and applying it separately, with different
     * effective weights -- see KOmegaSSTWeakFormulation's own doc comment). Where the true
     * solution's k stays below the ceiling (expected almost everywhere -- the production cap
     * should rarely if ever engage in a correctly-resolved, non-singular boundary layer), this
     * clamp never binds and the residual is byte-for-byte unchanged; it only engages transiently
     * at/near the singular point it exists for.
     *
     * A principled, non-arbitrary value (per Opus's derivation): k_ceiling ~ 0.05-0.1 * U_inf^2,
     * roughly an order of magnitude above the equilibrium boundary-layer peak
     * k_peak ~ u_tau^2/a1 (the SST eddy-viscosity limiter's own Bradshaw-relation implied peak).
     */
    void set_k_ceiling(double ceiling) { k_ceiling_ = ceiling; }

protected:
    // Mean-flow's own viscous-stress lookup (indices 0-3): swaps strain rate for vorticity
    // before delegating to the inherited get_turbulent_viscosity/sst_eddy_viscosity, both of
    // which are otherwise unchanged/reused as-is (sst_eddy_viscosity's "strain_rate" parameter
    // is deliberately generic -- see its doc comment).
    [[nodiscard]] double compute_local_mu_t(int elem_id, const DynVec& U,
                                            const GradUDyn& grad_U) const override;

    double k_ceiling_ = std::numeric_limits<double>::max();
};

}  // namespace dgfem
