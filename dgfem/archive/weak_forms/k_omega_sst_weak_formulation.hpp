/**
 * @file k_omega_sst_weak_formulation.hpp
 * @brief Weak formulation for compressible RANS with the Menter k-omega SST turbulence model
 * (Menter 1994/2003), built on top of NavierStokesWeakFormulation.
 */

#pragma once

#include "dgfem/weak_forms/k_omega_sst_model.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include <cmath>
#include <cstdint>

#include <limits>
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
 * Wall distance is per-element (see dgfem/diagnostics/wall_distance.hpp's build_wall_distance()),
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

    [[nodiscard]] const SSTModelConstants& get_constants() const noexcept { return constants_; }

    /**
     * @brief Enables the first-cell omega wall treatment: every element flagged in `adjacent`
     * (built via build_wall_adjacency(mesh)) gets a stiff volume relaxation source in its omega
     * equation, lambda*(rho*omega_wilcox(y_c) - rho*omega) with omega_wilcox = 6*nu/(beta1*y_c^2)
     * evaluated at the element's own wall distance y_c and lambda = 10*beta1*omega_wilcox (an
     * order-of-magnitude faster than the corresponding physical destruction rate beta1*omega, so
     * the relaxation dominates locally; its rate is folded into compute_local_stability_rate's
     * explicit reaction budget).
     *
     * This is Menter's standard first-cell-CENTER omega prescription (the practice essentially
     * every production FV RANS code implements by strongly overwriting the wall-adjacent cell
     * value), expressed as a residual term so the pseudo-steady state remains the exact fixed
     * point R(u)=0. It exists because the face-penalty route provably cannot do this job on a
     * wall-RESOLVED mesh: omega ~ 6*nu/(beta1*y^2) diverges at the wall, so any face target big
     * enough to matter forces the P1 wall cell into an enormous in-cell slope whose upper-face
     * trace goes NEGATIVE, driving the neighbor cell's omega mean negative and blowing up the
     * model's 1/omega nonlinearities (confirmed empirically on the graded flat-plate mesh:
     * cell-2 omega mean reached -8.4 and mu_t/mu ~ 4e13 right before divergence). A pointwise
     * volume relaxation toward a CONSTANT positive target instead damps the in-cell slope while
     * raising the mean -- no negative traces, no blowup.
     *
     * Optional (default: empty = disabled, preserving the previous weak face-penalty-only
     * behavior for callers that don't opt in).
     */
    void set_wall_adjacency(std::vector<std::uint8_t> adjacent) {
        wall_adjacent_ = std::move(adjacent);
    }

    // Inherited NS (advective + viscous/SIPG) rate PLUS the k/omega source-term reaction rate
    // (destruction's ~beta*omega linearization and the limited production term's bounded growth
    // rate) -- so the ENTIRE residual, sources included, stays explicit and the pseudo-steady
    // state is the exact fixed point R(u)=0 of the discretized SST equations. k/omega's own
    // diffusive flux needs no extra term here: (mu + sigma_{k,omega}*mu_t) <= (4/3)*(mu + mu_t)
    // always (max sigma is sigma_k2=1.0), so it is provably never tighter than the mean-flow
    // viscous rate the base class already includes. See the .cpp for why the previous
    // operator-split point-implicit destruction treatment was removed.
    [[nodiscard]] double compute_local_stability_rate(int elem_id, const DView2& u_coeffs_elem,
                                                      const ElementData& elem_data,
                                                      std::shared_ptr<DGSpace> dg_space,
                                                      double h_elem) const override;

    // d(source_v)/d(u_v) for the k/omega destruction terms: diag[4] = -beta_star*omega,
    // diag[5] = -2*beta_max*omega (beta_max = max(beta1,beta2), the same conservative bound
    // compute_local_stability_rate uses for its rate_omega), plus the wall-omega-relaxation
    // lambda term folded into diag[5] wherever has_wall_omega_relaxation is set -- the exact same
    // quadrature-point reduction compute_local_stability_rate already performs, just keeping the
    // k/omega contributions separate instead of combining them into one scalar CFL rate. Indices
    // 0-3 (mean flow) are always 0 -- Euler/NS have no reactive source of their own.
    [[nodiscard]] DynVec
    compute_source_jacobian_diag(int elem_id, const DView2& u_coeffs_elem,
                                 const ElementData& elem_data,
                                 std::shared_ptr<DGSpace> dg_space) const override;

    /**
     * @brief Upper ceiling on the pointwise k value read by every source-term evaluation,
     * alongside the existing realizability FLOOR (k=max(k_raw,0), unconditional, unaffected by
     * this). Default: effectively no ceiling (std::numeric_limits<double>::max()), zero behavior
     * change unless a caller opts in -- see KOmegaSSTVWeakFormulation::set_k_ceiling's fuller
     * doc comment for the complete rationale (a real, Opus-reviewed fix for a positive-eigenvalue
     * k-production-cap runaway confirmed on the NASA flat-plate case's leading-edge singularity).
     * This class's OWN production cap is 10x (not SST-V's 20x, see sst_production), giving a
     * gentler but still-positive +9*beta_star*rho*omega*k capped-regime source -- the same
     * mechanism, confirmed reproducing (at a higher Reynolds number than this class had
     * previously been stress-tested at) on a periodic channel-flow validation case with NO
     * leading edge or other geometric singularity at all, i.e. this vulnerability is generic to
     * the capped-production formula itself, not specific to a BC singularity.
     */
    void set_k_ceiling(double ceiling) { k_ceiling_ = ceiling; }

protected:
    // Menter eddy viscosity mu_t = rho*a1*k / max(a1*omega, S*F2) -- overrides the base class's
    // default-0 (laminar) hook, so the mean-flow momentum/energy viscous stress/heat flux
    // automatically pick up mu_eff = mu + mu_t via NavierStokesWeakFormulation's existing
    // compute_viscous_fluxes, with zero changes to that formula.
    [[nodiscard]] double get_turbulent_viscosity(int elem_id, double rho, double k, double omega,
                                                 double strain_rate) const override;

    // protected (not private): a log-space (psi = ln(omega)) SST variant subclasses this class
    // specifically to reuse wall_distance_/constants_/get_turbulent_viscosity unchanged, only
    // overriding the residual-assembly functions that touch omega's own state representation.
    // Zero behavior change for this class itself (still only reachable via this class's own
    // methods, exactly as before).
    std::vector<double> wall_distance_;
    SSTModelConstants constants_;
    double k_ceiling_ = std::numeric_limits<double>::max();

    // protected (not private): the SST-V variant (KOmegaSSTVWeakFormulation) subclasses this
    // class specifically to reuse this exact first-cell wall-omega relaxation mechanism
    // unchanged -- it is, byte-for-byte, the same prescription NASA's Turbulence Modeling
    // Resource documents for SST-V's wall boundary condition (omega_wall = 10*(6*nu)/
    // (beta1*Delta_d1^2), see https://tmbwg.github.io/turbmodels/sst.html#sst-v), so there is no
    // reason to reimplement it. Zero behavior change for this class itself.
    //
    // Wall-adjacent element flags for the first-cell omega treatment (see set_wall_adjacency);
    // empty = treatment disabled.
    std::vector<std::uint8_t> wall_adjacent_;

    // Relaxation-rate multiple for the first-cell omega treatment: lambda = C * beta1 * omega_t,
    // i.e. C times the physical destruction rate at the target -- large enough to dominate the
    // local source balance (deficit ~ 1/C), small enough to stay a modest, locally-handled
    // addition to the explicit reaction budget.
    static constexpr double kOmegaWallRelaxC = 10.0;

    [[nodiscard]] bool has_wall_omega_relaxation(int elem_id) const {
        return !wall_adjacent_.empty() && wall_adjacent_[elem_id] != 0 &&
               std::isfinite(wall_distance_[elem_id]);
    }
};

}  // namespace dgfem
