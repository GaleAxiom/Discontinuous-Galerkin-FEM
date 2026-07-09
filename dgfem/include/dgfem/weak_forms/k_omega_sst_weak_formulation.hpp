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
    [[nodiscard]] double compute_local_stability_rate(
        int elem_id, const DView2& u_coeffs_elem, const std::map<std::string, DView2>& elem_data,
        std::shared_ptr<DGSpace> dg_space, double h_elem) const override;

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
