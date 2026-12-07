/**
 * @file euler_weak_formulation.hpp
 * @brief Weak formulation for Euler equations
 */

#pragma once

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/kokkos_math.hpp"
#include "dgfem/weak_forms/weak_formulation_base.hpp"

#include <stdexcept>
#include <utility>

namespace dgfem {

/**
 * @brief Weak formulation for Euler equations
 */
/// Reusable per-thread scratch for one family of residual kernels (volume, interior face,
/// boundary face). Held in a PerThreadScratch by EulerWeakFormulation (inviscid kernels) and
/// NavierStokesWeakFormulation (viscous kernels).
struct ResidualScratch {
    DView2 r_vol;
    DView2 u_quad;
    DView2 r_face_l;
    DView2 r_face_r;
    DView2 r_face_bc;
};

/// SERIAL ONLY: pre-size every slot of `scratch` (see
/// EulerWeakFormulation::reserve_thread_scratch).
void reserve_residual_scratch(const PerThreadScratch<ResidualScratch>& scratch, int n_basis,
                              int n_vars, int n_vol_quad);

class EulerWeakFormulation : public TimeDependentWeakFormulation {
public:
    explicit EulerWeakFormulation(double gamma = 1.4);
    ~EulerWeakFormulation() override = default;

    // Delete copy, default move
    EulerWeakFormulation(const EulerWeakFormulation&) = delete;
    EulerWeakFormulation& operator=(const EulerWeakFormulation&) = delete;
    EulerWeakFormulation(EulerWeakFormulation&&) noexcept = default;
    EulerWeakFormulation& operator=(EulerWeakFormulation&&) noexcept = default;

    [[nodiscard]] std::string get_type() const override { return "Euler"; }
    [[nodiscard]] int get_n_vars() const override { return 4; }

    /**
     * @brief Assemble for Euler - note: Euler uses residual-based assembly, not matrix assembly
     */
    void assemble(DGAssembler& assembler, std::function<double(const Vec2&)> source_func = nullptr,
                  std::function<double(const Vec2&)> bc_func = nullptr) const override;

    /**
     * @brief Not used for Euler (residual-based formulation)
     */
    [[nodiscard]] DView2 compute_volume_integral(const ElementData& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const override {
        throw std::runtime_error("Euler formulation uses residual assembly, not matrix assembly");
    }

    /**
     * @brief Not used for Euler (residual-based formulation)
     */
    [[nodiscard]] std::tuple<DView2, DView2, DView2, DView2>
    compute_interior_face_integral(int elem_L, int face_L, int elem_R, int face_R,
                                   std::shared_ptr<DGMesh> mesh,
                                   const IView1& permutation = IView1()) const override {
        throw std::runtime_error("Euler formulation uses residual assembly, not matrix assembly");
    }

    /**
     * @brief Not used for Euler (residual-based formulation)
     */
    [[nodiscard]] std::tuple<DView2, DView1>
    compute_boundary_face_integral(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                   std::function<double(const Vec2&)> bc_func) const override {
        throw std::runtime_error("Euler formulation uses residual assembly, not matrix assembly");
    }

public:
    /**
     * @brief Compute volume residual: R_vol_i = ∫_K (F ⋅ ∇φ_i_x + G ⋅ ∇φ_i_y) dK. elem_id is
     * passed through (unused by this base implementation) so derived formulations can use a
     * consistent residual interface when element-local data is required.
     */
    [[nodiscard]] virtual DView2 volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                 const ElementData& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const;

    /**
     * @brief Compute interior face residual using Rusanov flux. elem_L/elem_R identify the two
     * elements sharing this face, for the same reason volume_residual takes elem_id.
     */
    [[nodiscard]] virtual std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& u_coeffs_L,
                           const DView2& u_coeffs_R, const FaceData& face_data_L,
                           const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const;

    /**
     * @brief Compute boundary face residual. elem_id identifies the (single) interior element
     * on this boundary face, for the same reason volume_residual takes elem_id.
     */
    [[nodiscard]] virtual DView2 boundary_face_residual(int elem_id, const DView2& u_coeffs,
                                                        const FaceData& face_data,
                                                        std::shared_ptr<BoundaryConditionEuler> bc,
                                                        std::shared_ptr<DGSpace> dg_space) const;

    /**
     * @brief Get flux vectors F and G from the four conserved Euler variables.
     */
    [[nodiscard]] virtual std::tuple<DynVec, DynVec> get_fluxes(const DynVec& U) const;

    /**
     * @brief Compute the four-component Rusanov numerical flux.
     */
    [[nodiscard]] virtual DynVec rusanov_flux(const DynVec& U_L, const DynVec& U_R,
                                              const Vec2& normal) const;

    /**
     * @brief Conserved four-component ghost state U_R(U_L) that boundary_face_residual feeds to
     * the Rusanov flux on a boundary face (single source of truth for the inviscid BC).
     */
    [[nodiscard]] Vec4 boundary_ghost_state(const DynVec& U_L, const Vec2& x, const Vec2& normal,
                                            const BoundaryConditionEuler& bc) const;

    /// Face-averaged x-momentum part of the CONVECTIVE (Rusanov) boundary flux, in residual sign
    /// convention (residual contribution = -H . phi). pressure = -{p} n_x (central pressure part),
    /// shear = the rest, -(H_x - {p} n_x): at a no-slip wall the mirrored ghost velocity makes
    /// the Rusanov dissipation contribute -lambda rho u_t, a genuine part of the applied wall
    /// traction.
    struct WallConvectiveMomentumFlux {
        double shear = 0.0;
        double pressure = 0.0;
    };

    /**
     * @brief Convective part of the applied wall x-momentum flux on a NO_SLIP_WALL face, computed
     * from the same boundary_ghost_state + rusanov_flux as boundary_face_residual (zero for
     * other BC types). Add compute_wall_momentum_flux_diagnostic (viscous consistency + penalty)
     * for the full, adjoint-consistent applied wall traction (Hartmann 2007).
     */
    [[nodiscard]] WallConvectiveMomentumFlux compute_wall_convective_momentum_flux_diagnostic(
        const DView2& u_coeffs, const FaceData& face_data,
        const std::shared_ptr<BoundaryConditionEuler>& bc,
        const std::shared_ptr<DGSpace>& dg_space) const;

    [[nodiscard]] virtual bool has_viscous_terms() const noexcept { return false; }

    /// SERIAL ONLY: pre-size every thread's residual scratch for (n_basis, n_vars) states and
    /// n_vol_quad volume points, so the residual kernels above never allocate inside a Kokkos
    /// parallel region (provided the shapes then match).
    virtual void reserve_thread_scratch(int n_basis, int n_vars, int n_vol_quad) const;

    [[nodiscard]] virtual DView2 viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                         const ElementData& elem_data,
                                                         std::shared_ptr<DGSpace> dg_space) const;

    [[nodiscard]] virtual std::tuple<DView2, DView2>
    viscous_interior_face_residual(int elem_L, int elem_R, const DView2& u_coeffs_L,
                                   const DView2& u_coeffs_R, const FaceData& face_data_L,
                                   const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
                                   const IView1& permutation = IView1()) const;

    [[nodiscard]] virtual DView2
    viscous_boundary_face_residual(int elem_id, const DView2& u_coeffs, const FaceData& face_data,
                                   std::shared_ptr<BoundaryConditionEuler> bc,
                                   std::shared_ptr<DGSpace> dg_space) const;

    [[nodiscard]] virtual double compute_penalty_parameter(int /*p*/, double /*h*/) const {
        return 0.0;
    }

    /**
     * @brief Per-element explicit-stability RATE (inverse timescale, 1/dt) for this element,
     * for a correctly-normalized CFL number: CFL_elem = dt * compute_local_stability_rate(...).
     * The base (inviscid Euler) implementation returns the advective/acoustic rate
     * (2p+1)*(|u|+c)/h -- the (2p+1) RKDG stability constant (Cockburn & Shu), not just 1,
     * matters even for pure advection (a factor of 3 at p=1). NavierStokesWeakFormulation
     * overrides to add the viscous/SIPG-penalty rate on top.
     * h_elem is passed in (not recomputed here) since only the caller (which owns the mesh) has
     * cheap access to element geometry -- this function is purely the PHYSICS side of the
     * estimate.
     */
    [[nodiscard]] virtual double compute_local_stability_rate(int elem_id,
                                                              const DView2& u_coeffs_elem,
                                                              const ElementData& elem_data,
                                                              std::shared_ptr<DGSpace> dg_space,
                                                              double h_elem) const;

    /**
     * @brief Per-element diagonal linearization d(source_v)/d(u_v) of THIS formulation's OWN
     * pointwise (non-gradient) source terms, one entry per variable, for use by
     * PointImplicitTimeIntegrator's stiff-source correction (via ResidualContext::
     * source_jacobian_diag_func). Deliberately excludes any gradient-dependent term (diffusive
     * flux, cross-diffusion) -- those have no simple per-DOF algebraic Jacobian in this sense and
     * are left fully explicit, exactly as compute_local_stability_rate's own reaction-rate
     * augmentation already does. Deliberately excludes PRODUCTION-side growth too (unlike
     * compute_local_stability_rate's rate_k, which conservatively bounds BOTH production and
     * destruction for CFL safety): only genuinely DISSIPATIVE (destruction-like, <= 0) terms
     * belong here, since production is the non-stiff forcing term a point-implicit IMEX split
     * must keep explicit.
     *
     * Default (Euler, plain NavierStokes -- neither has a volumetric reactive source term): all
     * zero, i.e. an integrator using this hook degenerates to a plain explicit update for every
     * variable -- zero behavior change for either class.
     *
     * Mirrors compute_local_stability_rate's per-element-scalar granularity (a single
     * representative value per element, not per quadrature point or per basis mode): a
     * point-implicit scheme's CONSISTENCY does not depend on this estimate's accuracy (it is
     * exact at any true fixed point for any Jacobian value, including 0 -- see
     * PointImplicitTimeIntegrator's doc comment for the proof), only its EFFECTIVENESS per step,
     * so the cheapest safe granularity is the right choice here too.
     */
    [[nodiscard]] virtual DynVec
    compute_source_jacobian_diag(int /*elem_id*/, const DView2& u_coeffs_elem,
                                 const ElementData& /*elem_data*/,
                                 std::shared_ptr<DGSpace> /*dg_space*/) const {
        return DynVec(static_cast<int>(u_coeffs_elem.extent(1)));
    }

    /**
     * @brief Diagnostic-only: the ACTUAL discrete x-momentum viscous flux at a wall-adjacent
     * boundary face -- consistency term (Fv.n) plus the SIPG penalty term, exactly as computed
     * inside viscous_boundary_face_residual, quadrature-averaged over the face. NOT used by
     * residual assembly; exists purely so a caller can validate a computed wall-bounded flow's
     * wall shear against a known exact value (e.g. a force-balance identity) using the discrete
     * flux the solver actually enforces, instead of a naive pointwise mu*du/dy estimate -- the
     * two need not agree closely at low polynomial order, and pointwise gradients say nothing
     * about how much of the flux comes from genuine consistency vs. the SIPG penalty.
     * Returns {consistency_flux, penalty_flux} (not summed) so the caller can also check the
     * penalty's fractional contribution -- large at convergence indicates poor wall resolution
     * or an oversized penalty prefactor, per independent review of this diagnostic's design.
     * Sign convention: same as the residual (dU/dt = +div(F_visc)), so a physically outward
     * (draining) momentum flux at either wall comes out NEGATIVE by construction -- callers
     * should compare signed values, not magnitudes, to avoid masking a sign bug.
     * Default: 0 (no viscous terms in Euler).
     */
    [[nodiscard]] virtual std::pair<double, double> compute_wall_momentum_flux_diagnostic(
        int elem_id, const DView2& u_coeffs_elem, const FaceData& face_data,
        std::shared_ptr<BoundaryConditionEuler> bc, std::shared_ptr<DGSpace> dg_space) const {
        (void)elem_id;
        (void)u_coeffs_elem;
        (void)face_data;
        (void)bc;
        (void)dg_space;
        return {0.0, 0.0};
    }

    [[nodiscard]] double get_gamma() const noexcept { return gamma_; }

protected:
    double gamma_;            ///< Ratio of specific heats
    double gamma_minus_one_;  ///< Cached gamma - 1.0 for performance

private:
    // Reused scratch buffers for volume_residual/interior_face_residual/boundary_face_residual,
    // instead of a fresh Kokkos::View allocation on every call (confirmed via profiling to be a
    // dominant per-step cost -- see kokkos_math.hpp's ensure_zeroed_scratch doc comment). Public
    // signature is unchanged (still returns DView2 by value -- a Kokkos::View copy is a cheap
    // shared-pointer-style rebind, not a data copy) so every caller/test is unaffected; only the
    // buffer's LIFETIME changed, not the math. Thread safety: the buffers live in a
    // PerThreadScratch (one set per host thread, see kokkos_math.hpp), so these methods may be
    // called concurrently from a threaded Kokkos::parallel_for; under Kokkos::Serial there is
    // exactly one set, i.e. the previous single-buffer behaviour.
    //
    // CALLER CONTRACT (the exact hazard that caused a real, confirmed NaN regression the first
    // time this was added): the returned DView2 IS the scratch buffer, not a copy of it. A caller
    // that plainly ASSIGNS the result somewhere and expects it to stay valid past the next call
    // on this same instance (e.g. `residuals_out[e] = weak_form->volume_residual(...)`) will see
    // that slot silently aliased/overwritten by the next call ON THE SAME THREAD. Callers must
    // either (a) consume the result immediately (e.g. axpy into an independently-owned accumulator,
    // as every face-residual call site in DGAssembler does), or (b) Kokkos::deep_copy it into an
    // independently-owned buffer before this instance computes another residual (as
    // DGAssembler::assemble_euler_residual's volume-residual loop does).
    PerThreadScratch<ResidualScratch> scratch_;
};

/// Thrown when a flux evaluation meets a non-physical state (rho <= 0, p <= 0 or non-finite)
/// that would otherwise produce a NaN wave speed. Derives from std::runtime_error, so callers
/// that treat any runtime_error as divergence keep working; the time-accurate driver catches it
/// to reject the step and retry with a smaller dt.
class NonPhysicalStateError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

// Utility functions for Euler equations
[[nodiscard]] Vec4 primitive_to_conserved(const Vec4& primitive, double gamma = 1.4);
[[nodiscard]] Vec4 conserved_to_primitive(const Vec4& conserved, double gamma = 1.4);

/// Static pressure of a conserved state: p = (gamma-1) * (E - 0.5*(rho_u^2 + rho_v^2)/rho).
/// The kinetic-energy density 0.5*rho*|u|^2 is written directly in conserved variables, so there
/// is exactly one factor of 1/rho -- the single shared formula for every call site that needs p
/// from (rho, rho_u, rho_v, E) without building a full primitive vector.
[[nodiscard]] inline double pressure_from_conserved(double rho, double rho_u, double rho_v,
                                                    double E, double gamma) {
    return (gamma - 1.0) * (E - 0.5 * (rho_u * rho_u + rho_v * rho_v) / rho);
}

}  // namespace dgfem
