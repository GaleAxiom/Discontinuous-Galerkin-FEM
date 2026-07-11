/**
 * @file k_omega_sst_log_weak_formulation.hpp
 * @brief Menter k-omega SST with the omega equation solved in log-space (psi = ln(omega)),
 * following the standard DG-RANS near-wall representability fix (Bassi, Crivellini, Rebay et
 * al.). See /Users/florentdistree/.claude/plans/moonlit-herding-micali.md for the full
 * derivation, the chain of disproven hypotheses that led here, and the Opus-reviewed design
 * rationale -- this file's comments summarize the key points, not the whole story.
 */

#pragma once

#include "dgfem/weak_forms/k_omega_sst_weak_formulation.hpp"

namespace dgfem {

/**
 * @brief Identical physics to KOmegaSSTWeakFormulation, EXCEPT state index 5 is `rho*psi`
 * (`psi = ln(omega)`) instead of `rho*omega`. Index 4 (`rho*k`) and indices 0-3 (mean flow) are
 * byte-for-byte the same as the base class -- this subclass only overrides the functions that
 * touch omega's own residual (its diffusive flux/penalty operate on psi/grad(psi) instead of
 * omega/grad(omega)) plus compute_local_mu_t (the one seam where the mean-flow's own viscous
 * stress reads omega back out of the state vector).
 *
 * Why: omega's near-wall asymptotic behavior omega ~ 6*nu/(beta1*y^2) is a near-singular 1/y^2
 * curve that a low-order DG polynomial cannot represent within a cell no matter how fine the
 * mesh -- a known, published difficulty for DG-RANS specifically (unlike FVM, where each cell
 * only ever needs to represent ONE value, not a curve). Substituting omega = exp(psi):
 *   - guarantees omega > 0 identically, for ANY real psi -- no realizability clamp needed, no
 *     "unclipped omega so a negative undershoot gets pulled back" mechanism needed;
 *   - compresses omega's ~13-orders-of-magnitude near-wall range into a modest, close-to-
 *     linear-in-ln(y) psi field, which a low-order polynomial CAN represent;
 *   - turns the omega equation's diffusion operator div(D*grad(omega)) into
 *     div(D*grad(psi)) + D*|grad(psi)|^2 (chain rule; D = mu + sigma_omega*mu_t unchanged) --
 *     the extra term is always non-negative, a standard, expected feature of log-diffusion
 *     equations, not a bug;
 *   - lets every existing SST source-term formula (production, destruction, cross-diffusion --
 *     all OpenFOAM-verified, unchanged here) be reused exactly as-is, evaluated at
 *     omega = exp(psi), then divided by that same omega once to get psi's own source.
 *
 * Explicitly NOT carried over from KOmegaSSTWeakFormulation: the wall-adjacency volume-
 * relaxation mechanism (set_wall_adjacency/build_wall_adjacency) and Menter's 10x Wilcox-
 * asymptote inflation factor. Both existed to patch around raw omega's non-representability and
 * the resulting weak/inconsistent SIPG enforcement; psi's own SIPG face penalty is an ordinary,
 * rigorous linear jump penalty with no positivity risk, so neither patch should be needed here.
 * Confirmed empirically (flat-plate probe + Opus review): the representability fix alone cuts the
 * u_tau overshoot roughly in half (18.3% -> 9.9% at the same settings the raw class was tested
 * at) WITHOUT either patch. A real, smaller weak-enforcement deficit against the wall target
 * still remains (grad(psi) ~ 2/y is gentler than raw omega's near-singular gradient, but still
 * unbounded at y=0) -- near-wall omega comes out ~1 decade below the analytic Wilcox target, the
 * expected signature of that residual deficit, not a new bug. Worth revisiting (strengthening the
 * psi penalty directly, since doing so carries no positivity risk here) if closing that remaining
 * gap is worth pursuing further.
 */
class KOmegaSSTLogWeakFormulation : public KOmegaSSTWeakFormulation {
public:
    using KOmegaSSTWeakFormulation::KOmegaSSTWeakFormulation;

    [[nodiscard]] std::string get_type() const override { return "KOmegaSSTLog"; }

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

    // Self-contained (NOT "call base then halve diag[5]"): the base class's diag[5] may include
    // a has_wall_omega_relaxation() term this class never uses (its wall treatment is the SIPG
    // penalty boost above, not the base class's volumetric relaxation -- see this file's header).
    // diag[4] is identical to the base class (k's own state didn't change). diag[5] uses the SAME
    // conservative 2*beta_max*omega bound as this class's OWN compute_local_stability_rate does
    // for rate_psi -- that function's comment derives the mathematically exact chain-rule value
    // as beta_max*omega (half the raw-omega magnitude, since d(exp(psi))/d(psi) = omega) but
    // deliberately keeps the more conservative bound anyway ("costs a modest, safe reduction...
    // not a correctness risk, and this class hasn't had the same empirical stress-testing"); this
    // hook matches that same deliberate choice rather than deriving away from it.
    [[nodiscard]] DynVec
    compute_source_jacobian_diag(int elem_id, const DView2& u_coeffs_elem,
                                 const ElementData& elem_data,
                                 std::shared_ptr<DGSpace> dg_space) const override;

    /**
     * @brief Multiplies the wall (NO_SLIP_WALL) SIPG penalty coefficient on psi by `factor`
     * (default 1.0 = no change). Unlike the raw-omega class's Menter 10x TARGET inflation (which
     * changed what value the wall pushed toward, to compensate for weak enforcement), this
     * strengthens the ENFORCEMENT of the same, un-inflated Wilcox target -- safe to do here with
     * no positivity risk, unlike the raw-omega class. Confirmed empirically (Opus review + probe)
     * that a real, non-zero weak-enforcement deficit remains even in log-space (near-wall omega
     * comes out ~1 decade below the analytic target with factor=1.0); this knob exists to let
     * that deficit be closed empirically rather than left unaddressed or patched by re-inflating
     * the target. Only affects the wall boundary branch of viscous_boundary_face_residual --
     * interior-face jump penalties and the FAR_FIELD branch are unaffected.
     */
    void set_wall_psi_penalty_boost(double factor) { wall_psi_penalty_boost_ = factor; }

protected:
    // Reinterprets index 5 as rho*psi (psi = ln(omega)) before delegating to the inherited
    // get_turbulent_viscosity(elem_id, rho, k, omega, strain_rate) -- that function and
    // KOmegaSSTWeakFormulation::get_turbulent_viscosity are otherwise unchanged/reused as-is.
    [[nodiscard]] double compute_local_mu_t(int elem_id, const DynVec& U,
                                            const GradUDyn& grad_U) const override;

    double wall_psi_penalty_boost_ = 1.0;
};

}  // namespace dgfem
