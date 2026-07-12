/**
 * @file k_omega_sst_weak_formulation.cpp
 * @brief Implementation of the Menter k-omega SST weak formulation.
 */

#include "dgfem/weak_forms/k_omega_sst_weak_formulation.hpp"

#include "dgfem/core/space.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>

namespace dgfem {

KOmegaSSTWeakFormulation::KOmegaSSTWeakFormulation(double gamma, double dynamic_viscosity,
                                                   double prandtl, double penalty_prefactor,
                                                   std::vector<double> wall_distance,
                                                   SSTModelConstants constants)
    : NavierStokesWeakFormulation(gamma, dynamic_viscosity, prandtl, penalty_prefactor),
      wall_distance_(std::move(wall_distance)), constants_(constants) {
    if (wall_distance_.empty()) {
        throw std::invalid_argument(
            "KOmegaSSTWeakFormulation: wall_distance must be sized to the mesh's element count "
            "(build it via build_wall_distance(mesh) before constructing this weak formulation)");
    }
}

double KOmegaSSTWeakFormulation::compute_local_stability_rate(int elem_id,
                                                              const DView2& u_coeffs_elem,
                                                              const ElementData& elem_data,
                                                              std::shared_ptr<DGSpace> dg_space,
                                                              double h_elem) const {
    // Advective + viscous/SIPG rate from the base class (k/omega's own diffusivity
    // (mu + sigma*mu_t) <= (4/3)*(mu + mu_t) is provably never tighter than the mean-flow
    // viscous rate already included there).
    const double base_rate = NavierStokesWeakFormulation::compute_local_stability_rate(
        elem_id, u_coeffs_elem, elem_data, dg_space, h_elem);

    // Source-term (reaction) stiffness on top: the destruction terms linearize to
    //   d(-beta_star*rho*k*omega)/d(rho*k)   = -beta_star*omega        (k equation)
    //   d(-beta*rho*omega^2)/d(rho*omega)    = -2*beta*omega           (omega equation)
    // and the k-equation's production term is bounded by Menter's stagnation-point limiter,
    // P_k <= min(mu_t*S^2, 10*beta_star*rho*k*omega), whose growth rate w.r.t. rho*k is at most
    // min(S^2/omega, 10*beta_star*omega). All of these are finite, O(omega) rates -- large only
    // where omega is large (the Wilcox near-wall BC), where they are still a modest addition to
    // the (already dominant) viscous/SIPG rate on any wall-resolving mesh. Folding them into the
    // explicit CFL budget keeps the WHOLE residual explicit, so the pseudo-steady state is the
    // exact fixed point R(u)=0 of the discretized equations. (An earlier revision instead
    // removed destruction from the residual and applied it as a post-RK-stage backward-Euler
    // "point-implicit" correction; composing that correction with the SSP-RK3 stage blending
    // integrates destruction with an effective weight of 11/6*dt per step vs exactly 1*dt for
    // production, biasing the converged state toward over-destruction (~1.8x) -- confirmed as
    // the driver of the turbulent channel flow case's spurious relaminarization -- so that
    // mechanism was removed entirely.)
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const int n_quad = static_cast<int>(phi.extent(0));

    const double beta_max = std::max(constants_.beta1, constants_.beta2);
    double max_reaction_rate = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        DynVec U_q(n_vars);
        GradUDyn grad_U(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            const Vec2 grad_phi_i{dphi_dx(q * n_basis + i, 0), dphi_dx(q * n_basis + i, 1)};
            for (int v = 0; v < n_vars; ++v) {
                U_q[v] += phi_val * u_coeffs_elem(i, v);
                grad_U[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                grad_U[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
            }
        }
        Vec4 U4{U_q[0], U_q[1], U_q[2], U_q[3]};
        GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
        auto mean = compute_primitive_gradients(U4, grad_U4);
        const double rho_safe = std::max(mean.rho, 1e-12);
        const double omega = std::max(U_q[5] / rho_safe, 1e-8);
        const double S = sst_strain_rate_magnitude(mean.grad_u[0], mean.grad_u[1], mean.grad_v[0],
                                                   mean.grad_v[1]);

        const double production_rate_k =
            std::min(S * S / omega, 10.0 * constants_.beta_star * omega);
        const double rate_k = constants_.beta_star * omega + production_rate_k;
        const double rate_omega = 2.0 * beta_max * omega;
        max_reaction_rate = std::max(max_reaction_rate, std::max(rate_k, rate_omega));
    }

    // First-cell omega wall treatment (see set_wall_adjacency): its relaxation rate lambda is a
    // reaction-rate contribution exactly like destruction's, so fold it into the same explicit
    // budget. Uses rho=1 for the nu estimate -- lambda's exact rho dependence (nu = mu/rho) is a
    // near-1 factor here, and the relaxation coefficient itself, not this bound, is what the
    // residual uses.
    if (has_wall_omega_relaxation(elem_id)) {
        const double y_w = wall_distance_[elem_id];
        // 10x Menter inflation, matching the SIPG wall-face target (viscous_boundary_face_
        // residual's omega_wall) exactly -- these two mechanisms previously targeted DIFFERENT
        // values (this one, the bare Wilcox asymptote; that one, its 10x-inflated form), a real
        // inconsistency that let near-wall omega settle ~10x too low wherever the volume
        // relaxation dominated, confirmed (via Opus review) as a root cause of a k-equation
        // production-cap runaway in the SST-V variant's much-higher-Reynolds-number validation
        // case: an anomalously low omega there pushes vorticity/omega past the cap's ~1.3-x
        // threshold, and once capped, k's source term becomes linear-in-k with a POSITIVE
        // eigenvalue that no amount of explicit timestep tightening can stabilize (only a
        // correct near-wall omega, keeping the model out of the capped regime in the first
        // place, actually fixes it).
        const double omega_t =
            10.0 * 6.0 * get_dynamic_viscosity() / (constants_.beta1 * y_w * y_w);
        max_reaction_rate += kOmegaWallRelaxC * constants_.beta1 * omega_t;
    }

    return base_rate + max_reaction_rate;
}

DynVec
KOmegaSSTWeakFormulation::compute_source_jacobian_diag(int elem_id, const DView2& u_coeffs_elem,
                                                       const ElementData& elem_data,
                                                       std::shared_ptr<DGSpace> dg_space) const {
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    DynVec diag(n_vars);  // zero-initialized; indices 0-3 stay 0 (no mean-flow reactive source).

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const int n_quad = static_cast<int>(phi.extent(0));

    const double beta_max = std::max(constants_.beta1, constants_.beta2);
    double max_beta_star_omega = 0.0;
    double max_beta_max_omega = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        DynVec U_q(n_vars);
        GradUDyn grad_U(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            const Vec2 grad_phi_i{dphi_dx(q * n_basis + i, 0), dphi_dx(q * n_basis + i, 1)};
            for (int v = 0; v < n_vars; ++v) {
                U_q[v] += phi_val * u_coeffs_elem(i, v);
                grad_U[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                grad_U[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
            }
        }
        Vec4 U4{U_q[0], U_q[1], U_q[2], U_q[3]};
        GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
        auto mean = compute_primitive_gradients(U4, grad_U4);
        const double rho_safe = std::max(mean.rho, 1e-12);
        const double omega = std::max(U_q[5] / rho_safe, 1e-8);

        max_beta_star_omega = std::max(max_beta_star_omega, constants_.beta_star * omega);
        max_beta_max_omega = std::max(max_beta_max_omega, beta_max * omega);
    }
    diag[4] = -max_beta_star_omega;       // d(-beta_star*rho*k*omega)/d(rho*k)
    diag[5] = -2.0 * max_beta_max_omega;  // d(-beta_blend*rho*omega^2)/d(rho*omega), beta_max bound

    // Same first-cell wall-omega relaxation contribution compute_local_stability_rate folds in,
    // as an additional (negative) diagonal term on omega -- see that function's rationale.
    if (has_wall_omega_relaxation(elem_id)) {
        const double y_w = wall_distance_[elem_id];
        const double omega_t =
            10.0 * 6.0 * get_dynamic_viscosity() / (constants_.beta1 * y_w * y_w);
        diag[5] -= kOmegaWallRelaxC * constants_.beta1 * omega_t;
    }

    return diag;
}

double KOmegaSSTWeakFormulation::get_turbulent_viscosity(int elem_id, double rho, double k,
                                                         double omega, double strain_rate) const {
    const double y = wall_distance_[elem_id];
    const double f2 = sst_f2(rho, get_dynamic_viscosity(), k, omega, y, constants_);
    return sst_eddy_viscosity(rho, k, omega, strain_rate, f2, constants_.a1);
}

DView2 KOmegaSSTWeakFormulation::viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                         const ElementData& elem_data,
                                                         std::shared_ptr<DGSpace> dg_space) const {
    // Base class handles the mean-flow (indices 0-3) viscous stress/heat flux, with mu_eff =
    // mu + get_turbulent_viscosity(...) automatically picked up via the virtual hook above --
    // and sizes/zeroes indices 4,5, which this override now fills in.
    DView2 R = NavierStokesWeakFormulation::viscous_volume_residual(elem_id, u_coeffs_elem,
                                                                    elem_data, dg_space);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const DView2& J_det = elem_data.J_det_vol;
    const int n_quad = static_cast<int>(weights.size());

    const double mu = get_dynamic_viscosity();
    const double y = wall_distance_[elem_id];

    for (int q = 0; q < n_quad; ++q) {
        DynVec U_q(n_vars);
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                U_q[v] += phi_val * u_coeffs_elem(i, v);
            }
        }
        GradUDyn grad_U(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i{dphi_dx(q * n_basis + i, 0), dphi_dx(q * n_basis + i, 1)};
            for (int v = 0; v < n_vars; ++v) {
                grad_U[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                grad_U[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
            }
        }

        Vec4 U4{U_q[0], U_q[1], U_q[2], U_q[3]};
        GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
        auto mean = compute_primitive_gradients(U4, grad_U4);

        const double rho_safe = std::max(mean.rho, 1e-12);
        const double k_raw = U_q[4] / rho_safe;
        const double omega_raw = U_q[5] / rho_safe;
        const Vec2 grad_k = (grad_U[4] - k_raw * mean.grad_rho) * (1.0 / rho_safe);
        const Vec2 grad_omega = (grad_U[5] - omega_raw * mean.grad_rho) * (1.0 / rho_safe);
        // Realizability clip: k/omega must never be negative (a DG/SIPG representation of a
        // steep near-wall gradient can produce small negative Gibbs-type overshoots even though
        // the true field is non-negative -- confirmed via diagnostics showing k dipping to
        // O(-1e-4) at an interior element right before the turbulent Couette flow example's
        // eventual NaN blowup). Clipping the *value* fed into the model's nonlinear source terms
        // (not the gradient, which must stay consistent with the true DG representation for
        // correct diffusive transport) is the standard, universal "bounded" treatment production
        // RANS codes use for exactly this failure mode.
        // Floor (unconditional realizability) AND ceiling (see set_k_ceiling's doc comment --
        // default effectively infinite/inert unless a caller opts in) on the pointwise k value
        // fed into the source terms below.
        const double k = std::min(std::max(k_raw, 0.0), k_ceiling_);
        const double omega = std::max(omega_raw, 1e-8);

        const double strain_rate = sst_strain_rate_magnitude(mean.grad_u[0], mean.grad_u[1],
                                                             mean.grad_v[0], mean.grad_v[1]);
        const double grad_k_dot_grad_omega = dot(grad_k, grad_omega);
        const double cd_komega =
            sst_cross_diffusion(mean.rho, omega, grad_k_dot_grad_omega, constants_.sigma_omega2);
        const double f1 = sst_f1(mean.rho, mu, k, omega, y, cd_komega, constants_);
        const double f2 = sst_f2(mean.rho, mu, k, omega, y, constants_);
        const double mu_t = sst_eddy_viscosity(mean.rho, k, omega, strain_rate, f2, constants_.a1);

        const double sigma_k = sst_blend(f1, constants_.sigma_k1, constants_.sigma_k2);
        const double sigma_omega = sst_blend(f1, constants_.sigma_omega1, constants_.sigma_omega2);
        const double gamma_c = sst_blend(f1, sst_gamma1(constants_), sst_gamma2(constants_));

        const double production =
            sst_production(mu_t, strain_rate, constants_.beta_star, mean.rho, k, omega);
        // Omega equation's production term, CAPPED via sst_production_omega -- matches
        // OpenFOAM's kOmegaSSTBase.C exactly (its omegaEqn production term uses
        // min(GbyNu, (c1/a1)*betaStar*omega*max(a1*omega, F23*sqrt(S2)))). This directly caps
        // S^2 with no division by mu_t anywhere, so it carries none of the division-by-near-zero
        // blowup risk that a naive gamma*(rho/mu_t)*P_k re-derivation would (that alternative
        // formula, using the ALREADY-capped P_k and dividing by mu_t, was tried previously and
        // caused a confirmed NaN blowup in the turbulent Couette flow example -- this is not
        // that; it is the actual, direct formula OpenFOAM implements, not a manual re-derivation
        // of it from P_k).
        const double production_omega =
            sst_production_omega(gamma_c, mean.rho, strain_rate, omega, f2, constants_);
        const double beta_blend = sst_blend(f1, constants_.beta1, constants_.beta2);
        double cross_diff_source = sst_omega_cross_diffusion_source(
            f1, mean.rho, omega, grad_k_dot_grad_omega, constants_.sigma_omega2);
        // Robustness clamp on the cross-diffusion source: |cd| <= 10 * beta * rho * omega^2
        // (10x the local destruction term, evaluated at the realizability-CLIPPED omega). In any
        // physical state this is far above the actual cd magnitude (log-layer equilibrium has
        // grad_k ~ 0; even free-shear/wake balances keep cd at O(production) ~ O(destruction)),
        // so the clamp is inert. It exists for transiently UNPHYSICAL states: a Gibbs-type
        // negative omega undershoot clips to omega=1e-8, turning this term's 1/omega into a ~1e8
        // amplifier of grad_k.grad_omega -- confirmed empirically as THE blowup path when the
        // near-wall omega treatment drives steep P1 in-cell slopes on the graded flat-plate mesh
        // (omega reached +5.8e12 / -4.2e11 in adjacent cells within ~15 pseudo-steps, seeded at
        // exactly the quadrature points whose linear omega trace had gone negative). Since the
        // clamp scales with omega^2 at the clip floor, it zeroes the term precisely in those
        // states while leaving every healthy state untouched.
        const double cd_cap = 10.0 * beta_blend * mean.rho * omega * omega;
        cross_diff_source = std::clamp(cross_diff_source, -cd_cap, cd_cap);

        // Destruction terms, fully explicit alongside production, so the residual is the TRUE
        // residual of the model equations (R(u)=0 at pseudo-steady state is then exactly the
        // discretized SST system, independent of dt). Their finite reaction rate (~beta*omega)
        // is folded into the explicit CFL budget by this class's compute_local_stability_rate
        // override -- see the extended rationale there for why the previous operator-split
        // "point-implicit" post-stage treatment was removed (it systematically over-applied
        // destruction by ~11/6 per SSP-RK3 step, relaminarizing the turbulent channel case).
        const double destruction_k = constants_.beta_star * mean.rho * k * omega;
        const double destruction_omega = beta_blend * mean.rho * omega * omega;
        const double source_k = production - destruction_k;
        double source_omega = production_omega + cross_diff_source - destruction_omega;

        // First-cell omega wall treatment (opt-in; see set_wall_adjacency's doc comment for the
        // full rationale): stiff pointwise relaxation of the wall-adjacent cell's omega toward
        // Menter's first-cell-center value 10*6*nu/(beta1*y_c^2) -- the SAME 10x-inflated target
        // the SIPG wall-face penalty uses (see viscous_boundary_face_residual's omega_wall);
        // previously this used the bare (non-inflated) asymptote, a real inconsistency between
        // the two wall-enforcement mechanisms (see the matching fix/comment in
        // compute_local_stability_rate above). Uses the UNCLIPPED omega_raw so a transient
        // negative undershoot is pulled back up at full strength.
        if (has_wall_omega_relaxation(elem_id)) {
            const double nu = mu / rho_safe;
            const double omega_t = 10.0 * 6.0 * nu / (constants_.beta1 * y * y);
            const double lambda = kOmegaWallRelaxC * constants_.beta1 * omega_t;
            source_omega += lambda * (mean.rho * omega_t - U_q[5]);
        }

        const double diff_k = mu + sigma_k * mu_t;
        const double diff_omega = mu + sigma_omega * mu_t;

        const double w = weights[q] * std::abs(J_det(q, 0));

        for (int i = 0; i < n_basis; ++i) {
            const double dphidx = dphi_dx(q * n_basis + i, 0);
            const double dphidy = dphi_dx(q * n_basis + i, 1);
            // k/omega's own diffusive flux, sign=-1 matching the base class's viscous
            // convention (see NavierStokesWeakFormulation::viscous_volume_residual).
            R(i, 4) -= w * (dphidx * diff_k * grad_k[0] + dphidy * diff_k * grad_k[1]);
            R(i, 5) -=
                w * (dphidx * diff_omega * grad_omega[0] + dphidy * diff_omega * grad_omega[1]);
            // Volume-integrated source terms (test-function VALUE, not gradient).
            R(i, 4) += w * phi(q, i) * source_k;
            R(i, 5) += w * phi(q, i) * source_omega;
        }
    }

    return R;
}

std::tuple<DView2, DView2> KOmegaSSTWeakFormulation::viscous_interior_face_residual(
    int elem_L, int elem_R, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const FaceData& face_data_L, const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    auto [R_L, R_R] = NavierStokesWeakFormulation::viscous_interior_face_residual(
        elem_L, elem_R, u_coeffs_L, u_coeffs_R, face_data_L, face_data_R, dg_space, permutation);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = get_n_vars();
    const DView2& weights = face_data_L.weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const DView2& grad_phi_L = face_data_L.dphi_dx_face;
    const DView2& grad_phi_R = face_data_R.dphi_dx_face;
    const Vec2 normal = to_vec2(face_data_L.normal);
    const double face_length = face_data_L.length(0, 0);
    const int n_quad = static_cast<int>(weights.extent(0));
    const int order = dg_space->get_order();
    const double mu = get_dynamic_viscosity();
    // Base molecular-only penalty; scaled below (per quadrature point, per equation) by the
    // actual local diffusion coefficient (mu + sigma_{k,omega}*mu_t), matching the mean-flow
    // fix in NavierStokesWeakFormulation -- k/omega's own diffusivity grows with mu_t just like
    // the mean flow's does, so reusing the fixed molecular-only sigma here has exactly the same
    // dt-independent under-penalization failure mode.
    // NOTE: deliberately face_length, NOT the shape-robust h_perp scale the mean-flow SIPG
    // penalties use. Strong (h_perp-scaled) k/omega penalties on the wall-graded anisotropic
    // mesh make each thin cell chase its neighbor's TRACE value; since a P1 cell cannot
    // represent omega's decade-per-cell near-wall decay without its far-side trace undershooting
    // NEGATIVE, that chase locks in a persistent band of negative-omega cell means above the
    // wall (confirmed empirically: means of -500..-1200 across the y+~2..7 layers, stable to
    // 6000 pseudo-steps). The physically-important job -- holding the near-wall omega magnitude
    // -- is done by the first-cell volume relaxation (see set_wall_adjacency), which propagates
    // outward through these ordinary weak fluxes via the destruction balance without forcing
    // steep in-cell slopes. (The principled alternative that would make strong scalar penalties
    // safe is solving for ln(omega), as DG-RANS codes do -- out of scope here.)
    const double penalty_shape = compute_penalty_parameter(order, face_length) / mu;

    for (int q = 0; q < n_quad; ++q) {
        const int qR = permutation.size() > 0 ? permutation[q] : q;

        DynVec U_L_q(n_vars), U_R_q(n_vars);
        for (int i = 0; i < n_basis; ++i) {
            const double p_L = phi_L(q, i);
            const double p_R = phi_R(qR, i);
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += p_L * u_coeffs_L(i, v);
                U_R_q[v] += p_R * u_coeffs_R(i, v);
            }
        }
        GradUDyn grad_UL(n_vars, Vec2{0.0, 0.0}), grad_UR(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            Vec2 g_L = row2(grad_phi_L, q * n_basis + i);
            Vec2 g_R = row2(grad_phi_R, qR * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                grad_UL[v][0] += u_coeffs_L(i, v) * g_L[0];
                grad_UL[v][1] += u_coeffs_L(i, v) * g_L[1];
                grad_UR[v][0] += u_coeffs_R(i, v) * g_R[0];
                grad_UR[v][1] += u_coeffs_R(i, v) * g_R[1];
            }
        }

        Vec4 UL4{U_L_q[0], U_L_q[1], U_L_q[2], U_L_q[3]};
        Vec4 UR4{U_R_q[0], U_R_q[1], U_R_q[2], U_R_q[3]};
        GradU4 gUL4{grad_UL[0], grad_UL[1], grad_UL[2], grad_UL[3]};
        GradU4 gUR4{grad_UR[0], grad_UR[1], grad_UR[2], grad_UR[3]};
        auto meanL = compute_primitive_gradients(UL4, gUL4);
        auto meanR = compute_primitive_gradients(UR4, gUR4);

        const double rhoL = std::max(meanL.rho, 1e-12);
        const double rhoR = std::max(meanR.rho, 1e-12);
        const double kL_raw = U_L_q[4] / rhoL, omegaL_raw = U_L_q[5] / rhoL;
        const double kR_raw = U_R_q[4] / rhoR, omegaR_raw = U_R_q[5] / rhoR;
        const Vec2 grad_kL = (grad_UL[4] - kL_raw * meanL.grad_rho) * (1.0 / rhoL);
        const Vec2 grad_omegaL = (grad_UL[5] - omegaL_raw * meanL.grad_rho) * (1.0 / rhoL);
        const Vec2 grad_kR = (grad_UR[4] - kR_raw * meanR.grad_rho) * (1.0 / rhoR);
        const Vec2 grad_omegaR = (grad_UR[5] - omegaR_raw * meanR.grad_rho) * (1.0 / rhoR);
        // Realizability clip -- see the matching comment in viscous_volume_residual.
        // Floor and ceiling -- see set_k_ceiling's doc comment.
        const double kL = std::min(std::max(kL_raw, 0.0), k_ceiling_);
        const double kR = std::min(std::max(kR_raw, 0.0), k_ceiling_);
        const double omegaL = std::max(omegaL_raw, 1e-8), omegaR = std::max(omegaR_raw, 1e-8);

        const double SL = sst_strain_rate_magnitude(meanL.grad_u[0], meanL.grad_u[1],
                                                    meanL.grad_v[0], meanL.grad_v[1]);
        const double SR = sst_strain_rate_magnitude(meanR.grad_u[0], meanR.grad_u[1],
                                                    meanR.grad_v[0], meanR.grad_v[1]);
        const double cdL = sst_cross_diffusion(meanL.rho, omegaL, dot(grad_kL, grad_omegaL),
                                               constants_.sigma_omega2);
        const double cdR = sst_cross_diffusion(meanR.rho, omegaR, dot(grad_kR, grad_omegaR),
                                               constants_.sigma_omega2);
        const double f1L =
            sst_f1(meanL.rho, mu, kL, omegaL, wall_distance_[elem_L], cdL, constants_);
        const double f1R =
            sst_f1(meanR.rho, mu, kR, omegaR, wall_distance_[elem_R], cdR, constants_);
        const double f2L = sst_f2(meanL.rho, mu, kL, omegaL, wall_distance_[elem_L], constants_);
        const double f2R = sst_f2(meanR.rho, mu, kR, omegaR, wall_distance_[elem_R], constants_);
        const double mu_tL = sst_eddy_viscosity(meanL.rho, kL, omegaL, SL, f2L, constants_.a1);
        const double mu_tR = sst_eddy_viscosity(meanR.rho, kR, omegaR, SR, f2R, constants_.a1);

        const double sigma_kL = sst_blend(f1L, constants_.sigma_k1, constants_.sigma_k2);
        const double sigma_kR = sst_blend(f1R, constants_.sigma_k1, constants_.sigma_k2);
        const double sigma_omegaL =
            sst_blend(f1L, constants_.sigma_omega1, constants_.sigma_omega2);
        const double sigma_omegaR =
            sst_blend(f1R, constants_.sigma_omega1, constants_.sigma_omega2);

        const double diff_kL = mu + sigma_kL * mu_tL;
        const double diff_kR = mu + sigma_kR * mu_tR;
        const double diff_omegaL = mu + sigma_omegaL * mu_tL;
        const double diff_omegaR = mu + sigma_omegaR * mu_tR;

        // TRUE average (both sides dotted with L's normal), not the previous "L*normal +
        // R*(-normal)" jump -- and the overall accumulation sign below is flipped to match: see
        // the matching fix (and full rationale) in NavierStokesWeakFormulation::
        // viscous_interior_face_residual, which this was previously "kept identical" to under
        // the mistaken belief that convention was validated.
        const double flux_k_n = 0.5 * ((diff_kL * grad_kL[0] + diff_kR * grad_kR[0]) * normal[0] +
                                       (diff_kL * grad_kL[1] + diff_kR * grad_kR[1]) * normal[1]);
        const double flux_omega_n =
            0.5 * ((diff_omegaL * grad_omegaL[0] + diff_omegaR * grad_omegaR[0]) * normal[0] +
                   (diff_omegaL * grad_omegaL[1] + diff_omegaR * grad_omegaR[1]) * normal[1]);

        const double penalty_coeff_k = penalty_shape * std::max(diff_kL, diff_kR);
        const double penalty_coeff_omega = penalty_shape * std::max(diff_omegaL, diff_omegaR);
        const double penalty_k = penalty_coeff_k * (U_R_q[4] - U_L_q[4]);
        const double penalty_omega = penalty_coeff_omega * (U_R_q[5] - U_L_q[5]);

        const double Fn_k = flux_k_n + penalty_k;
        const double Fn_omega = flux_omega_n + penalty_omega;

        const double w_q = weights(q, 0) * face_length * 0.5;
        for (int i = 0; i < n_basis; ++i) {
            const double scale_L = w_q * phi_L(q, i);
            const double scale_R = w_q * phi_R(qR, i);
            R_L(i, 4) += scale_L * Fn_k;
            R_L(i, 5) += scale_L * Fn_omega;
            R_R(i, 4) -= scale_R * Fn_k;
            R_R(i, 5) -= scale_R * Fn_omega;
        }
    }

    return {R_L, R_R};
}

DView2 KOmegaSSTWeakFormulation::viscous_boundary_face_residual(
    int elem_id, const DView2& u_coeffs, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> bc, std::shared_ptr<DGSpace> dg_space) const {
    DView2 R = NavierStokesWeakFormulation::viscous_boundary_face_residual(elem_id, u_coeffs,
                                                                           face_data, bc, dg_space);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = get_n_vars();
    const DView2& weights = face_data.weights;
    const DView2& phi = face_data.phi;
    const DView2& grad_phi = face_data.dphi_dx_face;
    const DView2& quad_points = face_data.quad_points;
    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = face_data.length(0, 0);
    const int order = dg_space->get_order();
    // Shape-robust h_perp length scale, matching the mean-flow boundary-face penalty (see
    // NavierStokesWeakFormulation::penalty_length_scale's doc comment). On the wall-graded
    // flat-plate mesh this strengthens the wall-face penalty by the cell aspect ratio (~15x),
    // which is what lets the omega wall condition below actually hold against the steep
    // near-wall omega flux instead of collapsing ~50x under its target.
    const double penalty_shape =
        compute_penalty_parameter(order, penalty_length_scale(face_data)) / get_dynamic_viscosity();
    const int n_quad = static_cast<int>(weights.extent(0));
    const double mu = get_dynamic_viscosity();
    const double y = wall_distance_[elem_id];

    for (int q = 0; q < n_quad; ++q) {
        DynVec U_L_q(n_vars);
        for (int i = 0; i < n_basis; ++i) {
            const double p = phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += p * u_coeffs(i, v);
            }
        }
        GradUDyn grad_UL(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                grad_UL[v][0] += u_coeffs(i, v) * grad_phi_i[0];
                grad_UL[v][1] += u_coeffs(i, v) * grad_phi_i[1];
            }
        }

        Vec4 UL4{U_L_q[0], U_L_q[1], U_L_q[2], U_L_q[3]};
        GradU4 gUL4{grad_UL[0], grad_UL[1], grad_UL[2], grad_UL[3]};
        auto mean = compute_primitive_gradients(UL4, gUL4);

        const double rho_safe = std::max(mean.rho, 1e-12);
        const double k_raw = U_L_q[4] / rho_safe;
        const double omega_raw = U_L_q[5] / rho_safe;
        const Vec2 grad_k = (grad_UL[4] - k_raw * mean.grad_rho) * (1.0 / rho_safe);
        const Vec2 grad_omega = (grad_UL[5] - omega_raw * mean.grad_rho) * (1.0 / rho_safe);
        // Floor and ceiling -- see set_k_ceiling's doc comment / viscous_volume_residual.
        const double k = std::min(std::max(k_raw, 0.0), k_ceiling_);
        const double omega = std::max(omega_raw, 1e-8);

        const double S = sst_strain_rate_magnitude(mean.grad_u[0], mean.grad_u[1], mean.grad_v[0],
                                                   mean.grad_v[1]);
        const double cd =
            sst_cross_diffusion(mean.rho, omega, dot(grad_k, grad_omega), constants_.sigma_omega2);
        const double f1 = sst_f1(mean.rho, mu, k, omega, y, cd, constants_);
        const double f2 = sst_f2(mean.rho, mu, k, omega, y, constants_);
        const double mu_t = sst_eddy_viscosity(mean.rho, k, omega, S, f2, constants_.a1);
        const double sigma_k = sst_blend(f1, constants_.sigma_k1, constants_.sigma_k2);
        const double sigma_omega = sst_blend(f1, constants_.sigma_omega1, constants_.sigma_omega2);
        const double diff_k = mu + sigma_k * mu_t;
        const double diff_omega = mu + sigma_omega * mu_t;

        // Ghost value for k/omega at the boundary. Default: interior copy-through (Neumann),
        // for any BC type this pass doesn't have a specific k-omega treatment for.
        double k_bc = U_L_q[4];
        double omega_bc = U_L_q[5];
        if (bc && bc->get_type() == BCTypeEuler::NO_SLIP_WALL) {
            // Standard k-omega wall treatment (wall functions, not a fully wall-resolved low-Re
            // mesh -- see the k-omega SST plan's Future Work section): k=0 at a solid wall
            // (turbulence production vanishes exactly at the wall; the near-wall k peak sits
            // slightly off it, unresolved at this pass's mesh resolution). omega uses Wilcox's
            // near-wall asymptotic solution omega -> 6*nu/(beta1*y^2) as y->0, evaluated at the
            // wall-adjacent element's own wall distance y = wall_distance_[elem_id] -- the
            // standard simplified choice used whether y corresponds to a fully-resolved viscous-
            // sublayer cell or a coarser wall-function-scaled one (a full blended "automatic
            // wall treatment" that interpolates toward a log-law-consistent value at larger y+
            // is deliberately out of scope for this pass).
            const double nu = mu / std::max(mean.rho, 1e-12);
            const double y_wall = std::max(y, 1e-10);
            // Menter's recommended factor-10 inflation of the Wilcox asymptote (Menter 1994,
            // eq. for the "smooth wall" omega BC: omega_wall = 10 * 6*nu/(beta1 * dy1^2), dy1 =
            // distance to the first cell center). Two independent reasons it matters here:
            // (1) physically, the sublayer solution is insensitive to omega_wall being TOO BIG
            // (mu_t ~ k/omega -> 0 either way) but very sensitive to it being too small (leftover
            // eddy viscosity INSIDE the viscous sublayer -> spurious extra wall shear -- exactly
            // the +58% tau_wall observed on the wall-resolved graded flat-plate mesh before this
            // factor); (2) numerically, this BC is enforced weakly (SIPG penalty), so the
            // achieved face value always sits a flux/sigma deficit BELOW the target -- an
            // inflated target keeps the achieved value at or above the true asymptote instead
            // of far under it.
            const double omega_wall = 10.0 * 6.0 * nu / (constants_.beta1 * y_wall * y_wall);
            k_bc = 0.0;
            omega_bc = mean.rho * omega_wall;
        } else if (bc && bc->get_type() == BCTypeEuler::FAR_FIELD) {
            DynVec bc_full = bc->evaluate(row2(quad_points, q));
            k_bc = bc_full[4];
            omega_bc = bc_full[5];
        }

        const double flux_k_n = diff_k * grad_k[0] * normal[0] + diff_k * grad_k[1] * normal[1];
        const double flux_omega_n =
            diff_omega * grad_omega[0] * normal[0] + diff_omega * grad_omega[1] * normal[1];
        const double penalty_coeff_k = penalty_shape * diff_k;
        const double penalty_coeff_omega = penalty_shape * diff_omega;
        const double penalty_k = penalty_coeff_k * (k_bc - U_L_q[4]);
        const double penalty_omega = penalty_coeff_omega * (omega_bc - U_L_q[5]);
        // Same overall sign fix as the interior-face version above.
        const double Fn_k = flux_k_n + penalty_k;
        const double Fn_omega = flux_omega_n + penalty_omega;

        const double w_q = weights(q, 0) * face_length * 0.5;
        for (int i = 0; i < n_basis; ++i) {
            const double scale = w_q * phi(q, i);
            R(i, 4) += scale * Fn_k;
            R(i, 5) += scale * Fn_omega;
        }
    }

    return R;
}

}  // namespace dgfem
