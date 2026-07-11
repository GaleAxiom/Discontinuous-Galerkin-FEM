/**
 * @file k_omega_sst_log_weak_formulation.cpp
 * @brief Implementation of the log-space (psi = ln(omega)) Menter k-omega SST weak formulation.
 */

#include "dgfem/weak_forms/k_omega_sst_log_weak_formulation.hpp"

#include "dgfem/core/space.hpp"

#include <cmath>

#include <algorithm>

namespace dgfem {

double KOmegaSSTLogWeakFormulation::compute_local_mu_t(int elem_id, const DynVec& U,
                                                       const GradUDyn& grad_U) const {
    const int n_vars = U.size();
    Vec4 U4{U[0], U[1], U[2], U[3]};
    GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
    PrimitiveGradientData data = compute_primitive_gradients(U4, grad_U4);

    const double s_xx = data.grad_u[0];
    const double s_yy = data.grad_v[1];
    const double s_xy = 0.5 * (data.grad_u[1] + data.grad_v[0]);
    const double strain_rate = std::sqrt(2.0 * (s_xx * s_xx + s_yy * s_yy + 2.0 * s_xy * s_xy));

    const double rho_safe = std::max(data.rho, 1e-12);
    const double k = (n_vars > 4) ? U[4] / rho_safe : 0.0;
    // Index 5 is rho*psi (psi = ln(omega)) for this class, not rho*omega -- exponentiate before
    // handing off to the inherited get_turbulent_viscosity/sst_eddy_viscosity, both of which are
    // otherwise completely unchanged.
    const double psi = (n_vars > 5) ? U[5] / rho_safe : 0.0;
    const double omega = std::exp(psi);

    return get_turbulent_viscosity(elem_id, data.rho, k, omega, strain_rate);
}

DView2
KOmegaSSTLogWeakFormulation::viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                     const ElementData& elem_data,
                                                     std::shared_ptr<DGSpace> dg_space) const {
    // Base class handles the mean-flow (indices 0-3) viscous stress/heat flux, via
    // compute_local_mu_t (overridden above) -- and sizes/zeroes indices 4,5, filled in below.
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
        // psi = ln(omega) needs NO realizability clip -- omega = exp(psi) > 0 for any real psi,
        // unlike the raw-omega class's std::max(omega_raw, 1e-8). This is the whole point.
        const double psi = U_q[5] / rho_safe;
        const double omega = std::exp(psi);
        const Vec2 grad_k = (grad_U[4] - k_raw * mean.grad_rho) * (1.0 / rho_safe);
        const Vec2 grad_psi = (grad_U[5] - psi * mean.grad_rho) * (1.0 / rho_safe);
        // k keeps its existing realizability clip -- unrelated to this reformulation, which only
        // changes omega's own representation (see the matching comment in the raw-omega class).
        const double k = std::max(k_raw, 0.0);

        const double strain_rate = sst_strain_rate_magnitude(mean.grad_u[0], mean.grad_u[1],
                                                             mean.grad_v[0], mean.grad_v[1]);
        // grad(omega) = omega * grad(psi) (chain rule) -- needed by the cross-diffusion/F1
        // formulas below, which are otherwise reused unchanged from the raw-omega class.
        const Vec2 grad_omega = grad_psi * omega;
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
        // Every source-term formula below is REUSED UNCHANGED from the raw-omega class, called
        // with omega = exp(psi) -- see the header's doc comment for why this is valid (the
        // physical omega-equation RHS is identical either way; only the STATE representation
        // and its own diffusion/penalty terms change).
        const double production_omega =
            sst_production_omega(gamma_c, mean.rho, strain_rate, omega, f2, constants_);
        const double beta_blend = sst_blend(f1, constants_.beta1, constants_.beta2);
        double cross_diff_source = sst_omega_cross_diffusion_source(
            f1, mean.rho, omega, grad_k_dot_grad_omega, constants_.sigma_omega2);
        const double cd_cap = 10.0 * beta_blend * mean.rho * omega * omega;
        cross_diff_source = std::clamp(cross_diff_source, -cd_cap, cd_cap);

        const double destruction_k = constants_.beta_star * mean.rho * k * omega;
        const double destruction_omega = beta_blend * mean.rho * omega * omega;
        const double source_k = production - destruction_k;

        const double diff_k = mu + sigma_k * mu_t;
        const double diff_omega = mu + sigma_omega * mu_t;

        // psi's source term, per the header's derivation: the physical omega-equation's RHS
        // (production + cross-diffusion - destruction, all unchanged formulas above) divided by
        // omega once, PLUS the new log-diffusion term D_omega*|grad(psi)|^2 (always
        // non-negative -- the chain-rule byproduct of div(D*grad(omega)) = omega*[div(D*
        // grad(psi)) + D*|grad(psi)|^2], not a bug to guard against).
        const double source_omega_physical =
            production_omega + cross_diff_source - destruction_omega;
        const double grad_psi_sq = dot(grad_psi, grad_psi);
        const double source_psi = source_omega_physical / omega + diff_omega * grad_psi_sq;

        const double w = weights[q] * std::abs(J_det(q, 0));

        for (int i = 0; i < n_basis; ++i) {
            const double dphidx = dphi_dx(q * n_basis + i, 0);
            const double dphidy = dphi_dx(q * n_basis + i, 1);
            R(i, 4) -= w * (dphidx * diff_k * grad_k[0] + dphidy * diff_k * grad_k[1]);
            // Diffusive flux on psi/grad(psi) directly, NOT omega/grad(omega).
            R(i, 5) -= w * (dphidx * diff_omega * grad_psi[0] + dphidy * diff_omega * grad_psi[1]);
            R(i, 4) += w * phi(q, i) * source_k;
            R(i, 5) += w * phi(q, i) * source_psi;
        }
    }

    return R;
}

std::tuple<DView2, DView2> KOmegaSSTLogWeakFormulation::viscous_interior_face_residual(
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
    // Same penalty length scale (plain face_length) as the raw-omega class -- see that class's
    // extended comment for why a strong h_perp-scaled scalar penalty was unsafe THERE (steep
    // in-cell omega slopes driving negative traces). That hazard doesn't exist for psi (no
    // positivity constraint to violate), but the scale is kept identical here so any difference
    // in results is attributable to the state-representation change, not a penalty-scale change
    // riding along with it.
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
        const double kL_raw = U_L_q[4] / rhoL, psiL = U_L_q[5] / rhoL;
        const double kR_raw = U_R_q[4] / rhoR, psiR = U_R_q[5] / rhoR;
        const double omegaL = std::exp(psiL), omegaR = std::exp(psiR);
        const Vec2 grad_kL = (grad_UL[4] - kL_raw * meanL.grad_rho) * (1.0 / rhoL);
        const Vec2 grad_psiL = (grad_UL[5] - psiL * meanL.grad_rho) * (1.0 / rhoL);
        const Vec2 grad_kR = (grad_UR[4] - kR_raw * meanR.grad_rho) * (1.0 / rhoR);
        const Vec2 grad_psiR = (grad_UR[5] - psiR * meanR.grad_rho) * (1.0 / rhoR);
        const double kL = std::max(kL_raw, 0.0), kR = std::max(kR_raw, 0.0);

        const double SL = sst_strain_rate_magnitude(meanL.grad_u[0], meanL.grad_u[1],
                                                    meanL.grad_v[0], meanL.grad_v[1]);
        const double SR = sst_strain_rate_magnitude(meanR.grad_u[0], meanR.grad_u[1],
                                                    meanR.grad_v[0], meanR.grad_v[1]);
        const Vec2 grad_omegaL = grad_psiL * omegaL;
        const Vec2 grad_omegaR = grad_psiR * omegaR;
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

        const double flux_k_n = 0.5 * ((diff_kL * grad_kL[0] + diff_kR * grad_kR[0]) * normal[0] +
                                       (diff_kL * grad_kL[1] + diff_kR * grad_kR[1]) * normal[1]);
        // Diffusive flux on psi directly (D_omega*grad(psi)), not omega/grad(omega).
        const double flux_psi_n =
            0.5 * ((diff_omegaL * grad_psiL[0] + diff_omegaR * grad_psiR[0]) * normal[0] +
                   (diff_omegaL * grad_psiL[1] + diff_omegaR * grad_psiR[1]) * normal[1]);

        const double penalty_coeff_k = penalty_shape * std::max(diff_kL, diff_kR);
        const double penalty_coeff_psi = penalty_shape * std::max(diff_omegaL, diff_omegaR);
        const double penalty_k = penalty_coeff_k * (U_R_q[4] - U_L_q[4]);
        // Ordinary linear jump penalty on rho*psi -- no rho-bookkeeping ambiguity the way a
        // penalty directly on raw omega would have (see the header's doc comment).
        const double penalty_psi = penalty_coeff_psi * (U_R_q[5] - U_L_q[5]);

        const double Fn_k = flux_k_n + penalty_k;
        const double Fn_psi = flux_psi_n + penalty_psi;

        const double w_q = weights(q, 0) * face_length * 0.5;
        for (int i = 0; i < n_basis; ++i) {
            const double scale_L = w_q * phi_L(q, i);
            const double scale_R = w_q * phi_R(qR, i);
            R_L(i, 4) += scale_L * Fn_k;
            R_L(i, 5) += scale_L * Fn_psi;
            R_R(i, 4) -= scale_R * Fn_k;
            R_R(i, 5) -= scale_R * Fn_psi;
        }
    }

    return {R_L, R_R};
}

DView2 KOmegaSSTLogWeakFormulation::viscous_boundary_face_residual(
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
        const double psi = U_L_q[5] / rho_safe;
        const double omega = std::exp(psi);
        const Vec2 grad_k = (grad_UL[4] - k_raw * mean.grad_rho) * (1.0 / rho_safe);
        const Vec2 grad_psi = (grad_UL[5] - psi * mean.grad_rho) * (1.0 / rho_safe);
        const double k = std::max(k_raw, 0.0);

        const double S = sst_strain_rate_magnitude(mean.grad_u[0], mean.grad_u[1], mean.grad_v[0],
                                                   mean.grad_v[1]);
        const Vec2 grad_omega = grad_psi * omega;
        const double cd =
            sst_cross_diffusion(mean.rho, omega, dot(grad_k, grad_omega), constants_.sigma_omega2);
        const double f1 = sst_f1(mean.rho, mu, k, omega, y, cd, constants_);
        const double f2 = sst_f2(mean.rho, mu, k, omega, y, constants_);
        const double mu_t = sst_eddy_viscosity(mean.rho, k, omega, S, f2, constants_.a1);
        const double sigma_k = sst_blend(f1, constants_.sigma_k1, constants_.sigma_k2);
        const double sigma_omega = sst_blend(f1, constants_.sigma_omega1, constants_.sigma_omega2);
        const double diff_k = mu + sigma_k * mu_t;
        const double diff_omega = mu + sigma_omega * mu_t;

        // Ghost value for k/psi at the boundary. Default: interior copy-through (Neumann).
        double k_bc = U_L_q[4];
        double psi_bc = U_L_q[5];
        // Only the wall branch gets the boost (see set_wall_psi_penalty_boost) -- this
        // strengthens ENFORCEMENT of the un-inflated Wilcox target, not the target itself, and is
        // safe here (no positivity risk, unlike the raw-omega class's SIPG penalty). Defaults to
        // 1.0 (no change) for the FAR_FIELD branch and for callers that don't opt in.
        double psi_penalty_boost = 1.0;
        if (bc && bc->get_type() == BCTypeEuler::NO_SLIP_WALL) {
            // Bare Wilcox asymptote in LOG space -- no Menter 10x inflation. Confirmed empirically
            // (Opus review + flat-plate probe) that the SIPG penalty here still has a real,
            // non-zero weak-enforcement deficit against grad(psi) ~ 2/y being unbounded at the
            // wall (near-wall omega comes out ~1 decade below this target, consistent with
            // Delta_psi ~ D*grad(psi)/penalty) -- this is smaller than the raw-omega class's
            // deficit (which needed the 10x inflation to compensate), not eliminated. See
            // set_wall_psi_penalty_boost for the (default-off) knob that lets this be closed.
            const double nu = mu / std::max(mean.rho, 1e-12);
            const double y_wall = std::max(y, 1e-10);
            const double psi_wall = std::log(6.0 * nu / (constants_.beta1 * y_wall * y_wall));
            k_bc = 0.0;
            psi_bc = mean.rho * psi_wall;
            psi_penalty_boost = wall_psi_penalty_boost_;
        } else if (bc && bc->get_type() == BCTypeEuler::FAR_FIELD) {
            // Convention for this class: whatever BoundaryConditionEuler::evaluate() returns for
            // index 5 must already be rho*ln(omega), not rho*omega.
            DynVec bc_full = bc->evaluate(row2(quad_points, q));
            k_bc = bc_full[4];
            psi_bc = bc_full[5];
        }

        const double flux_k_n = diff_k * grad_k[0] * normal[0] + diff_k * grad_k[1] * normal[1];
        const double flux_psi_n =
            diff_omega * grad_psi[0] * normal[0] + diff_omega * grad_psi[1] * normal[1];
        const double penalty_coeff_k = penalty_shape * diff_k;
        const double penalty_coeff_psi = penalty_shape * diff_omega * psi_penalty_boost;
        const double penalty_k = penalty_coeff_k * (k_bc - U_L_q[4]);
        const double penalty_psi = penalty_coeff_psi * (psi_bc - U_L_q[5]);
        const double Fn_k = flux_k_n + penalty_k;
        const double Fn_psi = flux_psi_n + penalty_psi;

        const double w_q = weights(q, 0) * face_length * 0.5;
        for (int i = 0; i < n_basis; ++i) {
            const double scale = w_q * phi(q, i);
            R(i, 4) += scale * Fn_k;
            R(i, 5) += scale * Fn_psi;
        }
    }

    return R;
}

double KOmegaSSTLogWeakFormulation::compute_local_stability_rate(int elem_id,
                                                                 const DView2& u_coeffs_elem,
                                                                 const ElementData& elem_data,
                                                                 std::shared_ptr<DGSpace> dg_space,
                                                                 double h_elem) const {
    const double base_rate = NavierStokesWeakFormulation::compute_local_stability_rate(
        elem_id, u_coeffs_elem, elem_data, dg_space, h_elem);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const int n_quad = static_cast<int>(phi.extent(0));

    const double beta_max = std::max(constants_.beta1, constants_.beta2);
    const double sigma_omega_max = std::max(constants_.sigma_omega1, constants_.sigma_omega2);
    const double mu = get_dynamic_viscosity();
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
        // No clamp needed -- omega = exp(psi) is always positive by construction.
        const double psi = U_q[5] / rho_safe;
        const double omega = std::exp(psi);
        const double S = sst_strain_rate_magnitude(mean.grad_u[0], mean.grad_u[1], mean.grad_v[0],
                                                   mean.grad_v[1]);

        // k's own reaction-rate bound is unchanged from the raw-omega class -- its production/
        // destruction formulas didn't change, only omega's own state representation did.
        const double production_rate_k =
            std::min(S * S / omega, 10.0 * constants_.beta_star * omega);
        const double rate_k = constants_.beta_star * omega + production_rate_k;
        // psi's destruction term is -beta*rho*omega (the omega-equation's beta*rho*omega^2
        // divided by omega, per the header's derivation), whose linearized rate w.r.t. psi is
        // d(beta*omega)/d(psi) = beta*omega (chain rule: d(exp(psi))/d(psi) = exp(psi) = omega)
        // -- genuinely HALF the raw-omega class's 2*beta*omega bound for the SAME physical
        // destruction term (an expected, real consequence of the state change: reaction
        // stiffness w.r.t. the STATE variable drops when that variable is psi instead of omega).
        // Kept at the more conservative 2*beta_max*omega anyway: costs a modest, safe reduction
        // in the achievable target_cfl, not a correctness risk, and this class hasn't had the
        // same empirical stress-testing the raw-omega class's tighter bound has.
        const double rate_psi = 2.0 * beta_max * omega;

        // The new log-diffusion volume source D_omega*|grad(psi)|^2 (absent from the raw-omega
        // class entirely -- see the header) is NOT a reaction term in the usual sense, but it is
        // a nonlinear-in-state volume source and needs its own bound here (flagged by Opus's
        // review: this is the one piece of the stability analysis that doesn't transfer
        // unchanged from the raw-omega class). Perturbing a nodal psi coefficient by delta
        // changes grad(psi) by ~delta*|grad(phi)| ~ delta/h_elem (basis gradients scale as 1/h),
        // so d(source)/d(delta) ~ 2*D_omega*|grad(psi)|/h_elem -- treated as an explicit
        // pseudo-advective rate at the local gradient magnitude, matching how the base class
        // treats other gradient-scaling terms. D_omega = mu + sigma_omega*mu_t is bounded above
        // WITHOUT recomputing F1/F2/cross-diffusion here: mu_t = a1*rho*k/max(a1*omega,
        // b1*F2*S) <= rho*k/omega always (the max's other branch can only make the denominator
        // bigger), so diff_omega <= mu + sigma_omega_max*rho*k/omega, a safe (if not tight)
        // upper bound.
        const double k_raw = U_q[4] / rho_safe;
        const double k = std::max(k_raw, 0.0);
        const Vec2 grad_psi = (grad_U[5] - psi * mean.grad_rho) * (1.0 / rho_safe);
        const double grad_psi_mag = std::sqrt(dot(grad_psi, grad_psi));
        const double diff_omega_bound = mu + sigma_omega_max * mean.rho * k / omega;
        const double rate_grad_psi_sq =
            2.0 * diff_omega_bound * grad_psi_mag / std::max(h_elem, 1e-12);

        max_reaction_rate =
            std::max(max_reaction_rate, std::max({rate_k, rate_psi, rate_grad_psi_sq}));
    }

    return base_rate + max_reaction_rate;
}

DynVec KOmegaSSTLogWeakFormulation::compute_source_jacobian_diag(
    int /*elem_id*/, const DView2& u_coeffs_elem, const ElementData& /*elem_data*/,
    std::shared_ptr<DGSpace> dg_space) const {
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    DynVec diag(n_vars);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(phi.extent(0));
    const double beta_max = std::max(constants_.beta1, constants_.beta2);

    double max_beta_star_omega = 0.0;
    double max_beta_max_omega = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        DynVec U_q(n_vars);
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                U_q[v] += phi_val * u_coeffs_elem(i, v);
            }
        }
        const double rho_safe = std::max(U_q[0], 1e-12);
        const double psi = U_q[5] / rho_safe;
        const double omega = std::exp(psi);  // no clamp needed -- exp() > 0 always.
        max_beta_star_omega = std::max(max_beta_star_omega, constants_.beta_star * omega);
        max_beta_max_omega = std::max(max_beta_max_omega, beta_max * omega);
    }
    diag[4] = -max_beta_star_omega;       // k's own linearization is unchanged.
    diag[5] = -2.0 * max_beta_max_omega;  // see header: matches compute_local_stability_rate's
                                          // own deliberately-conservative rate_psi bound.
    return diag;
}

}  // namespace dgfem
