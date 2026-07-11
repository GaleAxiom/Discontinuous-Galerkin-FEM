/**
 * @file k_omega_sst_v_weak_formulation.cpp
 * @brief Implementation of the SST-V (vorticity source term) Menter k-omega SST weak
 * formulation. Mirrors KOmegaSSTWeakFormulation almost line-for-line -- see that file's .cpp for
 * the fuller rationale on shared pieces (wall BC, F1/F2, destruction, penalty structure); this
 * file's comments focus on what's DIFFERENT (vorticity instead of strain rate, 20x k-production
 * cap, uncapped omega-production).
 */

#include "dgfem/weak_forms/k_omega_sst_v_weak_formulation.hpp"

#include "dgfem/core/space.hpp"

#include <cmath>

#include <algorithm>

namespace dgfem {

double KOmegaSSTVWeakFormulation::compute_local_mu_t(int elem_id, const DynVec& U,
                                                     const GradUDyn& grad_U) const {
    const int n_vars = U.size();
    Vec4 U4{U[0], U[1], U[2], U[3]};
    GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
    PrimitiveGradientData data = compute_primitive_gradients(U4, grad_U4);

    // SST-V: vorticity magnitude, not strain-rate magnitude, feeds the eddy-viscosity limiter.
    const double vorticity = sst_vorticity_magnitude(data.grad_u[1], data.grad_v[0]);

    const double rho_safe = std::max(data.rho, 1e-12);
    const double k = (n_vars > 4) ? U[4] / rho_safe : 0.0;
    const double omega = (n_vars > 5) ? U[5] / rho_safe : 0.0;

    return get_turbulent_viscosity(elem_id, data.rho, k, omega, vorticity);
}

DView2 KOmegaSSTVWeakFormulation::viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                          const ElementData& elem_data,
                                                          std::shared_ptr<DGSpace> dg_space) const {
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
        // Floor (unconditional realizability) AND ceiling (see set_k_ceiling's doc comment --
        // default effectively infinite/inert unless a caller opts in) on the pointwise k value
        // fed into the source terms below. The ceiling does NOT touch grad_k (which must stay
        // consistent with the true DG representation for correct diffusive transport), only the
        // value multiplying the (otherwise unbounded-in-k, when capped) production/destruction
        // source terms.
        const double k = std::min(std::max(k_raw, 0.0), k_ceiling_);
        const double omega = std::max(omega_raw, 1e-8);

        // SST-V: vorticity, not strain rate.
        const double vorticity = sst_vorticity_magnitude(mean.grad_u[1], mean.grad_v[0]);
        const double grad_k_dot_grad_omega = dot(grad_k, grad_omega);
        const double cd_komega =
            sst_cross_diffusion(mean.rho, omega, grad_k_dot_grad_omega, constants_.sigma_omega2);
        const double f1 = sst_f1(mean.rho, mu, k, omega, y, cd_komega, constants_);
        const double f2 = sst_f2(mean.rho, mu, k, omega, y, constants_);
        const double mu_t = sst_eddy_viscosity(mean.rho, k, omega, vorticity, f2, constants_.a1);

        const double sigma_k = sst_blend(f1, constants_.sigma_k1, constants_.sigma_k2);
        const double sigma_omega = sst_blend(f1, constants_.sigma_omega1, constants_.sigma_omega2);
        const double gamma_c = sst_blend(f1, sst_gamma1(constants_), sst_gamma2(constants_));

        // SST-V k-production: vorticity-based, 20x cap (not this codebase's default 10x).
        const double production =
            sst_production_v(mu_t, vorticity, constants_.beta_star, mean.rho, k, omega);
        // SST-V omega-production: uncapped, gamma*rho*Omega^2 (not OpenFOAM's capped S-based
        // formula the default class uses).
        const double production_omega = sst_production_omega_v(gamma_c, mean.rho, vorticity);
        const double beta_blend = sst_blend(f1, constants_.beta1, constants_.beta2);
        double cross_diff_source = sst_omega_cross_diffusion_source(
            f1, mean.rho, omega, grad_k_dot_grad_omega, constants_.sigma_omega2);
        // Same defensive cross-diffusion clamp as the base class -- not part of NASA's
        // documented model, a numerical safety net against a transient negative-omega undershoot
        // (see the base class's extended comment); harmless/inert in any physical state.
        const double cd_cap = 10.0 * beta_blend * mean.rho * omega * omega;
        cross_diff_source = std::clamp(cross_diff_source, -cd_cap, cd_cap);

        const double destruction_k = constants_.beta_star * mean.rho * k * omega;
        const double destruction_omega = beta_blend * mean.rho * omega * omega;
        const double source_k = production - destruction_k;
        double source_omega = production_omega + cross_diff_source - destruction_omega;

        // First-cell omega wall treatment (opt-in; see KOmegaSSTWeakFormulation::
        // set_wall_adjacency): uses the 10x-inflated Menter target 10*6*nu/(beta1*y^2), matching
        // the SIPG wall-face target exactly (previously this used the bare, non-inflated
        // asymptote -- a real inconsistency, confirmed via Opus review as a root cause of a
        // k-equation production-cap runaway on this case's much-higher-Reynolds-number mesh: an
        // anomalously low near-wall omega from the under-inflated relaxation target pushes
        // vorticity/omega past the cap's threshold, and the resulting capped k-source is
        // linear-in-k with a positive eigenvalue no explicit-timestep fix can stabilize -- see
        // the matching fix in compute_local_stability_rate below).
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
            R(i, 4) -= w * (dphidx * diff_k * grad_k[0] + dphidy * diff_k * grad_k[1]);
            R(i, 5) -=
                w * (dphidx * diff_omega * grad_omega[0] + dphidy * diff_omega * grad_omega[1]);
            R(i, 4) += w * phi(q, i) * source_k;
            R(i, 5) += w * phi(q, i) * source_omega;
        }
    }

    return R;
}

std::tuple<DView2, DView2> KOmegaSSTVWeakFormulation::viscous_interior_face_residual(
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
        // Floor and ceiling -- see set_k_ceiling's doc comment.
        const double kL = std::min(std::max(kL_raw, 0.0), k_ceiling_);
        const double kR = std::min(std::max(kR_raw, 0.0), k_ceiling_);
        const double omegaL = std::max(omegaL_raw, 1e-8), omegaR = std::max(omegaR_raw, 1e-8);

        // SST-V: vorticity, not strain rate.
        const double vorticityL = sst_vorticity_magnitude(meanL.grad_u[1], meanL.grad_v[0]);
        const double vorticityR = sst_vorticity_magnitude(meanR.grad_u[1], meanR.grad_v[0]);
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
        const double mu_tL =
            sst_eddy_viscosity(meanL.rho, kL, omegaL, vorticityL, f2L, constants_.a1);
        const double mu_tR =
            sst_eddy_viscosity(meanR.rho, kR, omegaR, vorticityR, f2R, constants_.a1);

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

DView2 KOmegaSSTVWeakFormulation::viscous_boundary_face_residual(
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
        const double omega_raw = U_L_q[5] / rho_safe;
        const Vec2 grad_k = (grad_UL[4] - k_raw * mean.grad_rho) * (1.0 / rho_safe);
        const Vec2 grad_omega = (grad_UL[5] - omega_raw * mean.grad_rho) * (1.0 / rho_safe);
        // Floor and ceiling -- see set_k_ceiling's doc comment.
        const double k = std::min(std::max(k_raw, 0.0), k_ceiling_);
        const double omega = std::max(omega_raw, 1e-8);

        // SST-V: vorticity, not strain rate.
        const double vorticity = sst_vorticity_magnitude(mean.grad_u[1], mean.grad_v[0]);
        const double cd =
            sst_cross_diffusion(mean.rho, omega, dot(grad_k, grad_omega), constants_.sigma_omega2);
        const double f1 = sst_f1(mean.rho, mu, k, omega, y, cd, constants_);
        const double f2 = sst_f2(mean.rho, mu, k, omega, y, constants_);
        const double mu_t = sst_eddy_viscosity(mean.rho, k, omega, vorticity, f2, constants_.a1);
        const double sigma_k = sst_blend(f1, constants_.sigma_k1, constants_.sigma_k2);
        const double sigma_omega = sst_blend(f1, constants_.sigma_omega1, constants_.sigma_omega2);
        const double diff_k = mu + sigma_k * mu_t;
        const double diff_omega = mu + sigma_omega * mu_t;

        // Wall BC unchanged from the base class: already NASA's exact documented SST omega wall
        // condition (omega_wall = 10*(6*nu)/(beta1*y_wall^2)), independent of strain/vorticity.
        double k_bc = U_L_q[4];
        double omega_bc = U_L_q[5];
        if (bc && bc->get_type() == BCTypeEuler::NO_SLIP_WALL) {
            const double nu = mu / std::max(mean.rho, 1e-12);
            const double y_wall = std::max(y, 1e-10);
            const double omega_wall = 10.0 * 6.0 * nu / (constants_.beta1 * y_wall * y_wall);
            k_bc = 0.0;
            omega_bc = mean.rho * omega_wall;
        } else if (bc && bc->get_type() == BCTypeEuler::FAR_FIELD) {
            DynVec bc_full = bc->evaluate(row2(quad_points, q));
            k_bc = bc_full[4];
            omega_bc = bc_full[5];
        }
        // SLIP_WALL and OUTFLOW: fall through to the interior-copy defaults above (zero-gradient
        // Neumann), matching the base class's own behavior -- correct for a symmetry boundary
        // (no wall, no shear) and for a subsonic outflow (nothing to enforce on k/omega there).

        const double flux_k_n = diff_k * grad_k[0] * normal[0] + diff_k * grad_k[1] * normal[1];
        const double flux_omega_n =
            diff_omega * grad_omega[0] * normal[0] + diff_omega * grad_omega[1] * normal[1];
        const double penalty_coeff_k = penalty_shape * diff_k;
        const double penalty_coeff_omega = penalty_shape * diff_omega;
        const double penalty_k = penalty_coeff_k * (k_bc - U_L_q[4]);
        const double penalty_omega = penalty_coeff_omega * (omega_bc - U_L_q[5]);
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

double KOmegaSSTVWeakFormulation::compute_local_stability_rate(int elem_id,
                                                               const DView2& u_coeffs_elem,
                                                               const ElementData& elem_data,
                                                               std::shared_ptr<DGSpace> dg_space,
                                                               double h_elem) const {
    // Mirrors KOmegaSSTWeakFormulation::compute_local_stability_rate almost exactly, with the
    // TWO substitutions that matter for correctness here: vorticity instead of strain rate, and
    // SST-V's actual 20x k-production cap (not the base class's 10x) -- using the wrong (10x)
    // cap here caused a confirmed real divergence isolated to the k-equation's residual on the
    // NASA flat-plate validation case (see the header's doc comment).
    const double base_rate = NavierStokesWeakFormulation::compute_local_stability_rate(
        elem_id, u_coeffs_elem, elem_data, dg_space, h_elem);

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
        const double vorticity = sst_vorticity_magnitude(mean.grad_u[1], mean.grad_v[0]);

        // SST-V: 20x cap (not the base class's 10x), vorticity (not strain rate).
        const double production_rate_k =
            std::min(vorticity * vorticity / omega, 20.0 * constants_.beta_star * omega);
        const double rate_k = constants_.beta_star * omega + production_rate_k;
        const double rate_omega = 2.0 * beta_max * omega;
        max_reaction_rate = std::max(max_reaction_rate, std::max(rate_k, rate_omega));
    }

    if (has_wall_omega_relaxation(elem_id)) {
        const double y_w = wall_distance_[elem_id];
        // 10x-inflated target, matching the volume-residual fix above.
        const double omega_t =
            10.0 * 6.0 * get_dynamic_viscosity() / (constants_.beta1 * y_w * y_w);
        max_reaction_rate += kOmegaWallRelaxC * constants_.beta1 * omega_t;
    }

    return base_rate + max_reaction_rate;
}

}  // namespace dgfem
