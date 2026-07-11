/**
 * @file spalart_allmaras_weak_formulation.cpp
 * @brief Implementation of the Spalart-Allmaras (SA-noft2) weak formulation.
 */

#include "dgfem/weak_forms/spalart_allmaras_weak_formulation.hpp"

#include "dgfem/core/space.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>

namespace dgfem {

SpalartAllmarasWeakFormulation::SpalartAllmarasWeakFormulation(
    double gamma, double dynamic_viscosity, double prandtl, double penalty_prefactor,
    std::vector<double> wall_distance, SAModelConstants constants)
    : NavierStokesWeakFormulation(gamma, dynamic_viscosity, prandtl, penalty_prefactor),
      wall_distance_(std::move(wall_distance)), constants_(constants) {
    if (wall_distance_.empty()) {
        throw std::invalid_argument(
            "SpalartAllmarasWeakFormulation: wall_distance must be sized to the mesh's element "
            "count (build it via build_wall_distance(mesh) before constructing this weak "
            "formulation)");
    }
}

double SpalartAllmarasWeakFormulation::get_turbulent_viscosity(int elem_id, double rho, double k,
                                                               double /*omega*/,
                                                               double /*strain_rate*/) const {
    // "k" is nu_tilde here -- see the header doc comment for why this hook (not
    // compute_local_mu_t) is the correct override point.
    const double nu_tilde = k;
    const double rho_safe = std::max(rho, 1e-12);
    const double nu = get_dynamic_viscosity() / rho_safe;
    const double chi = sa_chi(nu_tilde, nu);
    const double fv1 = sa_fv1(chi, constants_.cv1);
    (void)elem_id;
    return sa_eddy_viscosity(rho_safe, nu_tilde, fv1);
}

double SpalartAllmarasWeakFormulation::compute_local_stability_rate(
    int elem_id, const DView2& u_coeffs_elem, const std::map<std::string, DView2>& elem_data,
    std::shared_ptr<DGSpace> dg_space, double h_elem) const {
    const double base_rate = NavierStokesWeakFormulation::compute_local_stability_rate(
        elem_id, u_coeffs_elem, elem_data, dg_space, h_elem);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.at("dphi_dx_vol");
    const int n_quad = static_cast<int>(phi.extent(0));
    const int p = dg_space->get_order();

    const double mu = get_dynamic_viscosity();
    const double y = wall_distance_[elem_id];
    const double cw1 = sa_cw1(constants_);

    double max_diffusive_nu = 0.0;
    double max_destruction_rate = 0.0;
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
        const double nu_tilde = std::max(U_q[4] / rho_safe, 0.0);
        const double nu = mu / rho_safe;

        // Extra explicit diffusive rate: (nu+nu_tilde)/sigma does NOT provably stay under the
        // base class's own (4/3)*(mu+mu_t) bound -- see this class's compute_local_stability_rate
        // doc comment for why. Same (p+1)^4/h^2 convention as the base class's own viscous rate.
        const double nu_sa_diff = (nu + nu_tilde) / constants_.sigma;
        max_diffusive_nu = std::max(max_diffusive_nu, nu_sa_diff);

        // Destruction reaction rate: needs S_hat/fw, which need vorticity + wall distance.
        const double vorticity = sa_vorticity_magnitude(mean.grad_u[1], mean.grad_v[0]);
        const double chi = sa_chi(nu_tilde, nu);
        const double fv1 = sa_fv1(chi, constants_.cv1);
        const double fv2 = sa_fv2(chi, fv1);
        const double s_bar = sa_s_bar(nu_tilde, fv2, y, constants_.karman);
        const double s_hat = sa_s_hat(vorticity, s_bar);
        const double r = sa_r(nu_tilde, s_hat, y, constants_.karman);
        const double g = sa_g(r, constants_.cw2);
        const double fw = sa_fw(g, constants_.cw3);

        const double y_safe = std::max(y, 1e-10);
        const double destruction_rate = 2.0 * cw1 * fw * nu_tilde / (y_safe * y_safe);
        max_destruction_rate = std::max(max_destruction_rate, destruction_rate);
    }

    // Recover sigma0_ (private to NavierStokesWeakFormulation) via the public
    // compute_penalty_parameter(p,h) = sigma0_*mu_*(p+1)^2/h: evaluated at p=0,h=1 this is
    // exactly sigma0_*mu_, so dividing by mu_ (via get_dynamic_viscosity()) recovers sigma0_
    // without needing a new accessor on the base class.
    const double sigma0 = compute_penalty_parameter(0, 1.0) / mu;
    const double c_sigma = std::max(sigma0, 1.0);
    const double p1 = p + 1.0;
    const double h_safe = std::max(h_elem, 1e-12);
    const double extra_diffusive_rate =
        c_sigma * (p1 * p1 * p1 * p1) * max_diffusive_nu / (h_safe * h_safe);

    return base_rate + extra_diffusive_rate + max_destruction_rate;
}

DynVec SpalartAllmarasWeakFormulation::compute_source_jacobian_diag(
    int elem_id, const DView2& u_coeffs_elem, const std::map<std::string, DView2>& elem_data,
    std::shared_ptr<DGSpace> dg_space) const {
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    DynVec diag(n_vars);  // zero-initialized; indices 0-3 stay 0.

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.at("dphi_dx_vol");
    const int n_quad = static_cast<int>(phi.extent(0));

    const double mu = get_dynamic_viscosity();
    const double y = wall_distance_[elem_id];
    const double cw1 = sa_cw1(constants_);

    double max_destruction_rate = 0.0;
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
        const double nu_tilde = std::max(U_q[4] / rho_safe, 0.0);
        const double nu = mu / rho_safe;

        const double vorticity = sa_vorticity_magnitude(mean.grad_u[1], mean.grad_v[0]);
        const double chi = sa_chi(nu_tilde, nu);
        const double fv1 = sa_fv1(chi, constants_.cv1);
        const double fv2 = sa_fv2(chi, fv1);
        const double s_bar = sa_s_bar(nu_tilde, fv2, y, constants_.karman);
        const double s_hat = sa_s_hat(vorticity, s_bar);
        const double r = sa_r(nu_tilde, s_hat, y, constants_.karman);
        const double g = sa_g(r, constants_.cw2);
        const double fw = sa_fw(g, constants_.cw3);

        const double y_safe = std::max(y, 1e-10);
        const double destruction_rate = 2.0 * cw1 * fw * nu_tilde / (y_safe * y_safe);
        max_destruction_rate = std::max(max_destruction_rate, destruction_rate);
    }
    diag[4] = -max_destruction_rate;
    return diag;
}

DView2 SpalartAllmarasWeakFormulation::viscous_volume_residual(
    int elem_id, const DView2& u_coeffs_elem, const std::map<std::string, DView2>& elem_data,
    std::shared_ptr<DGSpace> dg_space) const {
    DView2 R = NavierStokesWeakFormulation::viscous_volume_residual(elem_id, u_coeffs_elem,
                                                                    elem_data, dg_space);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.at("dphi_dx_vol");
    const DView2& J_det = elem_data.at("J_det_vol");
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
        const double nu_tilde_raw = U_q[4] / rho_safe;
        const Vec2 grad_nu_tilde = (grad_U[4] - nu_tilde_raw * mean.grad_rho) * (1.0 / rho_safe);
        // Realizability floor -- SA-neg (negative nu_tilde excursions) is not implemented; clip
        // the value fed into the nonlinear source terms, same convention k_omega_sst_weak_
        // formulation.cpp uses for k (the gradient stays consistent with the true DG
        // representation for correct diffusive transport).
        const double nu_tilde = std::max(nu_tilde_raw, 0.0);
        const double nu = mu / rho_safe;

        const double vorticity = sa_vorticity_magnitude(mean.grad_u[1], mean.grad_v[0]);
        const double chi = sa_chi(nu_tilde, nu);
        const double fv1 = sa_fv1(chi, constants_.cv1);
        const double fv2 = sa_fv2(chi, fv1);
        const double s_bar = sa_s_bar(nu_tilde, fv2, y, constants_.karman);
        const double s_hat = sa_s_hat(vorticity, s_bar);
        const double r = sa_r(nu_tilde, s_hat, y, constants_.karman);
        const double g = sa_g(r, constants_.cw2);
        const double fw = sa_fw(g, constants_.cw3);
        const double cw1 = sa_cw1(constants_);

        const double production = sa_production(constants_.cb1, s_hat, nu_tilde);
        const double destruction = sa_destruction(cw1, fw, nu_tilde, y);
        const double grad_nu_tilde_sq = dot(grad_nu_tilde, grad_nu_tilde);
        const double gradient_source = (constants_.cb2 / constants_.sigma) * grad_nu_tilde_sq;

        // Conserved-form (rho*nu_tilde) source terms: the model equations above are per-unit-
        // mass (D(nu_tilde)/Dt = ...), so the CONSERVED equation's source is rho times that --
        // exactly how KOmegaSSTWeakFormulation's own destruction_k = beta_star*rho*k*omega
        // carries an explicit rho factor for the same reason.
        const double source_nu_tilde = mean.rho * (production - destruction + gradient_source);

        const double diff_nu_tilde = (mu + mean.rho * nu_tilde) / constants_.sigma;

        const double w = weights[q] * std::abs(J_det(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            const double dphidx = dphi_dx(q * n_basis + i, 0);
            const double dphidy = dphi_dx(q * n_basis + i, 1);
            // nu_tilde's own diffusive flux, sign=-1 matching the base class's viscous
            // convention (see NavierStokesWeakFormulation::viscous_volume_residual).
            R(i, 4) -= w * (dphidx * diff_nu_tilde * grad_nu_tilde[0] +
                            dphidy * diff_nu_tilde * grad_nu_tilde[1]);
            // Volume-integrated source term (test-function VALUE, not gradient).
            R(i, 4) += w * phi(q, i) * source_nu_tilde;
        }
    }

    return R;
}

std::tuple<DView2, DView2> SpalartAllmarasWeakFormulation::viscous_interior_face_residual(
    int elem_L, int elem_R, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const std::map<std::string, DView2>& face_data_L,
    const std::map<std::string, DView2>& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    auto [R_L, R_R] = NavierStokesWeakFormulation::viscous_interior_face_residual(
        elem_L, elem_R, u_coeffs_L, u_coeffs_R, face_data_L, face_data_R, dg_space, permutation);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = get_n_vars();
    const DView2& weights = face_data_L.at("weights");
    const DView2& phi_L = face_data_L.at("phi");
    const DView2& phi_R = face_data_R.at("phi");
    const DView2& grad_phi_L = face_data_L.at("dphi_dx_face");
    const DView2& grad_phi_R = face_data_R.at("dphi_dx_face");
    const Vec2 normal = to_vec2(face_data_L.at("normal"));
    const double face_length = face_data_L.at("length")(0, 0);
    const int n_quad = static_cast<int>(weights.extent(0));
    const int order = dg_space->get_order();
    const double mu = get_dynamic_viscosity();
    // Base molecular-only penalty; scaled below (per quadrature point) by the actual local
    // diffusion coefficient (mu+rho*nu_tilde)/sigma, matching k-omega SST's own fix for the same
    // dt-independent under-penalization failure mode as mu_t grows.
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
        const double nu_tilde_L_raw = U_L_q[4] / rhoL;
        const double nu_tilde_R_raw = U_R_q[4] / rhoR;
        const Vec2 grad_nuL = (grad_UL[4] - nu_tilde_L_raw * meanL.grad_rho) * (1.0 / rhoL);
        const Vec2 grad_nuR = (grad_UR[4] - nu_tilde_R_raw * meanR.grad_rho) * (1.0 / rhoR);
        const double nu_tilde_L = std::max(nu_tilde_L_raw, 0.0);
        const double nu_tilde_R = std::max(nu_tilde_R_raw, 0.0);

        const double diff_L = (mu + meanL.rho * nu_tilde_L) / constants_.sigma;
        const double diff_R = (mu + meanR.rho * nu_tilde_R) / constants_.sigma;

        // TRUE average (both sides dotted with L's normal) -- matches NavierStokesWeakFormulation
        // and KOmegaSSTWeakFormulation's own interior-face convention.
        const double flux_n = 0.5 * ((diff_L * grad_nuL[0] + diff_R * grad_nuR[0]) * normal[0] +
                                     (diff_L * grad_nuL[1] + diff_R * grad_nuR[1]) * normal[1]);
        const double penalty_coeff = penalty_shape * std::max(diff_L, diff_R);
        const double penalty = penalty_coeff * (U_R_q[4] - U_L_q[4]);
        const double Fn = flux_n + penalty;

        const double w_q = weights(q, 0) * face_length * 0.5;
        for (int i = 0; i < n_basis; ++i) {
            const double scale_L = w_q * phi_L(q, i);
            const double scale_R = w_q * phi_R(qR, i);
            R_L(i, 4) += scale_L * Fn;
            R_R(i, 4) -= scale_R * Fn;
        }
    }

    return {R_L, R_R};
}

DView2 SpalartAllmarasWeakFormulation::viscous_boundary_face_residual(
    int elem_id, const DView2& u_coeffs, const std::map<std::string, DView2>& face_data,
    std::shared_ptr<BoundaryConditionEuler> bc, std::shared_ptr<DGSpace> dg_space) const {
    DView2 R = NavierStokesWeakFormulation::viscous_boundary_face_residual(elem_id, u_coeffs,
                                                                           face_data, bc, dg_space);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = get_n_vars();
    const DView2& weights = face_data.at("weights");
    const DView2& phi = face_data.at("phi");
    const DView2& grad_phi = face_data.at("dphi_dx_face");
    const Vec2 normal = to_vec2(face_data.at("normal"));
    const double face_length = face_data.at("length")(0, 0);
    const int order = dg_space->get_order();
    const double penalty_shape =
        compute_penalty_parameter(order, penalty_length_scale(face_data)) / get_dynamic_viscosity();
    const int n_quad = static_cast<int>(weights.extent(0));
    const double mu = get_dynamic_viscosity();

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
        const double nu_tilde_raw = U_L_q[4] / rho_safe;
        const Vec2 grad_nu_tilde = (grad_UL[4] - nu_tilde_raw * mean.grad_rho) * (1.0 / rho_safe);
        const double nu_tilde = std::max(nu_tilde_raw, 0.0);

        const double diff = (mu + mean.rho * nu_tilde) / constants_.sigma;

        // Ghost value for nu_tilde at the boundary. Default: interior copy-through (Neumann).
        double nu_tilde_bc = U_L_q[4];
        if (bc && bc->get_type() == BCTypeEuler::NO_SLIP_WALL) {
            // Exact SA wall condition (NASA TMR): nu_tilde_wall = 0. Unlike k-omega's omega,
            // which needs an inflated near-wall TARGET plus a separate volume-relaxation
            // mechanism to hold against weak SIPG enforcement, nu_tilde=0 is a smooth, easily-
            // enforced Dirichlet-like target -- no analog of set_wall_adjacency needed here.
            nu_tilde_bc = 0.0;
        } else if (bc && bc->get_type() == BCTypeEuler::FAR_FIELD) {
            DynVec bc_full = bc->evaluate(row2(face_data.at("quad_points"), q));
            nu_tilde_bc = bc_full[4];
        }

        const double flux_n =
            diff * grad_nu_tilde[0] * normal[0] + diff * grad_nu_tilde[1] * normal[1];
        const double penalty_coeff = penalty_shape * diff;
        const double penalty = penalty_coeff * (nu_tilde_bc - U_L_q[4]);
        const double Fn = flux_n + penalty;

        const double w_q = weights(q, 0) * face_length * 0.5;
        for (int i = 0; i < n_basis; ++i) {
            const double scale = w_q * phi(q, i);
            R(i, 4) += scale * Fn;
        }
    }

    return R;
}

}  // namespace dgfem
