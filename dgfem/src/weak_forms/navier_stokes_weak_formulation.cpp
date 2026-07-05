/**
 * @file navier_stokes_weak_formulation.cpp
 * @brief Implementation of the compressible Navier-Stokes viscous SIPG terms
 */

#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include "dgfem/core/space.hpp"

#include <cmath>

namespace dgfem {

namespace {

/// Physical gas constant used by the compressible tests (T = p / (rho * R)).
constexpr double kGasConstant = 1.0;

/**
 * @brief Compute the 2D compressible viscous flux vectors (Fv, Gv) from the
 *        conserved state and its physical gradient.
 *
 * @param U      Conserved state [rho, rho*u, rho*v, E].
 * @param gradU  Physical gradient of the conserved state, 4x2 (column 0 = d/dx, column 1 = d/dy).
 * @param gamma  Ratio of specific heats.
 * @param mu     Dynamic viscosity.
 * @param kappa  Thermal conductivity.
 * @param[out] Fv x-viscous flux; @param[out] Gv y-viscous flux.
 *
 * Newtonian stress with the Stokes hypothesis (lambda = -2/3 mu) and Fourier heat
 * flux q = -kappa * grad(T). Viscous energy flux = u.tau - q.
 */
void viscous_flux(const Eigen::Vector4d& U, const Eigen::Matrix<double, 4, 2>& gradU, double gamma,
                  double mu, double kappa, Eigen::Vector4d& Fv, Eigen::Vector4d& Gv) {
    const double rho = U[0];
    const double u = U[1] / rho;
    const double v = U[2] / rho;
    const double E = U[3];

    // Gradients of conserved variables.
    const double rho_x = gradU(0, 0), rho_y = gradU(0, 1);
    const double rhou_x = gradU(1, 0), rhou_y = gradU(1, 1);
    const double rhov_x = gradU(2, 0), rhov_y = gradU(2, 1);
    const double E_x = gradU(3, 0), E_y = gradU(3, 1);

    // Velocity gradients via the quotient rule, e.g. u = (rho*u)/rho.
    const double u_x = (rhou_x - u * rho_x) / rho;
    const double u_y = (rhou_y - u * rho_y) / rho;
    const double v_x = (rhov_x - v * rho_x) / rho;
    const double v_y = (rhov_y - v * rho_y) / rho;

    // Newtonian stress tensor (Stokes hypothesis).
    const double divergence = u_x + v_y;
    const double tau_xx = mu * (2.0 * u_x - (2.0 / 3.0) * divergence);
    const double tau_yy = mu * (2.0 * v_y - (2.0 / 3.0) * divergence);
    const double tau_xy = mu * (u_y + v_x);

    // Temperature gradient. With R = 1: T = (gamma-1) * (E/rho - 0.5*(u^2+v^2)).
    const double T_x = (gamma - 1.0) / kGasConstant *
                       ((E_x * rho - E * rho_x) / (rho * rho) - (u * u_x + v * v_x));
    const double T_y = (gamma - 1.0) / kGasConstant *
                       ((E_y * rho - E * rho_y) / (rho * rho) - (u * u_y + v * v_y));

    // Heat flux q = -kappa * grad(T); viscous energy flux carries -q = +kappa*grad(T).
    const double qx = -kappa * T_x;
    const double qy = -kappa * T_y;

    Fv << 0.0, tau_xx, tau_xy, u * tau_xx + v * tau_xy - qx;
    Gv << 0.0, tau_xy, tau_yy, u * tau_xy + v * tau_yy - qy;
}

/**
 * @brief Adjoint (symmetric-term) coefficient matrix for SIPG.
 *
 * The viscous normal flux Fv(U, gradU).n is linear in gradU, so
 *   Theta_{m,d} = jump . ( Fv(U, E_{m,d}).n_x + Gv(U, E_{m,d}).n_y )
 * where E_{m,d} is the unit gradient (1 in row m, column d). Then the SIPG symmetric
 * term for test basis i contributes  0.5 * w * (grad_phi_i . Theta_{m,:})  to component m,
 * i.e. R += 0.5 * w * grad_phi * Theta^T. Computed by exploiting linearity (8 flux evals).
 */
Eigen::Matrix<double, 4, 2> adjoint_theta(const Eigen::Vector4d& U, const Eigen::Vector4d& jump,
                                          const Eigen::Vector2d& n, double gamma, double mu,
                                          double kappa) {
    Eigen::Matrix<double, 4, 2> Theta = Eigen::Matrix<double, 4, 2>::Zero();
    Eigen::Vector4d Fv, Gv;
    for (int m = 0; m < 4; ++m) {
        for (int d = 0; d < 2; ++d) {
            Eigen::Matrix<double, 4, 2> E = Eigen::Matrix<double, 4, 2>::Zero();
            E(m, d) = 1.0;
            viscous_flux(U, E, gamma, mu, kappa, Fv, Gv);
            const Eigen::Vector4d fvn = Fv * n[0] + Gv * n[1];
            Theta(m, d) = jump.dot(fvn);
        }
    }
    return Theta;
}

}  // namespace

NavierStokesWeakFormulation::NavierStokesWeakFormulation(double gamma, double dynamic_viscosity,
                                                         double prandtl, double penalty_prefactor)
    : EulerWeakFormulation(gamma), gamma_(gamma), mu_(dynamic_viscosity), prandtl_(prandtl),
      penalty_prefactor_(penalty_prefactor),
      kappa_(dynamic_viscosity * gamma * kGasConstant / ((gamma - 1.0) * prandtl)) {}

Eigen::MatrixXd NavierStokesWeakFormulation::viscous_volume_residual(
    const Eigen::MatrixXd& u_coeffs_elem, const std::map<std::string, Eigen::MatrixXd>& elem_data,
    std::shared_ptr<DGSpace> dg_space) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.cols());
    Eigen::MatrixXd R_vol = Eigen::MatrixXd::Zero(n_basis, n_vars);

    const Eigen::VectorXd& weights = dg_space->get_volume_quad()->weights;
    const Eigen::VectorXd& J_det = elem_data.at("J_det_vol");
    const Eigen::MatrixXd& phi = dg_space->get_volume_basis_values();
    const Eigen::MatrixXd& dphi_dx = elem_data.at("dphi_dx_vol");

    const int n_quad = static_cast<int>(weights.size());
    const Eigen::ArrayXd w_phys = weights.array() * J_det.array().abs();

    // Solution at every volume quadrature point: (n_quad, n_vars).
    const Eigen::MatrixXd U_quad_points = phi * u_coeffs_elem;

    for (int q = 0; q < n_quad; ++q) {
        const Eigen::Vector4d U_q = U_quad_points.row(q).transpose();

        // Physical basis gradients at quad point q: (n_basis, 2).
        const auto grad_phi_q = dphi_dx.block(q * n_basis, 0, n_basis, 2);

        // Physical gradient of the conserved state: gradU(v, d) = sum_i grad_phi(i,d)*U(i,v).
        const Eigen::Matrix<double, 4, 2> gradU =
            (grad_phi_q.transpose() * u_coeffs_elem).transpose();

        Eigen::Vector4d Fv, Gv;
        viscous_flux(U_q, gradU, gamma_, mu_, kappa_, Fv, Gv);

        // RHS term +div(Fv) integrates by parts to -int grad(phi).Fv (opposite sign to inviscid).
        const double w = w_phys[q];
        R_vol -= w * (grad_phi_q.col(0) * Fv.transpose() + grad_phi_q.col(1) * Gv.transpose());
    }

    return R_vol;
}

std::tuple<Eigen::MatrixXd, Eigen::MatrixXd>
NavierStokesWeakFormulation::viscous_interior_face_residual(
    const Eigen::MatrixXd& u_coeffs_L, const Eigen::MatrixXd& u_coeffs_R,
    const std::map<std::string, Eigen::MatrixXd>& face_data_L,
    const std::map<std::string, Eigen::MatrixXd>& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const Eigen::VectorXi& permutation) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_L.cols());
    const int p_order = dg_space->get_order();
    Eigen::MatrixXd R_L = Eigen::MatrixXd::Zero(n_basis, n_vars);
    Eigen::MatrixXd R_R = Eigen::MatrixXd::Zero(n_basis, n_vars);

    const Eigen::VectorXd weights = face_data_L.at("weights").col(0);
    const Eigen::MatrixXd& phi_L = face_data_L.at("phi");
    const Eigen::MatrixXd& phi_R = face_data_R.at("phi");
    const Eigen::MatrixXd& dphi_L = face_data_L.at("dphi_dx_face");
    const Eigen::MatrixXd& dphi_R = face_data_R.at("dphi_dx_face");
    const Eigen::Vector2d normal = face_data_L.at("normal").col(0);
    const double hF = face_data_L.at("length")(0, 0);
    const int n_quad = static_cast<int>(weights.size());

    // SIPG penalty eta = C * mu * p^2 / h, applied to momentum & energy (not continuity).
    const double eta = penalty_prefactor_ * mu_ * static_cast<double>(p_order * p_order) / hF;

    for (int q = 0; q < n_quad; ++q) {
        const int qR = (permutation.size() > 0) ? permutation[q] : q;

        const auto gphi_L = dphi_L.block(q * n_basis, 0, n_basis, 2);
        const auto gphi_R = dphi_R.block(qR * n_basis, 0, n_basis, 2);

        const Eigen::Vector4d U_L = (phi_L.row(q) * u_coeffs_L).transpose();
        const Eigen::Vector4d U_R = (phi_R.row(qR) * u_coeffs_R).transpose();
        const Eigen::Matrix<double, 4, 2> gradU_L = (gphi_L.transpose() * u_coeffs_L).transpose();
        const Eigen::Matrix<double, 4, 2> gradU_R = (gphi_R.transpose() * u_coeffs_R).transpose();

        // Consistency: averaged viscous normal flux {Fv.n}.
        Eigen::Vector4d Fv_L, Gv_L, Fv_R, Gv_R;
        viscous_flux(U_L, gradU_L, gamma_, mu_, kappa_, Fv_L, Gv_L);
        viscous_flux(U_R, gradU_R, gamma_, mu_, kappa_, Fv_R, Gv_R);
        const Eigen::Vector4d fvn_avg =
            0.5 * ((Fv_L + Fv_R) * normal[0] + (Gv_L + Gv_R) * normal[1]);

        const Eigen::Vector4d jump = U_L - U_R;
        const Eigen::Vector4d U_avg = 0.5 * (U_L + U_R);

        // Penalty (no penalty on the continuity component, which has no viscous flux).
        Eigen::Vector4d pen = eta * jump;
        pen[0] = 0.0;

        // Numerical viscous flux = averaged consistency flux minus penalty.
        const Eigen::Vector4d Hv = fvn_avg - pen;
        const double w = weights[q] * hF * 0.5;

        // Consistency + penalty: R += w {phi} Hv with [phi] = phi_L - phi_R.
        for (int i = 0; i < n_basis; ++i) {
            const double sL = w * phi_L(q, i);
            const double sR = w * phi_R(qR, i);
            for (int v = 0; v < n_vars; ++v) {
                R_L(i, v) += sL * Hv[v];
                R_R(i, v) -= sR * Hv[v];
            }
        }

        // Symmetric adjoint term: R += 0.5 w grad_phi Theta^T (each side uses its own grad_phi).
        const Eigen::Matrix<double, 4, 2> Theta =
            adjoint_theta(U_avg, jump, normal, gamma_, mu_, kappa_);
        R_L += (0.5 * w) * (gphi_L * Theta.transpose());
        R_R += (0.5 * w) * (gphi_R * Theta.transpose());
    }

    return {R_L, R_R};
}

Eigen::MatrixXd NavierStokesWeakFormulation::viscous_boundary_face_residual(
    const Eigen::MatrixXd& u_coeffs, const std::map<std::string, Eigen::MatrixXd>& face_data,
    std::shared_ptr<BoundaryConditionEuler> bc, std::shared_ptr<DGSpace> dg_space) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs.cols());
    const int p_order = dg_space->get_order();
    Eigen::MatrixXd R = Eigen::MatrixXd::Zero(n_basis, n_vars);

    // Only Dirichlet-type BCs (no-slip wall, inlet) impose a viscous state. Outflow and
    // far-field use a natural (zero viscous normal flux) condition => no contribution.
    const BCTypeEuler type = bc->get_type();
    const bool dirichlet = (type == BCTypeEuler::NO_SLIP_WALL || type == BCTypeEuler::INLET);
    if (!dirichlet) {
        return R;
    }

    const Eigen::VectorXd weights = face_data.at("weights").col(0);
    const Eigen::MatrixXd& phi = face_data.at("phi");
    const Eigen::MatrixXd& dphi = face_data.at("dphi_dx_face");
    const Eigen::Vector2d normal = face_data.at("normal").col(0);
    const double hF = face_data.at("length")(0, 0);
    const Eigen::MatrixXd& quad_points_mat = face_data.at("quad_points");
    const int n_quad = static_cast<int>(weights.size());
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, 2, Eigen::RowMajor>> quad_points(
        quad_points_mat.data(), n_quad, 2);

    const double eta = penalty_prefactor_ * mu_ * static_cast<double>(p_order * p_order) / hF;

    for (int q = 0; q < n_quad; ++q) {
        const auto gphi = dphi.block(q * n_basis, 0, n_basis, 2);
        const Eigen::Vector4d U_L = (phi.row(q) * u_coeffs).transpose();
        const Eigen::Matrix<double, 4, 2> gradU_L = (gphi.transpose() * u_coeffs).transpose();

        // Dirichlet target state (BC provides primitive [rho, u, v, p]).
        const Eigen::Vector2d x_q = quad_points.row(q);
        const Eigen::Vector4d U_ghost = primitive_to_conserved(bc->evaluate(x_q), gamma_);

        Eigen::Vector4d Fv_L, Gv_L;
        viscous_flux(U_L, gradU_L, gamma_, mu_, kappa_, Fv_L, Gv_L);
        const Eigen::Vector4d fvn = Fv_L * normal[0] + Gv_L * normal[1];

        const Eigen::Vector4d jump = U_L - U_ghost;
        Eigen::Vector4d pen = eta * jump;
        pen[0] = 0.0;

        // Consistency (one-sided interior flux) + penalty; full weight at the boundary.
        const Eigen::Vector4d Hv = fvn - pen;
        const double w = weights[q] * hF * 0.5;
        for (int i = 0; i < n_basis; ++i) {
            const double s = w * phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                R(i, v) += s * Hv[v];
            }
        }

        // Symmetric adjoint term with the interior state frozen (full weight at boundary).
        const Eigen::Matrix<double, 4, 2> Theta =
            adjoint_theta(U_L, jump, normal, gamma_, mu_, kappa_);
        R += w * (gphi * Theta.transpose());
    }

    return R;
}

}  // namespace dgfem
