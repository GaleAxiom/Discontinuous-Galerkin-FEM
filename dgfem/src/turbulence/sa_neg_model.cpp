/**
 * @file sa_neg_model.cpp
 * @brief Pointwise SA-neg closure evaluation (TMR "SA" + "SA-neg").
 */

#include "dgfem/turbulence/sa_neg_model.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <string>

namespace dgfem {
namespace {

constexpr double kRClip = 10.0;

void require_positive_finite(double v, const char* name) {
    if (!std::isfinite(v) || v <= 0.0) {
        throw std::invalid_argument(std::string("SA-neg ") + name + " must be finite and positive");
    }
}

void require_finite(double v, const char* name) {
    if (!std::isfinite(v)) {
        throw std::invalid_argument(std::string("SA-neg ") + name + " must be finite");
    }
}

double fv1_of(double chi, double cv1) {
    const double chi3 = chi * chi * chi;
    return chi3 / (chi3 + cv1 * cv1 * cv1);
}

}  // namespace

double SANegConstants::cw1() const {
    return cb1 / (kappa * kappa) + (1.0 + cb2) / sigma;
}

double sa_neg_eddy_viscosity(double rho, double nu_tilde, double mu, const SANegConstants& c) {
    if (!(nu_tilde > 0.0)) {
        return 0.0;
    }
    const double chi = rho * nu_tilde / mu;
    return rho * nu_tilde * fv1_of(chi, c.cv1);
}

SANegModel::SANegModel(SANegConstants c, bool include_ft2, SANegVariants variants)
    : c_(c), include_ft2_(include_ft2), variants_(variants) {}

double sa_qcr2000_rotation(const std::array<double, 2>& grad_u,
                           const std::array<double, 2>& grad_v) {
    // TMR "SA-QCR2000": O_ik = 2 W_ik / sqrt(du_m/dx_n du_m/dx_n), W_ik = (du_i/dx_k -
    // du_k/dx_i)/2.
    const double norm2 = grad_u[0] * grad_u[0] + grad_u[1] * grad_u[1] + grad_v[0] * grad_v[0] +
                         grad_v[1] * grad_v[1];
    if (!(norm2 > 0.0)) {
        return 0.0;
    }
    const double w_xy = 0.5 * (grad_u[1] - grad_v[0]);
    return 2.0 * w_xy / std::sqrt(norm2);
}

SAStress2 sa_qcr2000_correct(const SAStress2& tau, double o_xy, double ccr1) {
    // c_ij = O_ik tau_jk + O_jk tau_ik with O_xy = o, O_yx = -o, O_xx = O_yy = 0.
    const double c_xx = 2.0 * o_xy * tau.xy;
    const double c_yy = -2.0 * o_xy * tau.xy;
    const double c_xy = o_xy * (tau.yy - tau.xx);
    return SAStress2{tau.xx - ccr1 * c_xx, tau.xy - ccr1 * c_xy, tau.yy - ccr1 * c_yy};
}

SANegPointOutput SANegModel::evaluate(const SANegPointInput& in) const {
    require_positive_finite(in.rho, "rho");
    require_positive_finite(in.mu, "mu");
    require_finite(in.nu_tilde, "nu_tilde");
    require_finite(in.vorticity, "vorticity");
    require_finite(in.wall_distance, "wall_distance");

    const double rho = in.rho;
    const double nt = in.nu_tilde;
    const double nu = in.mu / rho;
    const double chi = nt / nu;
    const double chi3 = chi * chi * chi;
    const double omega = std::abs(in.vorticity);
    const double d = std::max(in.wall_distance, kMinWallDistance);
    const double kappa2 = c_.kappa * c_.kappa;
    const double kd2 = kappa2 * d * d;
    const double nt_over_d2 = (nt / d) * (nt / d);

    double fn = 1.0;
    double P = 0.0;  // per unit mass (kinematic)
    double D = 0.0;
    if (nt >= 0.0) {
        const double fv1 = fv1_of(chi, c_.cv1);
        const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
        const double ft2 = include_ft2_ ? c_.ct3 * std::exp(-c_.ct4 * chi * chi) : 0.0;

        const double S_bar = nt * fv2 / kd2;
        double S_tilde = 0.0;
        if (S_bar >= -c_.cv2 * omega) {
            S_tilde = omega + S_bar;
        } else {
            S_tilde = omega + omega * (c_.cv2 * c_.cv2 * omega + c_.cv3 * S_bar) /
                                  ((c_.cv3 - 2.0 * c_.cv2) * omega - S_bar);
        }

        // r = min(nu~/(S~ kappa^2 d^2), 10); S~ <= 0 (or a vanishing denominator) -> clip.
        double r = kRClip;
        const double denom = S_tilde * kd2;
        if (denom > 0.0 && nt < kRClip * denom) {
            r = nt / denom;
        }
        const double r2 = r * r;
        const double r6 = r2 * r2 * r2;
        const double g = r + c_.cw2 * (r6 - r);
        const double cw3_2 = c_.cw3 * c_.cw3;
        const double cw3_6 = cw3_2 * cw3_2 * cw3_2;
        const double g2 = g * g;
        const double g6 = g2 * g2 * g2;
        const double fw = g * std::pow((1.0 + cw3_6) / (g6 + cw3_6), 1.0 / 6.0);

        P = c_.cb1 * (1.0 - ft2) * S_tilde * nt;
        D = (c_.cw1() * fw - c_.cb1 * ft2 / kappa2) * nt_over_d2;
    } else {
        fn = (c_.cn1 + chi3) / (c_.cn1 - chi3);
        P = c_.cb1 * (1.0 - c_.ct3) * omega * nt;
        D = -c_.cw1() * nt_over_d2;
    }

    const auto& gn = in.grad_nu_tilde;
    const auto& gr = in.grad_rho;
    const double grad_nt2 = gn[0] * gn[0] + gn[1] * gn[1];
    const double grad_rho_dot_grad_nt = gr[0] * gn[0] + gr[1] * gn[1];

    SANegPointOutput out{};
    out.chi = chi;
    out.mu_t = sa_neg_eddy_viscosity(rho, nt, in.mu, c_);
    out.diffusion_coefficient = (in.mu + rho * nt * fn) / c_.sigma;
    out.production = rho * P;
    out.destruction = rho * D;
    out.source = out.production - out.destruction + rho * c_.cb2 / c_.sigma * grad_nt2 -
                 (nu + nt * fn) / c_.sigma * grad_rho_dot_grad_nt;
    if (variants_.compressibility_correction && nt >= 0.0) {
        // TMR "SA-comp": - C5 rho nu~^2 (du_i/dx_j du_i/dx_j) / a^2 on the RHS.
        require_positive_finite(in.sound_speed_sq, "sound_speed_sq");
        require_finite(in.velocity_gradient_sq, "velocity_gradient_sq");
        const double comp = c_.c5 * rho * nt * nt * in.velocity_gradient_sq / in.sound_speed_sq;
        out.compressibility_destruction = comp;
        out.destruction += comp;
        out.source -= comp;
    }
    return out;
}

SANegFaceCoefficients SANegModel::evaluate_face_coefficients(double rho, double nu_tilde,
                                                             double mu) const {
    require_positive_finite(rho, "rho");
    require_positive_finite(mu, "mu");
    require_finite(nu_tilde, "nu_tilde");

    const double nu = mu / rho;
    const double chi = nu_tilde / nu;
    const double chi3 = chi * chi * chi;
    const double fn = (nu_tilde >= 0.0) ? 1.0 : ((c_.cn1 + chi3) / (c_.cn1 - chi3));

    SANegFaceCoefficients out{};
    out.chi = chi;
    out.mu_t = sa_neg_eddy_viscosity(rho, nu_tilde, mu, c_);
    out.diffusion_coefficient = (mu + rho * nu_tilde * fn) / c_.sigma;
    return out;
}

}  // namespace dgfem
