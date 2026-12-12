/**
 * @file sa_neg_model.hpp
 * @brief Pointwise SA-neg closure (Allmaras, Johnson & Spalart, ICCFD7-1902, 2012).
 *
 * Formulas follow the NASA TMR page (turbmodels.larc.nasa.gov/spalart.html), sections "SA"
 * (standard model, with the cv2/cv3 modification of S-tilde) and "SA-neg" (negative-nu_tilde
 * branch). Compressible form of the conserved rho*nu_tilde equation (TMR):
 *
 *   d(rho nu~)/dt + div(rho u nu~) = rho (P - D)
 *        + (1/sigma) div[(mu + rho nu~ fn) grad nu~] + (rho cb2/sigma) |grad nu~|^2
 *        - (1/sigma) (nu + nu~ fn) grad rho . grad nu~
 *
 * Positive branch (nu~ >= 0), fn = 1:
 *   chi = nu~/nu, fv1 = chi^3/(chi^3+cv1^3), fv2 = 1 - chi/(1+chi fv1), ft2 = ct3 exp(-ct4 chi^2)
 *   Sbar = nu~ fv2/(kappa^2 d^2)
 *   S~ = Omega + Sbar                                             if Sbar >= -cv2 Omega
 *   S~ = Omega + Omega (cv2^2 Omega + cv3 Sbar)/((cv3-2cv2) Omega - Sbar)   otherwise
 *   r = min(nu~/(S~ kappa^2 d^2), 10), g = r + cw2 (r^6 - r),
 *   fw = g [(1+cw3^6)/(g^6+cw3^6)]^(1/6)
 *   P = cb1 (1-ft2) S~ nu~,  D = (cw1 fw - cb1 ft2/kappa^2) (nu~/d)^2,  mu_t = rho nu~ fv1
 * Negative branch (nu~ < 0):
 *   P = cb1 (1-ct3) Omega nu~,  D = -cw1 (nu~/d)^2,  fn = (cn1+chi^3)/(cn1-chi^3),  mu_t = 0
 *
 * ft2 defaults OFF ("SA-neg-noft2"): TMR reports that flat-plate / fully turbulent results are
 * insensitive to ft2, and the noft2 form is the recommended variant for fully turbulent flows.
 *
 * Optional variants (both OFF by default; defaults are bit-identical to plain SA-neg):
 *  - SA-comp (TMR section "SA-comp", Spalart, AIAA 2000-2306): extra term on the RHS of the
 *    rho nu~ equation (conservative compressible form, i.e. the kinematic term times rho)
 *        - C5 rho nu~^2 (du_i/dx_j du_i/dx_j) / a^2,   C5 = 3.5,  a = speed of sound.
 *    Applied on the positive branch (nu~ >= 0) only; reported as part of `destruction`.
 *  - SA-QCR2000 (TMR section "SA-QCR2000", Spalart, IJHFF 21, 2000): the Boussinesq turbulent
 *    stress tau_ij is replaced by
 *        tau_ij,QCR = tau_ij - Ccr1 [O_ik tau_jk + O_jk tau_ik],   Ccr1 = 0.3,
 *        O_ik = 2 W_ik / sqrt(du_m/dx_n du_m/dx_n),  W_ik = (du_i/dx_k - du_k/dx_i)/2.
 *    Pointwise helpers below; applied by the coupled residual to the mu_t stress only.
 */

#pragma once

#include <array>

namespace dgfem {

struct SANegConstants {
    double cb1 = 0.1355;
    double sigma = 2.0 / 3.0;
    double cb2 = 0.622;
    double kappa = 0.41;
    double cw2 = 0.3;
    double cw3 = 2.0;
    double cv1 = 7.1;
    double ct3 = 1.2;
    double ct4 = 0.5;
    double cn1 = 16.0;
    double cv2 = 0.7;
    double cv3 = 0.9;
    double c5 = 3.5;    ///< SA-comp (TMR "SA-comp")
    double ccr1 = 0.3;  ///< QCR2000 (TMR "SA-QCR2000")
    /** cw1 = cb1/kappa^2 + (1+cb2)/sigma. */
    [[nodiscard]] double cw1() const;
};

struct SANegPointInput {
    double rho;
    double nu_tilde;   ///< kinematic nu~, NOT rho*nu~
    double mu;         ///< laminar dynamic viscosity
    double vorticity;  ///< |Omega|
    double wall_distance;
    std::array<double, 2> grad_nu_tilde;
    std::array<double, 2> grad_rho;
    /** du_i/dx_j du_i/dx_j (only read by SA-comp). */
    double velocity_gradient_sq = 0.0;
    /** a^2 = gamma p / rho (only read by SA-comp; must be > 0 when it is on). */
    double sound_speed_sq = 0.0;
};

/** Optional SA variants; all OFF by default. */
struct SANegVariants {
    bool compressibility_correction = false;  ///< SA-comp
    bool qcr2000 = false;                     ///< SA-QCR2000
};

struct SANegPointOutput {
    double mu_t;
    double chi;
    /** (mu + rho nu~ fn)/sigma: coefficient of grad nu~ in the viscous flux of the rho nu~ eq. */
    double diffusion_coefficient;
    /** Volumetric source of the rho nu~ eq:
     *  rho(P-D) + (rho cb2/sigma)|grad nu~|^2 - (1/sigma)(nu + nu~ fn) grad rho . grad nu~. */
    double source;
    double production;   ///< volumetric rho*P
    double destruction;  ///< volumetric rho*D (+ SA-comp term if on; source contains -destruction)
    double compressibility_destruction = 0.0;  ///< C5 rho nu~^2 |grad u|^2 / a^2 (SA-comp), else 0
};

struct SANegFaceCoefficients {
    double chi = 0.0;
    double mu_t = 0.0;
    double diffusion_coefficient = 0.0;
};

class SANegModel {
public:
    /** Wall-distance floor: d is replaced by max(d, kMinWallDistance) to keep all terms finite. */
    static constexpr double kMinWallDistance = 1.0e-12;

    explicit SANegModel(SANegConstants c = {}, bool include_ft2 = false,
                        SANegVariants variants = {});

    [[nodiscard]] SANegPointOutput evaluate(const SANegPointInput& in) const;
    /// Face-only transport coefficients (chi, mu_t, diffusion_coefficient): bitwise identical to
    /// evaluate() while skipping production, destruction, r, g, fw, and ft2.
    [[nodiscard]] SANegFaceCoefficients evaluate_face_coefficients(double rho, double nu_tilde,
                                                                   double mu) const;
    [[nodiscard]] const SANegConstants& constants() const { return c_; }
    [[nodiscard]] bool include_ft2() const { return include_ft2_; }
    [[nodiscard]] const SANegVariants& variants() const { return variants_; }

private:
    SANegConstants c_;
    bool include_ft2_;
    SANegVariants variants_;
};

/** 2-D symmetric stress (xx, xy, yy). */
struct SAStress2 {
    double xx;
    double xy;
    double yy;
};

/**
 * QCR2000 normalized rotation tensor in 2-D: O = [[0, o_xy], [-o_xy, 0]] with
 * o_xy = 2 W_xy / sqrt(du_m/dx_n du_m/dx_n), W_xy = (du/dy - dv/dx)/2 (TMR "SA-QCR2000").
 * grad_u = (du/dx, du/dy), grad_v = (dv/dx, dv/dy). Returns 0 for a vanishing gradient norm.
 */
double sa_qcr2000_rotation(const std::array<double, 2>& grad_u,
                           const std::array<double, 2>& grad_v);

/**
 * tau_QCR = tau - ccr1 [O_ik tau_jk + O_jk tau_ik] for the 2-D antisymmetric O(o_xy):
 *   xx: tau_xx - 2 ccr1 o_xy tau_xy,  yy: tau_yy + 2 ccr1 o_xy tau_xy,
 *   xy: tau_xy - ccr1 o_xy (tau_yy - tau_xx).
 * Linear in tau for frozen o_xy. (tau_zz is unaffected in 2-D: O_z* = 0.)
 */
SAStress2 sa_qcr2000_correct(const SAStress2& tau, double o_xy, double ccr1);

/** mu_t = rho nu~ fv1 for nu~ >= 0, else 0. */
double sa_neg_eddy_viscosity(double rho, double nu_tilde, double mu, const SANegConstants& c = {});

}  // namespace dgfem
