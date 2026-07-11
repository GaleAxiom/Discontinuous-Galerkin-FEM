/**
 * @file k_omega_sst_model.hpp
 * @brief Pure, mesh/solver-independent math for the Menter k-omega SST turbulence model
 * (Menter, F.R. (1994), "Two-equation eddy-viscosity turbulence models for engineering
 * applications", AIAA Journal 32(8); constants per the 2003 revision). Deliberately factored
 * out of KOmegaSSTWeakFormulation so every formula here can be unit-tested against hand-derived
 * numeric values in isolation, before being wired into the residual assembly -- the same
 * methodology used for PerssonPeraireIndicator's Se_log and WenoReconstruction's blend_slopes
 * earlier in this codebase's development.
 */

#pragma once

#include <cmath>

#include <algorithm>

namespace dgfem {

/// Model constants, blended between an "inner" (near-wall, Wilcox k-omega) set and an "outer"
/// (far-field, transformed k-epsilon) set via the F1 blending function. Defaults are Menter's
/// standard 2003 values.
struct SSTModelConstants {
    double beta_star = 0.09;  ///< Single constant (not blended): destruction-term coefficient.
    double karman = 0.41;     ///< von Karman constant, used to derive gamma1/gamma2.
    double a1 = 0.31;         ///< Single constant (not blended): eddy-viscosity limiter.
    double c1 = 10.0;         ///< Single constant (not blended): omega-production limiter (see
                              ///< sst_production_omega) -- same numeric value OpenFOAM's
                              ///< kOmegaSSTBase.C uses (c1_, default 10), and coincidentally the
                              ///< same "10" already used in sst_production's k-equation cap, but
                              ///< a genuinely separate constant naming the same value on purpose.

    double sigma_k1 = 0.85, sigma_omega1 = 0.5, beta1 = 0.075;    // inner (near-wall) set
    double sigma_k2 = 1.0, sigma_omega2 = 0.856, beta2 = 0.0828;  // outer (far-field) set
};

/// gamma1 = beta1/beta_star - sigma_omega1*karman^2/sqrt(beta_star) (Menter's derived relation
/// tying the omega-equation's production coefficient to the other inner-set constants).
[[nodiscard]] inline double sst_gamma1(const SSTModelConstants& c) {
    return c.beta1 / c.beta_star - c.sigma_omega1 * c.karman * c.karman / std::sqrt(c.beta_star);
}

/// Same relation for the outer set.
[[nodiscard]] inline double sst_gamma2(const SSTModelConstants& c) {
    return c.beta2 / c.beta_star - c.sigma_omega2 * c.karman * c.karman / std::sqrt(c.beta_star);
}

/// Blends an inner/outer constant pair via F1: phi = F1*phi1 + (1-F1)*phi2. Used identically for
/// sigma_k, sigma_omega, beta, gamma -- a single small helper rather than repeating the same
/// linear-interpolation formula four times at each call site.
[[nodiscard]] inline double sst_blend(double f1, double phi1, double phi2) {
    return f1 * phi1 + (1.0 - f1) * phi2;
}

/// Strain-rate magnitude S = sqrt(2 S_ij S_ij), S_ij = 0.5(du_i/dx_j + du_j/dx_i), from the
/// velocity-gradient components directly (matches NavierStokesWeakFormulation's own strain-rate
/// computation in compute_viscous_fluxes, duplicated here only as plain doubles so this whole
/// file stays free of any DView2/Vec2/mesh dependency).
[[nodiscard]] inline double sst_strain_rate_magnitude(double du_dx, double du_dy, double dv_dx,
                                                      double dv_dy) {
    const double s_xx = du_dx;
    const double s_yy = dv_dy;
    const double s_xy = 0.5 * (du_dy + dv_dx);
    return std::sqrt(2.0 * (s_xx * s_xx + s_yy * s_yy + 2.0 * s_xy * s_xy));
}

/// Positive cross-diffusion term CD_komega = max(2*rho*sigma_omega2*(grad_k . grad_omega)/omega,
/// 1e-10) -- the floor prevents division issues in compute_f1 below when the dot product is
/// negative or omega is tiny, matching Menter's own formulation (CD_komega is used only inside a
/// max(), so clamping it to a small positive floor rather than allowing exactly 0 or a negative
/// value is the documented, standard treatment, not an ad hoc numerical fix).
[[nodiscard]] inline double sst_cross_diffusion(double rho, double omega,
                                                double grad_k_dot_grad_omega, double sigma_omega2) {
    const double omega_safe = std::max(omega, 1e-10);
    return std::max(2.0 * rho * sigma_omega2 * grad_k_dot_grad_omega / omega_safe, 1e-10);
}

/// F1 blending function (1 near-wall -> selects the inner/Wilcox constant set, 0 far-field ->
/// selects the outer/k-epsilon set). wall_distance is clamped away from exactly 0 to avoid
/// division by zero (the wall-adjacent element's true distance is never exactly 0 for a
/// cell-centered quantity, so this floor is a numerical safety net, not a physically meaningful
/// choice).
[[nodiscard]] inline double sst_f1(double rho, double mu, double k, double omega,
                                   double wall_distance, double cross_diffusion,
                                   const SSTModelConstants& c) {
    const double y = std::max(wall_distance, 1e-10);
    const double omega_safe = std::max(omega, 1e-10);
    const double sqrt_k = std::sqrt(std::max(k, 0.0));
    const double nu = mu / std::max(rho, 1e-10);

    const double term1 = sqrt_k / (c.beta_star * omega_safe * y);
    const double term2 = 500.0 * nu / (y * y * omega_safe);
    const double arg1_a = std::max(term1, term2);
    const double term3 = 4.0 * rho * c.sigma_omega2 * std::max(k, 0.0) / (cross_diffusion * y * y);
    const double arg1 = std::min(arg1_a, term3);

    const double arg1_sq = arg1 * arg1;
    return std::tanh(arg1_sq * arg1_sq);
}

/// F2 blending function (limits mu_t within the boundary layer). Same wall-distance floor as F1.
[[nodiscard]] inline double sst_f2(double rho, double mu, double k, double omega,
                                   double wall_distance, const SSTModelConstants& c) {
    const double y = std::max(wall_distance, 1e-10);
    const double omega_safe = std::max(omega, 1e-10);
    const double sqrt_k = std::sqrt(std::max(k, 0.0));
    const double nu = mu / std::max(rho, 1e-10);

    const double term1 = 2.0 * sqrt_k / (c.beta_star * omega_safe * y);
    const double term2 = 500.0 * nu / (y * y * omega_safe);
    const double arg2 = std::max(term1, term2);

    return std::tanh(arg2 * arg2);
}

/// Eddy (turbulent) viscosity: mu_t = rho*a1*k / max(a1*omega, X*F2), Menter's limiter that
/// prevents mu_t from over-predicting in adverse-pressure-gradient/separated flow. X is
/// deliberately generic (named `strain_rate` for the original/OpenFOAM-matching S-based variant,
/// this codebase's default -- see KOmegaSSTWeakFormulation): the SST-V variant (see
/// sst_vorticity_magnitude/sst_production_v below, matching NASA's Turbulence Modeling Resource
/// https://tmbwg.github.io/turbmodels/sst.html#sst-v) passes vorticity magnitude Omega here
/// instead, which is the ONLY formula difference SST-V has from the 1994/OpenFOAM original in
/// this particular function -- no new function needed, just a different call-site argument.
[[nodiscard]] inline double sst_eddy_viscosity(double rho, double k, double omega,
                                               double strain_rate, double f2, double a1) {
    const double denom = std::max(a1 * omega, strain_rate * f2);
    return rho * a1 * std::max(k, 0.0) / std::max(denom, 1e-10);
}

/// 2D vorticity magnitude Omega = |dv/dx - du/dy| -- the SST-V variant's production/eddy-
/// viscosity-limiter input, in place of the strain-rate magnitude S used by this codebase's
/// default (OpenFOAM-matching) KOmegaSSTWeakFormulation. See sst_production_v/
/// sst_production_omega_v below and NASA's Turbulence Modeling Resource,
/// https://tmbwg.github.io/turbmodels/sst.html#sst-v ("Menter SST Two-Equation Model with
/// Vorticity Source Term").
[[nodiscard]] inline double sst_vorticity_magnitude(double du_dy, double dv_dx) {
    return std::abs(dv_dx - du_dy);
}

/// SST-V's k-equation production term: P = min(mu_t*Omega^2, 20*beta_star*rho*k*omega) --
/// Omega (vorticity magnitude), NOT strain rate, and a 20x cap (NOT this codebase's default
/// sst_production's 10x cap) -- both confirmed directly against NASA's Turbulence Modeling
/// Resource page for this exact model variant (https://tmbwg.github.io/turbmodels/sst.html#sst-v
/// documents "min(P, 20*beta*_star*rho*omega*k)"; the compressibility correction term
/// -(2/3)*rho*k*delta_ij*du_i/dx_j is omitted here as it is confirmed negligible for low-Mach
/// flows -- the same page notes "SST-V and SST-Vm results are essentially the same...since the
/// second production term is negligible" for the M=0.2 flat-plate validation case this function
/// exists for).
[[nodiscard]] inline double sst_production_v(double mu_t, double vorticity, double beta_star,
                                             double rho, double k, double omega) {
    const double p_k = mu_t * vorticity * vorticity;
    const double p_k_limit = 20.0 * beta_star * rho * std::max(k, 0.0) * omega;
    return std::min(p_k, p_k_limit);
}

/// SST-V's omega-equation production term, UNCAPPED (per NASA's Turbulence Modeling Resource:
/// "The omega-equation uses the full production term without explicit capping"):
/// P_omega = gamma*rho*Omega^2. This is the textbook gamma*(rho/mu_t)*P_k form with mu_t
/// canceling algebraically against the UNCAPPED P_k = mu_t*Omega^2 (the compressibility
/// correction term dropped for the same reason as sst_production_v above) -- deliberately NOT
/// this codebase's default sst_production_omega, which caps S^2 to match OpenFOAM's specific
/// (different, also legitimate) SST revision rather than NASA's documented SST-V.
[[nodiscard]] inline double sst_production_omega_v(double gamma, double rho, double vorticity) {
    return gamma * rho * vorticity * vorticity;
}

/// Production term for the k equation, with Menter's standard limiter preventing unbounded
/// production in stagnation regions: P_k = min(mu_t*S^2, 10*beta_star*rho*k*omega).
[[nodiscard]] inline double sst_production(double mu_t, double strain_rate, double beta_star,
                                           double rho, double k, double omega) {
    const double p_k = mu_t * strain_rate * strain_rate;
    const double p_k_limit = 10.0 * beta_star * rho * std::max(k, 0.0) * omega;
    return std::min(p_k, p_k_limit);
}

/// Production term for the omega equation, CAPPED -- P_omega = gamma*rho*min(S^2, (c1/a1)*
/// beta_star*omega*max(a1*omega, F23*S)), matching OpenFOAM's kOmegaSSTBase.C exactly (its
/// omegaEqn production term, with F3 disabled so F23=F2 -- this codebase doesn't implement F3
/// either, matching OpenFOAM's own default). This directly caps S^2 -- unlike the tempting-but-
/// wrong alternative of computing P_omega = gamma*(rho/mu_t)*P_k from the ALREADY-capped P_k
/// (dividing by mu_t, which can be arbitrarily small at a cold start or near-laminar state,
/// caused a confirmed NaN blowup in the turbulent Couette flow example and was removed for that
/// reason) -- this formula needs no division by mu_t at all, so it carries no such risk while
/// still being a genuine, physically-real cap (previously omitted entirely: production_omega
/// was left as the uncapped gamma*rho*S^2, matching the textbook form only in the -- OpenFOAM
/// suggests not universally true -- assumption that the cap is rarely active).
[[nodiscard]] inline double sst_production_omega(double gamma, double rho, double strain_rate,
                                                 double omega, double f2,
                                                 const SSTModelConstants& c) {
    const double s2 = strain_rate * strain_rate;
    const double cap =
        (c.c1 / c.a1) * c.beta_star * omega * std::max(c.a1 * omega, f2 * strain_rate);
    return gamma * rho * std::min(s2, cap);
}

/// Raw cross-diffusion term added to the omega equation's source:
/// 2*(1-F1)*rho*sigma_omega2*(grad_k . grad_omega)/omega. Distinct from sst_cross_diffusion()
/// (CD_komega, used only inside sst_f1's own blending-function formula and floored to stay
/// positive) -- this is the actual PDE source term, which may legitimately be negative, so it is
/// NOT floored here.
[[nodiscard]] inline double sst_omega_cross_diffusion_source(double f1, double rho, double omega,
                                                             double grad_k_dot_grad_omega,
                                                             double sigma_omega2) {
    const double omega_safe = std::max(omega, 1e-10);
    return 2.0 * (1.0 - f1) * rho * sigma_omega2 * grad_k_dot_grad_omega / omega_safe;
}

}  // namespace dgfem
