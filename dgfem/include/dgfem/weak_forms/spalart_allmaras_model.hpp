/**
 * @file spalart_allmaras_model.hpp
 * @brief Pure, mesh/solver-independent math for the Spalart-Allmaras (SA) one-equation
 * turbulence model, SA-noft2 variant (the trip term f_t2 dropped -- equivalent to setting
 * c_t3=0 -- which NASA's Turbulence Modeling Resource states "many implementations" use and
 * "probably makes very little difference" versus the original; https://tmbwg.github.io/
 * turbmodels/spalart.html, fetched directly 2026-07-10, is the source for every formula and
 * constant below). Deliberately factored out of SpalartAllmarasWeakFormulation so every formula
 * here can be unit-tested against hand-derived numeric values in isolation, mirroring
 * k_omega_sst_model.hpp's exact pattern (this file has zero DView2/Vec2/mesh dependency on
 * purpose).
 *
 * This is the "positive" SA model: nu_tilde is assumed floored at 0 by the caller (the same
 * realizability convention k_omega_sst_model.hpp uses for k) -- the SA-neg extension for
 * negative nu_tilde excursions is NOT implemented here.
 */

#pragma once

#include <cmath>

#include <algorithm>

namespace dgfem {

/// Model constants (SA-noft2). cw1 is a DERIVED relation (not independently tunable) -- see
/// sa_cw1 below, not a member here, to make that dependency explicit rather than allowing it to
/// silently drift out of sync with cb1/karman/cb2/sigma.
struct SAModelConstants {
    double cb1 = 0.1355;
    double sigma = 2.0 / 3.0;
    double cb2 = 0.622;
    double karman = 0.41;
    double cw2 = 0.3;
    double cw3 = 2.0;
    double cv1 = 7.1;
};

/// cw1 = cb1/karman^2 + (1+cb2)/sigma -- Menter-style derived relation, NOT an independent
/// constant (evaluates to ~3.2391 for the default constants above).
[[nodiscard]] inline double sa_cw1(const SAModelConstants& c) {
    return c.cb1 / (c.karman * c.karman) + (1.0 + c.cb2) / c.sigma;
}

/// chi = nu_tilde/nu (nu = mu/rho, molecular kinematic viscosity).
[[nodiscard]] inline double sa_chi(double nu_tilde, double nu) {
    return nu_tilde / std::max(nu, 1e-300);
}

/// Viscosity-damping function fv1 = chi^3/(chi^3+cv1^3).
[[nodiscard]] inline double sa_fv1(double chi, double cv1) {
    const double chi3 = chi * chi * chi;
    const double cv1_3 = cv1 * cv1 * cv1;
    return chi3 / (chi3 + cv1_3);
}

/// fv2 = 1 - chi/(1+chi*fv1).
[[nodiscard]] inline double sa_fv2(double chi, double fv1) {
    return 1.0 - chi / (1.0 + chi * fv1);
}

/// 2D vorticity magnitude Omega = |dv/dx - du/dy| -- same formula as
/// k_omega_sst_model.hpp's sst_vorticity_magnitude, duplicated here (not shared) so this file
/// stays free of any dependency on the k-omega model file.
[[nodiscard]] inline double sa_vorticity_magnitude(double du_dy, double dv_dx) {
    return std::abs(dv_dx - du_dy);
}

/// Eddy viscosity: mu_t = rho*nu_tilde*fv1. Floors nu_tilde at 0 (realizability), mirroring
/// sst_eddy_viscosity's own std::max(k,0.0) floor.
[[nodiscard]] inline double sa_eddy_viscosity(double rho, double nu_tilde, double fv1) {
    return rho * std::max(nu_tilde, 0.0) * fv1;
}

/// S_bar = (nu_tilde/(karman^2*d^2))*fv2 -- the raw (unregularized) addition to vorticity that
/// sa_s_hat's piecewise correction consumes. d (wall distance) floored to avoid division by 0.
[[nodiscard]] inline double sa_s_bar(double nu_tilde, double fv2, double d, double karman) {
    const double d_safe = std::max(d, 1e-10);
    return (nu_tilde / (karman * karman * d_safe * d_safe)) * fv2;
}

/// Regularized S_hat (the production/destruction input), per Allmaras, Johnson & Spalart (2012),
/// "Modifications and Clarifications for the Implementation of the Spalart-Allmaras Turbulence
/// Model," ICCFD7-1902 -- the modern standard fix for S_hat reaching zero/negative near the wall
/// (simple clipping is an older, cruder alternative NASA's own reference page documents but does
/// not recommend as the primary method):
///   S_hat = Omega + S_bar                                              when S_bar >= -c2*Omega
///   S_hat = Omega + Omega*(c2^2*Omega + c3*S_bar) / ((c3-2*c2)*Omega - S_bar)   otherwise
/// with c2=0.7, c3=0.9 (NASA TMR's stated values).
[[nodiscard]] inline double sa_s_hat(double omega_vorticity, double s_bar, double c2 = 0.7,
                                     double c3 = 0.9) {
    if (s_bar >= -c2 * omega_vorticity) {
        return omega_vorticity + s_bar;
    }
    const double numerator = omega_vorticity * (c2 * c2 * omega_vorticity + c3 * s_bar);
    const double denominator = (c3 - 2.0 * c2) * omega_vorticity - s_bar;
    return omega_vorticity + numerator / std::max(denominator, 1e-10);
}

/// r = min(nu_tilde/(S_hat*karman^2*d^2), 10), guarded against S_hat<=0: NASA TMR's own page
/// states "whenever S_hat = 0, set r=10" to avoid a 0/0 -- extended here to S_hat<0 as a
/// defensive floor (the sa_s_hat regularization above is designed to keep S_hat>0 in practice,
/// but guarding the consumer costs nothing and avoids a NaN if it's ever called out of context).
[[nodiscard]] inline double sa_r(double nu_tilde, double s_hat, double d, double karman) {
    if (s_hat <= 1e-10) {
        return 10.0;
    }
    const double d_safe = std::max(d, 1e-10);
    return std::min(nu_tilde / (s_hat * karman * karman * d_safe * d_safe), 10.0);
}

/// g = r + cw2*(r^6 - r).
[[nodiscard]] inline double sa_g(double r, double cw2) {
    const double r6 = r * r * r * r * r * r;
    return r + cw2 * (r6 - r);
}

/// fw = g*[(1+cw3^6)/(g^6+cw3^6)]^(1/6) -- the wall-destruction damping function.
[[nodiscard]] inline double sa_fw(double g, double cw3) {
    const double g6 = g * g * g * g * g * g;
    const double cw3_6 = cw3 * cw3 * cw3 * cw3 * cw3 * cw3;
    return g * std::pow((1.0 + cw3_6) / (g6 + cw3_6), 1.0 / 6.0);
}

/// Production term: cb1*S_hat*nu_tilde (nu_tilde floored at 0, matching sa_eddy_viscosity's own
/// realizability convention).
[[nodiscard]] inline double sa_production(double cb1, double s_hat, double nu_tilde) {
    return cb1 * s_hat * std::max(nu_tilde, 0.0);
}

/// Destruction term: cw1*fw*(nu_tilde/d)^2 (always >= 0, subtracted at the call site).
[[nodiscard]] inline double sa_destruction(double cw1, double fw, double nu_tilde, double d) {
    const double d_safe = std::max(d, 1e-10);
    const double ratio = std::max(nu_tilde, 0.0) / d_safe;
    return cw1 * fw * ratio * ratio;
}

}  // namespace dgfem
