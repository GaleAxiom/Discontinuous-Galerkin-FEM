/**
 * @file channel_flow_diagnostics.cpp
 * @brief Implementation of the channel-flow validation diagnostics.
 */

#include "dgfem/solver/channel_flow_diagnostics.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/dns_reference_data.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include <cmath>

#include <algorithm>

namespace dgfem {

namespace {

// Cell-averaged du/dy for one element, reconstructed directly from the DG solution's own
// polynomial representation -- ALL basis modes, not just mode 0 -- via the quotient rule
// d(u)/dy = (d(rho*u)/dy - u*d(rho)/dy) / rho, evaluated at each volume quadrature point and
// averaged with the true physical quadrature weight (reference weight * |Jacobian determinant|,
// matching accumulate_volume_residual's own convention, dgfem/include/dgfem/weak_forms/
// quadrature_loop.hpp). Same dphi_dx_vol machinery NavierStokesWeakFormulation::
// compute_primitive_gradients uses internally for the actual viscous flux.
//
// Deliberately NOT a cross-cell finite difference: an FD of cell-averaged neighbor values stacks
// two compounding, curvature-proportional O(h^2) error sources (the cell-average-vs-pointwise
// bias, and the FD stencil's own truncation error), both worst exactly where curvature is
// largest (e.g. the near-wall sublayer) -- confirmed via instrumented per-point debugging to be
// the dominant cause of a ~9% "total-stress-linearity" channel-flow diagnostic deviation that
// collapsed to ~1.7% (then <1% under mesh refinement) once this reconstruction replaced the FD.
double compute_cell_average_dudy(const std::shared_ptr<DGSpace>& dg_space, const DView2& vertices,
                                 const DView2& sol, int elem_id, int n_vars) {
    auto elem_data = dg_space->compute_element_data(vertices);
    const DView2& dphi_dx = elem_data.at("dphi_dx_vol");
    const DView2& J_det = elem_data.at("J_det_vol");
    const DView2& phi = dg_space->get_volume_basis_values();
    auto quad = dg_space->get_volume_quad();
    const int n_quad = quad->size();
    const int n_basis = dg_space->get_basis()->get_n_basis();

    double sum_w = 0.0, sum_dudy_w = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        double rho_q = 0.0, rhou_q = 0.0, drho_dy = 0.0, drhou_dy = 0.0;
        for (int i = 0; i < n_basis; ++i) {
            const double c_rho = sol(elem_id, i * n_vars + 0);
            const double c_rhou = sol(elem_id, i * n_vars + 1);
            const double phi_i = phi(q, i);
            rho_q += phi_i * c_rho;
            rhou_q += phi_i * c_rhou;
            drho_dy += dphi_dx(q * n_basis + i, 1) * c_rho;
            drhou_dy += dphi_dx(q * n_basis + i, 1) * c_rhou;
        }
        const double rho_safe = std::max(rho_q, 1e-12);
        const double u_q = rhou_q / rho_safe;
        const double dudy_q = (drhou_dy - u_q * drho_dy) / rho_safe;
        // Matches accumulate_volume_residual's own convention (quadrature_loop.hpp) exactly:
        // physical weight = reference weight * |Jacobian determinant|.
        const double w_phys = quad->weights(q) * std::abs(J_det(q, 0));
        sum_w += w_phys;
        sum_dudy_w += w_phys * dudy_q;
    }
    return (sum_w > 0.0) ? (sum_dudy_w / sum_w) : 0.0;
}

}  // namespace

std::vector<ChannelProfilePoint> extract_channel_profile(const std::shared_ptr<DGMesh>& mesh,
                                                         const DView2& sol, int n_vars,
                                                         bool log_omega) {
    std::vector<ChannelProfilePoint> profile;
    profile.reserve(mesh->get_n_elements());
    auto dg_space = mesh->get_dg_space();
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double y_c = 0.0;
        for (int i = 0; i < n_verts; ++i) {
            y_c += vertices(i, 1);
        }
        y_c /= n_verts;
        double rho = sol(e, 0);
        ChannelProfilePoint pt;
        pt.elem_id = e;
        pt.y = y_c;
        pt.rho = rho;
        pt.u = sol(e, 1) / rho;
        pt.dudy = compute_cell_average_dudy(dg_space, vertices, sol, e, n_vars);
        // index 4 exists whenever n_vars>=5 -- k-omega SST's rho*k (n_vars=6) AND
        // Spalart-Allmaras's rho*nu_tilde (n_vars=5, its only extra transport variable) both
        // land here; SA-aware callers (compute_sa_turbulence_diagnostics) read this field back
        // out AS nu_tilde. omega (below) stays gated at n_vars>=6 since SA has no second scalar.
        pt.k = (n_vars >= 5) ? sol(e, 4) / rho : 0.0;
        if (n_vars >= 6) {
            const double state5 = sol(e, 5) / rho;
            pt.omega = log_omega ? std::exp(state5) : state5;
        } else {
            pt.omega = 0.0;
        }
        profile.push_back(pt);
    }
    std::sort(profile.begin(), profile.end(),
              [](const ChannelProfilePoint& a, const ChannelProfilePoint& b) { return a.y < b.y; });
    return profile;
}

WallShearResult
compute_channel_wall_shear(const std::shared_ptr<DGMesh>& mesh,
                           const std::shared_ptr<NavierStokesWeakFormulation>& weak_form,
                           const DView2& sol, const std::vector<ChannelProfilePoint>& profile,
                           double force_x, double delta) {
    WallShearResult result;
    result.tau_wall_expected = force_x * delta;

    double du_dy_wall = (profile.size() > 1) ? profile[0].u / profile[0].y : 0.0;
    result.tau_wall_naive = weak_form->get_dynamic_viscosity() * du_dy_wall;

    auto dg_space = mesh->get_dg_space();
    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = weak_form->get_n_vars();
    double sum_visc_flux = 0.0, sum_inviscid_flux = 0.0;
    int n_wall_faces = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (!face.bc_euler || face.bc_euler->get_type() != BCTypeEuler::NO_SLIP_WALL) {
            continue;
        }
        DView2 u_coeffs_elem("u_coeffs_elem", n_basis, n_vars);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                u_coeffs_elem(i, v) = sol(face.elem_L, i * n_vars + v);
            }
        }
        const auto& face_data = mesh->get_face_data(face.elem_L, face.face_L);
        auto [consistency_flux, penalty_flux] = weak_form->compute_wall_momentum_flux_diagnostic(
            face.elem_L, u_coeffs_elem, face_data, face.bc_euler, dg_space);
        sum_visc_flux += (consistency_flux + penalty_flux);

        DView2 R_inv = weak_form->boundary_face_residual(face.elem_L, u_coeffs_elem, face_data,
                                                         face.bc_euler, dg_space);
        const double phi0 = face_data.at("phi")(0, 0);
        const double face_length = face_data.at("length")(0, 0);
        sum_inviscid_flux += R_inv(0, 1) / (phi0 * face_length);
        ++n_wall_faces;
    }
    result.n_wall_faces = n_wall_faces;
    result.tau_wall_visc = (n_wall_faces > 0) ? -(sum_visc_flux / n_wall_faces) : 0.0;
    result.tau_wall_inviscid = (n_wall_faces > 0) ? -(sum_inviscid_flux / n_wall_faces) : 0.0;
    result.tau_wall_flux = result.tau_wall_visc + result.tau_wall_inviscid;

    result.rel_error =
        (result.tau_wall_expected > 0.0)
            ? std::abs(result.tau_wall_flux - result.tau_wall_expected) / result.tau_wall_expected
            : 0.0;
    result.pass_tight = result.rel_error < 0.001;
    result.pass_loose = result.rel_error < 0.005;
    return result;
}

StressLinearityResult
compute_total_stress_linearity(const std::vector<ChannelProfilePoint>& profile,
                               const std::shared_ptr<NavierStokesWeakFormulation>& weak_form,
                               double tau_wall, double delta) {
    StressLinearityResult result;
    if (profile.size() < 3 || tau_wall <= 0.0) {
        return result;
    }

    const double mu = weak_form->get_dynamic_viscosity();
    double max_abs_dev = 0.0;
    int checked = 0;
    // Every point is now checkable (dudy is self-contained per cell, no neighbor FD needed) --
    // unlike the old finite-difference version, which had to skip the first/last point.
    for (std::size_t i = 0; i < profile.size(); ++i) {
        if (profile[i].y > delta) {
            continue;  // bottom half only -- see header doc comment.
        }
        const double dudy = profile[i].dudy;
        const double mu_t = weak_form->compute_turbulent_viscosity_diagnostic(
            profile[i].elem_id, profile[i].rho, profile[i].k, profile[i].omega, std::abs(dudy));
        const double total_stress = (mu + mu_t) * dudy;
        const double expected_stress = tau_wall * (1.0 - profile[i].y / delta);
        max_abs_dev = std::max(max_abs_dev, std::abs(total_stress - expected_stress));
        ++checked;
    }
    result.max_abs_deviation = max_abs_dev;
    result.max_rel_deviation = max_abs_dev / tau_wall;
    result.n_points_checked = checked;
    return result;
}

AnalyticLaminarComparison
compare_profile_to_analytic_laminar(const std::vector<ChannelProfilePoint>& profile, double force_x,
                                    double mu, double height, double cell_height) {
    AnalyticLaminarComparison result;
    // Exact cell-average correction (see header doc comment): u''(y) = -force_x/mu identically
    // for the Poiseuille parabola, so avg_cell(u) = u(y_c) - (force_x*h^2)/(24*mu) exactly, not
    // an asymptotic approximation. 0 when cell_height is 0 (the default) -- zero behavior change.
    const double cell_avg_correction =
        (cell_height > 0.0) ? (force_x * cell_height * cell_height) / (24.0 * mu) : 0.0;
    for (const auto& p : profile) {
        const double u_analytic_pointwise = force_x / (2.0 * mu) * p.y * (height - p.y);
        const double u_analytic = u_analytic_pointwise - cell_avg_correction;
        const double rel_err = (u_analytic > 1e-8) ? std::abs(p.u - u_analytic) / u_analytic : 0.0;
        result.max_rel_error = std::max(result.max_rel_error, rel_err);
        result.u_max_computed = std::max(result.u_max_computed, p.u);
        // u_max_analytic intentionally tracks the TRUE pointwise peak (at the centerline), not
        // the cell-average-corrected value -- it's reported against the physical U_max target,
        // not used in the per-point error above.
        result.u_max_analytic = std::max(result.u_max_analytic, u_analytic_pointwise);
    }
    result.u_max_ratio =
        (result.u_max_analytic > 0.0) ? result.u_max_computed / result.u_max_analytic : 0.0;
    return result;
}

namespace {
// Simple least-squares linear regression y = a + b*x, returning {slope, r2}. r2 is 0 (not 1) for
// a degenerate (< 2 points, or zero-variance x) input -- deliberately "no fit", not "perfect fit".
struct LinearFit {
    double slope{};
    double r2{};
};

LinearFit fit_line(const std::vector<double>& xs, const std::vector<double>& ys) {
    const std::size_t n = xs.size();
    if (n < 2) {
        return LinearFit{};
    }
    double sum_x = 0.0, sum_y = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        sum_x += xs[i];
        sum_y += ys[i];
    }
    const double mean_x = sum_x / n;
    const double mean_y = sum_y / n;

    double s_xx = 0.0, s_xy = 0.0, s_yy = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double dx = xs[i] - mean_x;
        const double dy = ys[i] - mean_y;
        s_xx += dx * dx;
        s_xy += dx * dy;
        s_yy += dy * dy;
    }
    if (s_xx <= 0.0) {
        return LinearFit{};
    }
    const double slope = s_xy / s_xx;
    const double r2 = (s_yy > 0.0) ? (s_xy * s_xy) / (s_xx * s_yy) : 0.0;
    return LinearFit{slope, r2};
}
}  // namespace

ResidualDecayClassification classify_residual_decay(const std::vector<double>& residual_history) {
    ResidualDecayClassification result;

    std::vector<double> steps, ln_steps, ln_residuals_exp, ln_residuals_pow;
    for (std::size_t i = 0; i < residual_history.size(); ++i) {
        const double residual = residual_history[i];
        if (residual <= 0.0) {
            continue;  // ln(residual) undefined -- skip (a residual of exactly 0 is not real data).
        }
        const double step = static_cast<double>(i + 1);  // 1-indexed, see header doc comment.
        steps.push_back(step);
        ln_residuals_exp.push_back(std::log(residual));
        ln_steps.push_back(std::log(step));
        ln_residuals_pow.push_back(std::log(residual));
    }

    if (steps.size() < 4) {
        result.decay_class = ResidualDecayClass::InsufficientData;
        return result;
    }

    const LinearFit exp_fit = fit_line(steps, ln_residuals_exp);
    const LinearFit pow_fit = fit_line(ln_steps, ln_residuals_pow);
    result.r2_exponential_fit = exp_fit.r2;
    result.r2_power_law_fit = pow_fit.r2;
    result.exponential_slope = exp_fit.slope;
    result.power_law_slope = pow_fit.slope;

    constexpr double kMinConvincingR2 = 0.9;
    const bool exp_convincing = exp_fit.r2 >= kMinConvincingR2 && exp_fit.slope < 0.0;
    const bool pow_convincing = pow_fit.r2 >= kMinConvincingR2 && pow_fit.slope < 0.0;

    if (!exp_convincing && !pow_convincing) {
        result.decay_class = ResidualDecayClass::Stalled;
    } else if (exp_fit.r2 >= pow_fit.r2) {
        result.decay_class = ResidualDecayClass::Exponential;
    } else {
        result.decay_class = ResidualDecayClass::PowerLaw;
    }
    return result;
}

DnsProfileComparison compare_profile_to_dns(const std::vector<ChannelProfilePoint>& profile,
                                            double u_tau, double mu, double delta,
                                            double target_re_tau) {
    DnsProfileComparison result;
    if (u_tau <= 0.0) {
        return result;
    }
    const auto selected = select_nearest_mkm1999_table(target_re_tau);
    result.dns_actual_re_tau = selected.actual_re_tau;

    double sublayer_max_rel = 0.0, log_outer_max_rel = 0.0;
    int compared = 0, extrapolated = 0;
    for (const auto& p : profile) {
        if (p.y > delta || p.y <= 0.0) {
            continue;
        }
        const double y_plus = p.y * u_tau / mu;
        const double u_plus_computed = p.u / u_tau;
        const auto dns = interpolate_dns_u_plus(*selected.table, y_plus);
        if (dns.u_plus <= 1e-8) {
            continue;  // right at the wall -- both are ~0, a relative error is meaningless here.
        }
        const double rel_err = std::abs(u_plus_computed - dns.u_plus) / dns.u_plus;
        if (y_plus < 5.0) {
            sublayer_max_rel = std::max(sublayer_max_rel, rel_err);
        } else {
            log_outer_max_rel = std::max(log_outer_max_rel, rel_err);
        }
        if (dns.extrapolated) {
            ++extrapolated;
        }
        ++compared;
    }
    result.sublayer_max_rel_error = sublayer_max_rel;
    result.log_outer_max_rel_error = log_outer_max_rel;
    result.n_points_compared = compared;
    result.n_extrapolated = extrapolated;
    result.pass_sublayer = sublayer_max_rel < 0.02;
    result.pass_log_outer = log_outer_max_rel < 0.05;
    return result;
}

TurbulenceStructureDiagnostics compute_turbulence_structure_diagnostics(
    const std::vector<ChannelProfilePoint>& profile,
    const std::shared_ptr<NavierStokesWeakFormulation>& weak_form, double u_tau, double delta,
    const SSTModelConstants& constants) {
    TurbulenceStructureDiagnostics result;
    if (profile.size() < 3 || u_tau <= 0.0) {
        return result;
    }
    const double mu = weak_form->get_dynamic_viscosity();
    const double u_tau2 = u_tau * u_tau;

    double sum_wilcox_ratio = 0.0;
    double sum_bradshaw_ratio = 0.0;
    double mu_t_max_ratio = 0.0;
    bool absurd = false;

    for (std::size_t i = 0; i < profile.size(); ++i) {
        const auto& p = profile[i];
        if (p.y > delta || p.y <= 0.0) {
            continue;
        }
        const double y_plus = p.y * u_tau / mu;
        const double k_plus = p.k / u_tau2;
        if (k_plus > result.k_plus_peak) {
            result.k_plus_peak = k_plus;
            result.k_plus_peak_y_plus = y_plus;
        }

        const double dudy = p.dudy;
        const double mu_t = weak_form->compute_turbulent_viscosity_diagnostic(
            p.elem_id, p.rho, p.k, p.omega, std::abs(dudy));
        const double mu_t_ratio = mu_t / mu;
        mu_t_max_ratio = std::max(mu_t_max_ratio, mu_t_ratio);
        if (mu_t < 0.0 || mu_t_ratio > 1.0e6) {
            absurd = true;
        }

        if (y_plus < 5.0 && p.omega > 0.0) {
            const double omega_wilcox = 6.0 * mu / (p.rho * constants.beta1 * p.y * p.y);
            sum_wilcox_ratio += p.omega / omega_wilcox;
            ++result.n_wilcox_points;
        }

        if (y_plus >= 30.0 && y_plus <= 100.0 && p.k > 0.0) {
            sum_bradshaw_ratio += (mu_t * std::abs(dudy)) / (p.rho * p.k);
            ++result.n_bradshaw_points;
        }
    }

    result.omega_wilcox_ratio_mean =
        (result.n_wilcox_points > 0) ? sum_wilcox_ratio / result.n_wilcox_points : 0.0;
    result.bradshaw_ratio_mean =
        (result.n_bradshaw_points > 0) ? sum_bradshaw_ratio / result.n_bradshaw_points : 0.0;
    result.mu_t_over_mu_max = mu_t_max_ratio;
    result.mu_t_has_negative_or_absurd_value = absurd;
    return result;
}

SATurbulenceDiagnostics
compute_sa_turbulence_diagnostics(const std::vector<ChannelProfilePoint>& profile,
                                  const std::shared_ptr<NavierStokesWeakFormulation>& weak_form,
                                  double delta) {
    SATurbulenceDiagnostics result;
    if (profile.size() < 3) {
        return result;
    }
    const double mu = weak_form->get_dynamic_viscosity();

    double mu_t_max_ratio = 0.0;
    bool absurd = false;
    int checked = 0;
    for (std::size_t i = 0; i < profile.size(); ++i) {
        const auto& p = profile[i];
        if (p.y > delta || p.y <= 0.0) {
            continue;
        }
        const double dudy = p.dudy;
        // p.k holds nu_tilde for a SpalartAllmarasWeakFormulation solve -- see
        // ChannelProfilePoint's doc comment. omega is unused (SA has no second scalar).
        const double mu_t = weak_form->compute_turbulent_viscosity_diagnostic(
            p.elem_id, p.rho, /*k=*/p.k, /*omega=*/0.0, std::abs(dudy));
        const double mu_t_ratio = mu_t / mu;
        mu_t_max_ratio = std::max(mu_t_max_ratio, mu_t_ratio);
        if (mu_t < 0.0 || mu_t_ratio > 1.0e6) {
            absurd = true;
        }
        ++checked;
    }
    result.mu_t_over_mu_max = mu_t_max_ratio;
    result.mu_t_has_negative_or_absurd_value = absurd;
    result.n_points_checked = checked;
    return result;
}

}  // namespace dgfem
