/**
 * @file turbulent_channel_flow_example.cpp
 * @brief k-omega SST pressure-gradient-driven turbulent channel flow: both walls stationary
 * no-slip, periodic in x, driven by a uniform volumetric body force (BodyForcedKOmegaSSTWeak
 * Formulation) representing the mean pressure gradient -- the standard technique (Kim, Moin &
 * Moser 1987) for periodic channel-flow DNS/RANS, and a considerably more standard RANS
 * validation case than plane Couette flow (the canonical Moser, Kim & Mansour 1999 DNS reference
 * data is for exactly this configuration).
 *
 * Unlike Couette flow, the wall shear stress here is NOT an emergent quantity that has to be
 * measured after the fact: for a fully-developed, statistically-steady channel flow, integrating
 * the mean streamwise momentum equation over half the channel gives the EXACT relation
 * tau_wall = force_x * delta (delta = half-channel-height) -- so choosing force_x deterministically
 * TARGETS a specific friction Reynolds number Re_tau = u_tau*delta/nu, rather than requiring an
 * a priori guess the way Couette's U_wall-based Re did. This example targets the classic
 * Re_tau=180 case.
 *
 * Same honest-reporting methodology as turbulent_couette_flow_example.cpp: prints per-frame
 * diagnostics (including mean density and mean temperature, to directly monitor the same
 * adiabatic-wall secular-heating drift identified during the Couette validation) and the final
 * u+/y+ profile against the classical log-law, without manufacturing a pass/fail.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/diagnostics/channel_flow_diagnostics.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/time_integration/point_implicit_time_integrator.hpp"
#include "dgfem/time_integration/timestep_controller_base.hpp"
#include "dgfem/diagnostics/wall_distance.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/weak_forms/body_forced_k_omega_sst_log_weak_formulation.hpp"
#include "dgfem/weak_forms/body_forced_k_omega_sst_weak_formulation.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstring>

#include <algorithm>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

using namespace dgfem;

namespace {

struct RhoTStats {
    double min_rho, max_rho, mean_rho, mean_T, mean_momentum;
};

// mean_momentum (domain-averaged rho*u) is the key steady-state diagnostic: at TRUE statistical
// steady state, total momentum is constant (d/dt=0), so the applied body force is exactly
// balanced by wall dissipation regardless of how that dissipation is measured. If mean_momentum
// is STILL RISING, the flow is provably not yet at steady state -- independent of, and more
// robust than, any specific wall-shear-estimate formula (which needs to reproduce the exact
// SIPG/eddy-viscosity flux the solver itself uses to be a meaningful direct comparison).
RhoTStats compute_rho_t_stats(const std::shared_ptr<DGMesh>& mesh, const DView2& sol, double gamma,
                              double gas_constant) {
    RhoTStats stats{std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest(), 0.0,
                    0.0, 0.0};
    double sum_rho = 0.0, sum_T = 0.0, sum_rho_u = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        double rho = sol(e, 0);
        double rho_u = sol(e, 1);
        double u = rho_u / rho, v = sol(e, 2) / rho;
        double E = sol(e, 3);
        double p = (gamma - 1.0) * (E - 0.5 * rho * (u * u + v * v));
        double T = p / (rho * gas_constant);
        stats.min_rho = std::min(stats.min_rho, rho);
        stats.max_rho = std::max(stats.max_rho, rho);
        sum_rho += rho;
        sum_T += T;
        sum_rho_u += rho_u;
    }
    stats.mean_rho = sum_rho / mesh->get_n_elements();
    stats.mean_T = sum_T / mesh->get_n_elements();
    stats.mean_momentum = sum_rho_u / mesh->get_n_elements();
    return stats;
}

void print_diagnostic_line(int frame_idx, int pseudo_step,
                           const std::vector<ChannelProfilePoint>& profile, double min_rho,
                           double max_rho, double mean_rho, double mean_temperature,
                           double mean_momentum, double gamma) {
    double max_u = 0.0, max_k = 0.0, max_omega = 0.0;
    for (const auto& p : profile) {
        max_u = std::max(max_u, p.u);
        max_k = std::max(max_k, p.k);
        max_omega = std::max(max_omega, p.omega);
    }
    // One-sided wall shear estimate from the near-wall cell (row 0, y closest to the bottom wall).
    double du_dy_wall = (!profile.empty()) ? profile[0].u / profile[0].y : 0.0;
    (void)gamma;
    // "pseudo_step" (not a physical time): with LocalTimestepController each element advances by
    // its own locally-stable dt, so there is no single meaningful physical time to report here --
    // only how many pseudo-time-stepping iterations have elapsed.
    std::cout << "  [diag] frame " << frame_idx << " pseudo_step=" << pseudo_step
              << "  max_u=" << std::scientific << std::setprecision(4) << max_u
              << "  max_k=" << max_k << "  max_omega=" << max_omega << "  du/dy|wall=" << du_dy_wall
              << "  rho=[" << min_rho << "," << max_rho << "]"
              << "  mean_rho=" << std::setprecision(8) << mean_rho << std::setprecision(4)
              << "  mean_T=" << mean_temperature << "  mean_momentum=" << std::setprecision(8)
              << mean_momentum << std::setprecision(4);
    if (!profile.empty()) {
        std::cout << "  wall_cell(u=" << profile[0].u << ",k=" << profile[0].k
                  << ",omega=" << profile[0].omega << ")";
        size_t center = profile.size() / 2;
        std::cout << "  center_cell(u=" << profile[center].u << ",k=" << profile[center].k
                  << ",omega=" << profile[center].omega << ")";
    }
    std::cout << std::endl;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        bool point_implicit = false;
        bool log_omega = false;
        int max_steps_opt = 600000;
        for (int a = 1; a < argc; ++a) {
            if (!std::strcmp(argv[a], "--point-implicit"))
                point_implicit = true;
            else if (!std::strcmp(argv[a], "--log-omega"))
                log_omega = true;
            else if (!std::strcmp(argv[a], "--steps") && a + 1 < argc)
                max_steps_opt = std::atoi(argv[++a]);
        }

        std::cout << "=== DGFEM k-omega SST Turbulent Channel Flow Example ===" << std::endl;
        std::cout << "  time_integrator = "
                  << (point_implicit ? "PointImplicit" : "SSPRK3 (default)") << "  weak_form = "
                  << (log_omega ? "KOmegaSSTLog" : "KOmegaSST (raw omega, default)") << std::endl;

        constexpr double gamma = 1.4;
        constexpr double height = 1.0;
        constexpr double delta = height / 2.0;  // half-channel-height
        constexpr double gas_constant = 1.0;    // matches NavierStokesWeakFormulation's default

        // Target the classic Moser, Kim & Mansour (1999) Re_tau=180 DNS reference case. Unlike
        // Couette's U_wall-based Re, Re_tau is DETERMINISTICALLY set here (up to the small,
        // expected wall-density deviation from 1.0) via the exact mean-momentum force balance
        // tau_wall = force_x*delta, u_tau = sqrt(tau_wall), Re_tau = u_tau*delta/mu.
        constexpr double mu = 1.0e-4;
        constexpr double target_re_tau = 180.0;
        constexpr double u_tau_target = target_re_tau * mu / delta;
        constexpr double tau_wall_target = u_tau_target * u_tau_target;
        constexpr double force_x = tau_wall_target / delta;
        constexpr double prandtl = 0.72;
        constexpr double penalty = 1.0;

        // dx=0.0125 (80 elements across the full height) -> first-cell centroid y1=0.00625,
        // y1+ = (y1/delta)*Re_tau = 2.25 -- within the informal y1+ <~ 3 guidance for the Wilcox
        // wall-function omega BC to behave sensibly (same criterion applied to the Couette case).
        constexpr double dx = 0.0125;
        auto mesh = MeshSetup::create_standard_mesh(
            /*use_triangles=*/false,
            /*order=*/1,
            /*dx=*/dx,
            /*n_vars=*/6,
            /*xmin=*/0.0,
            /*xmax=*/dx,
            /*ymin=*/0.0,
            /*ymax=*/height);
        MeshSetup::print_info(mesh);

        mesh->set_periodic_boundaries("Left", "Right");

        // Both walls stationary (no wall motion at all -- the flow is driven entirely by the
        // volumetric body force below), matching BoundaryConditionEuler's raw-primitive
        // {rho,u,v,p} convention for NO_SLIP_WALL (rho/p are ignored/extrapolated from the
        // interior; only u,v are physically consumed -- see conditions.hpp).
        DynVec wall_state{1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        // Isothermal wall, held at the same reference temperature as the initial/wall state
        // (rho=1, p=1 -> T=p/(rho*R)=1.0): gives the energy equation a genuine heat sink,
        // eliminating the secular energy drift the adiabatic default has under constant body
        // forcing (mechanical work injected by force_x*u with no wall heat loss to balance it).
        // Confirmed on the SA counterpart (pipe_gt1_sa_turbulent_example.cpp) to turn residual
        // decay from Stalled into genuine Exponential convergence without changing the DNS
        // profile/wall-shear/total-stress-linearity verdicts.
        const double wall_temperature = wall_state[3] / (wall_state[0] * gas_constant);
        auto bottom_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
        auto top_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
        bottom_bc->set_isothermal_wall_temperature(wall_temperature);
        top_bc->set_isothermal_wall_temperature(wall_temperature);
        mesh->set_boundary_condition_euler("Bottom", bottom_bc);
        mesh->set_boundary_condition_euler("Top", top_bc);

        std::vector<double> wall_distance = build_wall_distance(mesh);

        std::shared_ptr<KOmegaSSTWeakFormulation> weak_form;
        if (log_omega) {
            weak_form = std::make_shared<BodyForcedKOmegaSSTLogWeakFormulation>(
                gamma, mu, prandtl, penalty, wall_distance, force_x);
            // No set_wall_adjacency call: KOmegaSSTLogWeakFormulation's own wall treatment is the
            // SIPG penalty boost on psi, not the raw-omega class's volumetric relaxation -- see
            // that class's header.
        } else {
            weak_form = std::make_shared<BodyForcedKOmegaSSTWeakFormulation>(
                gamma, mu, prandtl, penalty, wall_distance, force_x);
        }
        NavierStokesDGSolver solver(mesh, weak_form);

        std::vector<double> residual_history;
        solver.set_residual_callback(
            [&residual_history](int /*step*/, double residual_norm,
                                const std::vector<double>& /*residual_norm_per_var*/) {
                residual_history.push_back(residual_norm);
            });

        constexpr double beta_star = 0.09;
        constexpr double karman = 0.41;
        constexpr double b_log = 5.2;
        const double k0 = u_tau_target * u_tau_target / std::sqrt(beta_star);

        // Symmetric (about the centerline) log-law-based IC: unlike Couette's antisymmetric
        // profile (0 at one wall, U_wall at the other), both walls here are identical (u=0), so
        // the profile is built from whichever wall is nearest and is naturally symmetric.
        auto ic = [=](const Vec2& x) -> DynVec {
            double y = x[1];
            double d = std::min(y, height - y);
            d = std::max(d, 1e-3);
            double y_plus = d * u_tau_target / mu;
            double u_plus = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
            double u = std::max(0.0, u_tau_target * u_plus);

            double omega = u_tau_target / (std::sqrt(beta_star) * karman * d);
            // KOmegaSSTLogWeakFormulation's index 5 convention is rho*ln(omega), not rho*omega.
            double omega_state = log_omega ? std::log(omega) : omega;

            Vec4 mean_conserved = primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
            // k is uniform (k0) everywhere, including the wall-adjacent cells: the L2 projection
            // only ever evaluates this IC at interior quadrature points (never exactly at y=0 or
            // y=height), so a "k=0 exactly at the wall" special case would be dead code -- the
            // wall value of k is enforced by the k_bc=0 SIPG penalty during the solve, not here.
            return DynVec{mean_conserved[0],      mean_conserved[1],
                          mean_conserved[2],      mean_conserved[3],
                          mean_conserved[0] * k0, mean_conserved[0] * omega_state};
        };

        // Pseudo-time-stepping to steady state via LocalTimestepController: each element uses
        // its own locally-stable dt (from the corrected compute_local_stability_rate chain), so
        // convergence to steady state is governed by the number of ITERATIONS, not by covering
        // the ~2500-convective-time-unit physical relaxation timescale via a shared global dt --
        // the whole point of this architecture (see the plan this session).
        const int max_steps = max_steps_opt;
        constexpr double residual_tol = 1e-10;
        const int save_every = std::max(1, max_steps / 24);
        // The entire residual (k-omega production, destruction, and cross-diffusion included) is
        // fully explicit, with the source terms' linearized reaction rate folded into
        // KOmegaSSTWeakFormulation::compute_local_stability_rate's CFL budget alongside the
        // advective and viscous/SIPG rates -- so the pseudo-steady state is the exact fixed
        // point R(u)=0 of the discretized SST equations, and target_cfl only affects the PATH
        // to it, not the answer. (The previous operator-split point-implicit destruction
        // treatment both biased the converged state -- effective destruction ~1.8x production's
        // integration weight per SSP-RK3 step, relaminarizing the flow -- and needed
        // target_cfl=0.05 to survive; see compute_local_stability_rate's comment.)
        // Empirically: 0.6 is stable for the full run; 0.8 diverges within ~70 steps (the
        // linear-sum advective+viscous+reaction rate estimate is a good but not exact proxy for
        // SSP-RK3's true coupled stability boundary, so a ~25% safety margin is required).
        constexpr double target_cfl = 0.6;

        solver.set_timestep_controller(std::make_shared<LocalTimestepController>());
        if (point_implicit) {
            solver.set_time_integrator(std::make_shared<PointImplicitTimeIntegrator>());
        }

        std::cout << "\n--- Solving body-forced k-omega SST channel flow (local time-stepping to "
                  << "steady state) ---" << std::endl;
        std::cout << "  target Re_tau = " << target_re_tau << ", mu = " << mu
                  << ", force_x = " << force_x << ", u_tau_target = " << u_tau_target << std::endl;
        std::cout << "  max_steps = " << max_steps << ", residual_tol = " << residual_tol
                  << ", target_cfl = " << target_cfl << std::endl;

        Timer solve_timer("Turbulent channel flow solve");
        auto solutions =
            solver.solve_to_steady_state(ic, max_steps, residual_tol, save_every, target_cfl);
        if (solutions.empty()) {
            throw std::runtime_error("Solver did not return any solution frames.");
        }
        DView2 current_state = solutions.back();

        std::cout << "\n--- Per-saved-frame convergence diagnostics ---" << std::endl;
        for (size_t f = 0; f < solutions.size(); ++f) {
            auto profile =
                extract_channel_profile(mesh, solutions[f], weak_form->get_n_vars(), log_omega);
            auto stats = compute_rho_t_stats(mesh, solutions[f], gamma, gas_constant);
            print_diagnostic_line(static_cast<int>(f), static_cast<int>(f) * save_every, profile,
                                  stats.min_rho, stats.max_rho, stats.mean_rho, stats.mean_T,
                                  stats.mean_momentum, gamma);
        }
        std::cout.flush();

        // Is the profile-vs-DNS error actually SHRINKING with more steps (still converging,
        // just needs more time) or STUCK at roughly the same value regardless of step count
        // (a real bug/limitation, not a convergence-speed issue)? Direct, model-free check --
        // no residual-shape reasoning involved, just: does the physical answer get better.
        std::cout << "\n--- Profile-vs-DNS error trend across saved frames ---" << std::endl;
        for (size_t f = 0; f < solutions.size(); ++f) {
            auto profile =
                extract_channel_profile(mesh, solutions[f], weak_form->get_n_vars(), log_omega);
            auto wall_shear_f =
                compute_channel_wall_shear(mesh, weak_form, solutions[f], profile, force_x, delta);
            if (wall_shear_f.tau_wall_flux < 1e-8) {
                std::cout << "  frame " << f << " (step " << f * save_every
                          << "): tau_wall_flux too small/noisy yet\n";
                continue;
            }
            double u_tau_f = std::sqrt(wall_shear_f.tau_wall_flux);
            auto dns_f = compare_profile_to_dns(profile, u_tau_f, mu, delta, target_re_tau);
            auto stress_f = compute_total_stress_linearity(profile, weak_form,
                                                           wall_shear_f.tau_wall_flux, delta);
            std::cout << "  frame " << f << " (step " << f * save_every << "): u_tau=" << u_tau_f
                      << " sublayer_err=" << dns_f.sublayer_max_rel_error
                      << " outer_err=" << dns_f.log_outer_max_rel_error
                      << " stress_lin_dev=" << stress_f.max_rel_deviation
                      << " wall_shear_rel_err=" << wall_shear_f.rel_error << "\n";
        }
        std::cout.flush();

        auto profile =
            extract_channel_profile(mesh, current_state, weak_form->get_n_vars(), log_omega);

        std::cout << "\n--- Validation methodology (Opus's metric set) ---" << std::endl;

        auto decay = classify_residual_decay(residual_history);
        const char* decay_name = "?";
        switch (decay.decay_class) {
        case ResidualDecayClass::Exponential:
            decay_name = "Exponential";
            break;
        case ResidualDecayClass::PowerLaw:
            decay_name = "PowerLaw";
            break;
        case ResidualDecayClass::Stalled:
            decay_name = "Stalled";
            break;
        case ResidualDecayClass::InsufficientData:
            decay_name = "InsufficientData";
            break;
        }
        std::cout << "  (c) Residual decay: " << decay_name
                  << " (r2_exp=" << decay.r2_exponential_fit
                  << ", r2_pow=" << decay.r2_power_law_fit << ")" << std::endl;

        auto wall_shear =
            compute_channel_wall_shear(mesh, weak_form, current_state, profile, force_x, delta);
        std::cout << "  (a) Wall shear: tau_wall_naive=" << wall_shear.tau_wall_naive
                  << " tau_wall_flux=" << wall_shear.tau_wall_flux
                  << " (visc=" << wall_shear.tau_wall_visc
                  << ", inviscid=" << wall_shear.tau_wall_inviscid << ")"
                  << " tau_wall_expected=" << wall_shear.tau_wall_expected
                  << " rel_error=" << wall_shear.rel_error << " (" << wall_shear.n_wall_faces
                  << " faces) -- "
                  << (wall_shear.pass_tight
                          ? "PASS (tight <0.1%)"
                          : (wall_shear.pass_loose ? "PASS (loose <0.5%)" : "FAIL"))
                  << std::endl;

        if (wall_shear.tau_wall_flux < 1e-8) {
            std::cout << "  tau_wall too small/noisy for a meaningful u_tau -- flow likely still "
                      << "developing. Raw profile:" << std::endl;
            std::cout << "  y        u          k          omega" << std::endl;
            for (const auto& p : profile) {
                std::cout << "  " << std::fixed << std::setprecision(4) << p.y << "   "
                          << std::setw(8) << p.u << "   " << std::setw(8) << p.k << "   "
                          << std::setw(8) << p.omega << std::endl;
            }
            std::cout << "\n=== Turbulent channel flow example COMPLETED ===" << std::endl;
            return 0;
        }

        const double u_tau = std::sqrt(wall_shear.tau_wall_flux);
        std::cout << "  u_tau (flux-based) = " << u_tau << std::endl;

        auto stress_lin =
            compute_total_stress_linearity(profile, weak_form, wall_shear.tau_wall_flux, delta);
        std::cout << "  (d) Total-stress linearity: max_abs_deviation="
                  << stress_lin.max_abs_deviation
                  << " max_rel_deviation=" << stress_lin.max_rel_deviation << " ("
                  << stress_lin.n_points_checked << " points checked) -- "
                  << ((stress_lin.max_rel_deviation < 0.01) ? "PASS (<1%)" : "FAIL") << std::endl;

        auto dns_cmp = compare_profile_to_dns(profile, u_tau, mu, delta, target_re_tau);
        std::cout << "  (b) Profile vs. DNS (MKM1999, actual Re_tau=" << dns_cmp.dns_actual_re_tau
                  << "): sublayer_max_rel_error=" << dns_cmp.sublayer_max_rel_error << " -- "
                  << (dns_cmp.pass_sublayer ? "PASS (<2%)" : "FAIL")
                  << ", log_outer_max_rel_error=" << dns_cmp.log_outer_max_rel_error << " -- "
                  << (dns_cmp.pass_log_outer ? "PASS (<5%)" : "FAIL") << " ("
                  << dns_cmp.n_points_compared << " points, " << dns_cmp.n_extrapolated
                  << " extrapolated)" << std::endl;

        auto turb_struct =
            compute_turbulence_structure_diagnostics(profile, weak_form, u_tau, delta);
        std::cout << "  (d) Turbulence structure: k+_peak=" << turb_struct.k_plus_peak
                  << " at y+=" << turb_struct.k_plus_peak_y_plus << "; Wilcox omega ratio (mean, "
                  << turb_struct.n_wilcox_points << " pts)=" << turb_struct.omega_wilcox_ratio_mean
                  << "; Bradshaw ratio (mean, " << turb_struct.n_bradshaw_points
                  << " pts)=" << turb_struct.bradshaw_ratio_mean
                  << " (target ~sqrt(beta_star)=0.3); mu_t/mu_max=" << turb_struct.mu_t_over_mu_max
                  << (turb_struct.mu_t_has_negative_or_absurd_value
                          ? " -- FAIL (negative/absurd mu_t found)"
                          : " -- PASS (no negative/absurd mu_t)")
                  << std::endl;

        std::cout << "\n--- Near-wall profile vs. classical log-law (kappa=0.41, B=5.2) ---"
                  << std::endl;
        std::cout << "  y        y+         u          u+ (computed)   u+ (log-law)" << std::endl;
        constexpr double karman_report = 0.41;
        constexpr double b_report = 5.2;
        for (const auto& p : profile) {
            double y = p.y;
            double d = std::min(y, height - y);
            double y_plus = d * u_tau / mu;
            double u_plus_computed = p.u / u_tau;
            double u_plus_loglaw = std::log(std::max(y_plus, 1e-6)) / karman_report + b_report;
            std::cout << "  " << std::fixed << std::setprecision(4) << y << "  " << std::setw(9)
                      << y_plus << "  " << std::setw(9) << p.u << "  " << std::setw(13)
                      << u_plus_computed << "  " << std::setw(13) << u_plus_loglaw << std::endl;
        }

        std::cout << "\n=== Turbulent channel flow example COMPLETED ===" << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
