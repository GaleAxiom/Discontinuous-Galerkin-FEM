/**
 * @file pipe_gt1_turbulent_example.cpp
 * @brief Turbulent counterpart of Wolf Dynamics' "Guided Tutorial 1: Laminar-Turbulent Pipe"
 * (https://www.wolfdynamics.com/ turbulence modeling training material), reproduced as a 2D
 * PLANAR periodic body-forced channel (this codebase has no axisymmetric equation set) at the
 * same target bulk Reynolds number (Re=10000), using the DEFAULT (2003-revision, strain-rate-
 * based, 10x k-production cap) KOmegaSSTWeakFormulation -- the GT1 slides' own printed
 * momentumTransport coefficients (c1=10, b1=1, gamma1=0.5556, etc.) are OpenFOAM's stock
 * kOmegaSST, which is this codebase's default class, NOT the NASA-TMR SST-V variant used for the
 * separate flat-plate validation elsewhere in this codebase.
 *
 * Re_tau target derived from Re_bulk=10000 via Dean's (1978) channel-flow correlation
 * Re_tau ~ 0.09*Re_bulk^0.88 ~ 298 -- rounded to 300. Mirrors
 * turbulent_channel_flow_example.cpp's already-validated Re_tau=180 methodology (periodic,
 * body-forced, both walls no-slip, deterministic tau_wall=force_x*delta target), just with the
 * higher Re_tau target and a CLI override for quick iteration.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/diagnostics/channel_flow_diagnostics.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/time_integration/point_implicit_time_integrator.hpp"
#include "dgfem/time_integration/timestep_controller_base.hpp"
#include "dgfem/diagnostics/wall_distance.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/weak_forms/body_forced_k_omega_sst_weak_formulation.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstring>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace dgfem;

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        double target_re_tau = 300.0;
        int max_steps = 400000;
        double dx = 0.0125;
        double target_cfl_opt = 0.6;
        bool point_implicit = false;
        for (int a = 1; a < argc; ++a) {
            if (!std::strcmp(argv[a], "--re-tau") && a + 1 < argc)
                target_re_tau = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--steps") && a + 1 < argc)
                max_steps = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--dx") && a + 1 < argc)
                dx = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--target-cfl") && a + 1 < argc)
                target_cfl_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--point-implicit"))
                point_implicit = true;
        }

        std::cout << "=== Pipe GT1 turbulent validation (2D planar channel, Re_bulk~10000, "
                     "target Re_tau="
                  << target_re_tau << ") ===\n"
                  << "  time_integrator = "
                  << (point_implicit ? "PointImplicit" : "SSPRK3 (default)") << "\n";

        constexpr double gamma = 1.4;
        constexpr double height = 1.0;
        constexpr double delta = height / 2.0;
        constexpr double mu = 1.0e-4;
        const double u_tau_target = target_re_tau * mu / delta;
        const double tau_wall_target = u_tau_target * u_tau_target;
        const double force_x = tau_wall_target / delta;
        constexpr double prandtl = 0.72;
        constexpr double penalty = 1.0;

        auto mesh = MeshSetup::create_standard_mesh(false, 1, dx, 6, 0.0, dx, 0.0, height);
        MeshSetup::print_info(mesh);
        mesh->set_periodic_boundaries("Left", "Right");

        DynVec wall_state{1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        auto wall_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
        // Isothermal wall, held at the reference temperature implied by wall_state (rho=1, p=1
        // -> T=p/(rho*R)=1.0, R=NavierStokesWeakFormulation's default gas_constant): gives the
        // energy equation a genuine heat sink instead of the adiabatic default's secular energy
        // drift under constant body forcing. Confirmed on the Re_tau=180 SA/k-omega cases to turn
        // residual decay from Stalled into genuine Exponential convergence.
        wall_bc->set_isothermal_wall_temperature(wall_state[3] / wall_state[0]);
        mesh->set_boundary_condition_euler("Bottom", wall_bc);
        mesh->set_boundary_condition_euler("Top", wall_bc);

        constexpr double beta_star = 0.09;
        constexpr double karman = 0.41;
        constexpr double b_log = 5.2;
        const double k0 = u_tau_target * u_tau_target / std::sqrt(beta_star);

        std::vector<double> wall_distance = build_wall_distance(mesh);
        auto weak_form = std::make_shared<BodyForcedKOmegaSSTWeakFormulation>(
            gamma, mu, prandtl, penalty, wall_distance, force_x);
        // NOT calling set_wall_adjacency -- matching turbulent_channel_flow_example.cpp's
        // already-validated Re_tau=180 case exactly, which never enables this mechanism (it
        // defaults to off/empty). Enabling it here was an unintentional difference from that
        // validated baseline (copied from a different example, scratch_flat_plate_graded_probe.cpp,
        // which DOES use it) and, combined with an earlier fix this session that strengthened
        // this exact mechanism's target 10x, was the actual cause of a confirmed divergence at
        // Re_tau=180 too -- i.e. a genuine bug in this file, not a real Re_tau=300-specific
        // stability problem.
        // k-value ceiling (see KOmegaSSTWeakFormulation::set_k_ceiling's doc comment): the same
        // capped-production positive-eigenvalue vulnerability confirmed on the NASA flat-plate
        // case's leading-edge singularity also reproduced here on a periodic channel (NO
        // geometric singularity at all) once pushed to a higher Reynolds number than this class
        // had previously been stress-tested at -- confirming the vulnerability is generic to the
        // 10x-capped production formula itself. 20*k0 is an order of magnitude above the
        // equilibrium log-layer k value, so it should be inert at the converged solution.
        weak_form->set_k_ceiling(20.0 * k0);
        NavierStokesDGSolver solver(mesh, weak_form);
        solver.set_timestep_controller(std::make_shared<LocalTimestepController>());
        if (point_implicit) {
            solver.set_time_integrator(std::make_shared<PointImplicitTimeIntegrator>());
        }

        std::vector<double> residual_history;
        solver.set_residual_callback(
            [&residual_history](int /*step*/, double residual_norm,
                                const std::vector<double>& /*residual_norm_per_var*/) {
                residual_history.push_back(residual_norm);
            });

        std::cout << "  mu=" << mu << " force_x=" << force_x << " u_tau_target=" << u_tau_target
                  << " k0=" << k0 << "\n";

        auto ic = [=](const Vec2& x) -> DynVec {
            double y = x[1];
            double d = std::max(std::min(y, height - y), 1e-3);
            double y_plus = d * u_tau_target / mu;
            double u_plus = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
            double u = std::max(0.0, u_tau_target * u_plus);
            double omega = u_tau_target / (std::sqrt(beta_star) * karman * d);
            Vec4 mean_conserved = primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
            return DynVec{mean_conserved[0], mean_conserved[1],      mean_conserved[2],
                          mean_conserved[3], mean_conserved[0] * k0, mean_conserved[0] * omega};
        };

        constexpr double residual_tol = 1e-10;
        const int save_every = std::max(1, max_steps / 20);
        const double target_cfl = target_cfl_opt;

        Timer solve_timer("Pipe GT1 turbulent solve");
        auto solutions =
            solver.solve_to_steady_state(ic, max_steps, residual_tol, save_every, target_cfl);
        DView2 sol = solutions.back();

        // Is the profile-vs-DNS error actually SHRINKING with more steps (still converging, just
        // needs more time) or STUCK at roughly the same value regardless of step count (a real
        // bug/limitation, not a convergence-speed issue)? Direct, model-free check.
        std::cout << "\n--- Profile-vs-DNS error trend across saved frames ---\n";
        for (size_t f = 0; f < solutions.size(); ++f) {
            auto profile_f = extract_channel_profile(mesh, solutions[f], weak_form->get_n_vars());
            auto wall_shear_f = compute_channel_wall_shear(mesh, weak_form, solutions[f], profile_f,
                                                           force_x, delta);
            if (wall_shear_f.tau_wall_flux < 1e-8) {
                std::cout << "  frame " << f << " (step " << f * save_every
                          << "): tau_wall_flux too small/noisy yet\n";
                continue;
            }
            double u_tau_f = std::sqrt(wall_shear_f.tau_wall_flux);
            auto dns_f = compare_profile_to_dns(profile_f, u_tau_f, mu, delta, target_re_tau);
            auto stress_f = compute_total_stress_linearity(profile_f, weak_form,
                                                           wall_shear_f.tau_wall_flux, delta);
            std::cout << "  frame " << f << " (step " << f * save_every << "): u_tau=" << u_tau_f
                      << " sublayer_err=" << dns_f.sublayer_max_rel_error
                      << " outer_err=" << dns_f.log_outer_max_rel_error
                      << " stress_lin_dev=" << stress_f.max_rel_deviation
                      << " wall_shear_rel_err=" << wall_shear_f.rel_error << "\n";
        }
        std::cout.flush();

        auto profile = extract_channel_profile(mesh, sol, weak_form->get_n_vars());

        std::cout << "\n--- Validation methodology (Opus's metric set) ---\n";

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
                  << ", r2_pow=" << decay.r2_power_law_fit << ")\n";

        auto wall_shear = compute_channel_wall_shear(mesh, weak_form, sol, profile, force_x, delta);
        std::cout << "  (a) Wall shear: tau_wall_naive=" << wall_shear.tau_wall_naive
                  << " (ratio=" << wall_shear.tau_wall_naive / wall_shear.tau_wall_expected << ")\n"
                  << "      tau_wall_flux (viscous=" << wall_shear.tau_wall_visc
                  << " + inviscid=" << wall_shear.tau_wall_inviscid
                  << ") = " << wall_shear.tau_wall_flux
                  << " (ratio=" << wall_shear.tau_wall_flux / wall_shear.tau_wall_expected << ", "
                  << wall_shear.n_wall_faces << " faces)\n"
                  << "      tau_wall_expected=" << wall_shear.tau_wall_expected
                  << " rel_error=" << wall_shear.rel_error << " -- "
                  << (wall_shear.pass_tight
                          ? "PASS (tight <0.1%)"
                          : (wall_shear.pass_loose ? "PASS (loose <0.5%)" : "FAIL"))
                  << "\n";

        const double u_tau_naive = std::sqrt(std::max(wall_shear.tau_wall_naive, 1e-12));
        const double u_tau_flux = std::sqrt(std::max(wall_shear.tau_wall_flux, 1e-12));
        std::cout << "      u_tau_naive=" << u_tau_naive << "  u_tau_flux=" << u_tau_flux
                  << "  u_tau_target=" << u_tau_target
                  << "  (flux ratio=" << u_tau_flux / u_tau_target << ")\n";

        // Use the flux-based (trustworthy) u_tau for the profile normalization below.
        const double u_tau_measured = u_tau_flux;

        auto stress_lin =
            compute_total_stress_linearity(profile, weak_form, wall_shear.tau_wall_flux, delta);
        std::cout << "  (d) Total-stress linearity: max_abs_deviation="
                  << stress_lin.max_abs_deviation
                  << " max_rel_deviation=" << stress_lin.max_rel_deviation << " ("
                  << stress_lin.n_points_checked << " points checked) -- "
                  << ((stress_lin.max_rel_deviation < 0.01) ? "PASS (<1%)" : "FAIL") << "\n";

        // target_re_tau=300 requires bracketing/interpolating against the embedded chan180 table
        // (Re_tau=178.12) -- honestly report the mismatch and widen expectations on the outer
        // region accordingly, per the plan's Re_tau targets decision.
        auto dns_cmp = compare_profile_to_dns(profile, u_tau_measured, mu, delta, target_re_tau);
        std::cout << "  (b) Profile vs. DNS (MKM1999, actual Re_tau=" << dns_cmp.dns_actual_re_tau
                  << ", target Re_tau=" << target_re_tau
                  << " -- outer-region tolerance widened due to this Re_tau mismatch):"
                  << " sublayer_max_rel_error=" << dns_cmp.sublayer_max_rel_error << " -- "
                  << (dns_cmp.pass_sublayer ? "PASS (<2%)" : "FAIL")
                  << ", log_outer_max_rel_error=" << dns_cmp.log_outer_max_rel_error << " -- "
                  << (dns_cmp.pass_log_outer ? "PASS (<5%)" : "FAIL") << " ("
                  << dns_cmp.n_points_compared << " points, " << dns_cmp.n_extrapolated
                  << " extrapolated)\n";

        auto turb_struct =
            compute_turbulence_structure_diagnostics(profile, weak_form, u_tau_measured, delta);
        std::cout << "  (d) Turbulence structure: k+_peak=" << turb_struct.k_plus_peak
                  << " at y+=" << turb_struct.k_plus_peak_y_plus << "; Wilcox omega ratio (mean, "
                  << turb_struct.n_wilcox_points << " pts)=" << turb_struct.omega_wilcox_ratio_mean
                  << "; Bradshaw ratio (mean, " << turb_struct.n_bradshaw_points
                  << " pts)=" << turb_struct.bradshaw_ratio_mean
                  << " (target ~sqrt(beta_star)=0.3); mu_t/mu_max=" << turb_struct.mu_t_over_mu_max
                  << (turb_struct.mu_t_has_negative_or_absurd_value
                          ? " -- FAIL (negative/absurd mu_t found)"
                          : " -- PASS (no negative/absurd mu_t)")
                  << "\n";

        std::cout << "\n--- Profile vs. log-law (kappa=0.41, B=5.2) ---\n"
                  << "     y        y+          u        u+(comp)   u+(log-law)   k        omega\n";
        for (const auto& p : profile) {
            if (p.y > height / 2.0)
                break;
            double y_plus = p.y * u_tau_measured / mu;
            double u_plus = p.u / u_tau_measured;
            double u_plus_log = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
            std::cout << std::scientific << std::setprecision(3) << "  " << p.y << "  "
                      << std::fixed << std::setw(9) << y_plus << "  " << std::scientific << p.u
                      << "  " << std::fixed << std::setw(8) << u_plus << "  " << std::setw(11)
                      << u_plus_log << "  " << std::scientific << p.k << "  " << p.omega << "\n";
        }

        std::cout << "\n=== PIPE GT1 TURBULENT VALIDATION COMPLETED ===\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
