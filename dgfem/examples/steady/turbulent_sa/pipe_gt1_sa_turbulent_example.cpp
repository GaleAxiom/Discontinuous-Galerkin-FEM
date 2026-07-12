/**
 * @file pipe_gt1_sa_turbulent_example.cpp
 * @brief Spalart-Allmaras (SA-noft2) counterpart of turbulent_channel_flow_example.cpp: the same
 * pressure-gradient-driven periodic channel case (Kim, Moin & Moser 1987 body-forcing technique),
 * same Re_tau=180 target (the canonical Moser, Kim & Mansour 1999 DNS reference case), same mesh/
 * BCs/solver architecture -- only the turbulence model differs. Built to give a direct,
 * apples-to-apples comparison against the k-omega SST (both raw-omega and log-omega) results
 * already on record for this exact case, per the Spalart-Allmaras plan's Verification section.
 *
 * Unlike k-omega SST, SA has no near-wall representability problem (nu_tilde -> 0 smoothly at
 * the wall, no 1/y^2-type singularity) and no F1/F2 blending -- the whole structural appeal of
 * choosing it. The ordinary SIPG face-penalty wall treatment (nu_tilde_bc=0.0) is used as-is,
 * with no analog of KOmegaSSTWeakFormulation's set_wall_adjacency workaround.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/diagnostics/channel_flow_diagnostics.hpp"
#include "dgfem/diagnostics/convergence_analysis.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/time_integration/implicit_euler_jfnk_time_integrator.hpp"
#include "dgfem/time_integration/implicit_euler_newton_time_integrator.hpp"
#include "dgfem/time_integration/point_implicit_time_integrator.hpp"
#include "dgfem/time_integration/timestep_controller_base.hpp"
#include "dgfem/diagnostics/wall_distance.hpp"
#include "dgfem/profiling.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/weak_forms/body_forced_spalart_allmaras_weak_formulation.hpp"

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
    double max_u = 0.0, max_nu_tilde = 0.0;
    for (const auto& p : profile) {
        max_u = std::max(max_u, p.u);
        max_nu_tilde =
            std::max(max_nu_tilde, p.k);  // p.k holds nu_tilde for SA -- see doc comment.
    }
    (void)gamma;
    std::cout << "  [diag] frame " << frame_idx << " pseudo_step=" << pseudo_step
              << "  max_u=" << std::scientific << std::setprecision(4) << max_u
              << "  max_nu_tilde=" << max_nu_tilde << "  rho=[" << min_rho << "," << max_rho << "]"
              << "  mean_rho=" << std::setprecision(8) << mean_rho << std::setprecision(4)
              << "  mean_T=" << mean_temperature << "  mean_momentum=" << std::setprecision(8)
              << mean_momentum << std::setprecision(4);
    if (!profile.empty()) {
        std::cout << "  wall_cell(u=" << profile[0].u << ",nu_tilde=" << profile[0].k << ")";
        size_t center = profile.size() / 2;
        std::cout << "  center_cell(u=" << profile[center].u << ",nu_tilde=" << profile[center].k
                  << ")";
    }
    std::cout << std::endl;
}

/// Result of one h/p-refinement resolution level -- just enough to feed a self-convergence study
/// (see run_sa_refinement_study's doc comment for why self-convergence, not an exact-solution
/// comparison, is what's available here).
struct SAResolutionResult {
    double u_tau = 0.0;
    double wall_shear_rel_error = 0.0;
    int converged_at_step = -1;  // -1 if not converged within max_steps
    double final_residual = -1.0;
};

/// Runs one (dx, order) resolution of the SA Re_tau=180 case with ImplicitEulerNewtonTimeIntegrator
/// to (up to) residual_tol or max_steps, and returns just the comparison-relevant diagnostics.
/// Factored out of main()'s single-run path (which is left untouched, still fully self-contained)
/// so --h-refinement/--p-refinement can loop over it without duplicating the mesh/BC/IC/solver
/// setup -- mirrors pipe_gt1_laminar_example.cpp's run_one_resolution, but always uses the implicit
/// solver (per the refinement study's purpose: confirm it doesn't corrupt spatial convergence
/// order, not just match SSP-RK3's wall-clock).
SAResolutionResult run_one_resolution(double dx, int order, double target_cfl,
                                      double newton_tol_rel, int max_steps, double residual_tol) {
    constexpr double gamma = 1.4;
    constexpr double height = 1.0;
    constexpr double delta = height / 2.0;
    constexpr double gas_constant = 1.0;
    constexpr double mu = 1.0e-4;
    constexpr double target_re_tau = 180.0;
    constexpr double u_tau_target = target_re_tau * mu / delta;
    constexpr double tau_wall_target = u_tau_target * u_tau_target;
    constexpr double force_x = tau_wall_target / delta;
    constexpr double prandtl = 0.72;
    constexpr double penalty = 1.0;
    constexpr double karman = 0.41;
    constexpr double b_log = 5.2;
    constexpr double nu_tilde_farfield = 5.0 * mu;
    constexpr double ramp_length = delta / 3.0;

    auto mesh = MeshSetup::create_standard_mesh(false, order, dx, 5, 0.0, dx, 0.0, height);
    mesh->set_periodic_boundaries("Left", "Right");

    DynVec wall_state{1.0, 0.0, 0.0, 1.0, 0.0};
    const double wall_temperature = wall_state[3] / (wall_state[0] * gas_constant);
    auto bottom_bc =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
    auto top_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
    bottom_bc->set_isothermal_wall_temperature(wall_temperature);
    top_bc->set_isothermal_wall_temperature(wall_temperature);
    mesh->set_boundary_condition_euler("Bottom", bottom_bc);
    mesh->set_boundary_condition_euler("Top", top_bc);

    std::vector<double> wall_distance = build_wall_distance(mesh);
    auto weak_form = std::make_shared<BodyForcedSpalartAllmarasWeakFormulation>(
        gamma, mu, prandtl, penalty, wall_distance, force_x);
    NavierStokesDGSolver solver(mesh, weak_form);

    ImplicitEulerNewtonConfig newton_cfg;
    newton_cfg.newton_tol_rel = newton_tol_rel;
    solver.set_time_integrator(std::make_shared<ImplicitEulerNewtonTimeIntegrator>(newton_cfg));
    solver.set_timestep_controller(std::make_shared<LocalTimestepController>());

    std::vector<double> residual_history;
    solver.set_residual_callback(
        [&residual_history](int /*step*/, double residual_norm,
                            const std::vector<double>& /*residual_norm_per_var*/) {
            residual_history.push_back(residual_norm);
        });

    auto ic = [=](const Vec2& x) -> DynVec {
        double y = x[1];
        double d = std::min(y, height - y);
        d = std::max(d, 1e-3);
        double y_plus = d * u_tau_target / mu;
        double u_plus = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
        double u = std::max(0.0, u_tau_target * u_plus);
        double nu_tilde = nu_tilde_farfield * std::tanh(d / ramp_length);
        Vec4 mean_conserved = primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
        return DynVec{mean_conserved[0], mean_conserved[1], mean_conserved[2],
                      mean_conserved[3], mean_conserved[0] * nu_tilde};
    };

    auto solutions = solver.solve_to_steady_state(ic, max_steps, residual_tol,
                                                   std::max(1, max_steps / 10), target_cfl);
    DView2 current_state = solutions.back();
    auto profile = extract_channel_profile(mesh, current_state, weak_form->get_n_vars());
    auto wall_shear =
        compute_channel_wall_shear(mesh, weak_form, current_state, profile, force_x, delta);

    SAResolutionResult result;
    result.wall_shear_rel_error = wall_shear.rel_error;
    result.u_tau = (wall_shear.tau_wall_flux > 0.0) ? std::sqrt(wall_shear.tau_wall_flux) : 0.0;
    result.final_residual = residual_history.empty() ? -1.0 : residual_history.back();
    result.converged_at_step =
        (result.final_residual >= 0.0 && result.final_residual < residual_tol)
            ? static_cast<int>(residual_history.size()) - 1
            : -1;
    return result;
}

/// Runs a refinement sweep and reports a SELF-CONVERGENCE observed order -- NOT validated against
/// an exact/analytic solution the way pipe_gt1_laminar_example.cpp's refinement studies are (SA
/// has no such solution; it's compared against DNS reference data, which has its own statistical
/// uncertainty and isn't a suitable "exact" target for a discretization-order study). Instead, the
/// FINEST level stands in as a proxy reference, and the observed order is computed from the OTHER
/// levels' deviation from it via compute_observed_orders -- a standard self-convergence/
/// Richardson-style estimate, but weaker evidence than a true exact-solution comparison: it can
/// only detect that the sequence IS converging toward something, not that that something is the
/// physically correct answer. CALLER CONTRACT: `param`/`dxs`/`orders` must be ordered COARSEST
/// first, FINEST last (the finest level is always taken as results.back(), index size()-1) --
/// e.g. dxs descending (0.05 -> 0.00625) or orders ascending (1 -> 3).
void run_sa_refinement_study(const std::vector<double>& param, const std::vector<double>& dxs,
                             const std::vector<int>& orders, double target_cfl,
                             double newton_tol_rel, int max_steps, double residual_tol,
                             const std::string& param_label) {
    std::vector<SAResolutionResult> results;
    for (size_t i = 0; i < param.size(); ++i) {
        auto r = run_one_resolution(dxs[i], orders[i], target_cfl, newton_tol_rel, max_steps,
                                    residual_tol);
        results.push_back(r);
        std::cout << "  [" << param_label << "=" << param[i] << ", dx=" << dxs[i]
                  << ", order=" << orders[i] << "] u_tau=" << r.u_tau
                  << " wall_shear_rel_error=" << r.wall_shear_rel_error
                  << " converged_at_step=" << r.converged_at_step
                  << " final_residual=" << r.final_residual << std::endl;
    }

    const size_t ref_idx = results.size() - 1;
    const double u_tau_ref = results[ref_idx].u_tau;
    std::cout << "\n  Self-convergence reference (finest level): " << param_label << "="
              << param[ref_idx] << ", u_tau_ref=" << u_tau_ref << std::endl;

    std::vector<double> cmp_param, cmp_error;
    for (size_t i = 0; i < param.size(); ++i) {
        if (i == ref_idx) {
            continue;
        }
        const double err = std::abs(results[i].u_tau - u_tau_ref);
        if (err <= 0.0) {
            continue;  // compute_observed_orders requires strictly positive error.
        }
        cmp_param.push_back(param[i]);
        cmp_error.push_back(err);
    }

    if (cmp_param.size() >= 2) {
        auto rates = compute_observed_orders(cmp_param, cmp_error);
        std::cout << "\n  Observed order between adjacent non-reference levels (self-convergence "
                     "vs. the finest level -- NOT validated against an exact/DNS solution, see "
                     "this function's doc comment):\n";
        for (size_t i = 0; i < rates.size(); ++i) {
            std::cout << "    " << param_label << "=" << cmp_param[i] << " -> " << cmp_param[i + 1]
                      << ": observed order = " << std::fixed << std::setprecision(3) << rates[i]
                      << std::defaultfloat << "\n";
        }
    } else {
        std::cout << "\n  Not enough non-reference levels with positive self-convergence error to "
                     "compute an observed order (need >= 2).\n";
    }
    std::cout << std::endl;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        bool point_implicit = false;
        bool implicit_newton = false;
        bool jfnk = false;
        bool h_refinement = false;
        bool p_refinement = false;
        int max_steps_opt = 600000;
        double dx_opt = 0.0125;
        int order_opt = 1;
        double target_cfl_opt = 0.6;
        double newton_tol_rel_opt = 1.0e-4;
        int gmres_max_iters_opt = 200;
        int gmres_restart_opt = 50;
        double linear_tol_opt = 1.0e-3;
        bool jfnk_no_precond = false;
        for (int a = 1; a < argc; ++a) {
            if (!std::strcmp(argv[a], "--point-implicit"))
                point_implicit = true;
            else if (!std::strcmp(argv[a], "--implicit-newton"))
                implicit_newton = true;
            else if (!std::strcmp(argv[a], "--jfnk"))
                jfnk = true;
            else if (!std::strcmp(argv[a], "--h-refinement"))
                h_refinement = true;
            else if (!std::strcmp(argv[a], "--p-refinement"))
                p_refinement = true;
            else if (!std::strcmp(argv[a], "--steps") && a + 1 < argc)
                max_steps_opt = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--dx") && a + 1 < argc)
                dx_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--order") && a + 1 < argc)
                order_opt = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--cfl") && a + 1 < argc)
                target_cfl_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--newton-tol-rel") && a + 1 < argc)
                newton_tol_rel_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--gmres-max-iters") && a + 1 < argc)
                gmres_max_iters_opt = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--gmres-restart") && a + 1 < argc)
                gmres_restart_opt = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--linear-tol") && a + 1 < argc)
                linear_tol_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--jfnk-no-precond"))
                jfnk_no_precond = true;
        }

        if (h_refinement) {
            std::cout << "=== Pipe GT1 SA h-refinement study (order=1 fixed, ImplicitEulerNewton, "
                         "self-convergence -- see run_sa_refinement_study's doc comment) ===\n";
            std::vector<double> dxs{0.05, 0.025, 0.0125, 0.00625};
            std::vector<int> orders{1, 1, 1, 1};
            run_sa_refinement_study(dxs, dxs, orders, target_cfl_opt, newton_tol_rel_opt,
                                    max_steps_opt, 1e-8, "dx");
            std::cout << "=== H-REFINEMENT STUDY COMPLETED ===\n";
            return 0;
        }

        if (p_refinement) {
            std::cout << "=== Pipe GT1 SA p-refinement study (dx=0.05 fixed, ImplicitEulerNewton, "
                         "self-convergence -- see run_sa_refinement_study's doc comment) ===\n";
            std::vector<double> orders_d{1.0, 2.0, 3.0};
            std::vector<int> orders{1, 2, 3};
            std::vector<double> dxs{0.05, 0.05, 0.05};
            run_sa_refinement_study(orders_d, dxs, orders, target_cfl_opt, newton_tol_rel_opt,
                                    max_steps_opt, 1e-8, "order");
            std::cout << "=== P-REFINEMENT STUDY COMPLETED ===\n";
            return 0;
        }

        std::cout << "=== DGFEM Spalart-Allmaras Turbulent Channel Flow Example ===" << std::endl;
        std::cout << "  time_integrator = "
                  << (jfnk ? "ImplicitEulerJFNK"
                          : (implicit_newton
                                 ? "ImplicitEulerNewton"
                                 : (point_implicit ? "PointImplicit" : "SSPRK3 (default)")))
                  << std::endl;

        constexpr double gamma = 1.4;
        constexpr double height = 1.0;
        constexpr double delta = height / 2.0;
        constexpr double gas_constant = 1.0;

        // Same Re_tau=180 target as turbulent_channel_flow_example.cpp -- direct comparison case.
        constexpr double mu = 1.0e-4;
        constexpr double target_re_tau = 180.0;
        constexpr double u_tau_target = target_re_tau * mu / delta;
        constexpr double tau_wall_target = u_tau_target * u_tau_target;
        constexpr double force_x = tau_wall_target / delta;
        constexpr double prandtl = 0.72;
        constexpr double penalty = 1.0;

        // Same mesh as the k-omega Re_tau=180 case: y1+ = 2.25, within the y1+<~3 comfort zone.
        // --dx overrides for h-refinement studies (e.g. isolating discretization error in
        // compute_total_stress_linearity's remaining deviation from a genuine defect).
        const double dx = dx_opt;
        auto mesh = MeshSetup::create_standard_mesh(
            /*use_triangles=*/false, /*order=*/order_opt, /*dx=*/dx, /*n_vars=*/5, /*xmin=*/0.0,
            /*xmax=*/dx, /*ymin=*/0.0, /*ymax=*/height);
        MeshSetup::print_info(mesh);
        mesh->set_periodic_boundaries("Left", "Right");

        DynVec wall_state{1.0, 0.0, 0.0, 1.0, 0.0};
        // Isothermal wall, held at the same reference temperature as the initial/wall state
        // (rho=1, p=1 -> T=p/(rho*R)=1.0): gives the energy equation a genuine heat sink,
        // eliminating the secular energy drift the adiabatic default has under constant body
        // forcing (mechanical work injected by force_x*u with no wall heat loss to balance it).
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

        auto weak_form = std::make_shared<BodyForcedSpalartAllmarasWeakFormulation>(
            gamma, mu, prandtl, penalty, wall_distance, force_x);
        NavierStokesDGSolver solver(mesh, weak_form);
        if (jfnk) {
            ImplicitEulerJFNKConfig jfnk_cfg;
            jfnk_cfg.newton_tol_rel = newton_tol_rel_opt;
            jfnk_cfg.gmres_max_iters = gmres_max_iters_opt;
            jfnk_cfg.gmres_restart = gmres_restart_opt;
            jfnk_cfg.linear_tol = linear_tol_opt;
            jfnk_cfg.use_preconditioner = !jfnk_no_precond;
            solver.set_time_integrator(std::make_shared<ImplicitEulerJFNKTimeIntegrator>(jfnk_cfg));
        } else if (implicit_newton) {
            ImplicitEulerNewtonConfig newton_cfg;
            newton_cfg.newton_tol_rel = newton_tol_rel_opt;
            solver.set_time_integrator(
                std::make_shared<ImplicitEulerNewtonTimeIntegrator>(newton_cfg));
        } else if (point_implicit) {
            solver.set_time_integrator(std::make_shared<PointImplicitTimeIntegrator>());
        }

        std::vector<double> residual_history;
        solver.set_residual_callback(
            [&residual_history](int /*step*/, double residual_norm,
                                const std::vector<double>& /*residual_norm_per_var*/) {
                residual_history.push_back(residual_norm);
            });

        constexpr double karman = 0.41;
        constexpr double b_log = 5.2;
        // nu_tilde IC: 0 at the wall (matching the exact BC), ramping smoothly to a far-field
        // target via tanh(d/L) -- NASA TMR's recommended far-field range is 3-5*nu_inf; 5*nu is
        // used here to give the field room to develop, L=delta/3 an arbitrary but reasonable
        // near-wall ramp length scale (this is a starting guess for the pseudo-time iteration to
        // relax from, not an attempt at an accurate analytic profile the way the laminar
        // Poiseuille IC is).
        constexpr double nu_tilde_farfield = 5.0 * mu;  // rho=1 -> nu=mu
        constexpr double ramp_length = delta / 3.0;

        auto ic = [=](const Vec2& x) -> DynVec {
            double y = x[1];
            double d = std::min(y, height - y);
            d = std::max(d, 1e-3);
            double y_plus = d * u_tau_target / mu;
            double u_plus = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
            double u = std::max(0.0, u_tau_target * u_plus);
            double nu_tilde = nu_tilde_farfield * std::tanh(d / ramp_length);

            Vec4 mean_conserved = primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
            return DynVec{mean_conserved[0], mean_conserved[1], mean_conserved[2],
                          mean_conserved[3], mean_conserved[0] * nu_tilde};
        };

        const int max_steps = max_steps_opt;
        constexpr double residual_tol = 1e-10;
        const int save_every = std::max(1, max_steps / 24);
        const double target_cfl = target_cfl_opt;

        solver.set_timestep_controller(std::make_shared<LocalTimestepController>());

        std::cout << "\n--- Solving body-forced Spalart-Allmaras channel flow (local "
                     "time-stepping to steady state) ---"
                  << std::endl;
        std::cout << "  target Re_tau = " << target_re_tau << ", mu = " << mu
                  << ", force_x = " << force_x << ", u_tau_target = " << u_tau_target << std::endl;
        std::cout << "  max_steps = " << max_steps << ", residual_tol = " << residual_tol
                  << ", target_cfl = " << target_cfl << std::endl;

        Timer solve_timer("Pipe GT1 SA turbulent solve");
        auto solutions =
            solver.solve_to_steady_state(ic, max_steps, residual_tol, save_every, target_cfl);
        if (solutions.empty()) {
            throw std::runtime_error("Solver did not return any solution frames.");
        }
        DView2 current_state = solutions.back();

        std::cout << "\n--- Per-saved-frame convergence diagnostics ---" << std::endl;
        for (size_t f = 0; f < solutions.size(); ++f) {
            auto profile = extract_channel_profile(mesh, solutions[f], weak_form->get_n_vars());
            auto stats = compute_rho_t_stats(mesh, solutions[f], gamma, gas_constant);
            print_diagnostic_line(static_cast<int>(f), static_cast<int>(f) * save_every, profile,
                                  stats.min_rho, stats.max_rho, stats.mean_rho, stats.mean_T,
                                  stats.mean_momentum, gamma);
        }
        std::cout.flush();

        // Profile-vs-DNS error trend across saved frames (same "is it actually converging or
        // stuck" check used for the k-omega cases).
        std::cout << "\n--- Profile-vs-DNS error trend across saved frames ---" << std::endl;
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

        auto profile = extract_channel_profile(mesh, current_state, weak_form->get_n_vars());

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
            std::cout << "  y        u          nu_tilde" << std::endl;
            for (const auto& p : profile) {
                std::cout << "  " << std::fixed << std::setprecision(4) << p.y << "   "
                          << std::setw(8) << p.u << "   " << std::setw(8) << p.k << std::endl;
            }
            dgfem::profiling::report();
            std::cout << "\n=== Pipe GT1 SA turbulent example COMPLETED ===" << std::endl;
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

        auto sa_struct = compute_sa_turbulence_diagnostics(profile, weak_form, delta);
        std::cout << "  (d) SA turbulence structure: mu_t/mu_max=" << sa_struct.mu_t_over_mu_max
                  << " (" << sa_struct.n_points_checked << " points)"
                  << (sa_struct.mu_t_has_negative_or_absurd_value
                          ? " -- FAIL (negative/absurd mu_t found)"
                          : " -- PASS (no negative/absurd mu_t)")
                  << std::endl;

        std::cout << "\n--- Near-wall profile vs. classical log-law (kappa=0.41, B=5.2) ---"
                  << std::endl;
        std::cout << "  y        y+         u          u+ (computed)   u+ (log-law)   nu_tilde"
                  << std::endl;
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
                      << u_plus_computed << "  " << std::setw(13) << u_plus_loglaw << "  "
                      << std::scientific << p.k << std::fixed << std::endl;
        }

        dgfem::profiling::report();
        std::cout << "\n=== Pipe GT1 SA turbulent example COMPLETED ===" << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
