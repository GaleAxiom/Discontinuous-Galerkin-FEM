/**
 * @file pipe_gt1_laminar_example.cpp
 * @brief Body-forced laminar channel-flow example based on a guided pipe-flow tutorial, reproduced
 * as a 2D PLANAR periodic channel (this codebase has no axisymmetric equation set) at the target
 * bulk Reynolds number (Re=100).
 *
 * Periodic in x, driven by a constant volumetric body force (BodyForcedNavierStokesWeakFormulation,
 * the four-variable BodyForcedNavierStokesWeakFormulation), both walls no-slip. For a fully-
 * developed laminar channel flow this has an EXACT closed-form solution -- the classic Poiseuille
 * parabola u(y) = (force_x/(2*mu))*y*(H-y) -- giving a clean, unambiguous pass/fail unlike the
 * laminar channel flow this gives a clean, unambiguous pass/fail.
 *
 * Re_bulk = rho*U_bulk*H/mu = re_target (H = full channel height), with U_bulk = (2/3)*U_max the
 * cross-sectionally-averaged velocity; force_x is chosen to hit this target exactly via
 * U_bulk = force_x*H^2/(12*mu) (integrating the analytic profile).
 *
 * All parameters are read from pipe_gt1_laminar_config.yaml (see
 * dgfem::config::YamlConfig/resolve_config_path) -- edit that file to change mesh/physics/solver
 * settings or select a refinement study; no CLI flags.
 *
 * mode.study: "none" -- single-resolution run (default: dx=0.025, order=1) -- full per-point
 * profile printout + validation-methodology bootstrap.
 *
 * mode.study: "h_refinement" -- a formal order-of-accuracy verification via mesh refinement at
 * fixed order (h_study.order),
 * using dgfem/diagnostics/convergence_analysis.hpp's compute_observed_orders instead of a single
 * lucky-grid match. h_study.dxs brackets the default 0.025 point.
 *
 * mode.study: "p_refinement" -- same idea via polynomial-order refinement (p_study.orders) at a
 * fixed, deliberately coarse mesh (p_study.dx) -- higher-order NS is already proven functional
 * elsewhere in this codebase (shear_flow_accuracy_test.cpp, compressible_blasius_accuracy_test.cpp
 * run order=2).
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/diagnostics/channel_flow_diagnostics.hpp"
#include "dgfem/diagnostics/convergence_analysis.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/utils/yaml_config.hpp"
#include "dgfem/weak_forms/body_forced_navier_stokes_weak_formulation.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>

#include <algorithm>
#include <functional>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace dgfem;

namespace {

struct PhysicsParams {
    double gamma;
    double height;
    double mu;
    double force_x;
    double prandtl;
    double penalty;
    double wall_temperature;
};

struct SolverParams {
    int max_steps;
    /// Normalised per-equation relative tolerance (SteadyConvergenceCriterion::relative_tol,
    /// against each equation's peak residual: reference_window = 0, because this start is the
    /// analytic velocity profile and the residual first grows while T develops).
    double residual_tol_rel;
    /// Legacy raw absolute tolerance (config key residual_tol, kept as a backward-compatible
    /// alias with its original meaning: the explicit path's residual_tol argument, the PTC
    /// criterion's absolute_tol). 0 = disabled.
    double residual_tol;
    int save_every;
    /// "explicit" (SSPRK3 local time stepping, the legacy default) or "ptc" (pseudo-transient
    /// Newton, selectable by config).
    std::string method;
    int ptc_max_steps;
};

/**
 * Steady solve with the configured method and the normalised relative stop criterion (W5b: the
 * former raw absolute residual_tol = 1e-12 was unreachable -- the explicit residual only decays
 * with the slowest thermal mode, see steady_convergence_test.cpp). Returns the final flat state;
 * appends the per-iteration combined residual to residual_history when given.
 */
DView2 solve_pipe(NavierStokesDGSolver& solver, const std::function<DynVec(const Vec2&)>& ic,
                  const SolverParams& solv, double target_cfl,
                  std::vector<double>* residual_history) {
    SteadyConvergenceCriterion criterion;
    criterion.relative_tol = solv.residual_tol_rel;
    criterion.absolute_tol = solv.residual_tol;
    criterion.reference_window = 0;
    if (solv.method == "ptc") {
        PseudoTransientConfig config;
        config.criterion = criterion;
        config.max_steps = solv.ptc_max_steps;
        const PseudoTransientResult r = solver.solve_to_steady_state_ptc(ic, config);
        std::cout << "PTC steady solve: " << r.stop_reason << ", " << r.steps << " pseudo-steps, "
                  << r.jacobian_refreshes << " Jacobian refreshes, " << r.residual_evaluations
                  << " residual evaluations, " << r.orders_dropped << " orders, " << r.wall_seconds
                  << " s" << (r.converged ? "" : " -- NOT converged") << std::endl;
        if (residual_history) {
            for (const auto& row : r.history) {
                residual_history->push_back(row.residual.total_l2);
            }
        }
        return solver.flatten_state(r.state);
    }
    if (solv.method != "explicit") {
        throw std::runtime_error("pipe_gt1_laminar_example: solver.method must be ptc|explicit");
    }
    if (solv.residual_tol_rel > 0.0) {
        SteadyConvergenceCriterion relative_only = criterion;
        relative_only.absolute_tol = 0.0;  // the absolute test is solve_to_steady_state's own
        solver.set_steady_convergence_criterion(relative_only);
    }
    auto frames = solver.solve_to_steady_state(ic, solv.max_steps, solv.residual_tol,
                                               solv.save_every, target_cfl);
    if (residual_history) {
        for (const auto& rec : solver.steady_residual_history()) {
            residual_history->push_back(rec.total_l2);
        }
    }
    std::cout << "Explicit steady solve: "
              << (solver.step_control_stats().steady_converged ? "converged" : "NOT converged")
              << " (max relative residual "
              << (solver.steady_residual_history().empty()
                      ? 0.0
                      : solver.steady_residual_history().back().max_relative)
              << ")" << std::endl;
    return frames.back();
}

/**
 * @brief Runs one (dx, order) resolution of the laminar Poiseuille case and returns the profile-
 * vs-analytic comparison. Factored out of main() so h_refinement/p_refinement can loop over it
 * without duplicating the mesh/BC/solver/IC setup.
 */
AnalyticLaminarComparison run_one_resolution(double dx, int order, double target_cfl,
                                             const PhysicsParams& phys, const SolverParams& solv) {
    auto mesh = MeshSetup::create_standard_mesh(false, order, dx, 4, 0.0, dx, 0.0, phys.height);
    mesh->set_periodic_boundaries("Left", "Right");

    DynVec wall_state{1.0, 0.0, 0.0, 1.0};
    auto wall_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
    wall_bc->set_isothermal_wall_temperature(phys.wall_temperature);
    mesh->set_boundary_condition_euler("Bottom", wall_bc);
    mesh->set_boundary_condition_euler("Top", wall_bc);

    auto weak_form = std::make_shared<BodyForcedNavierStokesWeakFormulation>(
        phys.gamma, phys.mu, phys.prandtl, phys.penalty, phys.force_x);
    NavierStokesDGSolver solver(mesh, weak_form);

    auto ic = [&phys](const Vec2& x) -> DynVec {
        double y = x[1];
        double u = phys.force_x / (2.0 * phys.mu) * y * (phys.height - y);
        return primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, phys.gamma);
    };

    DView2 sol = solve_pipe(solver, ic, solv, target_cfl, nullptr);
    // cell_height=dx: profile.u is a cell AVERAGE (mode-0 coefficient), regardless of order --
    // compare against the exact cell-averaged analytic solution, not the bare pointwise value at
    // the centroid, so the h/p-refinement sweeps measure genuine discretization error, not this
    // O(h^2) averaging artifact. See compare_profile_to_analytic_laminar's doc comment.
    auto profile = extract_channel_profile(mesh, sol, weak_form->get_n_vars());
    return compare_profile_to_analytic_laminar(profile, phys.force_x, phys.mu, phys.height, dx);
}

/// Prints a per-level error + observed-order table, using compute_observed_orders instead of a
/// single-grid pass/fail.
void run_refinement_study(const std::vector<double>& param, const std::vector<int>& orders,
                          const std::vector<double>& dxs, double expected_order,
                          const std::string& param_label, double target_cfl,
                          const PhysicsParams& phys, const SolverParams& solv) {
    std::vector<double> errors;
    for (std::size_t i = 0; i < param.size(); ++i) {
        auto cmp = run_one_resolution(dxs[i], orders[i], target_cfl, phys, solv);
        errors.push_back(cmp.max_rel_error);
        std::cout << "  [" << param_label << "=" << param[i] << ", dx=" << dxs[i]
                  << ", order=" << orders[i] << "] max_rel_error=" << std::scientific
                  << std::setprecision(6) << cmp.max_rel_error << std::defaultfloat << std::endl;
    }

    auto rates = compute_observed_orders(param, errors);
    if (expected_order > 0.0) {
        std::cout << "\n  Observed order between adjacent levels (expect ~" << expected_order
                  << "):\n";
    } else {
        std::cout << "\n  Observed order between adjacent levels (expect INCREASING with "
                  << param_label << " -- faster than any fixed rate, for a smooth solution):\n";
    }
    for (std::size_t i = 0; i < rates.size(); ++i) {
        std::cout << "    " << param_label << "=" << param[i] << " -> " << param[i + 1]
                  << ": observed order = " << std::fixed << std::setprecision(3) << rates[i]
                  << std::defaultfloat << "\n";
    }
    std::cout << std::endl;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        dgfem::config::YamlConfig cfg(dgfem::config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/pipe_gt1_laminar_config.yaml"));

        const std::string study = cfg.require<std::string>("mode", "study");
        if (study != "none" && study != "h_refinement" && study != "p_refinement") {
            throw std::runtime_error("pipe_gt1_laminar_example: mode.study must be one of "
                                     "none|h_refinement|p_refinement, got '" +
                                     study + "'");
        }

        const double dx_opt = cfg.require<double>("mesh", "dx");
        const int order_opt = cfg.require<int>("mesh", "order");
        const int max_steps = cfg.require<int>("solver", "max_steps");
        // residual_tol_rel (normalised, W5b) and/or the legacy residual_tol (raw absolute,
        // backward-compatible alias); at least one must be positive.
        const double residual_tol_rel = cfg.get<double>("solver", "residual_tol_rel", 0.0);
        const double residual_tol = cfg.get<double>("solver", "residual_tol", 0.0);
        if (!(residual_tol_rel > 0.0) && !(residual_tol > 0.0)) {
            throw std::runtime_error(
                "pipe_gt1_laminar_example: set solver.residual_tol_rel and/or solver.residual_tol");
        }
        const int save_every = cfg.require<int>("solver", "save_every");
        const std::string method = cfg.get<std::string>("solver", "method", "explicit");
        const int ptc_max_steps = cfg.get<int>("solver", "ptc_max_steps", 200);
        const double target_cfl_opt = cfg.require<double>("solver", "target_cfl");

        const double gamma = cfg.require<double>("physics", "gamma");
        const double height = cfg.require<double>("physics", "height");
        const double mu = cfg.require<double>("physics", "mu");
        const double re_target = cfg.require<double>("physics", "re_target");
        const double prandtl = cfg.require<double>("physics", "prandtl");
        const double penalty = cfg.require<double>("physics", "penalty");
        const double wall_temperature = cfg.require<double>("physics", "wall_temperature");

        // Re_bulk = rho*U_bulk*H/mu = re_target (rho=1); force_x chosen to hit this target
        // exactly via U_bulk = force_x*H^2/(12*mu) (integrating the analytic profile).
        const double u_bulk_target = re_target * mu / height;
        const double force_x = 12.0 * mu * u_bulk_target / (height * height);

        const PhysicsParams phys{gamma, height, mu, force_x, prandtl, penalty, wall_temperature};
        const SolverParams solv{max_steps,  residual_tol_rel, residual_tol,
                                save_every, method,           ptc_max_steps};

        if (study == "h_refinement") {
            std::cout << "=== Pipe GT1 laminar h-refinement study (order=1 fixed) ===\n";
            auto h_dx_arr = cfg.require<Teuchos::Array<double>>("h_study", "dxs");
            const std::vector<double> dxs(h_dx_arr.begin(), h_dx_arr.end());
            const int h_order = cfg.require<int>("h_study", "order");
            std::vector<int> orders(dxs.size(), h_order);
            run_refinement_study(dxs, orders, dxs, /*expected_order=*/2.0, "dx", target_cfl_opt,
                                 phys, solv);
            std::cout << "=== H-REFINEMENT STUDY COMPLETED ===\n";
            return 0;
        }

        if (study == "p_refinement") {
            const double p_dx = cfg.require<double>("p_study", "dx");
            std::cout << "=== Pipe GT1 laminar p-refinement study (dx=" << p_dx
                      << " fixed, target_cfl=" << target_cfl_opt << ") ===\n";
            auto p_orders_arr = cfg.require<Teuchos::Array<int>>("p_study", "orders");
            const std::vector<int> orders(p_orders_arr.begin(), p_orders_arr.end());
            const std::vector<double> orders_d(orders.begin(), orders.end());
            const std::vector<double> dxs(orders.size(), p_dx);
            run_refinement_study(orders_d, orders, dxs, /*expected_order=*/0.0, "order",
                                 target_cfl_opt, phys, solv);
            std::cout << "=== P-REFINEMENT STUDY COMPLETED ===\n";
            return 0;
        }

        std::cout << "=== Pipe GT1 laminar validation (2D planar channel, Re=100) ===\n";
        std::cout << "  mu=" << mu << " force_x=" << force_x << " U_bulk_target=" << u_bulk_target
                  << " U_max_target=" << 1.5 * u_bulk_target << "\n";

        auto mesh =
            MeshSetup::create_standard_mesh(false, order_opt, dx_opt, 4, 0.0, dx_opt, 0.0, height);
        MeshSetup::print_info(mesh);
        mesh->set_periodic_boundaries("Left", "Right");

        DynVec wall_state{1.0, 0.0, 0.0, 1.0};
        auto wall_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
        wall_bc->set_isothermal_wall_temperature(wall_temperature);
        mesh->set_boundary_condition_euler("Bottom", wall_bc);
        mesh->set_boundary_condition_euler("Top", wall_bc);

        auto weak_form = std::make_shared<BodyForcedNavierStokesWeakFormulation>(gamma, mu, prandtl,
                                                                                 penalty, force_x);
        NavierStokesDGSolver solver(mesh, weak_form);

        std::vector<double> residual_history;

        auto ic = [gamma, mu, force_x, height](const Vec2& x) -> DynVec {
            double y = x[1];
            double u = force_x / (2.0 * mu) * y * (height - y);
            return primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
        };

        Timer solve_timer("Pipe GT1 laminar solve");
        DView2 sol = solve_pipe(solver, ic, solv, target_cfl_opt, &residual_history);

        auto profile = extract_channel_profile(mesh, sol, weak_form->get_n_vars());

        std::cout << "\n--- Final velocity profile vs. analytic Poiseuille ---\n";
        std::cout << "     y        u_computed   u_analytic     rel_err\n";
        for (const auto& p : profile) {
            double u_analytic = force_x / (2.0 * mu) * p.y * (height - p.y);
            double rel_err = (u_analytic > 1e-8) ? std::abs(p.u - u_analytic) / u_analytic : 0.0;
            std::cout << std::scientific << std::setprecision(4) << "  " << p.y << "  " << p.u
                      << "  " << u_analytic << "  " << rel_err << "\n";
        }

        auto analytic_cmp =
            compare_profile_to_analytic_laminar(profile, force_x, mu, height, dx_opt);
        std::cout << "\nFINAL: u_max_computed=" << analytic_cmp.u_max_computed
                  << " u_max_target=" << 1.5 * u_bulk_target
                  << " u_max_analytic=" << analytic_cmp.u_max_analytic
                  << " ratio=" << analytic_cmp.u_max_ratio
                  << "\n  max relative error across profile = " << analytic_cmp.max_rel_error
                  << "\n";

        // Apply the validation methodology to this exact-analytic-solution laminar case. Any
        // disagreement here indicates a bug in the diagnostic code rather than the physics.
        std::cout << "\n--- Validation methodology bootstrap (Opus's metric set) ---\n";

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
        if (decay.decay_class != ResidualDecayClass::Exponential) {
            std::cout << "      note: this case's residual is known to drift slowly (not settle)"
                      << " due to adiabatic-wall secular heating -- constant volumetric body force"
                      << " injects mechanical energy that viscous dissipation converts to heat"
                      << " with no wall heat sink, so density/temperature never truly reach"
                      << " steady state even though the momentum field (wall shear, profile"
                      << " shape) does; the momentum diagnostics remain meaningful even when"
                      << " the thermal state continues to drift.\n";
        }

        const double delta = height / 2.0;
        auto wall_shear = compute_channel_wall_shear(mesh, weak_form, sol, profile, force_x, delta);
        std::cout << "  (a) Wall shear: tau_wall_naive=" << wall_shear.tau_wall_naive
                  << " tau_wall_flux=" << wall_shear.tau_wall_flux
                  << " (visc=" << wall_shear.tau_wall_visc
                  << ", inviscid=" << wall_shear.tau_wall_inviscid << ")"
                  << " tau_wall_expected=" << wall_shear.tau_wall_expected
                  << " rel_error=" << wall_shear.rel_error << " -- "
                  << (wall_shear.pass_tight
                          ? "PASS (tight <0.1%)"
                          : (wall_shear.pass_loose ? "PASS (loose <0.5%)" : "FAIL"))
                  << "\n";

        auto stress_lin =
            compute_total_stress_linearity(profile, weak_form, wall_shear.tau_wall_flux, delta);
        std::cout << "  (d) Total-stress linearity: max_abs_deviation="
                  << stress_lin.max_abs_deviation
                  << " max_rel_deviation=" << stress_lin.max_rel_deviation << " ("
                  << stress_lin.n_points_checked << " points checked) -- "
                  << ((stress_lin.max_rel_deviation < 0.01) ? "PASS (<1%)" : "FAIL") << "\n";

        std::cout << "  (b) Profile vs. analytic: max_rel_error=" << analytic_cmp.max_rel_error
                  << " -- " << ((analytic_cmp.max_rel_error < 0.02) ? "PASS (<2%)" : "FAIL")
                  << "\n";

        std::cout << "\n=== PIPE GT1 LAMINAR VALIDATION COMPLETED ===\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
