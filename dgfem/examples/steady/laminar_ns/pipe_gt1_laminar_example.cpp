/**
 * @file pipe_gt1_laminar_example.cpp
 * @brief Laminar counterpart of Wolf Dynamics' "Guided Tutorial 1: Laminar-Turbulent Pipe"
 * (turbulence modeling training material, https://www.wolfdynamics.com/) -- reproduced as a 2D
 * PLANAR periodic channel (this codebase has no axisymmetric equation set) rather than their
 * true axisymmetric pipe, at the same target bulk Reynolds number (Re=100).
 *
 * Periodic in x, driven by a constant volumetric body force (BodyForcedNavierStokesWeakFormulation,
 * the laminar analog of BodyForcedKOmegaSSTWeakFormulation), both walls no-slip. For a fully-
 * developed laminar channel flow this has an EXACT closed-form solution -- the classic Poiseuille
 * parabola u(y) = (force_x/(2*mu))*y*(H-y) -- giving a clean, unambiguous pass/fail unlike the
 * turbulence-model cases elsewhere in this codebase.
 *
 * Re_bulk = rho*U_bulk*H/mu = 100 (H = full channel height), with U_bulk = (2/3)*U_max the
 * cross-sectionally-averaged velocity; force_x is chosen to hit this target exactly via
 * U_bulk = force_x*H^2/(12*mu) (integrating the analytic profile).
 *
 * Default (no flags): single-resolution run (dx=0.025, order=1), exactly as before -- full
 * per-point profile printout + validation-methodology bootstrap.
 *
 * --h-refinement: Stage 1 of the laminar-to-turbulent methodology (see the plan) -- a formal
 * order-of-accuracy verification via mesh refinement at fixed order=1, using
 * dgfem/diagnostics/convergence_analysis.hpp's compute_observed_orders instead of a single lucky-grid
 * match. dx in {0.05, 0.025, 0.0125}, bracketing the already-tested 0.025 point.
 *
 * --p-refinement: same idea via polynomial-order refinement (order in {1,2,3}) at a fixed,
 * deliberately coarse dx=0.1 -- higher-order NS is already proven functional elsewhere in this
 * codebase (shear_flow_accuracy_test.cpp, compressible_blasius_accuracy_test.cpp run order=2).
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/diagnostics/channel_flow_diagnostics.hpp"
#include "dgfem/diagnostics/convergence_analysis.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/weak_forms/body_forced_navier_stokes_weak_formulation.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstring>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace dgfem;

namespace {

constexpr double kGamma = 1.4;
constexpr double kHeight = 1.0;
constexpr double kMu = 1.0e-3;
constexpr double kReTarget = 100.0;
constexpr double kUBulkTarget = kReTarget * kMu / kHeight;  // rho=1
constexpr double kForceX = 12.0 * kMu * kUBulkTarget / (kHeight * kHeight);
constexpr double kPrandtl = 0.72;
constexpr double kPenalty = 1.0;
// Isothermal-wall temperature. Adiabatic walls (the default) give viscous dissipation no sink in
// this body-forced, streamwise-periodic channel, so internal energy accumulates without bound and
// the energy equation has no steady state. Pin the wall to the reference temperature
// T = p/(rho*R) = 1/(1*1) = 1.0 (gas_constant_ = 1.0), matching the uniform initial temperature, so
// the energy budget closes (dissipation balanced by wall conduction) and a true thermal steady
// state exists.
constexpr double kWallTemperature = 1.0;

constexpr int kMaxSteps = 40000;
constexpr double kResidualTol = 1e-12;
constexpr int kSaveEvery = 2000;
constexpr double kTargetCfl = 0.6;

/**
 * @brief Runs one (dx, order) resolution of the laminar Poiseuille case and returns the profile-
 * vs-analytic comparison. Factored out of main() so --h-refinement/--p-refinement can loop over
 * it without duplicating the mesh/BC/solver/IC setup.
 */
AnalyticLaminarComparison run_one_resolution(double dx, int order, double target_cfl = kTargetCfl) {
    auto mesh = MeshSetup::create_standard_mesh(false, order, dx, 4, 0.0, dx, 0.0, kHeight);
    mesh->set_periodic_boundaries("Left", "Right");

    DynVec wall_state{1.0, 0.0, 0.0, 1.0};
    auto wall_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
    wall_bc->set_isothermal_wall_temperature(kWallTemperature);
    mesh->set_boundary_condition_euler("Bottom", wall_bc);
    mesh->set_boundary_condition_euler("Top", wall_bc);

    auto weak_form = std::make_shared<BodyForcedNavierStokesWeakFormulation>(kGamma, kMu, kPrandtl,
                                                                             kPenalty, kForceX);
    NavierStokesDGSolver solver(mesh, weak_form);

    auto ic = [](const Vec2& x) -> DynVec {
        double y = x[1];
        double u = kForceX / (2.0 * kMu) * y * (kHeight - y);
        return primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, kGamma);
    };

    auto solutions =
        solver.solve_to_steady_state(ic, kMaxSteps, kResidualTol, kSaveEvery, target_cfl);
    DView2 sol = solutions.back();
    auto profile = extract_channel_profile(mesh, sol, weak_form->get_n_vars());
    // cell_height=dx: profile.u is a cell AVERAGE (mode-0 coefficient), regardless of order --
    // compare against the exact cell-averaged analytic solution, not the bare pointwise value at
    // the centroid, so the h/p-refinement sweeps measure genuine discretization error, not this
    // O(h^2) averaging artifact. See compare_profile_to_analytic_laminar's doc comment.
    return compare_profile_to_analytic_laminar(profile, kForceX, kMu, kHeight, dx);
}

/// Prints a per-level error + observed-order table, using compute_observed_orders (Stage 1 of
/// the laminar-to-turbulent methodology) instead of a single-grid pass/fail.
void run_refinement_study(const std::vector<double>& param, const std::vector<int>& orders,
                          const std::vector<double>& dxs, double expected_order,
                          const std::string& param_label, double target_cfl = kTargetCfl) {
    std::vector<double> errors;
    for (std::size_t i = 0; i < param.size(); ++i) {
        auto cmp = run_one_resolution(dxs[i], orders[i], target_cfl);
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
        bool h_refinement = false;
        bool p_refinement = false;
        double target_cfl_opt = kTargetCfl;
        for (int a = 1; a < argc; ++a) {
            if (!std::strcmp(argv[a], "--h-refinement"))
                h_refinement = true;
            else if (!std::strcmp(argv[a], "--p-refinement"))
                p_refinement = true;
            else if (!std::strcmp(argv[a], "--target-cfl") && a + 1 < argc)
                target_cfl_opt = std::atof(argv[++a]);
        }

        if (h_refinement) {
            std::cout << "=== Pipe GT1 laminar h-refinement study (order=1 fixed) ===\n";
            std::vector<double> dxs{0.05, 0.025, 0.0125};
            std::vector<int> orders{1, 1, 1};
            run_refinement_study(dxs, orders, dxs, /*expected_order=*/2.0, "dx", target_cfl_opt);
            std::cout << "=== H-REFINEMENT STUDY COMPLETED ===\n";
            return 0;
        }

        if (p_refinement) {
            std::cout << "=== Pipe GT1 laminar p-refinement study (dx=0.1 fixed, target_cfl="
                      << target_cfl_opt << ") ===\n";
            std::vector<double> orders_d{1.0, 2.0, 3.0};
            std::vector<int> orders{1, 2, 3};
            std::vector<double> dxs{0.1, 0.1, 0.1};
            run_refinement_study(orders_d, orders, dxs, /*expected_order=*/0.0, "order",
                                 target_cfl_opt);
            std::cout << "=== P-REFINEMENT STUDY COMPLETED ===\n";
            return 0;
        }

        std::cout << "=== Pipe GT1 laminar validation (2D planar channel, Re=100) ===\n";
        std::cout << "  mu=" << kMu << " force_x=" << kForceX << " U_bulk_target=" << kUBulkTarget
                  << " U_max_target=" << 1.5 * kUBulkTarget << "\n";

        constexpr double dx = 0.025;  // 40 elements across the height
        auto mesh = MeshSetup::create_standard_mesh(false, 1, dx, 4, 0.0, dx, 0.0, kHeight);
        MeshSetup::print_info(mesh);
        mesh->set_periodic_boundaries("Left", "Right");

        DynVec wall_state{1.0, 0.0, 0.0, 1.0};
        auto wall_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
        wall_bc->set_isothermal_wall_temperature(kWallTemperature);
        mesh->set_boundary_condition_euler("Bottom", wall_bc);
        mesh->set_boundary_condition_euler("Top", wall_bc);

        auto weak_form = std::make_shared<BodyForcedNavierStokesWeakFormulation>(
            kGamma, kMu, kPrandtl, kPenalty, kForceX);
        NavierStokesDGSolver solver(mesh, weak_form);

        std::vector<double> residual_history;
        solver.set_residual_callback(
            [&residual_history](int /*step*/, double residual_norm,
                                const std::vector<double>& /*residual_norm_per_var*/) {
                residual_history.push_back(residual_norm);
            });

        auto ic = [](const Vec2& x) -> DynVec {
            double y = x[1];
            double u = kForceX / (2.0 * kMu) * y * (kHeight - y);
            return primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, kGamma);
        };

        Timer solve_timer("Pipe GT1 laminar solve");
        auto solutions =
            solver.solve_to_steady_state(ic, kMaxSteps, kResidualTol, kSaveEvery, kTargetCfl);
        DView2 sol = solutions.back();

        auto profile = extract_channel_profile(mesh, sol, weak_form->get_n_vars());

        std::cout << "\n--- Final velocity profile vs. analytic Poiseuille ---\n";
        std::cout << "     y        u_computed   u_analytic     rel_err\n";
        for (const auto& p : profile) {
            double u_analytic = kForceX / (2.0 * kMu) * p.y * (kHeight - p.y);
            double rel_err = (u_analytic > 1e-8) ? std::abs(p.u - u_analytic) / u_analytic : 0.0;
            std::cout << std::scientific << std::setprecision(4) << "  " << p.y << "  " << p.u
                      << "  " << u_analytic << "  " << rel_err << "\n";
        }

        auto analytic_cmp = compare_profile_to_analytic_laminar(profile, kForceX, kMu, kHeight, dx);
        std::cout << "\nFINAL: u_max_computed=" << analytic_cmp.u_max_computed
                  << " u_max_target=" << 1.5 * kUBulkTarget
                  << " u_max_analytic=" << analytic_cmp.u_max_analytic
                  << " ratio=" << analytic_cmp.u_max_ratio
                  << "\n  max relative error across profile = " << analytic_cmp.max_rel_error
                  << "\n";

        // --- Phase 3 bootstrap: apply the same validation methodology used for the turbulent
        // cases to this already-trusted (exact-analytic-solution) laminar case. Any disagreement
        // here means a bug in the new diagnostic code, not the physics -- see the plan's
        // Verification section.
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
                      << " shape) does; see turbulent_channel_flow_example.cpp's header for the"
                      << " same effect identified during the Couette validation.\n";
        }

        constexpr double delta = kHeight / 2.0;
        auto wall_shear = compute_channel_wall_shear(mesh, weak_form, sol, profile, kForceX, delta);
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
