/**
 * @file scratch_flat_plate_graded_probe.cpp
 * @brief Cheap graded-mesh reproduction of turbulent_flat_plate_example.cpp with full near-wall
 * k/omega/nu_t profile dumps, plus command-line ablation switches:
 *   --uniform          : MeshGrading::Uniform instead of ProgressionToBottom
 *   --dirichlet-right  : Right boundary = FAR_FIELD Dirichlet copy of inflow (old re-pinning)
 *   --better-inflow    : near-wall-damped k and asymptote-respecting omega in the inflow/IC
 *                        profile (instead of k=k0 at ALL y and log-form omega at all y)
 *   --low-fs-k         : decay k above the boundary-layer edge (y > delta) toward ~0 in the
 *                        inflow/IC/top profile, instead of freestream k = k0 (which gives
 *                        freestream nu_t/nu ~ 74, an 8.3%-intensity turbulent freestream)
 *   --steps N          : pseudo-step budget (default 40000)
 *   --coef C           : grading coefficient (default 0.769 => first cell height ~1.6e-3 at ny=20)
 *   --sublayer-yplus X : relax omega toward its analytic near-wall solution in EVERY cell whose
 *                        centroid wall distance is below X*nu/u_tau_target (0 = first-cell-only,
 *                        the pre-existing behavior)
 *   --log-omega        : solve omega in log-space (psi = ln(omega), KOmegaSSTLogWeakFormulation)
 *                        instead of the raw-omega KOmegaSSTWeakFormulation -- see
 *                        k_omega_sst_log_weak_formulation.hpp and
 *                        /Users/florentdistree/.claude/plans/moonlit-herding-micali.md. Ignores
 *                        --sublayer-yplus (that mechanism lives in the raw-omega class's own
 *                        overridden methods, which this class doesn't call).
 *   --wall-psi-penalty X : (--log-omega only) multiplies the wall SIPG penalty on psi by X
 *                        (default 1.0). Closes the residual weak-enforcement deficit against the
 *                        Wilcox wall target -- safe to push arbitrarily high in log-space (no
 *                        positivity risk, unlike the raw-omega class's own wall penalty).
 *   --sst-v            : use KOmegaSSTVWeakFormulation (vorticity source term, NASA Turbulence
 *                        Modeling Resource's SST-V/SST-Vm variant -- see
 *                        k_omega_sst_v_weak_formulation.hpp) instead of the strain-rate-based,
 *                        OpenFOAM-matching default. Mutually exclusive with --log-omega (raw
 *                        omega state either way). Reuses --sublayer-yplus identically to the
 *                        default class.
 * Mesh is 10x20 (dx=0.05) for speed; first-cell centroid ~8e-4 matches the real example's graded
 * mesh, so the near-wall behavior is directly comparable.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/time_integration/timestep_controller_base.hpp"
#include "dgfem/diagnostics/wall_distance.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/weak_forms/k_omega_sst_log_weak_formulation.hpp"
#include "dgfem/weak_forms/k_omega_sst_model.hpp"
#include "dgfem/weak_forms/k_omega_sst_v_weak_formulation.hpp"
#include "dgfem/weak_forms/k_omega_sst_weak_formulation.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstring>

#include <algorithm>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace dgfem;

namespace {

struct ProfilePoint {
    double y, u, k, omega, rho;
};

std::vector<ProfilePoint> extract_profile_at_x(const std::shared_ptr<DGMesh>& mesh,
                                               const DView2& sol, double target_x,
                                               bool log_omega = false) {
    double best_x = std::numeric_limits<double>::max();
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double x_c = 0.0;
        for (int i = 0; i < n_verts; ++i)
            x_c += vertices(i, 0);
        x_c /= n_verts;
        if (std::abs(x_c - target_x) < std::abs(best_x - target_x))
            best_x = x_c;
    }
    std::vector<ProfilePoint> profile;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double x_c = 0.0, y_c = 0.0;
        for (int i = 0; i < n_verts; ++i) {
            x_c += vertices(i, 0);
            y_c += vertices(i, 1);
        }
        x_c /= n_verts;
        y_c /= n_verts;
        if (std::abs(x_c - best_x) > 1e-9)
            continue;
        double rho = sol(e, 0);
        double omega = log_omega ? std::exp(sol(e, 5) / rho) : sol(e, 5) / rho;
        profile.push_back({y_c, sol(e, 1) / rho, sol(e, 4) / rho, omega, rho});
    }
    std::sort(profile.begin(), profile.end(),
              [](const ProfilePoint& a, const ProfilePoint& b) { return a.y < b.y; });
    return profile;
}

void print_station(const std::string& name, const std::vector<ProfilePoint>& p, double mu,
                   double u_tau_ref, const SSTModelConstants& c) {
    std::cout << "\n--- Station " << name << " (y+ ref via u_tau=" << u_tau_ref << ") ---\n";
    std::cout << "     y_c        y+       u        k          omega      omega_asym  nu_t/nu   "
                 "tau_tot/tau_ref  du/dy(FD)\n";
    const double nu = mu;  // rho ~ 1
    const double tau_ref = u_tau_ref * u_tau_ref;
    for (size_t i = 0; i < p.size(); ++i) {
        if (p[i].y > 0.8)
            break;
        double y_plus = p[i].y * u_tau_ref / nu;
        double omega_asym = 6.0 * nu / (c.beta1 * p[i].y * p[i].y);
        // FD du/dy centered-ish: between this cell and the next (or wall for i=0)
        double dudy;
        if (i == 0) {
            dudy = p[0].u / p[0].y;  // wall is u=0 at y=0
        } else {
            dudy = (p[i].u - p[i - 1].u) / (p[i].y - p[i - 1].y);
        }
        double f2 = sst_f2(p[i].rho, mu, p[i].k, p[i].omega, p[i].y, c);
        double mu_t = sst_eddy_viscosity(p[i].rho, p[i].k, p[i].omega, std::abs(dudy), f2, c.a1);
        double nu_t = mu_t / p[i].rho;
        double tau_tot = (mu + mu_t) * dudy;
        std::cout << std::scientific << std::setprecision(3) << "  " << p[i].y << "  " << std::fixed
                  << std::setprecision(2) << std::setw(7) << y_plus << "  " << std::scientific
                  << std::setprecision(3) << p[i].u << "  " << p[i].k << "  " << p[i].omega << "  "
                  << omega_asym << "  " << std::fixed << std::setprecision(3) << std::setw(8)
                  << nu_t / nu << "  " << std::setw(10) << tau_tot / tau_ref << "      "
                  << std::setprecision(3) << dudy << "\n";
    }
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        bool uniform = false, dirichlet_right = false, better_inflow = false, low_fs_k = false;
        bool log_omega = false, sst_v = false;
        int max_steps = 40000;
        double coef = 0.769;
        double sublayer_yplus = 0.0;
        double dx_opt = 0.05, length_opt = 0.5, height_opt = 1.0;
        int order_opt = 1;
        double wall_psi_penalty_boost = 1.0;
        for (int a = 1; a < argc; ++a) {
            if (!std::strcmp(argv[a], "--uniform"))
                uniform = true;
            else if (!std::strcmp(argv[a], "--dirichlet-right"))
                dirichlet_right = true;
            else if (!std::strcmp(argv[a], "--better-inflow"))
                better_inflow = true;
            else if (!std::strcmp(argv[a], "--low-fs-k"))
                low_fs_k = true;
            else if (!std::strcmp(argv[a], "--log-omega"))
                log_omega = true;
            else if (!std::strcmp(argv[a], "--sst-v"))
                sst_v = true;
            else if (!std::strcmp(argv[a], "--wall-psi-penalty") && a + 1 < argc)
                wall_psi_penalty_boost = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--steps") && a + 1 < argc)
                max_steps = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--coef") && a + 1 < argc)
                coef = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--sublayer-yplus") && a + 1 < argc)
                sublayer_yplus = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--dx") && a + 1 < argc)
                dx_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--length") && a + 1 < argc)
                length_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--height") && a + 1 < argc)
                height_opt = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--order") && a + 1 < argc)
                order_opt = std::atoi(argv[++a]);
        }
        std::cout << "=== GRADED PROBE: uniform=" << uniform
                  << " dirichlet_right=" << dirichlet_right << " better_inflow=" << better_inflow
                  << " low_fs_k=" << low_fs_k << " log_omega=" << log_omega
                  << " steps=" << max_steps << " coef=" << coef
                  << " sublayer_yplus=" << sublayer_yplus << " dx=" << dx_opt
                  << " length=" << length_opt << " ===" << std::endl;

        constexpr double gamma = 1.4;
        constexpr double mu = 1.0e-4;
        constexpr double prandtl = 0.72;
        constexpr double penalty = 1.0;
        constexpr double target_re_tau = 180.0;
        constexpr double delta_in = 0.5;
        constexpr double u_tau_target = target_re_tau * mu / delta_in;
        constexpr double beta_star = 0.09;
        constexpr double karman = 0.41;
        constexpr double b_log = 5.2;
        constexpr double beta1 = 0.075;
        const double k0 = u_tau_target * u_tau_target / std::sqrt(beta_star);

        const double dx = dx_opt;
        const double length = length_opt;
        const double height = height_opt;

        auto mesh = MeshSetup::create_standard_mesh(
            false, order_opt, dx, 6, 0.0, length, 0.0, height,
            uniform ? MeshGrading::Uniform : MeshGrading::ProgressionToBottom,
            uniform ? 1.0 : coef);
        MeshSetup::print_info(mesh);

        auto profile_fn = [=](const Vec2& x) -> DynVec {
            double y = x[1];
            double d = std::min(std::max(y, 1e-3), delta_in);
            double y_plus = d * u_tau_target / mu;
            double u_plus = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
            double u = std::max(0.0, u_tau_target * u_plus);
            double omega = u_tau_target / (std::sqrt(beta_star) * karman * d);
            double k_val = k0;
            if (better_inflow) {
                // near-wall damped k (k ~ (y+/20)^2 up to k0) and omega respecting the viscous
                // asymptote 6*nu/(beta1*y^2) near the wall (use the TRUE y, not the 1e-3 clamp)
                double y_true = std::max(y, 1e-6);
                double yp_true = y_true * u_tau_target / mu;
                k_val = k0 * std::min(1.0, (yp_true / 20.0) * (yp_true / 20.0));
                double omega_asym = 6.0 * mu / (beta1 * y_true * y_true);
                omega = std::max(omega, omega_asym);
                double u_plus_t = (yp_true < 11.0) ? yp_true : std::log(yp_true) / karman + b_log;
                u = std::max(0.0, u_tau_target * std::min(u_plus_t, 17.87));
            }
            if (low_fs_k && y > delta_in) {
                // Gaussian decay of k above the BL edge: freestream k -> ~0 instead of k0
                double t = (y - delta_in) / (0.15 * delta_in);
                k_val *= std::max(std::exp(-t * t), 1e-4);
            }
            Vec4 mean_conserved = primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
            // KOmegaSSTLogWeakFormulation's index 5 convention is rho*ln(omega), not rho*omega.
            double omega_state = log_omega ? std::log(omega) : omega;
            return DynVec{mean_conserved[0],         mean_conserved[1],
                          mean_conserved[2],         mean_conserved[3],
                          mean_conserved[0] * k_val, mean_conserved[0] * omega_state};
        };

        DynVec wall_state{1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        auto wall_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
        auto far_field_bc = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::FAR_FIELD, std::function<DynVec(const Vec2&)>(profile_fn));
        auto far_field_bc_top = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::FAR_FIELD, std::function<DynVec(const Vec2&)>(profile_fn));
        DynVec outflow_state{0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        auto outflow_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, outflow_state);
        mesh->set_boundary_condition_euler("Bottom", wall_bc);
        mesh->set_boundary_condition_euler("Left", far_field_bc);
        mesh->set_boundary_condition_euler("Top", far_field_bc_top);
        if (dirichlet_right) {
            auto right_bc = std::make_shared<BoundaryConditionEuler>(
                BCTypeEuler::FAR_FIELD, std::function<DynVec(const Vec2&)>(profile_fn));
            mesh->set_boundary_condition_euler("Right", right_bc);
        } else {
            mesh->set_boundary_condition_euler("Right", outflow_bc);
        }

        std::vector<double> wall_distance = build_wall_distance(mesh);
        std::shared_ptr<KOmegaSSTWeakFormulation> weak_form;
        if (log_omega) {
            auto log_weak_form = std::make_shared<KOmegaSSTLogWeakFormulation>(
                gamma, mu, prandtl, penalty, wall_distance);
            if (wall_psi_penalty_boost != 1.0) {
                log_weak_form->set_wall_psi_penalty_boost(wall_psi_penalty_boost);
                std::cout << "  wall psi penalty boost = " << wall_psi_penalty_boost << std::endl;
            }
            weak_form = log_weak_form;
            // The sublayer/first-cell wall-adjacency volume relaxation lives entirely in
            // KOmegaSSTWeakFormulation's own overridden methods, which this subclass does not
            // call -- calling set_wall_adjacency here would be silently inert, so skip it
            // (per the plan: psi's SIPG face penalty alone is expected to be enough).
        } else {
            weak_form = sst_v ? std::static_pointer_cast<KOmegaSSTWeakFormulation>(
                                    std::make_shared<KOmegaSSTVWeakFormulation>(
                                        gamma, mu, prandtl, penalty, wall_distance))
                              : std::make_shared<KOmegaSSTWeakFormulation>(gamma, mu, prandtl,
                                                                           penalty, wall_distance);
            // SST-V reuses the exact same wall_adjacency/set_wall_adjacency mechanism (inherited
            // unchanged), so this branch applies identically to both.
            if (sublayer_yplus > 0.0) {
                const double sublayer_thickness = sublayer_yplus * mu / u_tau_target;
                auto adj = build_wall_adjacency(mesh, wall_distance, sublayer_thickness);
                int n_flagged = 0;
                for (auto f : adj)
                    n_flagged += f;
                std::cout << "  sublayer omega treatment: thickness=" << sublayer_thickness << " ("
                          << n_flagged << " cells flagged)" << std::endl;
                weak_form->set_wall_adjacency(std::move(adj));
            } else {
                weak_form->set_wall_adjacency(build_wall_adjacency(mesh));
            }
        }
        NavierStokesDGSolver solver(mesh, weak_form);
        solver.set_timestep_controller(std::make_shared<LocalTimestepController>());

        constexpr double residual_tol = 1e-10;
        const int save_every = std::max(1, max_steps / 20);
        constexpr double target_cfl = 0.6;

        Timer solve_timer("Graded probe solve");
        auto solutions = solver.solve_to_steady_state(profile_fn, max_steps, residual_tol,
                                                      save_every, target_cfl);
        DView2 current_state = solutions.back();

        // du/dy trend over frames
        std::cout << "\n--- du/dy|wall trend (first-cell u/y) ---" << std::endl;
        for (size_t f = 0; f < solutions.size(); ++f) {
            auto ip = extract_profile_at_x(mesh, solutions[f], 0.0, log_omega);
            auto mp = extract_profile_at_x(mesh, solutions[f], length / 2.0, log_omega);
            auto op = extract_profile_at_x(mesh, solutions[f], length, log_omega);
            std::cout << "  frame " << f << " step=" << f * save_every
                      << "  IN=" << ip[0].u / ip[0].y << "  MID=" << mp[0].u / mp[0].y
                      << "  OUT=" << op[0].u / op[0].y << std::endl;
        }

        SSTModelConstants c;
        auto inflow_profile = extract_profile_at_x(mesh, current_state, 0.0, log_omega);
        auto mid_profile = extract_profile_at_x(mesh, current_state, length / 2.0, log_omega);
        auto outflow_profile = extract_profile_at_x(mesh, current_state, length, log_omega);
        print_station("INFLOW (x~0.025)", inflow_profile, mu, u_tau_target, c);
        print_station("MID (x~0.25)", mid_profile, mu, u_tau_target, c);
        print_station("OUTFLOW (x~0.475)", outflow_profile, mu, u_tau_target, c);

        double out_dudy = outflow_profile[0].u / outflow_profile[0].y;
        double u_tau_out = std::sqrt(std::max(mu * out_dudy, 1e-12));
        std::cout << "\nFINAL: OUT du/dy|wall=" << out_dudy << "  u_tau_out=" << u_tau_out
                  << " (target " << u_tau_target << ", ratio " << u_tau_out / u_tau_target << ")"
                  << std::endl;

        std::cout << "\n=== GRADED PROBE COMPLETED ===" << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
