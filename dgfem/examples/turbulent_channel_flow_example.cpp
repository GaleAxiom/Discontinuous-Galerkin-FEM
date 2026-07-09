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
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/solver/timestep_controller_base.hpp"
#include "dgfem/solver/wall_distance.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/weak_forms/body_forced_k_omega_sst_weak_formulation.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>

#include <algorithm>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

using namespace dgfem;

namespace {

struct ProfilePoint {
    double y, u, k, omega;
};

std::vector<ProfilePoint> extract_profile(const std::shared_ptr<DGMesh>& mesh, const DView2& sol) {
    std::vector<ProfilePoint> profile;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double y_c = 0.0;
        for (int i = 0; i < n_verts; ++i) {
            y_c += vertices(i, 1);
        }
        y_c /= n_verts;
        double rho = sol(e, 0);
        double u = sol(e, 1) / rho;
        double k = sol(e, 4) / rho;
        double omega = sol(e, 5) / rho;
        profile.push_back({y_c, u, k, omega});
    }
    std::sort(profile.begin(), profile.end(),
              [](const ProfilePoint& a, const ProfilePoint& b) { return a.y < b.y; });
    return profile;
}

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

void print_diagnostic_line(int frame_idx, int pseudo_step, const std::vector<ProfilePoint>& profile,
                           double min_rho, double max_rho, double mean_rho, double mean_temperature,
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
              << "  rho=[" << min_rho << "," << max_rho << "]" << "  mean_rho=" << std::setprecision(8)
              << mean_rho << std::setprecision(4) << "  mean_T=" << mean_temperature
              << "  mean_momentum=" << std::setprecision(8) << mean_momentum << std::setprecision(4);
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
        std::cout << "=== DGFEM k-omega SST Turbulent Channel Flow Example ===" << std::endl;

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
        auto bottom_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                   wall_state);
        auto top_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                wall_state);
        mesh->set_boundary_condition_euler("Bottom", bottom_bc);
        mesh->set_boundary_condition_euler("Top", top_bc);

        std::vector<double> wall_distance = build_wall_distance(mesh);

        auto weak_form = std::make_shared<BodyForcedKOmegaSSTWeakFormulation>(
            gamma, mu, prandtl, penalty, wall_distance, force_x);
        NavierStokesDGSolver solver(mesh, weak_form);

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

            Vec4 mean_conserved = primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
            // k is uniform (k0) everywhere, including the wall-adjacent cells: the L2 projection
            // only ever evaluates this IC at interior quadrature points (never exactly at y=0 or
            // y=height), so a "k=0 exactly at the wall" special case would be dead code -- the
            // wall value of k is enforced by the k_bc=0 SIPG penalty during the solve, not here.
            return DynVec{mean_conserved[0], mean_conserved[1], mean_conserved[2],
                         mean_conserved[3], mean_conserved[0] * k0, mean_conserved[0] * omega};
        };

        // Pseudo-time-stepping to steady state via LocalTimestepController: each element uses
        // its own locally-stable dt (from the corrected compute_local_stability_rate chain), so
        // convergence to steady state is governed by the number of ITERATIONS, not by covering
        // the ~2500-convective-time-unit physical relaxation timescale via a shared global dt --
        // the whole point of this architecture (see the plan this session).
        constexpr int max_steps = 600000;
        constexpr double residual_tol = 1e-10;
        constexpr int save_every = 25000;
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
            auto profile = extract_profile(mesh, solutions[f]);
            auto stats = compute_rho_t_stats(mesh, solutions[f], gamma, gas_constant);
            print_diagnostic_line(static_cast<int>(f), static_cast<int>(f) * save_every, profile,
                                  stats.min_rho, stats.max_rho, stats.mean_rho, stats.mean_T,
                                  stats.mean_momentum, gamma);
        }
        std::cout.flush();

        auto profile = extract_profile(mesh, current_state);

        // Naive pointwise estimate (kept for comparison only): a one-sided mu*du/dy at the
        // wall-adjacent cell CENTROID needn't match the discrete flux the SIPG scheme actually
        // enforces, especially at low polynomial order -- see the flux-based diagnostic below,
        // which is the one that should actually be trusted against the exact force balance.
        double du_dy_wall = (profile.size() > 1) ? profile[0].u / profile[0].y : 0.0;
        double tau_wall_naive = mu * du_dy_wall;
        double tau_wall_expected = force_x * delta;

        // Flux-based wall shear: the ACTUAL discrete wall drag, measured exactly as the scheme
        // applies it. Two genuine contributions at each NO_SLIP_WALL face:
        //   1. the viscous SIPG boundary flux (consistency + penalty), via
        //      compute_wall_momentum_flux_diagnostic;
        //   2. the INVISCID numerical wall flux (Rusanov dissipation against the reflected u=0
        //      ghost state), which drains streamwise momentum whenever the weakly-enforced
        //      no-slip trace isn't exactly zero -- a legitimate part of the total discrete drag
        //      at p=1, not an error term. Measured from the mode-0 x-momentum row of
        //      boundary_face_residual: R(0,1) = phi0 * L * (face-averaged signed flux), exact
        //      because phi0 is constant for this orthogonal (Legendre) basis.
        // At the discrete steady state, TOTAL drag (1+2) must balance force_x*delta exactly
        // (discrete momentum budget: periodic faces cancel, interior faces telescope). Sign
        // convention: a physically outward-draining momentum flux comes out NEGATIVE, so
        // tau_wall = -flux; comparing signed values (not abs) guards against a sign-convention
        // bug silently cancelling into a plausible-looking magnitude.
        auto dg_space = mesh->get_dg_space();
        int n_basis_diag = dg_space->get_basis()->get_n_basis();
        int n_vars_diag = weak_form->get_n_vars();
        double sum_visc_flux = 0.0, sum_penalty_flux = 0.0, sum_inviscid_flux = 0.0;
        int n_wall_faces = 0;
        for (const auto& face : mesh->get_boundary_face_data()) {
            if (!face.bc_euler || face.bc_euler->get_type() != BCTypeEuler::NO_SLIP_WALL) {
                continue;
            }
            DView2 u_coeffs_elem("u_coeffs_elem", n_basis_diag, n_vars_diag);
            for (int i = 0; i < n_basis_diag; ++i) {
                for (int v = 0; v < n_vars_diag; ++v) {
                    u_coeffs_elem(i, v) = current_state(face.elem_L, i * n_vars_diag + v);
                }
            }
            const auto& face_data = mesh->get_face_data(face.elem_L, face.face_L);
            auto [consistency_flux, penalty_flux] = weak_form->compute_wall_momentum_flux_diagnostic(
                face.elem_L, u_coeffs_elem, face_data, face.bc_euler, dg_space);
            sum_visc_flux += (consistency_flux + penalty_flux);
            sum_penalty_flux += penalty_flux;

            DView2 R_inv = weak_form->boundary_face_residual(face.elem_L, u_coeffs_elem,
                                                             face_data, face.bc_euler, dg_space);
            const double phi0 = face_data.at("phi")(0, 0);
            const double face_length = face_data.at("length")(0, 0);
            sum_inviscid_flux += R_inv(0, 1) / (phi0 * face_length);
            ++n_wall_faces;
        }
        double tau_wall_visc = (n_wall_faces > 0) ? -(sum_visc_flux / n_wall_faces) : 0.0;
        double tau_wall_inviscid = (n_wall_faces > 0) ? -(sum_inviscid_flux / n_wall_faces) : 0.0;
        double tau_wall_flux = tau_wall_visc + tau_wall_inviscid;
        double penalty_fraction =
            (std::abs(sum_visc_flux) > 1e-300) ? std::abs(sum_penalty_flux / sum_visc_flux) : 0.0;

        std::cout << "\n--- Wall shear stress: measured vs. exact force-balance expectation ---"
                  << std::endl;
        std::cout << "  tau_wall (naive, mu*du/dy|wall)              = " << tau_wall_naive
                  << std::endl;
        std::cout << "  tau_wall (viscous SIPG consistency+penalty)  = " << tau_wall_visc
                  << std::endl;
        std::cout << "  tau_wall (inviscid Rusanov wall dissipation) = " << tau_wall_inviscid
                  << std::endl;
        std::cout << "  tau_wall (TOTAL discrete wall drag, " << n_wall_faces
                  << " faces)   = " << tau_wall_flux << std::endl;
        std::cout << "  penalty fraction of viscous tau_wall         = " << penalty_fraction
                  << std::endl;
        std::cout << "  tau_wall (expected, force_x*delta)           = " << tau_wall_expected
                  << std::endl;

        double tau_wall_measured = tau_wall_flux;

        std::cout << "\n--- Near-wall profile vs. classical log-law (kappa=0.41, B=5.2) ---"
                  << std::endl;
        if (tau_wall_measured < 1e-8) {
            std::cout << "  tau_wall too small/noisy for a meaningful u_tau -- flow likely still "
                      << "developing. Raw profile:" << std::endl;
            std::cout << "  y        u          k          omega" << std::endl;
            for (const auto& p : profile) {
                std::cout << "  " << std::fixed << std::setprecision(4) << p.y << "   "
                          << std::setw(8) << p.u << "   " << std::setw(8) << p.k << "   "
                          << std::setw(8) << p.omega << std::endl;
            }
        } else {
            double u_tau = std::sqrt(tau_wall_measured);
            std::cout << "  u_tau (from near-wall gradient) = " << u_tau << std::endl;
            std::cout << "  y        y+         u          u+ (computed)   u+ (log-law)"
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
                          << u_plus_computed << "  " << std::setw(13) << u_plus_loglaw << std::endl;
            }
        }

        std::cout << "\n=== Turbulent channel flow example COMPLETED ===" << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
