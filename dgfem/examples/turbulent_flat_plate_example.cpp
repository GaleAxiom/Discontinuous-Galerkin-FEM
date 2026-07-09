/**
 * @file turbulent_flat_plate_example.cpp
 * @brief k-omega SST turbulent flat-plate boundary layer: a single no-slip wall along the bottom,
 * a prescribed equilibrium turbulent profile (same log-law construction as
 * turbulent_channel_flow_example.cpp) imposed at the Left/Top/Right FAR_FIELD boundaries, and
 * NOT periodic/body-forced -- a spatially-developing, non-periodic domain instead.
 *
 * This exists to sidestep two structural issues an independent review (Fable) found in the
 * periodic body-forced channel case, rather than trying to fix them in place:
 *   1. Periodic + adiabatic walls + volumetric body-force work with no energy sink means the
 *      energy equation has NO true steady state (mean_T rises forever) -- confirmed benign for
 *      the channel's own relaminarization question, but it means that case can never fully
 *      converge. Here, energy can leave through the Right/Top far-field boundaries, so a genuine
 *      steady state can exist.
 *   2. The channel's tau_wall/u_tau match to the exact force balance is a momentum-conservation
 *      identity (tau_wall = force_x*delta at ANY steady state, right or wrong physics) -- not
 *      independent confirmation of correct turbulence physics. Here there is no such built-in
 *      identity, so any agreement between the developed near-wall profile and the log-law is a
 *      more meaningful (if still imperfect -- same near-wall mesh-resolution caveat applies)
 *      check.
 *
 * This does NOT fix the near-wall mesh-resolution limitation Fable identified (first-cell y+
 * is still a few units with these P1 elements) -- by design, per the explicit choice to keep
 * the k-omega SST turbulence model in play rather than dropping to a laminar Blasius case.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/solver/timestep_controller_base.hpp"
#include "dgfem/solver/wall_distance.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/weak_forms/k_omega_sst_weak_formulation.hpp"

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

// Profile at whichever x-column is closest to target_x (elements form a structured grid at
// spacing ~dx, so "closest centroid x" cleanly picks out one column).
std::vector<ProfilePoint> extract_profile_at_x(const std::shared_ptr<DGMesh>& mesh,
                                               const DView2& sol, double target_x) {
    double best_x = std::numeric_limits<double>::max();
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double x_c = 0.0;
        for (int i = 0; i < n_verts; ++i) x_c += vertices(i, 0);
        x_c /= n_verts;
        if (std::abs(x_c - target_x) < std::abs(best_x - target_x)) best_x = x_c;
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
        if (std::abs(x_c - best_x) > 1e-9) continue;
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

void print_diagnostic_line(int frame_idx, int pseudo_step,
                           const std::vector<ProfilePoint>& inflow_profile,
                           const std::vector<ProfilePoint>& outflow_profile) {
    auto max_stats = [](const std::vector<ProfilePoint>& p) {
        double max_u = 0.0, max_k = 0.0, max_omega = 0.0;
        for (const auto& pt : p) {
            max_u = std::max(max_u, pt.u);
            max_k = std::max(max_k, pt.k);
            max_omega = std::max(max_omega, pt.omega);
        }
        double du_dy_wall = (!p.empty()) ? p[0].u / p[0].y : 0.0;
        return std::make_tuple(max_u, max_k, max_omega, du_dy_wall);
    };
    auto [in_u, in_k, in_omega, in_dudy] = max_stats(inflow_profile);
    auto [out_u, out_k, out_omega, out_dudy] = max_stats(outflow_profile);
    std::cout << std::scientific << std::setprecision(4);
    std::cout << "  [diag] frame " << frame_idx << " pseudo_step=" << pseudo_step
              << "  INFLOW(max_u=" << in_u << ",max_k=" << in_k << ",max_omega=" << in_omega
              << ",du/dy|wall=" << in_dudy << ")"
              << "  OUTFLOW(max_u=" << out_u << ",max_k=" << out_k << ",max_omega=" << out_omega
              << ",du/dy|wall=" << out_dudy << ")" << std::endl;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        std::cout << "=== DGFEM k-omega SST Turbulent Flat-Plate Boundary Layer Example ==="
                  << std::endl;

        constexpr double gamma = 1.4;
        constexpr double gas_constant = 1.0;
        constexpr double mu = 1.0e-4;
        constexpr double prandtl = 0.72;
        constexpr double penalty = 1.0;

        // Same target Re_tau/u_tau as turbulent_channel_flow_example.cpp, for direct continuity
        // and comparability with that (already-analyzed) case -- this is a prescribed-equilibrium
        // inflow profile, not a from-scratch leading-edge development, so delta_in/u_tau_target
        // are inputs, not emergent quantities.
        constexpr double target_re_tau = 180.0;
        constexpr double delta_in = 0.5;  // boundary-layer thickness at the inflow station
        constexpr double u_tau_target = target_re_tau * mu / delta_in;
        constexpr double tau_wall_target = u_tau_target * u_tau_target;

        constexpr double beta_star = 0.09;
        constexpr double karman = 0.41;
        constexpr double b_log = 5.2;
        const double k0 = u_tau_target * u_tau_target / std::sqrt(beta_star);

        // Longer development length than the first pass (0.1 -> 0.5) now that Right is a real
        // outflow (see below) instead of a fixed-Dirichlet copy of the inflow profile -- the
        // first pass's short domain + fixed-profile exit meant the "development" never actually
        // happened (confirmed independently: the converged outflow profile matched the imposed
        // IC to within 0.02-0.4% everywhere except the two wall-adjacent cells). Still short of
        // the ~11-length-unit scale a full diffusive relaxation would need, but long enough to
        // show a real, non-re-pinned trend instead of none at all.
        constexpr double dx = 0.025;
        constexpr double length = 0.5;   // streamwise extent
        constexpr double height = 1.0;   // >> delta_in, so Top is a clean far-field region

        // Wall-normal mesh grading: clusters elements toward the bottom (no-slip) wall only,
        // same number of y-divisions as a uniform mesh at this dx (ny unchanged), just
        // redistributed -- see MeshGrading's doc comment. coef=0.9 was tuned via a standalone
        // probe (dgfem/examples/scratch_grading_probe.cpp) to put the first-cell centroid at
        // y1+ ~ 0.3 (down from ~4.6 uniform), well inside the viscous sublayer instead of
        // straddling it with only ~2 cells -- the root cause (per an independent review) of
        // this case's earlier near-wall bias.
        constexpr double y_grading_coef = 0.9;

        auto mesh = MeshSetup::create_standard_mesh(
            /*use_triangles=*/false,
            /*order=*/1,
            /*dx=*/dx,
            /*n_vars=*/6,
            /*xmin=*/0.0,
            /*xmax=*/length,
            /*ymin=*/0.0,
            /*ymax=*/height,
            /*y_grading=*/MeshGrading::ProgressionToBottom,
            /*y_grading_coef=*/y_grading_coef);
        MeshSetup::print_info(mesh);

        // Single equilibrium-profile function of y, reused for the IC and for every non-wall
        // boundary (Left=inflow, Right=approximate outflow, Top=far-field): the outer profile is
        // capped at delta_in so it saturates to a constant freestream state for y >= delta_in,
        // which is exactly what's needed at Top (height > delta_in).
        //
        // NEAR-WALL BEHAVIOR (fixed after an independent Fable investigation of the graded-mesh
        // regression): the first version clamped the profile's wall distance at 1e-3, which on
        // the wall-RESOLVED graded mesh (first centroid ~8e-4 < 1e-3) imposed a spurious velocity
        // plateau u=0.013 through the first cell (measured du/dy|wall 15.6 instead of the
        // sublayer-exact u_tau^2/nu = 12.96 right AT the inflow), imposed the full log-layer k0
        // at every height INCLUDING inside the viscous sublayer (where k must vanish ~y^2), and
        // imposed the log-form omega at heights where the viscous asymptote 6*nu/(beta1*y^2)
        // dominates. All three are inconsistent with the resolved near-wall physics this mesh
        // exists to capture, and all three were invisible on the earlier coarse uniform mesh
        // (first centroid y+~4.6 >> the clamp). Now: u follows u+=y+ exactly down to y=0 (no
        // clamp in the sublayer branch), k is damped ~ (y+/20)^2 below its log-layer plateau, and
        // omega takes max(log form, viscous asymptote).
        auto profile_fn = [=](const Vec2& x) -> DynVec {
            double y = std::max(x[1], 1e-6);
            double d = std::min(y, delta_in);
            double y_plus = d * u_tau_target / mu;
            double u_plus = (y_plus < 11.0) ? y_plus : std::log(y_plus) / karman + b_log;
            double u = std::max(0.0, u_tau_target * u_plus);
            double k_val = k0 * std::min(1.0, (y_plus / 20.0) * (y_plus / 20.0));
            double omega_log = u_tau_target / (std::sqrt(beta_star) * karman * d);
            double omega_asym = 6.0 * mu / (0.075 * y * y);  // beta1 = 0.075
            double omega = std::max(omega_log, omega_asym);

            Vec4 mean_conserved = primitive_to_conserved(Vec4{1.0, u, 0.0, 1.0}, gamma);
            return DynVec{mean_conserved[0], mean_conserved[1], mean_conserved[2],
                         mean_conserved[3], mean_conserved[0] * k_val,
                         mean_conserved[0] * omega};
        };

        DynVec wall_state{1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        auto wall_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                 wall_state);
        auto far_field_bc = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::FAR_FIELD, std::function<DynVec(const Vec2&)>(profile_fn));
        auto far_field_bc_top = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::FAR_FIELD, std::function<DynVec(const Vec2&)>(profile_fn));
        // Real subsonic outflow at Right (fixed back-pressure only, density/velocity/passive
        // scalars extrapolated from the interior) instead of a fixed-Dirichlet copy of the
        // inflow profile -- the latter actively re-pinned the exit toward the inflow target,
        // which was the actual reason the first pass showed no genuine downstream development
        // (see the comment above the mesh setup). OUTFLOW's stored-vector convention only reads
        // index 3 (primitive back-pressure); this must match profile_fn's constant p=1.0.
        DynVec outflow_state{0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        auto outflow_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, outflow_state);
        mesh->set_boundary_condition_euler("Bottom", wall_bc);
        mesh->set_boundary_condition_euler("Left", far_field_bc);
        mesh->set_boundary_condition_euler("Top", far_field_bc_top);
        mesh->set_boundary_condition_euler("Right", outflow_bc);

        std::vector<double> wall_distance = build_wall_distance(mesh);
        auto weak_form = std::make_shared<KOmegaSSTWeakFormulation>(gamma, mu, prandtl, penalty,
                                                                    wall_distance);
        // Sublayer-band omega wall treatment (Menter's prescribe-omega-in-the-sublayer practice
        // as a stiff relaxation source; see set_wall_adjacency and the band overload's doc
        // comments). The band covers every cell with centroid y+ <~ 6, NOT just the first cell:
        // on this wall-RESOLVED graded mesh, solving (rather than prescribing) omega through its
        // 1/y^2 region left a persistent band of NEGATIVE omega cell means across y+ ~ 2..28
        // (P1 linears cannot represent a decade-per-cell decay without their far-side traces
        // undershooting negative). Realizability clipping then silently zeroed k's destruction
        // term there and dropped mu_t into its S*F2-limiter branch with an undamped k --
        // measured nu_t/nu ~ 0.5..2 across the buffer layer (5-15x the model-correct values),
        // which was THE root cause of the +27% u_tau / below-log-law regression on this mesh
        // (independently confirmed: the h_perp/omega-wall-BC changes made beforehand did not
        // move the converged mean flow at all). Prescribing the band restores positive omega,
        // proper near-wall k damping, and drops the outflow u_tau overshoot to ~ +11%.
        constexpr double sublayer_yplus = 6.0;
        weak_form->set_wall_adjacency(
            build_wall_adjacency(mesh, wall_distance, sublayer_yplus * mu / u_tau_target));
        NavierStokesDGSolver solver(mesh, weak_form);
        solver.set_timestep_controller(std::make_shared<LocalTimestepController>());

        constexpr int max_steps = 100000;
        constexpr double residual_tol = 1e-10;
        constexpr int save_every = 100;
        constexpr double target_cfl = 0.6;

        std::cout << "\n--- Solving k-omega SST flat-plate boundary layer (local time-stepping) ---"
                  << std::endl;
        std::cout << "  target Re_tau (inflow) = " << target_re_tau << ", mu = " << mu
                  << ", u_tau_target = " << u_tau_target << ", delta_in = " << delta_in
                  << std::endl;
        std::cout << "  length = " << length << ", height = " << height << ", dx = " << dx
                  << std::endl;
        std::cout << "  max_steps = " << max_steps << ", residual_tol = " << residual_tol
                  << ", target_cfl = " << target_cfl << std::endl;

        Timer solve_timer("Flat-plate boundary layer solve");
        auto solutions =
            solver.solve_to_steady_state(profile_fn, max_steps, residual_tol, save_every,
                                         target_cfl);
        if (solutions.empty()) {
            throw std::runtime_error("Solver did not return any solution frames.");
        }
        DView2 current_state = solutions.back();

        std::cout << "\n--- Per-saved-frame convergence diagnostics (inflow vs. outflow station) ---"
                  << std::endl;
        for (size_t f = 0; f < solutions.size(); ++f) {
            auto inflow_profile = extract_profile_at_x(mesh, solutions[f], 0.0);
            auto outflow_profile = extract_profile_at_x(mesh, solutions[f], length);
            print_diagnostic_line(static_cast<int>(f), static_cast<int>(f) * save_every,
                                  inflow_profile, outflow_profile);
        }
        std::cout.flush();

        auto outflow_profile = extract_profile_at_x(mesh, current_state, length);

        // Bulk flux-based tau_wall, averaged over every wall face along the whole plate (same
        // diagnostic as turbulent_channel_flow_example.cpp -- see that file for the derivation).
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

            DView2 R_inv = weak_form->boundary_face_residual(face.elem_L, u_coeffs_elem, face_data,
                                                             face.bc_euler, dg_space);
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

        std::cout << "\n--- Wall shear stress: bulk average over the whole plate ---" << std::endl;
        std::cout << "  tau_wall (viscous SIPG consistency+penalty)  = " << tau_wall_visc
                  << std::endl;
        std::cout << "  tau_wall (inviscid Rusanov wall dissipation) = " << tau_wall_inviscid
                  << std::endl;
        std::cout << "  tau_wall (TOTAL discrete wall drag, " << n_wall_faces
                  << " faces)   = " << tau_wall_flux << std::endl;
        std::cout << "  penalty fraction of viscous tau_wall         = " << penalty_fraction
                  << std::endl;
        std::cout << "  tau_wall (prescribed inflow-equilibrium target) = " << tau_wall_target
                  << std::endl;

        std::cout << "\n--- Outflow-station profile vs. classical log-law (kappa=0.41, B=5.2) ---"
                  << std::endl;
        double u_tau_out =
            (outflow_profile.empty() || outflow_profile[0].y <= 0.0)
                ? u_tau_target
                : std::sqrt(std::max(mu * outflow_profile[0].u / outflow_profile[0].y, 1e-12));
        std::cout << "  u_tau (outflow, from near-wall gradient) = " << u_tau_out
                  << "  (inflow target = " << u_tau_target << ")" << std::endl;
        std::cout << "  y        y+         u          u+ (computed)   u+ (log-law)" << std::endl;
        for (const auto& p : outflow_profile) {
            if (p.y > delta_in * 1.5) break;  // only print the boundary-layer region, not the
                                              // uniform far-field padding above it
            double y_plus = p.y * u_tau_out / mu;
            double u_plus_computed = p.u / u_tau_out;
            double u_plus_loglaw = std::log(std::max(y_plus, 1e-6)) / karman + b_log;
            std::cout << "  " << std::fixed << std::setprecision(4) << p.y << "  " << std::setw(9)
                      << y_plus << "  " << std::setw(9) << p.u << "  " << std::setw(13)
                      << u_plus_computed << "  " << std::setw(13) << u_plus_loglaw << std::endl;
        }

        std::cout << "\n=== Turbulent flat-plate boundary layer example COMPLETED ===" << std::endl;
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
