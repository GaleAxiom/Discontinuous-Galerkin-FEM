/**
 * @file von_karman_viscous_test.cpp
 * @brief Viscous von Karman vortex street behind a cylinder (Schafer & Turek 2D-2 benchmark).
 *
 * Unlike von_karman_test.cpp (inviscid Euler + slip wall + an artificial seeded velocity
 * perturbation that manufactures the wake pattern), this uses the real physical mechanism:
 * the Navier-Stokes solver with NO_SLIP walls on the cylinder and channel, at Re = 100 based
 * on cylinder diameter D and mean inflow velocity Ubar. Shedding here is driven by genuine
 * viscous boundary-layer separation, not a forced perturbation.
 *
 * Geometry (channel 2.2 x 0.41, cylinder radius 0.05 at (0.2, 0.2)) matches the well-known
 * DFG benchmark (Schafer, M., & Turek, S. (1996), "Benchmark computations of laminar flow
 * around a cylinder"). The literature Strouhal number for this confined case at Re=100 is
 * St ~ 0.30 (based on Ubar and D) -- higher than the ~0.164 unconfined-cylinder value because
 * of the channel blockage.
 *
 * Resolution/compute caveats (see conversation): the DG solver's IMEX scheme only makes the
 * viscous term implicit, so dt is still bounded by the explicit convective (acoustic) CFL.
 * Resolving the boundary layer well AND keeping the flow near-incompressible both push dt
 * down hard, so this example uses a practical compromise: the boundary layer is resolved by
 * only ~1-2 elements (not fully converged) and Mach ~0.2 (not asymptotically incompressible).
 * Expect the extracted Strouhal number to deviate from the ~0.30 literature value by a
 * noticeable margin; this is a physically-correct-mechanism demo, not a converged benchmark
 * reproduction.
 *
 * The lift/drag "coefficients" computed below are pressure-only (no viscous shear stress
 * contribution), which is standard practice for extracting the shedding frequency (lift
 * oscillation is pressure-dominated) but means the mean drag will read low vs. literature.
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <cmath>

#include <iomanip>
#include <iostream>
#include <vector>

namespace {

/**
 * @brief Perturbed parabolic-profile initial condition.
 *
 * Base state matches the inlet's parabolic profile everywhere (a better-conditioned start
 * than uniform flow), plus a small localized azimuthal perturbation near the cylinder to
 * seed the natural instability faster. The perturbation only accelerates onset; the shedding
 * mechanism itself is the no-slip boundary layer separating off the cylinder.
 */
auto create_ic(double rho_inf, double Um, double channel_height, double p_inf,
               const Eigen::Vector2d& cylinder_center, double cylinder_radius,
               double perturbation_amplitude) {
    return [=](const Eigen::Vector2d& x) -> Eigen::Vector4d {
        double u = 4.0 * Um * x[1] * (channel_height - x[1]) / (channel_height * channel_height);

        double dx = x[0] - cylinder_center[0];
        double dy = x[1] - cylinder_center[1];
        double r = std::sqrt(dx * dx + dy * dy);

        double v_pert = 0.0;
        if (r > cylinder_radius && r < cylinder_radius + 3.0 * cylinder_radius) {
            double decay = std::exp(-(r - cylinder_radius) / cylinder_radius);
            v_pert = perturbation_amplitude * u * decay * std::sin(5.0 * std::atan2(dy, dx));
        }

        return dgfem::primitive_to_conserved(Eigen::Vector4d(rho_inf, u, v_pert, p_inf), 1.4);
    };
}

/**
 * @brief Pressure-only force on the cylinder surface, integrated from the DG solution.
 *
 * F = sum over "Cylinder"-tagged boundary faces of (pressure * outward_normal * ds).
 * The mesh's face normal already points outward from the fluid element (i.e. into the
 * cylinder), which is exactly -n_body, so F = -oint p (-n_fluid) dA = oint p n_fluid dA:
 * using the stored normal directly (no sign flip) gives the force ON the body.
 */
Eigen::Vector2d compute_cylinder_pressure_force(const std::shared_ptr<dgfem::DGMesh>& mesh,
                                                const Eigen::MatrixXd& frame, double gamma) {
    Eigen::Vector2d F = Eigen::Vector2d::Zero();

    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Cylinder") {
            continue;
        }

        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const Eigen::MatrixXd& phi = face_data.at("phi");
        const Eigen::VectorXd weights = face_data.at("weights").col(0);
        const Eigen::Vector2d normal = face_data.at("normal").col(0);
        const double hF = face_data.at("length")(0, 0);
        const int n_quad = static_cast<int>(weights.size());
        const int n_basis = static_cast<int>(phi.cols());

        for (int q = 0; q < n_quad; ++q) {
            Eigen::Vector4d U = Eigen::Vector4d::Zero();
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 4; ++v) {
                    U[v] += frame(face.elem_L, i * 4 + v) * phi(q, i);
                }
            }
            const Eigen::Vector4d W = dgfem::conserved_to_primitive(U, gamma);
            const double p = W[3];
            const double dw = weights[q] * hF * 0.5;
            F += p * dw * normal;
        }
    }

    return F;
}

/**
 * @brief Estimate the dominant oscillation period from a (post-transient) signal via
 * discrete peak detection with parabolic sub-sample refinement, averaged over all
 * consecutive peak-to-peak intervals found.
 */
double estimate_period(const std::vector<double>& t, const std::vector<double>& signal) {
    std::vector<double> peak_times;
    for (size_t i = 1; i + 1 < signal.size(); ++i) {
        if (signal[i] > signal[i - 1] && signal[i] > signal[i + 1]) {
            // Parabolic interpolation of the peak location using the 3 neighboring samples.
            double y0 = signal[i - 1], y1 = signal[i], y2 = signal[i + 1];
            double denom = (y0 - 2.0 * y1 + y2);
            double offset = (std::abs(denom) > 1e-14) ? 0.5 * (y0 - y2) / denom : 0.0;
            double dt_local = t[i] - t[i - 1];
            peak_times.push_back(t[i] + offset * dt_local);
        }
    }

    if (peak_times.size() < 2) {
        return -1.0;
    }

    double total = 0.0;
    for (size_t i = 1; i < peak_times.size(); ++i) {
        total += peak_times[i] - peak_times[i - 1];
    }
    return total / static_cast<double>(peak_times.size() - 1);
}

}  // namespace

int main() {
    try {
        std::cout << "=== DGFEM Viscous von Karman Vortex Street (Re=100 benchmark) ===\n";

        // --- Physics: DFG 2D-2 benchmark parameters ---
        constexpr double gamma = 1.4;
        const double rho_inf = 1.0;
        const double cylinder_radius = 0.05;
        const double D = 2.0 * cylinder_radius;  // cylinder diameter
        const double Ubar = 1.0;                 // mean inflow velocity
        const double Um = 1.5 * Ubar;            // parabolic profile peak velocity
        const double Re = 100.0;
        const double mu = rho_inf * Ubar * D / Re;  // dynamic viscosity => mu = 1e-3
        const double prandtl = 0.72;

        // Compressible-flow closure: pick sound speed for Mach ~ 0.2 (practical compromise,
        // see file header) rather than a fully incompressible-limit Mach number.
        const double c_inf = 5.0 * Ubar;
        const double p_inf = c_inf * c_inf * rho_inf / gamma;
        const double Mach = Ubar / c_inf;

        std::cout << "\n--- Flow Conditions ---\n";
        std::cout << "  Reynolds number (D, Ubar): " << Re << "\n";
        std::cout << "  Mach number: " << Mach << "\n";
        std::cout << "  Dynamic viscosity: " << mu << "\n";
        std::cout << "  Literature Strouhal number (confined, Re=100): ~0.30\n";

        // --- Geometry & mesh (Schafer-Turek 2D-2 channel) ---
        const double channel_length = 2.2;
        const double channel_height = 0.41;
        const Eigen::Vector2d cylinder_center(0.2, 0.2);

        const int order = 2;
        const double dx_channel = 0.03;
        const double dx_cylinder = 0.008;  // ~1-2 elements across the Re=100 boundary layer
        const bool use_triangles = true;

        auto mesh = dgfem::MeshSetup::create_cylinder_channel_mesh(
            order, dx_channel, dx_cylinder, 4, channel_length, channel_height, cylinder_center,
            cylinder_radius, use_triangles);
        dgfem::MeshSetup::print_info(mesh);

        // --- Boundary conditions ---
        std::cout << "\n--- Boundary Conditions ---\n";

        // Inlet: parabolic profile u(y) = 4 Um y (H-y) / H^2 (Schafer-Turek benchmark profile).
        auto inlet_profile = [=](const Eigen::Vector2d& x) -> Eigen::Vector4d {
            double u =
                4.0 * Um * x[1] * (channel_height - x[1]) / (channel_height * channel_height);
            return Eigen::Vector4d(rho_inf, u, 0.0, p_inf);
        };
        auto bc_inlet = std::make_shared<dgfem::BoundaryConditionEuler>(dgfem::BCTypeEuler::INLET,
                                                                        inlet_profile);
        mesh->set_boundary_condition_euler("Inlet", bc_inlet);
        std::cout << "  Inlet: INLET, parabolic profile, peak u = " << Um << "\n";

        Eigen::Vector4d W_outlet(rho_inf, Ubar, 0.0, p_inf);
        Eigen::Vector4d U_outlet = dgfem::primitive_to_conserved(W_outlet, gamma);
        auto bc_outlet =
            std::make_shared<dgfem::BoundaryConditionEuler>(dgfem::BCTypeEuler::OUTLET, U_outlet);
        mesh->set_boundary_condition_euler("Outlet", bc_outlet);
        std::cout << "  Outlet: OUTLET with P = " << p_inf << "\n";

        // No-slip on the cylinder AND the channel walls (real benchmark, not slip walls).
        Eigen::Vector4d wall_state(rho_inf, 0.0, 0.0, p_inf);
        auto bc_wall = std::make_shared<dgfem::BoundaryConditionEuler>(
            dgfem::BCTypeEuler::NO_SLIP_WALL, wall_state);
        mesh->set_boundary_condition_euler("UpperWall", bc_wall);
        mesh->set_boundary_condition_euler("LowerWall", bc_wall);
        mesh->set_boundary_condition_euler("Cylinder", bc_wall);
        std::cout << "  UpperWall/LowerWall/Cylinder: NO_SLIP_WALL (viscous separation drives "
                     "shedding)\n";

        // --- Time stepping ---
        const double CFL_target = 0.15;
        const double dt = CFL_target * dx_cylinder / (Ubar + c_inf);
        const double T_final = 5.0;
        const int save_every = 150;

        std::cout << "\n--- Time Stepping (IMEX: viscous implicit, convective explicit) ---\n";
        std::cout << "  dt = " << dt << "\n";
        std::cout << "  T_final = " << T_final << "\n";
        std::cout << "  Total steps: " << static_cast<int>(T_final / dt) << "\n";
        std::cout << "  Diagnostic samples (save_every=" << save_every
                  << "): " << static_cast<int>(T_final / dt) / save_every + 1 << "\n";

        auto ic =
            create_ic(rho_inf, Um, channel_height, p_inf, cylinder_center, cylinder_radius, 0.02);

        dgfem::Timer solve_timer("Viscous von Karman solve");
        dgfem::NavierStokesDGSolver solver(mesh, gamma, mu, prandtl, /*penalty_prefactor=*/5.0);
        solver.set_implicit_viscous(true);

        std::cout << "\n--- Starting Simulation ---\n";
        auto solutions = solver.solve(ic, T_final, dt, save_every);

        // --- Force time series & Strouhal number extraction ---
        std::cout << "\n--- Force Analysis (pressure-only Cd/Cl) ---\n";
        const double q_dyn_D = 0.5 * rho_inf * Ubar * Ubar * D;

        std::vector<double> t_samples, cl_samples, cd_samples;
        for (size_t i = 0; i < solutions.size(); ++i) {
            double t = static_cast<double>(i) * save_every * dt;
            Eigen::Vector2d F = compute_cylinder_pressure_force(mesh, solutions[i], gamma);
            t_samples.push_back(t);
            cd_samples.push_back(F[0] / q_dyn_D);
            cl_samples.push_back(F[1] / q_dyn_D);
        }

        // Discard the first 40% as start-up transient before estimating the shedding period.
        size_t start_idx = static_cast<size_t>(0.4 * static_cast<double>(t_samples.size()));
        std::vector<double> t_post(t_samples.begin() + start_idx, t_samples.end());
        std::vector<double> cl_post(cl_samples.begin() + start_idx, cl_samples.end());
        std::vector<double> cd_post(cd_samples.begin() + start_idx, cd_samples.end());

        double cd_mean = 0.0, cl_max = -1e300, cl_min = 1e300;
        for (size_t i = 0; i < cd_post.size(); ++i) {
            cd_mean += cd_post[i];
            cl_max = std::max(cl_max, cl_post[i]);
            cl_min = std::min(cl_min, cl_post[i]);
        }
        cd_mean /= static_cast<double>(std::max<size_t>(cd_post.size(), 1));

        std::cout << "  Mean Cd (post-transient, pressure-only): " << cd_mean << "\n";
        std::cout << "  Cl range (post-transient): [" << cl_min << ", " << cl_max << "]\n";

        double period = estimate_period(t_post, cl_post);
        if (period > 0.0) {
            double freq = 1.0 / period;
            double strouhal = freq * D / Ubar;
            double lit_strouhal = 0.30;
            double rel_dev = 100.0 * (strouhal - lit_strouhal) / lit_strouhal;

            std::cout << "\n--- Strouhal Number ---\n";
            std::cout << "  Estimated shedding period: " << period << "\n";
            std::cout << "  Estimated shedding frequency: " << freq << "\n";
            std::cout << "  Strouhal number (simulated): " << std::fixed << std::setprecision(4)
                      << strouhal << "\n";
            std::cout << "  Strouhal number (literature, Schafer-Turek Re=100): " << lit_strouhal
                      << "\n";
            std::cout << "  Relative deviation: " << std::setprecision(1) << rel_dev << "%\n";
            std::cout << "  (Deviation expected: coarse boundary-layer mesh + Mach " << Mach
                      << " compressibility, see file header)\n";
        } else {
            std::cout << "\n  Could not detect periodic shedding in the simulated window -- "
                         "either T_final is too short or the flow has not left the transient.\n";
        }

        // --- Export a subset of frames (post-transient, periodic regime) to VTK ---
        std::cout << "\n--- Exporting frames to VTK ---\n";
        size_t export_start = solutions.size() > 20 ? solutions.size() - 20 : 0;
        for (size_t i = export_start; i < solutions.size(); ++i) {
            dgfem::VTKWriter::write_euler_solution(
                mesh, solutions[i], "../../output/von_karman_viscous_" + std::to_string(i), gamma,
                1);
        }
        std::cout << "  Wrote frames " << export_start << ".." << solutions.size() - 1
                  << " to output/von_karman_viscous_*.vtk\n";

        dgfem::MeshCreator::finalize_gmsh();
        std::cout << "\n=== Viscous von Karman Test COMPLETED! ===\n";

        return 0;

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        dgfem::MeshCreator::finalize_gmsh();
        return 1;
    }
}
