/**
 * @file nasa_flatplate_validation_example.cpp
 * @brief 2D zero-pressure-gradient flat-plate turbulent boundary layer, built to match NASA's
 * Turbulence Modeling Resource verification/validation case EXACTLY:
 *   https://tmbwg.github.io/turbmodels/flatplate.html (geometry, M=0.2, Re_L=5e6 based on L=1)
 *   https://tmbwg.github.io/turbmodels/flatplate_sst.html (SST-V/SST-Vm freestream turbulence
 *     conditions and reference Cf=0.00268311 at x=0.97008, CFL3D, 273x193 grid -- their
 *     freestream-turbulence-sensitivity table's primary/documented condition. A SEPARATE grid-
 *     convergence study on that same page, up to a 545x385 finest grid, reports ~0.3% relative
 *     fine-grid uncertainty at this station, so 0.00268311 should be within ~0.3% of the fully
 *     grid-converged value -- but it is not itself the finest-grid number, which the page shows
 *     only graphically/in a separate data file, not as quoted text)
 *   https://tmbwg.github.io/turbmodels/sst.html#sst-v (the SST-V model formula, implemented as
 *     KOmegaSSTVWeakFormulation)
 *
 * Geometry (their exact non-dimensional coordinates, L=1): domain x in [-2,4], y in [0,4]; solid
 * no-slip wall for x in [0,2]; SLIP_WALL (symmetry) for x in [-2,0] and [2,4] on the same y=0
 * edge, and for the whole y=4 top edge. Left (x=-2) is a subsonic inflow, approximated here as a
 * fixed freestream Dirichlet state (FAR_FIELD) -- NASA's own BC is a characteristic subsonic
 * total-pressure/total-temperature inflow with one extrapolated quantity; at M=0.2 the two
 * converge to the same static freestream state we impose, since the "1 quantity from interior"
 * detail exists mainly to pass small acoustic waves through without reflection, not to change the
 * converged mean state. Right (x=4) is a subsonic OUTFLOW at the freestream static pressure,
 * matching NASA's P/Pref=1.0 exactly.
 *
 * Freestream: rho=1, p=1, gamma=1.4 (this codebase's standing convention) => a_inf=sqrt(1.4),
 * U_inf = M*a_inf, mu_inf = rho*U_inf*L/Re_L. Freestream k/omega use SST-Vm's exact documented
 * values: k_inf = 9e-9*a_inf^2, omega_inf = 1e-6*rho*a_inf^2/mu_inf (freestream turbulence
 * intensity 0.039%, mu_t/mu=0.009 -- verified in-code below via an assertion-style print, not
 * just asserted in this comment).
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/time_integration/timestep_controller_base.hpp"
#include "dgfem/diagnostics/wall_distance.hpp"
#include "dgfem/utils/example_helpers.hpp"
#include "dgfem/utils/mesh_creation.hpp"
#include "dgfem/weak_forms/k_omega_sst_v_weak_formulation.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstring>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

using namespace dgfem;

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        bool mesh_only = false;
        int max_steps = 200000;
        // Calibrated empirically (see --mesh-only sweeps): ny=45 with coef=0.769 (the same
        // per-step growth ratio already used elsewhere in this codebase's graded meshes) gives a
        // first wall-adjacent element at y+~0.81 -- comfortably resolved, and comfortably clear
        // of the numerical-degeneracy zone (ny>=80 at this coef puts the first cell within
        // double-precision noise of y=0, per the same failure mode documented in
        // MeshGrading::ProgressionToBottom's own comments).
        int n_y = 45;
        double y_grading_coef = 0.769;
        double dx_upstream = 0.25, dx_wall = 0.05, dx_downstream = 0.25;
        int order_opt = 1;
        double Re_L_opt = 5.0e6;
        int save_every_opt = -1;  // -1 = default (max_steps/20)
        for (int a = 1; a < argc; ++a) {
            if (!std::strcmp(argv[a], "--mesh-only"))
                mesh_only = true;
            else if (!std::strcmp(argv[a], "--steps") && a + 1 < argc)
                max_steps = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--save-every") && a + 1 < argc)
                save_every_opt = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--ny") && a + 1 < argc)
                n_y = std::atoi(argv[++a]);
            else if (!std::strcmp(argv[a], "--coef") && a + 1 < argc)
                y_grading_coef = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--dx-wall") && a + 1 < argc)
                dx_wall = std::atof(argv[++a]);
            else if (!std::strcmp(argv[a], "--order") && a + 1 < argc)
                order_opt = std::atoi(argv[++a]);
            // NOT NASA's exact case when overridden -- a cheap diagnostic knob to isolate
            // whether the leading-edge singularity ALONE (same geometry/BCs, far gentler
            // Reynolds number / near-wall resolution demand) reproduces a given failure mode,
            // before committing to another expensive Re_L=5e6 attempt.
            else if (!std::strcmp(argv[a], "--re-l") && a + 1 < argc)
                Re_L_opt = std::atof(argv[++a]);
        }

        // --- Exact freestream state, per NASA's Turbulence Modeling Resource ---
        constexpr double gamma = 1.4;
        constexpr double rho_inf = 1.0;
        constexpr double p_inf = 1.0;
        constexpr double M = 0.2;
        const double Re_L = Re_L_opt;
        constexpr double L = 1.0;
        const double a_inf = std::sqrt(gamma * p_inf / rho_inf);
        const double U_inf = M * a_inf;
        const double mu_inf = rho_inf * U_inf * L / Re_L;
        // SST-Vm freestream turbulence, primary condition (flatplate_sst.html):
        // k_farfield = 9e-9*a_inf^2, omega_farfield = 1e-6*rho_inf*a_inf^2/mu_inf.
        const double k_inf = 9.0e-9 * a_inf * a_inf;
        const double omega_inf = 1.0e-6 * rho_inf * a_inf * a_inf / mu_inf;
        const double mu_t_inf = rho_inf * k_inf / omega_inf;  // freestream limit, a1*omega
                                                              // dominates the eddy-viscosity max()
        std::cout << std::scientific << std::setprecision(6);
        std::cout << "=== NASA flat-plate validation: freestream state ===\n"
                  << "  a_inf=" << a_inf << " U_inf=" << U_inf << " mu_inf=" << mu_inf << "\n"
                  << "  k_inf=" << k_inf << " omega_inf=" << omega_inf << "\n"
                  << "  mu_t_inf/mu_inf=" << mu_t_inf / mu_inf << " (NASA reference: 0.009)\n"
                  << "  freestream turbulence intensity sqrt(2/3*k_inf)/U_inf="
                  << std::sqrt(2.0 / 3.0 * k_inf) / U_inf << " (NASA reference: 0.00039)\n";

        // --- Geometry, exactly NASA's non-dimensional coordinates (L=1) ---
        constexpr double xmin = -2.0, x_le = 0.0, x_te = 2.0, xmax = 4.0, ymax = 4.0;

        MeshCreator::initialize_gmsh();
        auto mesh = MeshCreator::create_flat_plate_leading_edge_mesh(
            x_le, x_te, xmin, xmax, ymax, dx_upstream, dx_wall, dx_downstream, n_y, y_grading_coef);
        // create_flat_plate_leading_edge_mesh (unlike MeshSetup::create_standard_mesh) is a bare
        // MeshCreator call -- it does not construct/attach a DGSpace, which
        // NavierStokesDGSolver's assembler requires. Skipping this crashes (confirmed via lldb:
        // EXC_BAD_ACCESS in DGAssembler's constructor, reading through a null DGSpace pointer)
        // deep inside solver construction, well past this point in the log.
        constexpr int kNVars = 6;
        auto dg_space = std::make_shared<DGSpace>(mesh->get_element_type(), order_opt);
        mesh->initialize_dg_space(dg_space, kNVars);
        std::cout << "Generated mesh with " << mesh->get_n_elements() << " elements.\n";
        for (const auto& [name, tag] : mesh->get_boundary_tags()) {
            (void)tag;
            std::cout << "  boundary tag: " << name << "\n";
        }

        // Diagnostic: report the near-wall element spacing actually achieved, in wall units,
        // using the Cf=0.00268311 reference to estimate u_tau (NOT circular -- this is purely a
        // mesh-quality check printed BEFORE any flow solve, using the same reference value the
        // final result will be compared against).
        {
            const double Cf_ref = 0.00268311;
            const double tau_wall_ref = 0.5 * rho_inf * U_inf * U_inf * Cf_ref;
            const double u_tau_ref = std::sqrt(tau_wall_ref);
            const double nu_inf = mu_inf / rho_inf;
            double min_wall_y = std::numeric_limits<double>::max();
            for (int e = 0; e < mesh->get_n_elements(); ++e) {
                DView2 vertices = mesh->get_element_vertices(e);
                int n_verts = static_cast<int>(vertices.extent(0));
                double y_c = 0.0, x_c = 0.0;
                for (int i = 0; i < n_verts; ++i) {
                    y_c += vertices(i, 1);
                    x_c += vertices(i, 0);
                }
                y_c /= n_verts;
                x_c /= n_verts;
                if (x_c > x_le && x_c < x_te) {
                    min_wall_y = std::min(min_wall_y, y_c);
                }
            }
            std::cout << "  first wall-adjacent element centroid y=" << min_wall_y
                      << "  y+=" << min_wall_y * u_tau_ref / nu_inf << " (target ~1)\n";
        }

        if (mesh_only) {
            std::cout << "=== --mesh-only: stopping after mesh diagnostics ===\n";
            return 0;
        }

        // --- Boundary conditions ---
        Vec4 mean_flow = primitive_to_conserved(Vec4{rho_inf, U_inf, 0.0, p_inf}, gamma);
        DynVec freestream{mean_flow[0], mean_flow[1],    mean_flow[2],
                          mean_flow[3], rho_inf * k_inf, rho_inf * omega_inf};
        auto far_field_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, freestream);
        // NO_SLIP_WALL's k/omega slots are entirely overridden by KOmegaSSTVWeakFormulation's own
        // wall-function formula regardless of what's stored here.
        DynVec wall_state{rho_inf, 0.0, 0.0, p_inf, 0.0, 0.0};
        auto wall_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, wall_state);
        // SLIP_WALL is a pure symmetry condition -- doesn't call evaluate() at all (see
        // euler_weak_formulation.cpp), so the stored value here is unused; kept for API
        // consistency with the other BC constructors.
        auto symmetry_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, freestream);
        DynVec outflow_state{0.0, 0.0, 0.0, p_inf, 0.0, 0.0};
        auto outflow_bc =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, outflow_state);

        mesh->set_boundary_condition_euler("Left", far_field_bc);
        mesh->set_boundary_condition_euler("Right", outflow_bc);
        mesh->set_boundary_condition_euler("Top", symmetry_bc);
        mesh->set_boundary_condition_euler("UpstreamSymmetry", symmetry_bc);
        mesh->set_boundary_condition_euler("Wall", wall_bc);
        mesh->set_boundary_condition_euler("DownstreamSymmetry", symmetry_bc);

        std::vector<double> wall_distance = build_wall_distance(mesh);
        // Fully turbulent from the leading edge, no transition trip -- matching NASA's
        // documented convention for this case exactly.
        auto weak_form =
            std::make_shared<KOmegaSSTVWeakFormulation>(gamma, mu_inf, 0.72, 1.0, wall_distance);
        weak_form->set_wall_adjacency(build_wall_adjacency(mesh));
        // k-value ceiling (see set_k_ceiling's doc comment): confirmed via Opus review as the
        // fix for a real, reproduced divergence at the leading-edge singularity (x=0, where the
        // BC switches abruptly from symmetry to no-slip) -- a transient Gibbs-type k overshoot
        // there can engage SST-V's 20x production cap hard enough, combined with this case's very
        // large near-wall omega, to grow explosively (a positive-eigenvalue, dt-independent
        // runaway) before the flow's own dynamics can arrest it. ~0.1*U_inf^2 is an order of
        // magnitude above the equilibrium boundary-layer peak k~u_tau^2/a1 for this flow, so it
        // should be inert everywhere except transiently at the singular point it exists for.
        const double k_ceiling = 0.1 * U_inf * U_inf;
        weak_form->set_k_ceiling(k_ceiling);
        std::cout << "  k_ceiling = " << k_ceiling << " (0.1*U_inf^2)\n";

        NavierStokesDGSolver solver(mesh, weak_form);
        solver.set_timestep_controller(std::make_shared<LocalTimestepController>());

        constexpr double residual_tol = 1e-10;
        const int save_every = save_every_opt > 0 ? save_every_opt : std::max(1, max_steps / 20);
        constexpr double target_cfl = 0.5;

        auto ic = [=](const Vec2&) -> DynVec { return freestream; };

        Timer solve_timer("NASA flat-plate validation solve");
        auto solutions =
            solver.solve_to_steady_state(ic, max_steps, residual_tol, save_every, target_cfl);
        DView2 current_state = solutions.back();

        // --- Extract Cf at x=0.97008 (NASA's exact comparison station) ---
        // Two passes: first find the column (x centroid) closest to the target, then within
        // that column find the wall-adjacent (smallest y) element.
        constexpr double x_compare = 0.97008;
        double best_x = std::numeric_limits<double>::max();
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            DView2 vertices = mesh->get_element_vertices(e);
            int n_verts = static_cast<int>(vertices.extent(0));
            double x_c = 0.0;
            for (int i = 0; i < n_verts; ++i)
                x_c += vertices(i, 0);
            x_c /= n_verts;
            if (std::abs(x_c - x_compare) < std::abs(best_x - x_compare))
                best_x = x_c;
        }
        int best_elem = -1;
        double best_y = std::numeric_limits<double>::max();
        // Tolerance: half the wall-region streamwise spacing -- generous enough to tolerate any
        // sub-machine-epsilon x drift a 6-curve transfinite-surface mapping might introduce
        // between nominally-aligned columns (unlike the simple 4-curve rectangular mesh used
        // elsewhere in this codebase, where a tight 1e-9 tolerance is safe), while still tight
        // enough to distinguish real neighboring columns (spacing dx_wall apart).
        const double x_tol = 0.5 * dx_wall;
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
            if (std::abs(x_c - best_x) < x_tol && y_c < best_y) {
                best_y = y_c;
                best_elem = e;
            }
        }

        if (best_elem < 0) {
            std::cerr << "Error: could not locate comparison station.\n";
            return 1;
        }

        const double rho_w = current_state(best_elem, 0);
        const double u_w = current_state(best_elem, 1) / rho_w;
        const double dudy_wall = u_w / best_y;  // u=0 at the wall
        const double tau_wall = mu_inf * dudy_wall;
        const double Cf = tau_wall / (0.5 * rho_inf * U_inf * U_inf);

        std::cout << "\n=== RESULT at x=" << best_x << " (target 0.97008), first cell y=" << best_y
                  << " ===\n"
                  << "  Cf = " << Cf << "\n"
                  << "  NASA reference Cf = 0.00268311 (CFL3D, 273x193 grid, primary "
                     "freestream-turbulence condition; a separate finest-545x385-grid "
                     "convergence study reports ~0.3% additional grid uncertainty at this "
                     "station)\n"
                  << "  ratio = " << Cf / 0.00268311 << "\n";

        std::cout << "\n=== NASA FLAT-PLATE VALIDATION COMPLETED ===\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
}
