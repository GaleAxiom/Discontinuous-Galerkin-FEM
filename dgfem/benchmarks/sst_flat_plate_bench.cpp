/**
 * @file sst_flat_plate_bench.cpp
 * @brief Micro-benchmarks of one PTC step's building blocks on the SST flat plate (opt-in target,
 *        -DDGFEM_BUILD_BENCHMARKS=ON; not part of ctest).
 *
 * Usage: sst_flat_plate_bench <config.yaml> <restart.out> [order] [reps] [ptc_steps]
 *   config.yaml  an sst_flat_plate config (mesh, physics, bc, sst, solver keys are read; the
 *                setup below mirrors examples/turbulence/sst_flat_plate.cpp)
 *   restart.out  a p=1 restart state of that mesh (e.g. sst_diag/G60f.out); for order != 1 it is
 *                L2-transferred (state_transfer) to the order-p space
 *   order        polynomial order (default: mesh.order of the config)
 *   reps         repetitions of the cheap kernels (default 5)
 *   ptc_steps    > 0: also run that many PTC steps from the restart (solver keys of the config;
 *                the .ptc sidecar of the restart sets the CFL / scales) and report s/step
 *
 * Reported (wall time, Kokkos default host space, threads = OMP_NUM_THREADS):
 *   (a) one residual evaluation (SSTCoupledSolver::compute_rhs) and its split: prepare_residual
 *       (BR2 lifts), volume, interior faces, boundary faces, residual-View allocation; closure
 *       point evaluation (channel_point_data) and wall distance per point;
 *   (b) one coloured FD Jacobian (assemble_colored_fd_jacobian, as the PTC path calls it), its
 *       colour count and residual evaluations;
 *   (c) per-DOF FD feasibility (choose_feasible_eps with problem.fd_element_feasibility);
 *   (d) assembled CRS SpMV (Tpetra apply of diag(s) - J) and a classical Gram-Schmidt
 *       orthogonalisation step against 50 vectors (GMRES iteration costs);
 *   (e) restart write (sst_io::write_state) as the per-step I/O proxy;
 *   (f) optional end-to-end PTC steps. Block-ILU compute/apply live inside
 *       pseudo_transient_newton.cpp (anonymous namespace): their split comes from a
 *       DGFEM_ENABLE_PROFILING build of this benchmark (timer report printed after (f)).
 */

#include <BelosLinearProblem.hpp>
#include <BelosPseudoBlockGmresSolMgr.hpp>
#include <BelosTpetraAdapter.hpp>
#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/flat_plate_diagnostics.hpp>
#include <dgfem/diagnostics/sst_steady_state_io.hpp>
#include <dgfem/diagnostics/state_transfer.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/profiling.hpp>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/time_integration/colored_fd_jacobian.hpp>
#include <dgfem/time_integration/newton_integrator_detail.hpp>
#include <dgfem/turbulence/sst_boundary.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/utils/yaml_config.hpp>
#include <filesystem>

#include <algorithm>
#include <chrono>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include <gmsh.h>

using namespace dgfem;

namespace {

constexpr double kXMin = -0.33333;
constexpr double kXLeadingEdge = 0.0;
constexpr double kXMax = 2.0;
constexpr double kYMax = 1.0;

struct MeshParameters {
    int nx_upstream = 8;
    int nx_plate = 28;
    int ny = 25;
    double x_growth_plate = 1.15;
    double first_dy = 5.4e-6;
};

/** Same mesh as sst_flat_plate.cpp's make_flat_plate_mesh. */
std::shared_ptr<DGMesh> make_flat_plate_mesh(const MeshParameters& m) {
    using flat_plate::geometric_first_cell;
    using flat_plate::geometric_ratio_for_first_cell;
    const double first_dx =
        geometric_first_cell(kXMax - kXLeadingEdge, m.nx_plate, m.x_growth_plate);
    const double x_growth_upstream =
        geometric_ratio_for_first_cell(kXLeadingEdge - kXMin, m.nx_upstream, first_dx);
    const double y_growth = geometric_ratio_for_first_cell(kYMax, m.ny, m.first_dy);
    std::vector<std::string> models;
    gmsh::model::list(models);
    if (!models.empty()) {
        gmsh::clear();
    }
    gmsh::model::add("sst_flat_plate");
    namespace geo = gmsh::model::geo;
    const int p1 = geo::addPoint(kXMin, 0.0, 0.0);
    const int p2 = geo::addPoint(kXLeadingEdge, 0.0, 0.0);
    const int p3 = geo::addPoint(kXMax, 0.0, 0.0);
    const int p4 = geo::addPoint(kXMax, kYMax, 0.0);
    const int p5 = geo::addPoint(kXLeadingEdge, kYMax, 0.0);
    const int p6 = geo::addPoint(kXMin, kYMax, 0.0);
    const int bottom_up = geo::addLine(p1, p2);
    const int bottom_plate = geo::addLine(p2, p3);
    const int top_up = geo::addLine(p6, p5);
    const int top_plate = geo::addLine(p5, p4);
    const int left = geo::addLine(p1, p6);
    const int middle = geo::addLine(p2, p5);
    const int right = geo::addLine(p3, p4);
    const int loop_up = geo::addCurveLoop({bottom_up, middle, -top_up, -left});
    const int loop_plate = geo::addCurveLoop({bottom_plate, right, -top_plate, -middle});
    const int surface_up = geo::addPlaneSurface({loop_up});
    const int surface_plate = geo::addPlaneSurface({loop_plate});
    const double up_coefficient = 1.0 / x_growth_upstream;
    geo::mesh::setTransfiniteCurve(bottom_up, m.nx_upstream + 1, "Progression", up_coefficient);
    geo::mesh::setTransfiniteCurve(top_up, m.nx_upstream + 1, "Progression", up_coefficient);
    geo::mesh::setTransfiniteCurve(bottom_plate, m.nx_plate + 1, "Progression", m.x_growth_plate);
    geo::mesh::setTransfiniteCurve(top_plate, m.nx_plate + 1, "Progression", m.x_growth_plate);
    for (const int vertical : {left, middle, right}) {
        geo::mesh::setTransfiniteCurve(vertical, m.ny + 1, "Progression", y_growth);
    }
    geo::mesh::setTransfiniteSurface(surface_up, "Left", {p1, p2, p5, p6});
    geo::mesh::setTransfiniteSurface(surface_plate, "Left", {p2, p3, p4, p5});
    geo::mesh::setRecombine(2, surface_up);
    geo::mesh::setRecombine(2, surface_plate);
    geo::synchronize();
    gmsh::model::addPhysicalGroup(2, {surface_up, surface_plate}, 1);
    gmsh::model::addPhysicalGroup(1, {bottom_up}, 2);
    gmsh::model::addPhysicalGroup(1, {bottom_plate}, 3);
    gmsh::model::addPhysicalGroup(1, {right}, 4);
    gmsh::model::addPhysicalGroup(1, {top_up, top_plate}, 5);
    gmsh::model::addPhysicalGroup(1, {left}, 6);
    gmsh::model::setPhysicalName(2, 1, "Domain");
    gmsh::model::setPhysicalName(1, 2, "Symmetry");
    gmsh::model::setPhysicalName(1, 3, "Wall");
    gmsh::model::setPhysicalName(1, 4, "Right");
    gmsh::model::setPhysicalName(1, 5, "Top");
    gmsh::model::setPhysicalName(1, 6, "Left");
    geo::synchronize();
    gmsh::option::setNumber("Mesh.RecombineAll", 1);
    gmsh::model::mesh::generate(2);
    return MeshCreator::create_dg_mesh_from_gmsh();
}

double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
        .count();
}

/** Best-of-reps and mean wall time of f() in seconds. */
struct Timing {
    double best = 0.0;
    double mean = 0.0;
};
Timing time_it(int reps, const std::function<void()>& f) {
    Timing t{1e300, 0.0};
    for (int r = 0; r < reps; ++r) {
        const double t0 = now();
        f();
        const double dt = now() - t0;
        t.best = std::min(t.best, dt);
        t.mean += dt / reps;
    }
    return t;
}

void row(const char* name, const Timing& t, double n, const char* per) {
    std::printf("  %-40s best %10.3f ms  mean %10.3f ms  %10.1f ns/%s\n", name, 1e3 * t.best,
                1e3 * t.mean, 1e9 * t.best / n, per);
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    if (argc < 3) {
        std::cerr << "usage: sst_flat_plate_bench <config.yaml> <restart.out> [order] [reps] "
                     "[ptc_steps]\n";
        return 2;
    }
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    const config::YamlConfig config(argv[1]);
    const std::string restart = argv[2];
    const int order = argc > 3 ? std::stoi(argv[3]) : config.get<int>("mesh", "order", 1);
    const int reps = argc > 4 ? std::stoi(argv[4]) : 5;
    const int ptc_steps = argc > 5 ? std::stoi(argv[5]) : 0;

    // --- physics / mesh / boundaries / operator: as sst_flat_plate.cpp ---
    const double gamma = config.get<double>("physics", "gamma", 1.4);
    const double mach = config.require<double>("physics", "mach");
    const double re = config.require<double>("physics", "reynolds_per_length");
    const double rho_inf = 1.0;
    const double u_inf = mach;
    const double p_inf = 1.0 / gamma;
    const double mu = rho_inf * u_inf / re;
    const double k_inf = config.get<double>("physics", "k_inf_over_a2", 9.0e-9);
    const double omega_inf = config.get<double>("physics", "omega_inf_mu_over_rho_a2", 1.0e-6) / mu;
    const double omega_ref = config.get<double>("physics", "omega_ref", 1.0);
    const double delta_d1_plus = config.get<double>("physics", "delta_d1_plus", 0.1);
    const double wall_omega_x_min = config.get<double>("physics", "wall_omega_x_min", 0.01);
    MeshParameters mp;
    mp.nx_upstream = config.require<int>("mesh", "nx_upstream");
    mp.nx_plate = config.require<int>("mesh", "nx_plate");
    mp.ny = config.require<int>("mesh", "ny");
    mp.x_growth_plate = config.require<double>("mesh", "x_growth_plate");
    mp.first_dy = flat_plate::first_cell_height_for_y_plus(
        config.require<double>("mesh", "target_first_y_plus"), re, 0.0027);

    long long step0 = 0;
    sst_io::ModalState state = sst_io::read_state(restart, &step0);
    std::shared_ptr<DGMesh> source_mesh;
    if (order != 1) {
        source_mesh = make_flat_plate_mesh(mp);
        source_mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1),
                                         SSTStateLayout::N_VARIABLES);
        gmsh::clear();
    }
    auto mesh = make_flat_plate_mesh(mp);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                              SSTStateLayout::N_VARIABLES);
    if (source_mesh) {
        state = state_transfer::transfer_state(*source_mesh, state, *mesh);
        source_mesh.reset();
    }
    if (static_cast<int>(state.size()) != mesh->get_n_elements()) {
        throw std::runtime_error("restart element count does not match the mesh");
    }

    const Vec4 freestream{rho_inf, u_inf, 0.0, p_inf};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, freestream);
    std::shared_ptr<BoundaryConditionEuler> inflow = far_field;
    if (config.get<std::string>("bc", "inflow", "farfield") == "total") {
        inflow = make_subsonic_inflow_total_bc(
            freestream_total_inflow_data(rho_inf, p_inf, mach, gamma));
    }
    std::shared_ptr<BoundaryConditionEuler> top = far_field;
    if (config.get<std::string>("bc", "top", "farfield") == "riemann") {
        top = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD_RIEMANN, freestream);
    }
    mesh->set_boundary_condition_euler("Left", inflow);
    mesh->set_boundary_condition_euler("Top", top);
    mesh->set_boundary_condition_euler(
        "Right", std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, freestream));
    mesh->set_boundary_condition_euler(
        "Symmetry", std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, freestream));
    mesh->set_boundary_condition_euler(
        "Wall", std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         Vec4{rho_inf, 0.0, 0.0, p_inf}));
    const auto wall_distance = make_wall_distance_field(mesh);
    const double nu_wall = mu / rho_inf;
    const auto omega_wall = [=](const Vec2& x) {
        const double x_eff = std::max(x[0], wall_omega_x_min);
        const double u_tau = u_inf * std::sqrt(0.5 * flat_plate::cf_correlation(re * x_eff));
        return sst_wall_omega(nu_wall, sst_wall_first_distance(nu_wall, u_tau, delta_d1_plus));
    };
    SSTBoundaryProvider boundaries = [mesh, omega_wall, k_inf, omega_inf](int e, int f) {
        const std::string tag = mesh->get_face_boundary_tag(e, f);
        SSTTurbulenceBoundaryData data;
        const auto k_free = [k_inf](const Vec2&) { return k_inf; };
        const auto omega_free = [omega_inf](const Vec2&) { return omega_inf; };
        if (tag == "Wall") {
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = omega_wall;
        } else if (tag == "Left" || tag == "Top") {
            data.k_value = k_free;
            data.omega_value = omega_free;
        } else {
            data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [](const Vec2&) { return 0.0; };
            data.k_advective_inflow = k_free;
            data.omega_advective_inflow = omega_free;
        }
        return data;
    };
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        gamma, mu, config.get<double>("physics", "prandtl", 0.72),
        config.get<double>("physics", "turbulent_prandtl", 0.9),
        config.get<double>("physics", "penalty_prefactor", 5.0), wall_distance,
        std::move(boundaries), config.get<double>("physics", "turbulent_flux_scale", 1.0),
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA,
        omega_ref, 0.0);
    op->set_model(SSTFrozenMeanModel(SSTProductionForm::VORTICITY,
                                     config.get<std::string>("sst", "realizability", "on") == "on"
                                         ? SSTRealizabilityLimiter::ON
                                         : SSTRealizabilityLimiter::OFF));
    op->set_model_velocity_gradient(parse_sst_model_velocity_gradient(
        config.get<std::string>("sst", "model_velocity_gradient", "lifted")));
    op->set_cross_diffusion_gradient(parse_sst_cross_diffusion_gradient(
        config.get<std::string>("sst", "cross_diffusion_gradient", "broken")));
    op->set_k_clip_smoothing(config.get<double>("sst", "k_clip_smoothing", 0.0));
    op->set_switch_smoothing(config.get<double>("sst", "switch_smoothing", 0.0));
    SSTCoupledSolver solver(mesh, op);

    const int n_elem = mesh->get_n_elements();
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const int n_vars = SSTStateLayout::N_VARIABLES;
    const int n_dofs = n_elem * n_basis * n_vars;
    const int n_vq = static_cast<int>(space->get_volume_quad()->weights.extent(0));
    const int n_fq = static_cast<int>(space->get_face_quad()->weights.extent(0));
    const auto& interior_faces = mesh->get_interior_faces();
    const auto& boundary_faces = mesh->get_boundary_faces();
    const int n_if = static_cast<int>(interior_faces.size());
    const int n_bf = static_cast<int>(boundary_faces.size());
    std::printf("sst_flat_plate_bench: order=%d elements=%d n_basis=%d dofs=%d interior_faces=%d "
                "boundary_faces=%d threads=%d reps=%d restart=%s\n",
                order, n_elem, n_basis, n_dofs, n_if, n_bf,
                Kokkos::DefaultHostExecutionSpace().concurrency(), reps, restart.c_str());

    // ---------------- (a) residual evaluation ----------------
    std::printf("(a) residual evaluation\n");
    SSTCoupledSolver::State rhs = solver.compute_rhs(state);  // warm-up (caches, scratch)
    const Timing t_rhs = time_it(reps, [&] { rhs = solver.compute_rhs(state); });
    row("compute_rhs (full, M^-1 R)", t_rhs, n_elem, "elem");
    const Timing t_prep = time_it(reps, [&] { op->prepare_residual(state, *mesh); });
    row("  prepare_residual (BR2 lifts)", t_prep, n_elem, "elem");
    op->reserve_thread_scratch(n_basis, n_vq);
    std::vector<DView2> out(n_elem);
    const Timing t_alloc = time_it(reps, [&] {
        for (DView2& v : out) {
            v = DView2("dg_residual", n_basis, n_vars);
        }
    });
    row("  residual View allocation", t_alloc, n_elem, "elem");
    const Timing t_vol = time_it(reps, [&] {
        Kokkos::parallel_for("bench_volume", n_elem, [&](const int e) {
            op->volume_residual_into(e, state[e], mesh->get_element_data(e), space, out[e]);
        });
    });
    row("  volume", t_vol, n_elem, "elem");
    std::vector<DView2> fL(n_if), fR(n_if), fB(n_bf);
    for (int i = 0; i < n_if; ++i) {
        fL[i] = DView2("fL", n_basis, n_vars);
        fR[i] = DView2("fR", n_basis, n_vars);
    }
    for (int i = 0; i < n_bf; ++i) {
        fB[i] = DView2("fB", n_basis, n_vars);
    }
    const Timing t_if = time_it(reps, [&] {
        Kokkos::parallel_for("bench_interior", n_if, [&](const int i) {
            const auto& f = interior_faces[i];
            op->interior_face_residual_into(f.elem_L, f.elem_R, state[f.elem_L], state[f.elem_R],
                                            mesh->get_element_face_data(f.elem_L, f.face_L),
                                            mesh->get_element_face_data(f.elem_R, f.face_R), space,
                                            f.permutation, fL[i], fR[i]);
        });
    });
    row("  interior faces", t_if, n_if, "face");
    const Timing t_bf = time_it(reps, [&] {
        Kokkos::parallel_for("bench_boundary", n_bf, [&](const int i) {
            const int e = boundary_faces[i].first;
            const int f = boundary_faces[i].second;
            op->boundary_face_residual_into(e, f, state[e], mesh->get_element_face_data(e, f),
                                            mesh->get_boundary_condition_euler(e, f), space, fB[i]);
        });
    });
    row("  boundary faces", t_bf, n_bf, "face");
    {
        // Closure: one full SST point evaluation (interpolation, gradients, closure) per volume
        // quadrature point, serial; wall distance per point (std::function, brute force).
        const Timing t_cl = time_it(reps, [&] {
            double sink = 0.0;
            for (int e = 0; e < n_elem; ++e) {
                for (int q = 0; q < n_vq; ++q) {
                    sink += op->channel_point_data(e, state[e], mesh->get_element_data(e), space, q)
                                .turbulent_viscosity;
                }
            }
            if (sink == 12345.678) {
                std::puts("");
            }
        });
        row("  closure point eval (serial)", t_cl, static_cast<double>(n_elem) * n_vq, "point");
        const Timing t_wd = time_it(reps, [&] {
            double sink = 0.0;
            for (int e = 0; e < n_elem; ++e) {
                const auto& ed = mesh->get_element_data(e);
                for (int q = 0; q < n_vq; ++q) {
                    sink += wall_distance(Vec2{ed.quad_points_vol(q, 0), ed.quad_points_vol(q, 1)});
                }
            }
            if (sink == 12345.678) {
                std::puts("");
            }
        });
        row("  wall distance (serial)", t_wd, static_cast<double>(n_elem) * n_vq, "point");
        std::printf("  points per residual: volume %d, face %d (x2 sides) -> wall-distance calls "
                    "%d\n",
                    n_elem * n_vq, (n_if + n_bf) * n_fq, n_elem * n_vq + (2 * n_if + n_bf) * n_fq);
    }

    // ---------------- (b) coloured FD Jacobian ----------------
    std::printf("(b) coloured FD Jacobian\n");
    PseudoTransientProblem problem = solver.make_pseudo_transient_problem();
    const ElementColoring coloring = make_distance2_coloring(problem.adjacency);
    ElementBlockJacobian jacobian(problem.adjacency, n_basis, n_vars);
    using namespace newton_detail;
    std::vector<double> u = flatten(state, n_basis, n_vars);
    SSTCoupledSolver::State pert_state;
    SSTCoupledSolver::State delta_scratch;
    int last_delta = -1;
    NewtonScratch scratch{pert_state, delta_scratch, last_delta};
    long long evals = 0;
    const FlatResidualFunction F = [&](const std::vector<double>& flat) {
        unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
        ++evals;
        return flatten(problem.rhs(scratch.pert_state), n_basis, n_vars);
    };
    const std::vector<double> F0 = F(u);
    PseudoTransientConfig ptc_defaults;
    FDJacobianOptions fd_options{ptc_defaults.fd_eps_rel};
    fd_options.element_step_fraction = problem.fd_element_feasibility;
    {
        // fd_variable_floor_of (pseudo_transient_newton.cpp): per-variable RMS floored.
        std::vector<double> sum(n_vars, 0.0);
        for (size_t j = 0; j < u.size(); ++j) {
            sum[j % n_vars] += u[j] * u[j];
        }
        fd_options.variable_floor.resize(n_vars);
        for (int v = 0; v < n_vars; ++v) {
            fd_options.variable_floor[v] =
                std::max(std::sqrt(sum[v] / (static_cast<double>(u.size()) / n_vars)),
                         ptc_defaults.fd_floor_min);
        }
    }
    const auto feasibility = problem.fd_feasibility ? problem.fd_feasibility : problem.max_step;
    FDJacobianStats stats;
    evals = 0;
    const int jac_reps = std::max(1, reps / 5);
    const Timing t_jac = time_it(jac_reps, [&] {
        stats = assemble_colored_fd_jacobian(u, state, F0, F, coloring, problem.adjacency,
                                             feasibility, fd_options, scratch, jacobian);
    });
    std::printf("  colours %d, residual evaluations %d per Jacobian, central corrections %d\n",
                stats.n_colors, stats.residual_evaluations, stats.central_corrections);
    row("assemble_colored_fd_jacobian", t_jac, n_dofs, "dof");
    std::printf("  -> per residual evaluation inside the Jacobian: %.3f ms (full compute_rhs "
                "%.3f ms)\n",
                1e3 * t_jac.best / stats.residual_evaluations, 1e3 * t_rhs.best);
#ifdef DGFEM_BENCH_LOCALIZED
    std::printf("  assembler evaluations so far: full %lld, localized %lld\n",
                solver.assembler().full_evaluations(), solver.assembler().localized_evaluations());
    if (std::getenv("DGFEM_BENCH_CHECK_LOCAL") != nullptr) {
        // Same Jacobian with every probe evaluated in full (compute_rhs): must match bitwise.
        ElementBlockJacobian jacobian_full(problem.adjacency, n_basis, n_vars);
        const FlatResidualFunction F_full = [&](const std::vector<double>& flat) {
            unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
            return flatten(solver.compute_rhs(scratch.pert_state), n_basis, n_vars);
        };
        const std::vector<double> F0_full = F_full(u);
        (void)assemble_colored_fd_jacobian(u, state, F0_full, F_full, coloring, problem.adjacency,
                                           feasibility, fd_options, scratch, jacobian_full);
        long long differ = 0;
        long long total = 0;
        for (int e = 0; e < n_elem; ++e) {
            for (size_t s = 0; s < jacobian.column_elements(e).size(); ++s) {
                for (int r = 0; r < jacobian.n_local(); ++r) {
                    for (int k = 0; k < jacobian.n_local(); ++k) {
                        const double a = jacobian.at(e, static_cast<int>(s), r, k);
                        const double b = jacobian_full.at(e, static_cast<int>(s), r, k);
                        ++total;
                        if (std::memcmp(&a, &b, sizeof(double)) != 0) {
                            ++differ;
                        }
                    }
                }
            }
        }
        long long f_differ = 0;
        for (size_t j = 0; j < F0.size(); ++j) {
            if (std::memcmp(&F0[j], &F0_full[j], sizeof(double)) != 0) {
                ++f_differ;
            }
        }
        std::printf("  localized vs full: Jacobian entries differing bitwise %lld / %lld, F0 "
                    "entries differing %lld\n",
                    differ, total, f_differ);
    }
#endif
    // Bit-identity fingerprint of the Jacobian (compare before/after optimisations).
    {
        double s1 = 0.0;
        double s2 = 0.0;
        for (int e = 0; e < n_elem; ++e) {
            for (size_t s = 0; s < jacobian.column_elements(e).size(); ++s) {
                for (int r = 0; r < jacobian.n_local(); ++r) {
                    for (int k = 0; k < jacobian.n_local(); ++k) {
                        const double v = jacobian.at(e, static_cast<int>(s), r, k);
                        s1 += v;
                        s2 += std::abs(v) * (1.0 + ((e + r + k) % 7));
                    }
                }
            }
        }
        double r1 = 0.0;
        for (size_t j = 0; j < F0.size(); ++j) {
            r1 += std::abs(F0[j]) * (1.0 + (j % 5));
        }
        std::printf("  fingerprint: sum(J)=%.17e wsum|J|=%.17e wsum|F0|=%.17e\n", s1, s2, r1);
        // DGFEM_BENCH_DUMP=<prefix>: raw doubles of F0 (flat rhs at the state) and of every
        // Jacobian block entry, for exact before/after comparisons.
        if (const char* dump = std::getenv("DGFEM_BENCH_DUMP")) {
            const auto write = [](const std::string& path, const std::vector<double>& v) {
                std::FILE* f = std::fopen(path.c_str(), "wb");
                if (f != nullptr) {
                    std::fwrite(v.data(), sizeof(double), v.size(), f);
                    std::fclose(f);
                }
            };
            std::vector<double> jv;
            for (int e = 0; e < n_elem; ++e) {
                for (size_t s = 0; s < jacobian.column_elements(e).size(); ++s) {
                    for (int r = 0; r < jacobian.n_local(); ++r) {
                        for (int k = 0; k < jacobian.n_local(); ++k) {
                            jv.push_back(jacobian.at(e, static_cast<int>(s), r, k));
                        }
                    }
                }
            }
            write(std::string(dump) + ".F0.bin", F0);
            write(std::string(dump) + ".J.bin", jv);
            std::printf("  dumped F0 and J to %s.{F0,J}.bin\n", dump);
        }
    }

    // ---------------- (c) FD feasibility per DOF ----------------
    std::printf("(c) FD feasibility\n");
    const Timing t_feas = time_it(1, [&] {
        double sink = 0.0;
        for (int j = 0; j < n_dofs; ++j) {
            const double eps =
                fd_options.fd_eps_rel * std::max(std::abs(u[j]), fd_options.floor(j % n_vars));
            sink += choose_feasible_eps(state, n_elem, n_basis, n_vars, j, eps, feasibility,
                                        scratch, fd_options.element_step_fraction)
                        .eps_fwd;
        }
        if (sink == 12345.678) {
            std::puts("");
        }
    });
    row("choose_feasible_eps, all DOFs", t_feas, n_dofs, "dof");

    // ---------------- (d) GMRES matvec / orthogonalisation ----------------
    std::printf("(d) GMRES kernels\n");
    auto A = jacobian.make_crs_pattern();
    const std::vector<double> shift(n_dofs, 1.0e3);
    const Timing t_fill = time_it(reps, [&] { jacobian.fill_shifted_negative(*A, shift); });
    row("fill_shifted_negative (CRS copy)", t_fill, n_dofs, "dof");
    {
        // Check A = diag(shift) - J entry by entry against the blocks (bitwise).
        long long bad = 0;
        const auto col_map = A->getColMap();
        typename TpetraCrsMatrix::nonconst_local_inds_host_view_type cols(
            "cols", A->getLocalMaxNumRowEntries());
        typename TpetraCrsMatrix::nonconst_values_host_view_type vals(
            "vals", A->getLocalMaxNumRowEntries());
        const int n_local = jacobian.n_local();
        for (int rowi = 0; rowi < n_dofs; ++rowi) {
            size_t count = 0;
            A->getLocalRowCopy(rowi, cols, vals, count);
            const int e = rowi / n_local;
            const int r = rowi % n_local;
            for (size_t p = 0; p < count; ++p) {
                const long long g = col_map->getGlobalElement(cols(p));
                const int c = static_cast<int>(g / n_local);
                const int k = static_cast<int>(g % n_local);
                double expect = -jacobian.at(e, jacobian.slot(e, c), r, k);
                if (c == e && k == r) {
                    expect += shift[rowi];
                }
                if (std::memcmp(&expect, &vals(p), sizeof(double)) != 0) {
                    ++bad;
                }
            }
        }
        std::printf("  fill check: %lld entries differ from -J + shift\n", bad);
    }
    TpetraMultiVector x(A->getDomainMap(), 1);
    TpetraMultiVector y(A->getRangeMap(), 1);
    x.randomize();
    const Timing t_spmv = time_it(reps * 10, [&] { A->apply(x, y); });
    row("CRS SpMV (Tpetra apply)", t_spmv, static_cast<double>(A->getLocalNumEntries()), "nnz");
#ifdef DGFEM_BENCH_LOCALIZED
    {
        std::vector<double> xb(n_dofs);
        std::vector<double> yb(n_dofs);
        {
            const auto xv = x.getLocalViewHost(Tpetra::Access::ReadOnly);
            for (int j = 0; j < n_dofs; ++j) {
                xb[j] = xv(j, 0);
            }
        }
        const Timing t_bsr = time_it(
            reps * 10, [&] { jacobian.apply_shifted_negative(xb.data(), yb.data(), shift); });
        row("block SpMV (apply_shifted_negative)", t_bsr,
            static_cast<double>(A->getLocalNumEntries()), "nnz");
        A->apply(x, y);
        const auto yv = y.getLocalViewHost(Tpetra::Access::ReadOnly);
        double max_diff = 0.0;
        double max_y = 0.0;
        for (int j = 0; j < n_dofs; ++j) {
            max_diff = std::max(max_diff, std::abs(yv(j, 0) - yb[j]));
            max_y = std::max(max_y, std::abs(yv(j, 0)));
        }
        std::printf("  block vs CRS SpMV: max |dy| / max |y| = %.3e\n", max_diff / max_y);
    }
#endif
    std::printf("  nnz %zu (%.1f per row)\n", static_cast<size_t>(A->getLocalNumEntries()),
                static_cast<double>(A->getLocalNumEntries()) / n_dofs);
    {
        constexpr int kBasis = 50;
        TpetraMultiVector V(A->getDomainMap(), kBasis);
        V.randomize();
        TpetraMultiVector w(A->getDomainMap(), 1);
        w.randomize();
        Teuchos::Array<double> dots(kBasis);
        const Timing t_gs = time_it(reps * 4, [&] {
            // Classical Gram-Schmidt step against kBasis vectors (dots + one update each).
            for (int j = 0; j < kBasis; ++j) {
                dots[j] = V.getVector(j)->dot(*w.getVector(0));
            }
            for (int j = 0; j < kBasis; ++j) {
                w.update(-1e-3 * dots[j], *V.getVector(j), 1.0);
            }
        });
        row("Gram-Schmidt step vs 50 vectors", t_gs, static_cast<double>(n_dofs) * kBasis,
            "dof*vec");
    }

    {
        // Belos PseudoBlockGmres (as the PTC GMRES path, no preconditioner): 100 iterations in
        // one cycle (Num Blocks 200), per orthogonalisation option. Measures SpMV + Arnoldi.
        using LinearProblem = Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        using SolverManager =
            Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        auto rhs_mv = Teuchos::rcp(new TpetraMultiVector(A->getRangeMap(), 1));
        rhs_mv->randomize();
        for (const char* ortho : {"DEFAULT", "ICGS", "DGKS", "IMGS"}) {
            auto sol_mv = Teuchos::rcp(new TpetraMultiVector(A->getDomainMap(), 1));
            int iterations = 0;
            const Timing t_gmres = time_it(1, [&] {
                sol_mv->putScalar(0.0);
                auto lp = Teuchos::rcp(new LinearProblem(
                    Teuchos::rcp_implicit_cast<const TpetraOperator>(A), sol_mv, rhs_mv));
                lp->setProblem();
                auto params = Teuchos::rcp(new Teuchos::ParameterList());
                params->set("Maximum Iterations", 100);
                params->set("Num Blocks", 200);
                params->set("Convergence Tolerance", 1.0e-30);
                if (std::string(ortho) != "DEFAULT") {
                    params->set("Orthogonalization", std::string(ortho));
                }
                SolverManager manager(lp, params);
                (void)manager.solve();
                iterations = manager.getNumIters();
            });
            std::printf("  Belos GMRES %-7s %3d its: %8.3f ms total, %7.3f ms/iteration\n", ortho,
                        iterations, 1e3 * t_gmres.best,
                        1e3 * t_gmres.best / std::max(1, iterations));
        }
    }

    // ---------------- (e) I/O ----------------
    std::printf("(e) I/O\n");
    const std::string io_path =
        (std::filesystem::temp_directory_path() / "sst_flat_plate_bench_state.out").string();
    const Timing t_io = time_it(reps, [&] { sst_io::write_state(io_path, state, 0); });
    row("restart write (sst_io::write_state)", t_io, n_elem, "elem");
    std::filesystem::remove(io_path);

    // ---------------- (f) end-to-end PTC steps ----------------
    if (ptc_steps > 0) {
        std::printf("(f) end-to-end PTC, %d steps\n", ptc_steps);
        PseudoTransientConfig ptc;
        ptc.cfl_initial = config.get<double>("solver", "ptc_cfl0", 1.0);
        ptc.cfl_growth_max = config.get<double>("solver", "ptc_cfl_growth_max", ptc.cfl_growth_max);
        ptc.max_steps = ptc_steps;
        ptc.slow_growth_tolerance = config.get<double>("solver", "ptc_slow_growth_tolerance", 0.0);
        ptc.slow_growth_factor = config.get<double>("solver", "ptc_slow_growth_factor", 1.2);
        ptc.fd_variable_floor = config.get<bool>("solver", "ptc_fd_variable_floor", true);
        ptc.criterion.relative_tol = config.get<double>("solver", "ptc_rel_tol", 1.0e-10);
        ptc.max_residual_growth =
            config.get<double>("solver", "ptc_max_residual_growth", ptc.max_residual_growth);
        ptc.verbose = true;
        ptc.linear_solver = PTCLinearSolver::GMRES_BLOCK_ILU;
        ptc.gmres_tol = config.get<double>("solver", "ptc_gmres_tol", ptc.gmres_tol);
        ptc.gmres_max_iters = config.get<int>("solver", "ptc_gmres_max_iters", ptc.gmres_max_iters);
        ptc.gmres_restart = config.get<int>("solver", "ptc_gmres_restart", ptc.gmres_restart);
        ptc.block_ilu_ordering =
            config.get<std::string>("solver", "ptc_block_ilu_ordering", "natural") == "mdf"
                ? PTCBlockIluOrdering::MDF
                : PTCBlockIluOrdering::NATURAL;
        if (std::filesystem::exists(restart + ".ptc") && order == 1) {
            const sst_io::PTCContinuation previous = sst_io::read_continuation(restart + ".ptc");
            ptc.cfl_initial = previous.next_cfl;
            ptc.initial_trust = previous.trust;
            ptc.criterion.equation_scales = previous.equation_scales;
            ptc.criterion.preset_reference = previous.reference;
        }
        const double t0 = now();
        const PseudoTransientResult result =
            PseudoTransientNewtonSolver(ptc).solve(solver.make_pseudo_transient_problem(), state);
        const double dt = now() - t0;
        std::printf("  steps %d, residual evaluations %lld, linear iterations %lld, %.3f s total, "
                    "%.3f s/step\n",
                    result.steps, result.residual_evaluations, result.linear_iterations, dt,
                    dt / std::max(1, result.steps));
#ifdef DGFEM_ENABLE_PROFILING
        profiling::report(std::cout);
#endif
    }
    gmsh::finalize();
    return 0;
}
