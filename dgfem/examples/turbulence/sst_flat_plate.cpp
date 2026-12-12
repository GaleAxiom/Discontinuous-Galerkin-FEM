/**
 * @file sst_flat_plate.cpp
 * @brief NASA TMR 2D zero-pressure-gradient turbulent flat plate with k-omega SST-Vm (steady PTC).
 *
 * Case (https://tmbwg.github.io/turbmodels/flatplate.html): M_inf = 0.2, Re = 5e6 per unit
 * length, T_inf = 540 R, gamma = 1.4, Pr = 0.72, Pr_t = 0.9. Domain [-0.33333, 2] x [0, 1]; the
 * plate (no-slip, adiabatic) is 0 <= x <= 2 on y = 0, upstream of it (x < 0, y = 0) a symmetry
 * plane. Model: SST-Vm (production mu_t Omega^2, SSTProductionForm::VORTICITY), rho*log(omega)
 * variable, lifted model velocity gradient (default), realizability limiter ON.
 *
 * Non-dimensionalisation: rho_inf = 1, a_inf = 1, R = 1 (p = rho T), L = 1, so U_inf = M_inf,
 * p_inf = T_inf = 1/gamma, mu_inf = rho_inf U_inf L / Re (constant viscosity: no Sutherland law;
 * at M = 0.2 the adiabatic-wall temperature rise is ~0.8 %). TMR freestream turbulence:
 * k_inf = 9e-9 a_inf^2, omega_inf = 1e-6 rho_inf a_inf^2/mu_inf (mu_t/mu = 0.009).
 *
 * Boundaries (gmsh tags):
 *  - Left (x = -0.333) and Top (y = 1): FAR_FIELD, ghost = free-stream primitive state through the
 *    interface flux; Dirichlet k_inf, omega_inf (also the advective inflow data).
 *    bc.inflow: farfield (default, as above) | total = TMR inflow on Left: SUBSONIC_INFLOW_TOTAL
 *    with the free stream's isentropic totals p0/p_inf = (1 + 0.2 M^2)^3.5 = 1.02828,
 *    T0/T_inf = 1 + 0.2 M^2 = 1.008 at M = 0.2, flow along +x, one characteristic from the
 *    interior (TMR flat-plate BC figure). The k, omega data are unchanged.
 *    bc.top: farfield (default, as above) | riemann = TMR "farfield Riemann" on Top:
 *    FAR_FIELD_RIEMANN (free-stream data, boundary state from the normal Riemann invariants;
 *    far_field_riemann_primitive). The k, omega data are unchanged.
 *  - Right (x = 2): OUTFLOW, static back-pressure p_inf; zero-gradient (Neumann 0) k, omega with
 *    free-stream advective inflow data in case of local backflow.
 *  - Symmetry (y = 0, x < 0): SLIP_WALL; zero-gradient k, omega (free-stream inflow data).
 *  - Wall (y = 0, x >= 0): NO_SLIP_WALL, adiabatic; k = 0 and the D6 wall omega
 *    omega_w(x) = 60 nu/(beta1 Delta_d1^2), Delta_d1 = 0.1 nu/u_tau(x), with
 *    u_tau(x) = U_inf sqrt(cf(x)/2) from the turbulent correlation cf = 0.0592 Re_x^-0.2 at
 *    max(x, physics.wall_omega_x_min) (fixed data, independent of the mesh and the solution; a
 *    factor-2 error in u_tau moves cf by < 0.15 %, see sst_boundary.hpp). nu = mu_inf/rho_inf
 *    (the adiabatic-wall density differs by < 1 %).
 * The wall distance is measured to the plate only (NO_SLIP_WALL faces).
 *
 * Mesh: two structured transfinite quad blocks (upstream [-0.333, 0] and plate [0, 2]), clustered
 * geometrically toward the leading edge (plate ratio mesh.x_growth_plate; the upstream ratio is
 * solved so the two cells at x = 0 match) and toward y = 0 (first cell from
 * mesh.target_first_y_plus at x = 1 with cf = 0.0027).
 *
 * Usage: sst_flat_plate [config.yaml] [output_dir]
 *
 * Solver: solver.method ptc (PseudoTransientNewtonSolver; options as in sst_channel) or implicit
 * (fixed-dt advance_implicit). Restart: solver.restart_in / solver.restart_out (+ .ptc data).
 * Periodic restart: solver.restart_every N (> 0; PTC, needs restart_out) also writes
 * restart_out (+ .ptc) every N accepted steps (written to <file>.tmp, then renamed; same content
 * as the end-of-run write, so a restart from it continues like one from the final file);
 * 0 (default) = off.
 * Mesh/order sequencing: solver.sequence_from (a restart_out state of a run on another mesh
 * and/or order, described by the top-level sequence_mesh section with the mesh keys order,
 * nx_upstream, nx_plate, ny, x_growth_plate, target_first_y_plus) L2-projects that state onto
 * this mesh/order (state_transfer.hpp) and starts PTC from it with a fresh CFL (ptc_cfl0) and
 * fresh equation scales/reference (the source .ptc sidecar is NOT used); global steps restart at
 * 0 and output.dir must not hold a previous live/history.csv. Ignored when restart_in is set.
 * Live output (PTC), flushed after every accepted step and at step 0: <out>/live/history.csv
 * (residuals, CFL, cf(0.97), cf(1.90), C_D, closure counts), live/switches.csv (W14b closure
 * switch counts and flips), live/wall.csv (global_step + the wall columns, every
 * solver.live_wall_every steps). Final: wall.csv (x, cf, y+_1, Re_x per plate face),
 * profile_x0.97.csv (y, u, k, omega, mu_t/mu by element point evaluation on x = 0.97),
 * sst_flat_plate_ptc_history.csv and sst_flat_plate_summary.csv (SST variant, closure counts).
 *
 * References: TMR SST-Vm flat-plate results (cf(x = 0.97), C_D); see the config's reference block.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdint>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/flat_plate_diagnostics.hpp>
#include <dgfem/diagnostics/sst_steady_state_io.hpp>
#include <dgfem/diagnostics/state_transfer.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/reference/mapping.hpp>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/turbulence/sst_boundary.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/utils/yaml_config.hpp>
#include <filesystem>

#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gmsh.h>

using namespace dgfem;

namespace {

constexpr double kXMin = -0.33333;
constexpr double kXLeadingEdge = 0.0;
constexpr double kXMax = 2.0;
constexpr double kYMax = 1.0;

/** Free-stream state in the a_inf-based units of the file comment. */
struct Freestream {
    double gamma = 1.4;
    double rho = 1.0;
    double u = 0.2;
    double p = 1.0 / 1.4;
    double mu = 0.2 / 5.0e6;
    double k = 9.0e-9;
    double omega = 25.0;
    double re = 5.0e6;
};

struct MeshParameters {
    int nx_upstream = 8;
    int nx_plate = 28;
    int ny = 25;
    double x_growth_plate = 1.15;
    double first_dy = 5.4e-6;
    // Derived, reported in the summary.
    double x_growth_upstream = 1.0;
    double y_growth = 1.0;
    double first_dx = 0.0;
};

/**
 * Two-block transfinite quad mesh, tags Symmetry / Wall / Right / Top / Left. All horizontal
 * curves run left -> right and all vertical curves bottom -> top with identical progression on
 * opposite sides (the convention of MeshCreator::setup_rectangular_geometry), so the grid lines
 * are straight and every element is an axis-aligned rectangle.
 */
std::shared_ptr<DGMesh> make_flat_plate_mesh(MeshParameters& m) {
    using flat_plate::geometric_first_cell;
    using flat_plate::geometric_ratio_for_first_cell;
    m.first_dx = geometric_first_cell(kXMax - kXLeadingEdge, m.nx_plate, m.x_growth_plate);
    // Upstream cells shrink toward x = 0 and match the first plate cell there; a gmsh progression
    // runs along the curve (left -> right), so its coefficient is the inverse growth ratio.
    m.x_growth_upstream =
        geometric_ratio_for_first_cell(kXLeadingEdge - kXMin, m.nx_upstream, m.first_dx);
    m.y_growth = geometric_ratio_for_first_cell(kYMax, m.ny, m.first_dy);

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
    const int bottom_up = geo::addLine(p1, p2);     // Symmetry
    const int bottom_plate = geo::addLine(p2, p3);  // Wall
    const int top_up = geo::addLine(p6, p5);        // Top (left -> right)
    const int top_plate = geo::addLine(p5, p4);     // Top (left -> right)
    const int left = geo::addLine(p1, p6);          // Left (bottom -> top)
    const int middle = geo::addLine(p2, p5);        // interior (bottom -> top)
    const int right = geo::addLine(p3, p4);         // Right (bottom -> top)
    const int loop_up = geo::addCurveLoop({bottom_up, middle, -top_up, -left});
    const int loop_plate = geo::addCurveLoop({bottom_plate, right, -top_plate, -middle});
    const int surface_up = geo::addPlaneSurface({loop_up});
    const int surface_plate = geo::addPlaneSurface({loop_plate});

    const double up_coefficient = 1.0 / m.x_growth_upstream;
    geo::mesh::setTransfiniteCurve(bottom_up, m.nx_upstream + 1, "Progression", up_coefficient);
    geo::mesh::setTransfiniteCurve(top_up, m.nx_upstream + 1, "Progression", up_coefficient);
    geo::mesh::setTransfiniteCurve(bottom_plate, m.nx_plate + 1, "Progression", m.x_growth_plate);
    geo::mesh::setTransfiniteCurve(top_plate, m.nx_plate + 1, "Progression", m.x_growth_plate);
    for (const int vertical : {left, middle, right}) {
        geo::mesh::setTransfiniteCurve(vertical, m.ny + 1, "Progression", m.y_growth);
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

// TODO: share with sst_channel (W15 common header) -- generalised copy of project_reference:
// L2 projection of a pointwise conserved U6 state into the element's DG space.
DView2 project_state(
    const std::shared_ptr<DGMesh>& mesh, int elem_id,
    const std::function<std::array<double, SSTStateLayout::N_VARIABLES>(const Vec2&)>& values_at) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& element = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    constexpr int n_vars = SSTStateLayout::N_VARIABLES;
    std::vector<double> mass(n_basis * n_basis, 0.0);
    std::vector<double> rhs(n_basis * n_vars, 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
        const auto values = values_at(row2(element.quad_points_vol, q));
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int variable = 0; variable < n_vars; ++variable) {
                rhs[i * n_vars + variable] += w * phi(q, i) * values[variable];
            }
        }
    }
    for (int column = 0; column < n_basis; ++column) {
        for (int row = column + 1; row < n_basis; ++row) {
            const double factor = mass[row * n_basis + column] / mass[column * n_basis + column];
            for (int j = column; j < n_basis; ++j) {
                mass[row * n_basis + j] -= factor * mass[column * n_basis + j];
            }
            for (int variable = 0; variable < n_vars; ++variable) {
                rhs[row * n_vars + variable] -= factor * rhs[column * n_vars + variable];
            }
        }
    }
    DView2 coefficients("sst_flat_plate_initial", n_basis, n_vars);
    for (int row = n_basis - 1; row >= 0; --row) {
        for (int variable = 0; variable < n_vars; ++variable) {
            double value = rhs[row * n_vars + variable];
            for (int j = row + 1; j < n_basis; ++j) {
                value -= mass[row * n_basis + j] * coefficients(j, variable);
            }
            coefficients(row, variable) = value / mass[row * n_basis + row];
        }
    }
    return coefficients;
}

// TODO: share with sst_channel (W15 common header)
double rhs_inf(const SSTCoupledSolver::State& rhs) {
    double norm = 0.0;
    for (const auto& element : rhs) {
        for (std::size_t i = 0; i < element.extent(0); ++i) {
            for (std::size_t variable = 0; variable < element.extent(1); ++variable) {
                norm = std::max(norm, std::abs(element(i, variable)));
            }
        }
    }
    return norm;
}

/** Wall faces of the plate: centre x, length, cf, first-cell y+ and Re_x. */
struct WallRow {
    double x = 0.0;
    double length = 0.0;
    double cf = 0.0;
    double y_plus_1 = 0.0;
    double re_x = 0.0;
    double cf_viscous_only = 0.0;  // old viscous-only cf (no convective wall flux), debug only
};

std::vector<WallRow> wall_rows(const SSTCoupledSolver::State& state,
                               const std::shared_ptr<DGMesh>& mesh,
                               const std::shared_ptr<SSTCoupledResidualOperator>& op,
                               const Freestream& inf) {
    std::vector<WallRow> rows;
    const double q_inf = 0.5 * inf.rho * inf.u * inf.u;
    const auto space = mesh->get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Wall") {
            continue;
        }
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto diagnostic = op->compute_wall_momentum_flux_diagnostic(
            face.elem_L, state[face.elem_L], face_data,
            mesh->get_boundary_condition_euler(face.elem_L, face.face_L), space);
        // Same sign convention as sst_channel's bottom wall: tau_w = -(x-momentum flux).
        const double tau_w = -diagnostic.total();
        double x_sum = 0.0;
        const int n_face_q = static_cast<int>(face_data.quad_points.extent(0));
        for (int q = 0; q < n_face_q; ++q) {
            x_sum += face_data.quad_points(q, 0);
        }
        // Wall density: mean density of the adjacent element; first-cell height from its vertices.
        const auto& element = mesh->get_element_data(face.elem_L);
        double density = 0.0;
        double volume = 0.0;
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
            double rho_q = 0.0;
            for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                rho_q += phi(q, i) * state[face.elem_L](i, SSTStateLayout::DENSITY);
            }
            density += w * rho_q;
            volume += w;
        }
        density /= volume;
        const DView2 vertices = mesh->get_element_vertices(face.elem_L);
        double height = 0.0;
        for (int v = 0; v < static_cast<int>(vertices.extent(0)); ++v) {
            height = std::max(height, vertices(v, 1));
        }
        WallRow row;
        row.x = x_sum / n_face_q;
        row.length = face_data.length(0, 0);
        row.cf = tau_w / q_inf;  // full applied boundary flux (viscous + Rusanov), cp excluded
        row.cf_viscous_only = -diagnostic.shear_viscous_only() / q_inf;
        const double u_tau = std::sqrt(std::abs(tau_w) / density);
        row.y_plus_1 = height * u_tau * density / op->molecular_viscosity();
        row.re_x = inf.re * row.x;
        rows.push_back(row);
    }
    std::sort(rows.begin(), rows.end(),
              [](const WallRow& a, const WallRow& b) { return a.x < b.x; });
    return rows;
}

struct WallMetrics {
    double cf_097 = 0.0;
    double cf_190 = 0.0;
    double c_d = 0.0;
};

WallMetrics wall_metrics(const std::vector<WallRow>& rows) {
    std::vector<flat_plate::WallSample> samples;
    samples.reserve(rows.size());
    for (const auto& row : rows) {
        samples.push_back({row.x, row.length, row.cf});
    }
    return {flat_plate::interpolate_cf(samples, 0.97), flat_plate::interpolate_cf(samples, 1.90),
            flat_plate::drag_coefficient(samples)};
}

void write_wall_rows(std::ostream& out, bool header, const std::string& prefix_name,
                     long long prefix_value, const std::vector<WallRow>& rows) {
    if (header) {
        out << (prefix_name.empty() ? std::string() : prefix_name + ",")
            << "x,cf,y_plus_1,re_x,cf_viscous_only\n";
    }
    out << std::setprecision(12);
    for (const auto& row : rows) {
        if (!prefix_name.empty()) {
            out << prefix_value << ',';
        }
        out << row.x << ',' << row.cf << ',' << row.y_plus_1 << ',' << row.re_x << ','
            << row.cf_viscous_only << '\n';
    }
}

/**
 * Profile on x = x_station by element point evaluation: every element whose x-range contains the
 * station is sampled at n_per_element points (Gauss-Lobatto-like, end points included) in its
 * y-range; reference coordinates by GeometricMapping::find_reference_coords. mu_t/mu is the
 * unlimited rho k/(omega mu) (the SST a1 limiter needs the velocity gradient, not evaluated here).
 */
void write_profile(const std::string& path, double x_station, int n_per_element,
                   const SSTCoupledSolver::State& state, const std::shared_ptr<DGMesh>& mesh,
                   double omega_ref, double mu) {
    struct Point {
        double y, u, k, omega, mu_t_over_mu;
    };
    std::vector<Point> points;
    const auto space = mesh->get_dg_space();
    const auto mapping = space->get_mapping();
    const auto basis = space->get_basis();
    for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
        const DView2 vertices = mesh->get_element_vertices(element_id);
        double xmin = std::numeric_limits<double>::max();
        double xmax = std::numeric_limits<double>::lowest();
        double ymin = std::numeric_limits<double>::max();
        double ymax = std::numeric_limits<double>::lowest();
        for (int v = 0; v < static_cast<int>(vertices.extent(0)); ++v) {
            xmin = std::min(xmin, vertices(v, 0));
            xmax = std::max(xmax, vertices(v, 0));
            ymin = std::min(ymin, vertices(v, 1));
            ymax = std::max(ymax, vertices(v, 1));
        }
        if (x_station < xmin || x_station >= xmax) {
            continue;
        }
        for (int s = 0; s < n_per_element; ++s) {
            const double t = n_per_element > 1 ? static_cast<double>(s) / (n_per_element - 1) : 0.5;
            const double y = ymin + t * (ymax - ymin);
            const auto xi = mapping->find_reference_coords(vertices, Vec2{x_station, y});
            if (!xi) {
                continue;
            }
            const DView1 values = basis->evaluate(*xi);
            std::array<double, SSTStateLayout::N_VARIABLES> u_q{};
            for (int i = 0; i < static_cast<int>(values.extent(0)); ++i) {
                for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
                    u_q[variable] += values(i) * state[element_id](i, variable);
                }
            }
            const double rho = u_q[SSTStateLayout::DENSITY];
            const double k = u_q[4] / rho;
            const double omega = omega_ref * std::exp(u_q[5] / rho);
            points.push_back({y, u_q[SSTStateLayout::MOMENTUM_X] / rho, k, omega,
                              rho * std::max(k, 0.0) / (omega * mu)});
        }
    }
    std::sort(points.begin(), points.end(),
              [](const Point& a, const Point& b) { return a.y < b.y; });
    std::ofstream out(path);
    out << "# x = " << x_station << "; mu_t_over_mu = rho max(k,0)/(omega mu) (SST limiter off)\n"
        << "y,u,k,omega,mu_t_over_mu\n"
        << std::setprecision(12);
    for (const auto& point : points) {
        out << point.y << ',' << point.u << ',' << point.k << ',' << point.omega << ','
            << point.mu_t_over_mu << '\n';
    }
}

constexpr const char* kPtcHistoryHeader =
    "step,cfl,step_fraction,rejections,local_limited,jacobian_refreshed,segment_wall_s,"
    "mass_weighted_scaled_l2,max_relative,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_k,"
    "r_rho_log_omega,rhs_inf,cf_x0.97,cf_x1.90,c_d,k_clipped_solver,realizability_clipped_solver,"
    "negative_k_points,min_k";

void write_ptc_history_row(std::ostream& out, long long global_step, const PseudoTransientStep& row,
                           double rhs_max, const WallMetrics& wall, long long k_clipped,
                           long long realizability_clipped, int negative_k_points, double min_k) {
    out << global_step << ',' << row.cfl << ',' << row.step_fraction << ',' << row.rejections << ','
        << row.locally_limited_elements << ',' << (row.jacobian_refreshed ? 1 : 0) << ','
        << row.wall_seconds << ',' << row.residual.scaled_l2 << ',' << row.residual.max_relative;
    for (double value : row.residual.per_equation) {
        out << ',' << value;
    }
    out << ',' << rhs_max << ',' << wall.cf_097 << ',' << wall.cf_190 << ',' << wall.c_d << ','
        << k_clipped << ',' << realizability_clipped << ',' << negative_k_points << ',' << min_k
        << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        const config::YamlConfig config(config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/sst_flat_plate_config.yaml"));
        const std::string output_dir =
            argc > 2 ? argv[2] : config.require<std::string>("output", "dir");
        std::filesystem::create_directories(output_dir);

        // --- physics (a_inf-based units, see the file comment) ---
        Freestream inf;
        inf.gamma = config.get<double>("physics", "gamma", 1.4);
        const double mach = config.require<double>("physics", "mach");
        inf.re = config.require<double>("physics", "reynolds_per_length");
        inf.rho = 1.0;
        inf.u = mach;
        inf.p = 1.0 / inf.gamma;
        inf.mu = inf.rho * inf.u / inf.re;
        inf.k = config.get<double>("physics", "k_inf_over_a2", 9.0e-9);
        inf.omega = config.get<double>("physics", "omega_inf_mu_over_rho_a2", 1.0e-6) / inf.mu;
        const double prandtl = config.get<double>("physics", "prandtl", 0.72);
        const double turbulent_prandtl = config.get<double>("physics", "turbulent_prandtl", 0.9);
        const double penalty = config.get<double>("physics", "penalty_prefactor", 5.0);
        const double omega_ref = config.get<double>("physics", "omega_ref", 1.0);
        const double delta_d1_plus = config.get<double>("physics", "delta_d1_plus", 0.1);
        const double wall_omega_x_min = config.get<double>("physics", "wall_omega_x_min", 0.01);
        if (!(mach > 0.0) || !(inf.re > 0.0) || !(wall_omega_x_min > 0.0)) {
            throw std::invalid_argument("physics.mach, reynolds_per_length, wall_omega_x_min > 0");
        }

        // --- mesh ---
        MeshParameters mesh_parameters;
        mesh_parameters.nx_upstream = config.require<int>("mesh", "nx_upstream");
        mesh_parameters.nx_plate = config.require<int>("mesh", "nx_plate");
        mesh_parameters.ny = config.require<int>("mesh", "ny");
        mesh_parameters.x_growth_plate = config.require<double>("mesh", "x_growth_plate");
        const double target_first_y_plus = config.require<double>("mesh", "target_first_y_plus");
        // Wall units at x = 1 from cf = 0.0027 (TMR SST level), see flat_plate_diagnostics.hpp.
        mesh_parameters.first_dy =
            flat_plate::first_cell_height_for_y_plus(target_first_y_plus, inf.re, 0.0027);
        const int order = config.get<int>("mesh", "order", 2);

        // --- optional mesh/order sequencing source (built first: gmsh keeps the target model) ---
        const std::string restart_in = config.get<std::string>("solver", "restart_in", "");
        const std::string sequence_from = config.get<std::string>("solver", "sequence_from", "");
        const bool sequencing = !sequence_from.empty() && restart_in.empty();
        if (!sequence_from.empty() && !restart_in.empty()) {
            std::cout << "solver.sequence_from ignored: solver.restart_in is set\n";
        }
        std::shared_ptr<DGMesh> source_mesh;
        if (sequencing) {
            if (std::filesystem::exists(std::filesystem::path(output_dir) / "live" /
                                        "history.csv")) {
                throw std::runtime_error("sequencing restarts the step count at 0: output.dir " +
                                         output_dir + " must not hold a previous live/history.csv");
            }
            MeshParameters source_parameters;
            source_parameters.nx_upstream = config.require<int>("sequence_mesh", "nx_upstream");
            source_parameters.nx_plate = config.require<int>("sequence_mesh", "nx_plate");
            source_parameters.ny = config.require<int>("sequence_mesh", "ny");
            source_parameters.x_growth_plate =
                config.require<double>("sequence_mesh", "x_growth_plate");
            source_parameters.first_dy = flat_plate::first_cell_height_for_y_plus(
                config.require<double>("sequence_mesh", "target_first_y_plus"), inf.re, 0.0027);
            const int source_order = config.require<int>("sequence_mesh", "order");
            gmsh::clear();
            source_mesh = make_flat_plate_mesh(source_parameters);
            source_mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", source_order),
                                             SSTStateLayout::N_VARIABLES);
            std::cout << "sequencing source mesh: elements=" << source_mesh->get_n_elements()
                      << " order=" << source_order << " state=" << sequence_from << "\n";
        }
        gmsh::clear();
        auto mesh = make_flat_plate_mesh(mesh_parameters);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                                  SSTStateLayout::N_VARIABLES);
        std::cout << "flat-plate mesh: elements=" << mesh->get_n_elements()
                  << " first_dx=" << mesh_parameters.first_dx
                  << " x_growth_upstream=" << mesh_parameters.x_growth_upstream
                  << " first_dy=" << mesh_parameters.first_dy
                  << " y_growth=" << mesh_parameters.y_growth << "\n";

        // --- mean-flow boundaries (primitive {rho, u, v, p}) ---
        const Vec4 freestream_primitive{inf.rho, inf.u, 0.0, inf.p};
        auto far_field =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, freestream_primitive);
        // bc.inflow (Left): farfield (default, free-stream FAR_FIELD ghost) | total (TMR p0/T0).
        const std::string inflow_kind = config.get<std::string>("bc", "inflow", "farfield");
        std::shared_ptr<BoundaryConditionEuler> inflow;
        if (inflow_kind == "farfield") {
            inflow = far_field;
            std::cout << "inflow: farfield (free-stream ghost)\n";
        } else if (inflow_kind == "total") {
            const SubsonicInflowTotalData total =
                freestream_total_inflow_data(inf.rho, inf.p, mach, inf.gamma);
            inflow = make_subsonic_inflow_total_bc(total);
            std::cout << "inflow: total p0/p_inf=" << total.total_pressure / inf.p
                      << " T0/T_inf=" << total.total_temperature / (inf.p / inf.rho) << "\n";
        } else {
            throw std::invalid_argument("bc.inflow must be farfield or total, got " + inflow_kind);
        }
        auto outflow =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, freestream_primitive);
        auto symmetry =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, freestream_primitive);
        auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                             Vec4{inf.rho, 0.0, 0.0, inf.p});
        mesh->set_boundary_condition_euler("Left", inflow);
        // bc.top (Top, y = 1): farfield (default, free-stream FAR_FIELD ghost) | riemann
        // (TMR "farfield Riemann": FAR_FIELD_RIEMANN, characteristic state from the normal
        // Riemann invariants, conditions.hpp).
        const std::string top_kind = config.get<std::string>("bc", "top", "farfield");
        std::shared_ptr<BoundaryConditionEuler> top;
        if (top_kind == "farfield") {
            top = far_field;
            std::cout << "top: farfield (free-stream ghost)\n";
        } else if (top_kind == "riemann") {
            top = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD_RIEMANN,
                                                           freestream_primitive);
            std::cout << "top: riemann (characteristic far field)\n";
        } else {
            throw std::invalid_argument("bc.top must be farfield or riemann, got " + top_kind);
        }
        mesh->set_boundary_condition_euler("Top", top);
        mesh->set_boundary_condition_euler("Right", outflow);
        mesh->set_boundary_condition_euler("Symmetry", symmetry);
        mesh->set_boundary_condition_euler("Wall", wall);  // adiabatic: no isothermal target
        const auto wall_distance = make_wall_distance_field(mesh);  // NO_SLIP_WALL = plate only

        // --- turbulence boundaries ---
        const double nu_wall = inf.mu / inf.rho;
        const auto omega_wall = [=](const Vec2& x) {
            const double x_eff = std::max(x[0], wall_omega_x_min);
            const double u_tau =
                inf.u * std::sqrt(0.5 * flat_plate::cf_correlation(inf.re * x_eff));
            return sst_wall_omega(nu_wall, sst_wall_first_distance(nu_wall, u_tau, delta_d1_plus));
        };
        const double k_inf = inf.k;
        const double omega_inf = inf.omega;
        SSTBoundaryProvider turbulence_boundaries = [mesh, omega_wall, k_inf,
                                                     omega_inf](int elem_id, int face_id) {
            const std::string tag = mesh->get_face_boundary_tag(elem_id, face_id);
            SSTTurbulenceBoundaryData data;
            const auto k_free = [k_inf](const Vec2&) { return k_inf; };
            const auto omega_free = [omega_inf](const Vec2&) { return omega_inf; };
            if (tag == "Wall") {
                data.k_value = [](const Vec2&) { return 0.0; };
                data.omega_value = omega_wall;
            } else if (tag == "Left" || tag == "Top") {
                // Same k_inf, omega_inf inflow data for both bc.inflow options.
                data.k_value = k_free;
                data.omega_value = omega_free;
            } else if (tag == "Right" || tag == "Symmetry") {
                data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
                data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
                data.k_value = [](const Vec2&) { return 0.0; };
                data.omega_value = [](const Vec2&) { return 0.0; };
                data.k_advective_inflow = k_free;
                data.omega_advective_inflow = omega_free;
            } else {
                throw std::runtime_error("unexpected SST boundary face on the flat plate: " + tag);
            }
            return data;
        };
        auto op = std::make_shared<SSTCoupledResidualOperator>(
            inf.gamma, inf.mu, prandtl, turbulent_prandtl, penalty, wall_distance,
            std::move(turbulence_boundaries),
            // physics.turbulent_flux_scale: 1 = RANS (default); 0 = laminar mean flow (mu_t removed
            // from the momentum/energy fluxes; k/omega still transported, one-way coupled) for the
            // Blasius verification of the mean-flow discretisation and boundary conditions.
            config.get<double>("physics", "turbulent_flux_scale", 1.0),
            SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA,
            omega_ref, 0.0);
        // SST-Vm: production mu_t Omega^2 (TMR SST-Vm), realizability limiter ON (default).
        {
            // sst.realizability: on (default, spec L4) | off -- diagnostic switch.
            const std::string realiz = config.get<std::string>("sst", "realizability", "on");
            if (realiz != "on" && realiz != "off") {
                throw std::invalid_argument("sst.realizability must be on|off");
            }
            op->set_model(SSTFrozenMeanModel(SSTProductionForm::VORTICITY,
                                             realiz == "on" ? SSTRealizabilityLimiter::ON
                                                            : SSTRealizabilityLimiter::OFF));
        }
        if (op->model().production_form() != SSTProductionForm::VORTICITY) {
            throw std::logic_error("sst_flat_plate must run SST-Vm");
        }
        op->set_model_velocity_gradient(parse_sst_model_velocity_gradient(
            config.get<std::string>("sst", "model_velocity_gradient", "lifted")));
        // sst.cross_diffusion_gradient (W47/W48): broken (default, bit-identical) | lifted |
        // lifted_consistent (W48: + grad k_bar and zero-normal-gradient Neumann faces) -- CD_kw in
        // F1/arg1 and in the (1 - F1) source from the lifted grad k, grad ln(omega) (Bassi,
        // Crivellini, Rebay & Savini 2005, Comput. Fluids 34; see SSTCrossDiffusionGradient).
        op->set_cross_diffusion_gradient(parse_sst_cross_diffusion_gradient(
            config.get<std::string>("sst", "cross_diffusion_gradient", "broken")));
        op->set_k_clip_smoothing(config.get<double>("sst", "k_clip_smoothing", 0.0));
        {
            // sst.negative_k (W52): clip (default, D7 k_bar, bit-identical) | sa_neg_style
            // (Allmaras, Johnson & Spalart 2012 rules transferred to k: raw-k destruction, C^1
            // k_plus elsewhere; see SSTNegativeK). sst.k_delta: ABSOLUTE blend width in k units
            // (k/a_inf^2 here), default 1e-3 k_inf; results should be insensitive to it (check with
            // a k_delta sweep). Only read for sa_neg_style; sst.k_clip_smoothing is ignored then.
            const SSTNegativeK negative_k =
                parse_sst_negative_k(config.get<std::string>("sst", "negative_k", "clip"));
            warn_k_clip_smoothing_ignored(negative_k,
                                          config.get<double>("sst", "k_clip_smoothing", 0.0));
            if (negative_k == SSTNegativeK::SA_NEG_STYLE) {
                SSTFrozenMeanModel model = op->model();
                model.set_negative_k(negative_k,
                                     config.get<double>("sst", "k_delta", 1.0e-3 * inf.k));
                op->set_model(model);
                std::cout << "sst.negative_k=sa_neg_style k_delta=" << model.k_delta()
                          << " (k_inf=" << inf.k << ")\n";
            }
        }
        op->set_switch_smoothing(config.get<double>("sst", "switch_smoothing", 0.0));
        {
            // sst.limited_state: off (default, sst.realizability decides) | on (W40, Bassi et al.
            // 2005 limited state: forces the realizability limiter ON; every closure term uses
            // k_bar and omega_r = omega_ref exp(smax(log_omega, log_omega_r0))). The smooth-max
            // width sst.limited_state_smoothing is in ln-omega units; 0 = exact max (then "on" is
            // identical to sst.realizability: on). Only read when on, so "off" is bit-identical.
            const std::string limited = config.get<std::string>("sst", "limited_state", "off");
            if (limited != "on" && limited != "off") {
                throw std::invalid_argument("sst.limited_state must be on|off");
            }
            if (limited == "on") {
                SSTFrozenMeanModel model = op->model();
                model.set_realizability(SSTRealizabilityLimiter::ON);
                model.set_limited_state_smoothing(
                    config.get<double>("sst", "limited_state_smoothing", 0.1));
                op->set_model(model);
            }
        }
        {
            const double omega_floor = config.get<double>("sst", "omega_floor", 0.0);
            const double omega_floor_smoothing =
                config.get<double>("sst", "omega_floor_smoothing", 0.5);
            if (!is_finite_strict(omega_floor) || omega_floor != 0.0 ||
                !is_finite_strict(omega_floor_smoothing) || omega_floor_smoothing < 0.0) {
                SSTFrozenMeanModel model = op->model();
                model.set_omega_floor(omega_floor, omega_floor_smoothing);
                op->set_model(model);
                if (model.omega_floor() > 0.0) {
                    std::cout << "sst.omega_floor=" << model.omega_floor()
                              << " smoothing=" << model.omega_floor_smoothing()
                              << " (exact above omega="
                              << model.omega_floor() * std::exp(model.omega_floor_smoothing())
                              << ", omega_inf=" << inf.omega << ")\n";
                }
            }
        }
        SSTCoupledSolver solver(mesh, op);

        // --- initial state: free stream, optional linear no-slip ramp, or restart ---
        const std::string method = config.get<std::string>("solver", "method", "ptc");
        if (method != "implicit" && method != "ptc") {
            throw std::invalid_argument("solver.method must be implicit or ptc");
        }
        const std::string restart_out = config.get<std::string>("solver", "restart_out", "");
        const int restart_every = config.get<int>("solver", "restart_every", 0);
        if (restart_every < 0 || (restart_every > 0 && (restart_out.empty() || method != "ptc"))) {
            throw std::invalid_argument(
                "solver.restart_every must be >= 0 and needs solver.restart_out and method ptc");
        }
        const double ramp_height = config.get<double>("initial", "wall_ramp_height", 0.0);
        SSTCoupledSolver::State state;
        long long step_offset = 0;
        if (!restart_in.empty()) {
            state = sst_io::read_state(restart_in, &step_offset);
            if (static_cast<int>(state.size()) != mesh->get_n_elements()) {
                throw std::runtime_error("restart_in element count does not match the mesh");
            }
        } else if (sequencing) {
            long long source_step = 0;
            const sst_io::ModalState source_state = sst_io::read_state(sequence_from, &source_step);
            if (static_cast<int>(source_state.size()) != source_mesh->get_n_elements() ||
                static_cast<int>(source_state[0].extent(0)) !=
                    source_mesh->get_dg_space()->get_n_dofs()) {
                throw std::runtime_error("sequence_from state does not match sequence_mesh");
            }
            const auto t_transfer = std::chrono::steady_clock::now();
            state = state_transfer::transfer_state(*source_mesh, source_state, *mesh);
            std::cout << "sequenced from " << sequence_from << " (source step " << source_step
                      << ") in "
                      << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                                       t_transfer)
                             .count()
                      << " s; fresh PTC start, global step 0\n";
            source_mesh.reset();
        } else {
            const auto initial = [&](const Vec2& x) {
                double u = inf.u;
                if (ramp_height > 0.0 && x[0] >= kXLeadingEdge) {
                    u *= std::min(1.0, x[1] / ramp_height);
                }
                const double rho_e = inf.p / (inf.gamma - 1.0) + 0.5 * inf.rho * u * u;
                return std::array<double, SSTStateLayout::N_VARIABLES>{
                    inf.rho, inf.rho * u,     0.0,
                    rho_e,   inf.rho * inf.k, inf.rho * std::log(inf.omega / omega_ref)};
            };
            state.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
            for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
                state.push_back(project_state(mesh, element_id, initial));
            }
        }
        const double initial_rhs = rhs_inf(solver.compute_rhs(state));

        int completed = 0;
        bool converged = false;
        std::string ptc_status = "n/a";
        sst_io::PTCContinuation continuation;
        continuation.step = step_offset;
        SSTModelActivationCounts diagnostic{};  // diagnostic (non-solver) model evaluations
        const auto t_start = std::chrono::steady_clock::now();
        if (method == "implicit") {
            const int max_steps = config.get<int>("solver", "max_steps", 4);
            std::vector<double> dts(static_cast<std::size_t>(mesh->get_n_elements()),
                                    config.get<double>("solver", "dt", 1.0e-3));
            ImplicitEulerNewtonConfig newton;
            newton.max_newton_iters = config.get<int>("solver", "max_newton_iters", 12);
            newton.newton_tol_rel = config.get<double>("solver", "newton_tol_rel", 1.0e-5);
            for (; completed < max_steps; ++completed) {
                state = solver.advance_implicit(state, dts, newton);
            }
        } else {
            PseudoTransientConfig ptc;
            ptc.cfl_initial = config.get<double>("solver", "ptc_cfl0", 1.0);
            ptc.cfl_growth_max =
                config.get<double>("solver", "ptc_cfl_growth_max", ptc.cfl_growth_max);
            ptc.max_steps = config.get<int>("solver", "ptc_max_steps", 50);
            ptc.slow_growth_tolerance =
                config.get<double>("solver", "ptc_slow_growth_tolerance", 0.0);
            ptc.slow_growth_factor = config.get<double>("solver", "ptc_slow_growth_factor", 1.2);
            // Default true is an intended bug fix (W33): with the floor 1, the FD probe of
            // rho k ~ 1e-8 was ~100 % of the value (inaccurate Jacobian columns).
            ptc.fd_variable_floor = config.get<bool>("solver", "ptc_fd_variable_floor", true);
            ptc.fd_floor_min = config.get<double>("solver", "ptc_fd_floor_min", ptc.fd_floor_min);
            ptc.fd_element_local_floor =
                config.get<bool>("solver", "ptc_fd_element_local_floor", true);
            ptc.criterion.relative_tol = config.get<double>("solver", "ptc_rel_tol", 1.0e-10);
            ptc.jacobian_max_age = config.get<int>("solver", "ptc_jacobian_max_age", 1);
            ptc.jacobian_reuse_max_cfl =
                config.get<double>("solver", "ptc_jacobian_reuse_max_cfl", 0.0);
            ptc.time_limit_seconds = config.get<double>("solver", "ptc_time_limit", 0.0);
            ptc.max_residual_growth =
                config.get<double>("solver", "ptc_max_residual_growth", ptc.max_residual_growth);
            ptc.verbose = config.get<bool>("solver", "ptc_verbose", true);
            // W32b constrained PTC + line search (off by default); ptc_limited_variables is a
            // comma-separated list of variable indices (empty = all), YamlConfig has no lists.
            ptc.constrained = config.get<bool>("solver", "ptc_constrained", false);
            ptc.max_relative_change =
                config.get<double>("solver", "ptc_max_relative_change", ptc.max_relative_change);
            ptc.line_search_max_halvings = config.get<int>("solver", "ptc_line_search_max_halvings",
                                                           ptc.line_search_max_halvings);
            {
                const std::string list =
                    config.get<std::string>("solver", "ptc_limited_variables", "");
                size_t pos = 0;
                while (pos < list.size()) {
                    const size_t comma = std::min(list.find(',', pos), list.size());
                    const std::string item = list.substr(pos, comma - pos);
                    if (item.find_first_not_of(" \t") != std::string::npos) {
                        ptc.limited_variables.push_back(std::stoi(item));
                    }
                    pos = comma + 1;
                }
            }
            {
                // Linear solver of the PTC step: klu (Amesos2 KLU2, default) | gmres_ilu (Belos
                // GMRES + Ifpack2 RILUK, level ptc_iluk_level) | gmres_block_ilu (Belos GMRES +
                // element-block ILU(0)) | gmres_line (Belos GMRES + line-implicit block Jacobi,
                // ptc_line_coupling_ratio) | jfnk (matrix-free GMRES, lagged coloured-FD
                // preconditioner, ptc_jfnk_* keys). The gmres_* options share ptc_gmres_*.
                const std::string linear =
                    config.get<std::string>("solver", "ptc_linear_solver", "jfnk");
                if (linear == "klu") {
                    ptc.linear_solver = PTCLinearSolver::KLU2;
                } else if (linear == "gmres_ilu") {
                    ptc.linear_solver = PTCLinearSolver::GMRES_ILU;
                } else if (linear == "gmres_block_ilu") {
                    ptc.linear_solver = PTCLinearSolver::GMRES_BLOCK_ILU;
                } else if (linear == "gmres_line") {
                    ptc.linear_solver = PTCLinearSolver::GMRES_LINE;
                } else if (linear == "jfnk") {
                    ptc.linear_solver = PTCLinearSolver::JFNK;
                } else {
                    throw std::invalid_argument("solver.ptc_linear_solver must be klu | gmres_ilu "
                                                "| gmres_block_ilu | gmres_line | jfnk");
                }
                ptc.iluk_level = config.get<int>("solver", "ptc_iluk_level", ptc.iluk_level);
                ptc.gmres_tol = config.get<double>("solver", "ptc_gmres_tol", ptc.gmres_tol);
                ptc.gmres_max_iters =
                    config.get<int>("solver", "ptc_gmres_max_iters", ptc.gmres_max_iters);
                ptc.gmres_restart =
                    config.get<int>("solver", "ptc_gmres_restart", ptc.gmres_restart);
                // GMRES_BLOCK_ILU operator from the element blocks (not bitwise; default off).
                ptc.gmres_block_operator = config.get<bool>("solver", "ptc_gmres_block_operator",
                                                            ptc.gmres_block_operator);
                ptc.gmres_ortho =
                    config.get<std::string>("solver", "ptc_gmres_ortho", ptc.gmres_ortho);
                ptc.gmres_adaptive_tol =
                    config.get<bool>("solver", "ptc_gmres_adaptive_tol", ptc.gmres_adaptive_tol);
                ptc.gmres_ew_eta_max =
                    config.get<double>("solver", "ptc_gmres_ew_eta_max", ptc.gmres_ew_eta_max);
                ptc.gmres_ew_gamma =
                    config.get<double>("solver", "ptc_gmres_ew_gamma", ptc.gmres_ew_gamma);
                ptc.gmres_ew_alpha =
                    config.get<double>("solver", "ptc_gmres_ew_alpha", ptc.gmres_ew_alpha);
                ptc.gmres_ew_min_tol =
                    config.get<double>("solver", "ptc_gmres_ew_min_tol", ptc.gmres_ew_min_tol);
                ptc.line_coupling_ratio = config.get<double>("solver", "ptc_line_coupling_ratio",
                                                             ptc.line_coupling_ratio);
                ptc.jfnk_precond_age =
                    config.get<int>("solver", "ptc_jfnk_precond_age", ptc.jfnk_precond_age);
                ptc.jfnk_tol = config.get<double>("solver", "ptc_jfnk_tol", ptc.jfnk_tol);
                ptc.jfnk_max_iters =
                    config.get<int>("solver", "ptc_jfnk_max_iters", ptc.jfnk_max_iters);
                ptc.jfnk_refresh_iters =
                    config.get<int>("solver", "ptc_jfnk_refresh_iters", ptc.jfnk_refresh_iters);
                // Factorisation of the lagged JFNK preconditioner (same coloured-FD Jacobian):
                // klu (default) | block_ilu (element-block ILU(0)) | line (line block Jacobi,
                // ptc_line_coupling_ratio).
                const std::string jfnk_prec =
                    config.get<std::string>("solver", "ptc_jfnk_preconditioner", "block_ilu");
                if (jfnk_prec == "klu") {
                    ptc.jfnk_preconditioner = PTCJfnkPreconditioner::KLU2;
                } else if (jfnk_prec == "block_ilu") {
                    ptc.jfnk_preconditioner = PTCJfnkPreconditioner::BLOCK_ILU;
                } else if (jfnk_prec == "line") {
                    ptc.jfnk_preconditioner = PTCJfnkPreconditioner::LINE;
                } else {
                    throw std::invalid_argument(
                        "solver.ptc_jfnk_preconditioner must be klu | block_ilu | line");
                }
                const std::string ilu_order =
                    config.get<std::string>("solver", "ptc_block_ilu_ordering", "natural");
                if (ilu_order == "natural") {
                    ptc.block_ilu_ordering = PTCBlockIluOrdering::NATURAL;
                } else if (ilu_order == "mdf") {
                    ptc.block_ilu_ordering = PTCBlockIluOrdering::MDF;
                } else {
                    throw std::invalid_argument(
                        "solver.ptc_block_ilu_ordering must be natural | mdf");
                }
                ptc.block_ilu_reorder_age = config.get<int>("solver", "ptc_block_ilu_reorder_age",
                                                            ptc.block_ilu_reorder_age);
                ptc.block_ilu_coarse_level = config.get<int>("solver", "ptc_block_ilu_coarse_level",
                                                             ptc.block_ilu_coarse_level);
                ptc.pmg = config.get<bool>("solver", "ptc_pmg", ptc.pmg);
                ptc.pmg_pre_smooth =
                    config.get<int>("solver", "ptc_pmg_pre_smooth", ptc.pmg_pre_smooth);
                ptc.pmg_post_smooth =
                    config.get<int>("solver", "ptc_pmg_post_smooth", ptc.pmg_post_smooth);
                ptc.pmg_coarse_gmres_iters = config.get<int>("solver", "ptc_pmg_coarse_gmres_iters",
                                                             ptc.pmg_coarse_gmres_iters);
                ptc.pmg_coarse_tol =
                    config.get<double>("solver", "ptc_pmg_coarse_tol", ptc.pmg_coarse_tol);
            }
            if (!restart_in.empty() && std::filesystem::exists(restart_in + ".ptc")) {
                const sst_io::PTCContinuation previous =
                    sst_io::read_continuation(restart_in + ".ptc");
                ptc.cfl_initial = previous.next_cfl;
                ptc.initial_trust = previous.trust;
                ptc.criterion.equation_scales = previous.equation_scales;
                ptc.criterion.preset_reference = previous.reference;
            }
            PseudoTransientProblem problem = solver.make_pseudo_transient_problem();
            // physics.freeze_turbulence (diagnostic): zero the rho k / rho ln(omega) residual so k
            // and omega stay at their initial (free-stream) values; with turbulent_flux_scale 0
            // this is a purely laminar Navier-Stokes solve (Blasius verification).
            // physics.freeze_mean_flow (diagnostic): zero the rho, rho u, rho v, rho E residual so
            // only k and omega evolve on the (initial / restart) mean flow.
            if (config.get<bool>("physics", "freeze_mean_flow", false)) {
                problem.rhs_flat = {};
                problem.color_probe_jacobian = {};
                problem.rhs = [rhs = problem.rhs](const SSTCoupledSolver::State& current) {
                    auto r = rhs(current);
                    for (auto& block : r) {
                        for (int i = 0; i < static_cast<int>(block.extent(0)); ++i) {
                            for (int v = 0; v < 4; ++v) {
                                block(i, v) = 0.0;
                            }
                        }
                    }
                    return r;
                };
            }
            if (config.get<bool>("physics", "freeze_turbulence", false)) {
                problem.rhs_flat = {};
                problem.color_probe_jacobian = {};
                problem.rhs = [rhs = problem.rhs](const SSTCoupledSolver::State& current) {
                    auto r = rhs(current);
                    for (auto& block : r) {
                        for (int i = 0; i < static_cast<int>(block.extent(0)); ++i) {
                            block(i, SSTStateLayout::DENSITY_K) = 0.0;
                            block(i, SSTStateLayout::DENSITY_LOG_OMEGA) = 0.0;
                        }
                    }
                    return r;
                };
            }
            struct StepExtras {
                double rhs_inf = 0.0;
                WallMetrics wall;
                long long k_clipped = 0;
                long long realizability_clipped = 0;
                int negative_k_points = 0;
                double min_k = 0.0;
            };
            std::vector<StepExtras> extras;
            const auto& model = op->model();
            SSTModelActivationCounts last = model.activation_counts();
            const int live_wall_every = config.get<int>("solver", "live_wall_every", 1);
            const std::filesystem::path live_dir = std::filesystem::path(output_dir) / "live";
            std::filesystem::create_directories(live_dir);
            const bool live_history_new = !std::filesystem::exists(live_dir / "history.csv");
            const bool live_wall_new = !std::filesystem::exists(live_dir / "wall.csv");
            const bool live_switches_new = !std::filesystem::exists(live_dir / "switches.csv");
            std::ofstream live_history(live_dir / "history.csv", std::ios::app);
            std::ofstream live_wall(live_dir / "wall.csv", std::ios::app);
            std::ofstream live_switches(live_dir / "switches.csv", std::ios::app);
            live_history << std::setprecision(10);
            if (live_history_new) {
                live_history << "global_step," << kPtcHistoryHeader << '\n' << std::flush;
            }
            bool live_wall_header = live_wall_new;
            // W14b closure-switch diagnostics (TODO: share with sst_channel (W15 common header)).
            static const char* kSwitchNames[8] = {"kclip",   "mut_lim",   "prod_lim", "arg1_visc",
                                                  "arg1_cd", "arg2_visc", "cd_floor", "realiz"};
            if (live_switches_new) {
                live_switches << "global_step,points";
                for (const char* n : kSwitchNames) {
                    live_switches << ',' << n << "_on," << n << "_flips";
                }
                live_switches << ",mut_near1pct,prod_near1pct\n" << std::flush;
            }
            std::vector<std::uint8_t> previous_masks;
            const bool skip_step0 = !restart_in.empty() && !live_history_new;
            problem.on_accepted_record = [&](const PseudoTransientStep& record,
                                             const SSTCoupledSolver::State& s) {
                const int step = record.step;
                const long long global = step_offset + step;
                const SSTModelActivationCounts now = model.activation_counts();
                StepExtras row;
                row.rhs_inf = rhs_inf(solver.compute_rhs(s));
                const std::vector<WallRow> rows = wall_rows(s, mesh, op, inf);
                row.wall = wall_metrics(rows);
                if (live_wall_every > 0 && (step == 0 || step % live_wall_every == 0) &&
                    !(step == 0 && skip_step0)) {
                    write_wall_rows(live_wall, live_wall_header, "global_step", global, rows);
                    live_wall_header = false;
                    live_wall.flush();
                }
                {
                    op->prepare_residual(s, *mesh);
                    const auto space = mesh->get_dg_space();
                    const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
                    std::vector<std::uint8_t> masks;
                    masks.reserve(static_cast<size_t>(mesh->get_n_elements() * n_q));
                    long long mut_near = 0, prod_near = 0;
                    for (int e = 0; e < mesh->get_n_elements(); ++e) {
                        const auto& element = mesh->get_element_data(e);
                        for (int q = 0; q < n_q; ++q) {
                            const auto p = op->channel_point_data(e, s[e], element, space, q);
                            masks.push_back(p.switch_mask);
                            mut_near += std::abs(p.mu_t_limiter_ratio - 1.0) < 1e-2 ? 1 : 0;
                            prod_near += std::abs(p.production_limiter_ratio - 1.0) < 1e-2 ? 1 : 0;
                        }
                    }
                    if (!(step == 0 && skip_step0)) {
                        live_switches << global << ',' << masks.size();
                        for (int bit = 0; bit < 8; ++bit) {
                            long long on = 0, flips = 0;
                            for (size_t i = 0; i < masks.size(); ++i) {
                                const bool b = (masks[i] >> bit) & 1u;
                                on += b ? 1 : 0;
                                if (previous_masks.size() == masks.size() &&
                                    b != (((previous_masks[i] >> bit) & 1u) != 0)) {
                                    ++flips;
                                }
                            }
                            live_switches << ',' << on << ',' << flips;
                        }
                        live_switches << ',' << mut_near << ',' << prod_near << '\n' << std::flush;
                    }
                    previous_masks = std::move(masks);
                }
                const SSTModelActivationCounts after = model.activation_counts();
                diagnostic.evaluations += after.evaluations - now.evaluations;
                diagnostic.k_clipped += after.k_clipped - now.k_clipped;
                diagnostic.production_limited += after.production_limited - now.production_limited;
                diagnostic.omega_realizability_clipped +=
                    after.omega_realizability_clipped - now.omega_realizability_clipped;
                row.k_clipped = now.k_clipped - last.k_clipped;
                row.realizability_clipped =
                    now.omega_realizability_clipped - last.omega_realizability_clipped;
                const sst_io::KScan k = sst_io::scan_k(*mesh, s);
                row.negative_k_points = k.negative;
                row.min_k = k.min_k;
                if (static_cast<int>(extras.size()) != step) {
                    throw std::runtime_error("PTC step observer out of order");
                }
                extras.push_back(row);
                last = after;
                if (!(step == 0 && skip_step0)) {
                    live_history << global << ',';
                    write_ptc_history_row(live_history, global, record, row.rhs_inf, row.wall,
                                          row.k_clipped, row.realizability_clipped,
                                          row.negative_k_points, row.min_k);
                    live_history.flush();
                }
            };
            // solver.restart_every: every N accepted steps, the end-of-run restart write (same
            // writer, same continuation content), atomically overwriting restart_out.
            if (restart_every > 0) {
                problem.on_checkpoint = [&](int step, const SSTCoupledSolver::State& s,
                                            const PseudoTransientContinuation& c) {
                    if (step % restart_every != 0) {
                        return;
                    }
                    sst_io::PTCContinuation checkpoint;
                    checkpoint.step = step_offset + step;
                    checkpoint.next_cfl = c.next_cfl;
                    checkpoint.trust = c.trust;
                    checkpoint.reference = c.reference;
                    checkpoint.equation_scales = c.equation_scales;
                    sst_io::write_restart_atomic(restart_out, s, checkpoint.step, &checkpoint);
                    std::cout << "restart checkpoint " << restart_out << " (global step "
                              << checkpoint.step << ")" << std::endl;
                };
            }
            const PseudoTransientResult r = PseudoTransientNewtonSolver(ptc).solve(problem, state);
            state = r.state;
            completed = r.steps;
            ptc_status = r.stop_reason;
            converged = r.converged;
            continuation.step = step_offset + r.steps;
            continuation.next_cfl = r.next_cfl;
            continuation.trust = r.trust;
            continuation.reference = r.reference;
            continuation.equation_scales = r.equation_scales;
            const std::string history_path = output_dir + "/sst_flat_plate_ptc_history.csv";
            const bool append = !restart_in.empty() && std::filesystem::exists(history_path);
            std::ofstream history(history_path, append ? std::ios::app : std::ios::trunc);
            history << std::setprecision(10);
            if (!append) {
                history << kPtcHistoryHeader << '\n';
            }
            for (const PseudoTransientStep& row : r.history) {
                if (append && row.step == 0) {
                    continue;
                }
                const StepExtras& extra = extras.at(static_cast<std::size_t>(row.step));
                write_ptc_history_row(history, step_offset + row.step, row, extra.rhs_inf,
                                      extra.wall, extra.k_clipped, extra.realizability_clipped,
                                      extra.negative_k_points, extra.min_k);
            }
            const double seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            std::cout << "PTC status=" << r.stop_reason << " steps=" << r.steps
                      << " global_step=" << continuation.step << " wall_s=" << seconds
                      << " max_relative="
                      << (r.history.empty() ? 0.0 : r.history.back().residual.max_relative)
                      << " next_cfl=" << r.next_cfl << " rejected=" << r.rejected_steps
                      << " jacobian_refreshes=" << r.jacobian_refreshes << "\n";
        }
        if (!restart_out.empty()) {
            if (method == "implicit") {
                continuation.step = step_offset + completed;
            }
            sst_io::write_restart_atomic(restart_out, state, continuation.step,
                                         method == "ptc" ? &continuation : nullptr);
        }

        // --- final outputs (solver-only counts snapshot first: diagnostics evaluate the model) ---
        SSTModelActivationCounts solver_counts = op->model().activation_counts();
        solver_counts.evaluations -= diagnostic.evaluations;
        solver_counts.k_clipped -= diagnostic.k_clipped;
        solver_counts.production_limited -= diagnostic.production_limited;
        solver_counts.omega_realizability_clipped -= diagnostic.omega_realizability_clipped;
        const double final_rhs = rhs_inf(solver.compute_rhs(state));
        {
            // Diagnostic: per-element steady residual M^-1 R (max |coefficient| per variable)
            // at the element centroid, to locate where each equation fails to converge.
            const auto rhs = solver.compute_rhs(state);
            std::ofstream er(output_dir + "/element_residual.csv");
            er << std::setprecision(10)
               << "elem,x,y,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_k,r_rho_log_omega\n";
            const auto space = mesh->get_dg_space();
            const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
            for (int e = 0; e < mesh->get_n_elements(); ++e) {
                const auto& element = mesh->get_element_data(e);
                double xc = 0.0, yc = 0.0;
                for (int q = 0; q < n_q; ++q) {
                    xc += element.quad_points_vol(q, 0) / n_q;
                    yc += element.quad_points_vol(q, 1) / n_q;
                }
                er << e << ',' << xc << ',' << yc;
                for (int v = 0; v < static_cast<int>(rhs[e].extent(1)); ++v) {
                    double m = 0.0;
                    for (int i = 0; i < static_cast<int>(rhs[e].extent(0)); ++i) {
                        m = std::max(m, std::abs(rhs[e](i, v)));
                    }
                    er << ',' << m;
                }
                er << '\n';
            }
        }
        const std::vector<WallRow> rows = wall_rows(state, mesh, op, inf);
        const WallMetrics metrics = wall_metrics(rows);
        {
            std::ofstream wall_out(output_dir + "/wall.csv");
            write_wall_rows(wall_out, true, "", 0, rows);
        }
        {
            // Diagnostic field dump: every volume quadrature point (location, k, omega, mu_t/mu
            // and the closure switch mask; bit 0 k clipped, bit 7 realizability limited).
            op->prepare_residual(state, *mesh);
            const auto space = mesh->get_dg_space();
            const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
            std::ofstream field(output_dir + "/field_points.csv");
            field << std::setprecision(10) << "x,y,k,omega,mu_t_over_mu,switch_mask\n";
            for (int e = 0; e < mesh->get_n_elements(); ++e) {
                const auto& element = mesh->get_element_data(e);
                for (int q = 0; q < n_q; ++q) {
                    const auto p = op->channel_point_data(e, state[e], element, space, q);
                    field << element.quad_points_vol(q, 0) << ',' << element.quad_points_vol(q, 1)
                          << ',' << p.turbulent_kinetic_energy << ',' << p.omega << ','
                          << p.turbulent_viscosity / inf.mu << ','
                          << static_cast<int>(p.switch_mask) << '\n';
                }
            }
        }
        const double x_station = config.get<double>("output", "profile_x", 0.97);
        std::ostringstream profile_name;
        profile_name << output_dir << "/profile_x" << x_station << ".csv";
        write_profile(profile_name.str(), x_station,
                      config.get<int>("output", "profile_points_per_element", 5), state, mesh,
                      omega_ref, inf.mu);
        double max_y_plus_1 = 0.0;
        for (const auto& row : rows) {
            if (row.x > 0.1) {  // the leading-edge singularity is excluded from the y+ report
                max_y_plus_1 = std::max(max_y_plus_1, row.y_plus_1);
            }
        }
        const SSTModelActivationCounts total_counts = op->model().activation_counts();
        const sst_io::KScan k_scan = sst_io::scan_k(*mesh, state);
        const std::string variant = op->model().variant_name();
        {
            std::ofstream out(output_dir + "/sst_flat_plate_summary.csv");
            out << std::setprecision(12) << "# sst_variant=" << variant << " (must be SST-Vm)\n"
                << "# realizability_limiter="
                << (op->model().realizability() == SSTRealizabilityLimiter::ON ? "ON" : "OFF")
                << "\n";
            if (op->model().limited_state_smoothing() > 0.0) {
                out << "# limited_state_smoothing=" << op->model().limited_state_smoothing()
                    << " (Bassi limited state, smooth max in ln omega)\n";
            }
            out << "# counts are SOLVER-ONLY; *_total_incl_diagnostics adds the diagnostics\n"
                << "# model_evaluations=" << solver_counts.evaluations << "\n"
                << "# k_clip_activations=" << solver_counts.k_clipped << " (D7)\n"
                << "# realizability_limiter_activations="
                << solver_counts.omega_realizability_clipped << "\n"
                << "# production_limiter_activations=" << solver_counts.production_limited << "\n"
                << "# model_evaluations_total_incl_diagnostics=" << total_counts.evaluations << "\n"
                << "# k_clip_activations_total_incl_diagnostics=" << total_counts.k_clipped << "\n"
                << "# solver_method=" << method << "\n"
                << "# ptc_status=" << ptc_status << "\n"
                << "# restart_in=" << (restart_in.empty() ? "none" : restart_in)
                << " sequence_from=" << (sequencing ? sequence_from : std::string("none"))
                << " step_offset=" << step_offset << " global_step=" << step_offset + completed
                << "\n"
                << "# negative_k_closure_points=" << k_scan.negative << " of " << k_scan.points
                << " min_k=" << k_scan.min_k << "\n"
                << "# wall_omega: D6, Delta_d1+=" << delta_d1_plus
                << ", u_tau from cf=0.0592 Re_x^-0.2 at max(x," << wall_omega_x_min << ")\n";
            out << "mach,re_per_length,mu,k_inf,omega_inf,n_elements,order,nx_upstream,nx_plate,"
                   "ny,first_dx,x_growth_plate,x_growth_upstream,first_dy,y_growth,"
                   "max_y_plus_1_x_gt_0.1,initial_rhs_inf,final_rhs_inf,converged,completed_steps,"
                   "cf_x0.97,cf_x1.90,c_d\n";
            out << mach << ',' << inf.re << ',' << inf.mu << ',' << inf.k << ',' << inf.omega << ','
                << mesh->get_n_elements() << ',' << order << ',' << mesh_parameters.nx_upstream
                << ',' << mesh_parameters.nx_plate << ',' << mesh_parameters.ny << ','
                << mesh_parameters.first_dx << ',' << mesh_parameters.x_growth_plate << ','
                << mesh_parameters.x_growth_upstream << ',' << mesh_parameters.first_dy << ','
                << mesh_parameters.y_growth << ',' << max_y_plus_1 << ',' << initial_rhs << ','
                << final_rhs << ',' << (converged ? 1 : 0) << ',' << completed << ','
                << metrics.cf_097 << ',' << metrics.cf_190 << ',' << metrics.c_d << '\n';
        }
        std::cout << "SST flat plate variant=" << variant << " elements=" << mesh->get_n_elements()
                  << " steps=" << completed << " rhs_inf=" << final_rhs
                  << " cf(0.97)=" << metrics.cf_097 << " cf(1.90)=" << metrics.cf_190
                  << " C_D=" << metrics.c_d << " max y+_1(x>0.1)=" << max_y_plus_1
                  << " k_clips=" << solver_counts.k_clipped
                  << " realizability_clips=" << solver_counts.omega_realizability_clipped
                  << " converged=" << (converged ? 1 : 0) << "\n";
        if (method == "ptc" && !converged) {
            status = 2;
        }
    } catch (const std::exception& error) {
        std::cerr << "sst_flat_plate failed: " << error.what() << '\n';
        status = 1;
    }
    gmsh::finalize();
    return status;
}
