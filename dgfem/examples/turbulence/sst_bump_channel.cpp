/**
 * @file sst_bump_channel.cpp
 * @brief Steady k-omega SST solution of the NASA TMR 2D bump-in-channel (W16, implementation only).
 *
 * Case (NASA Turbulence Modeling Resource, "2D Bump-in-channel Verification Case",
 * https://tmbwg.github.io/turbmodels/bump.html):
 *   - Domain x in [-25, 26.5], y from the lower wall to y = 5.
 *   - Lower boundary: symmetry (SLIP_WALL) for -25 <= x < 0 ("UpstreamSymmetry") and
 *     1.5 < x <= 26.5 ("DownstreamSymmetry"); adiabatic no-slip wall for 0 <= x <= 1.5 ("Wall")
 *     carrying the bump y = 0.05 sin^4(pi x/0.9 - pi/3) on 0.3 <= x <= 1.2
 *     (dgfem/utils/tmr_bump_geometry.hpp). Upper boundary y = 5: symmetry ("Top", SLIP_WALL).
 *   - Inflow x = -25 ("Left"): FAR_FIELD with the freestream state, i.e. a Riemann-solver
 *     (characteristic) far field. TMR prescribes total pressure/temperature at the inflow; the
 *     far-field state is the documented substitute (differences are confined near x = -25).
 *   - Outflow x = 26.5 ("Right"): OUTFLOW with static back-pressure p_inf.
 *   - M_inf = 0.2, Re = 3e6 per unit length, gamma = 1.4, Pr = 0.72, Pr_t = 0.9.
 *
 * Nondimensionalisation (see the config header): rho_inf = 1, a_inf = 1, L = 1 (the unit grid
 * length of Re), so p_inf = 1/gamma, T_inf = p_inf/rho_inf = 1/gamma (R = 1), U_inf = M_inf and
 * mu = rho_inf U_inf L / Re (constant viscosity: the code has no Sutherland law; at M = 0.2 the
 * adiabatic-wall temperature rise is ~0.7 %, so mu varies by < 1 % in TMR's Sutherland data;
 * T_inf = 540 R is therefore recorded but only enters through Sutherland, which is not used).
 *
 * Turbulence: standard SST (exact production, SSTProductionForm default), log-omega
 * (rho ln(omega/omega_ref)), lifted model velocity gradient (sst.model_velocity_gradient).
 * Freestream (TMR SST practice): k_inf = 9e-9 a_inf^2, omega_inf = 1e-6 rho_inf a_inf^2/mu_inf.
 * Turbulence BCs: Dirichlet (k_inf, omega_inf) at the inflow; zero-gradient (Neumann 0) at the
 * outflow and the symmetry boundaries (advective inflow data = freestream there, used only if
 * the mass flux enters); wall k = 0 and the D6 wall omega (sst_wall_omega with the fixed
 * Delta_d1+ = 0.1). D6 needs u_tau: as in sst_flat_plate, the driver uses the x-dependent
 * estimate u_tau(x) = U_inf sqrt(cf(x)/2) with the turbulent flat-plate correlation
 * cf = 0.0592 Re_x^(-1/5) evaluated at max(x, physics.wall_omega_x_min) (default 0.01; the wall
 * starts at x = 0) and nu_w = mu/rho_inf -- fixed data, independent of mesh and solution. A
 * factor-2 error in u_tau moves c_f by < 0.15 % (tools/sst_channel_1d.py).
 *
 * Wall distance: the existing pointwise facility (make_wall_distance_field) -- the exact
 * Euclidean distance to the straight wall FACES of the mesh, i.e. to the polyline of the discrete
 * no-slip wall (the gmsh spline through the analytic bump is sampled at the mesh nodes). It is
 * exact for the discrete geometry and O(h^2) off the analytic bump; symmetry-plane points get
 * the distance to the wall end points (0, 0) / (1.5, 0), as in TMR.
 *
 * Mesh: five structured transfinite quad blocks (columns split at x = 0, 0.3, 1.2, 1.5), built
 * here with the gmsh API and converted with MeshCreator::create_dg_mesh_from_gmsh. Wall-normal
 * geometric clustering (first cell mesh.first_cell_height, y+ ~ 1 at x ~ 0.75 for 1e-5), uniform
 * streamwise spacing over the wall blocks, geometric stretching away from x = 0 and x = 1.5 in the
 * symmetry blocks (first cell mesh.dx_edge at the wall ends).
 *
 * Solver: PseudoTransientNewtonSolver (solver.method must be ptc; linear solver and PTC keys as in
 * sst_flat_plate, default ptc_linear_solver jfnk + ptc_jfnk_preconditioner block_ilu), restart
 * (solver.restart_in / restart_out + <file>.ptc), live output flushed after every accepted step:
 *   live/history.csv   global_step + PTC history columns + cf at x = 0.63/0.75/0.87, C_D,p, C_D,f
 *   live/switches.csv  closure switch counts/flips per accepted step (W14b)
 *   live/wall.csv      global_step + wall.csv columns, every solver.live_output_every steps
 * Wall shear: cf and y+ use the TANGENTIAL wall shear tau.t, t = (-n_y, n_x) toward +x (not the
 * x-traction, which is cos(theta) ~2.3 % low on the bump slopes); C_D,f stays the x-force.
 * Final output: sst_bump_channel_ptc_history.csv, wall.csv (per wall face: x, y, cf, cp, y+_1),
 * profiles.csv (x = 0.63, 0.75, 0.87: y, u/U_inf, k, omega, mu_t/mu), summary.csv (SST variant,
 * switch counts), bump_final.vtk.
 *
 * Usage: sst_bump_channel [config.yaml] [output_dir]
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdint>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/sst_log_omega_verification.hpp>
#include <dgfem/diagnostics/sst_steady_state_io.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/turbulence/sst_boundary.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/utils/tmr_bump_geometry.hpp>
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

constexpr std::array<double, 3> kStations{0.63, 0.75, 0.87};

struct BumpMeshParameters {
    int n_upstream = 20;
    int n_lead = 11;
    int n_bump = 32;
    int n_trail = 11;
    int n_downstream = 20;
    int n_normal = 25;
    double first_cell_height = 1.0e-5;
    double dx_edge = 0.3 / 11.0;  // = lead/trail wall dx (~ bump dx 0.9/32)
    int bump_spline_points = 101;
};

/** Five transfinite blocks; boundary tags UpstreamSymmetry, Wall, DownstreamSymmetry, Top,
 *  Left, Right. Every block's bottom and top curves run left to right with the same transfinite
 *  law, and every vertical runs bottom to top (the MeshCreator convention for identical node
 *  placement on opposite sides). */
std::shared_ptr<DGMesh> build_bump_mesh(const BumpMeshParameters& m) {
    constexpr double kXMin = -25.0;
    constexpr double kXMax = 26.5;
    constexpr double kYMax = 5.0;
    const std::array<double, 6> xs{kXMin, 0.0,  tmr_bump::kBumpStart, tmr_bump::kBumpEnd,
                                   1.5,   kXMax};
    const std::array<int, 5> nx{m.n_upstream, m.n_lead, m.n_bump, m.n_trail, m.n_downstream};
    // Geometric stretching from the wall ends outward (first cell dx_edge at x = 0 / x = 1.5).
    const double r_up = tmr_bump::geometric_ratio(xs[1] - xs[0], m.dx_edge, m.n_upstream);
    const double r_down = tmr_bump::geometric_ratio(xs[5] - xs[4], m.dx_edge, m.n_downstream);
    const double r_y = tmr_bump::geometric_ratio(kYMax, m.first_cell_height, m.n_normal);

    std::vector<std::string> models;
    gmsh::model::list(models);
    if (!models.empty()) {
        gmsh::clear();
    }
    gmsh::model::add("tmr_bump_channel");
    std::array<int, 6> bottom_points{};
    std::array<int, 6> top_points{};
    for (int i = 0; i < 6; ++i) {
        bottom_points[i] = gmsh::model::geo::addPoint(xs[i], 0.0, 0.0);
        top_points[i] = gmsh::model::geo::addPoint(xs[i], kYMax, 0.0);
    }
    std::array<int, 5> bottom{};
    std::array<int, 5> top{};
    std::array<int, 6> vertical{};
    for (int i = 0; i < 5; ++i) {
        if (i == 2) {
            std::vector<int> spline{bottom_points[2]};
            const int n = std::max(3, m.bump_spline_points);
            for (int j = 1; j < n - 1; ++j) {
                const double x = xs[2] + (xs[3] - xs[2]) * j / (n - 1.0);
                spline.push_back(gmsh::model::geo::addPoint(x, tmr_bump::bump_height(x), 0.0));
            }
            spline.push_back(bottom_points[3]);
            bottom[i] = gmsh::model::geo::addSpline(spline);
        } else {
            bottom[i] = gmsh::model::geo::addLine(bottom_points[i], bottom_points[i + 1]);
        }
        top[i] = gmsh::model::geo::addLine(top_points[i], top_points[i + 1]);
    }
    for (int i = 0; i < 6; ++i) {
        vertical[i] = gmsh::model::geo::addLine(bottom_points[i], top_points[i]);
    }
    std::vector<int> surfaces;
    for (int i = 0; i < 5; ++i) {
        const int loop =
            gmsh::model::geo::addCurveLoop({bottom[i], vertical[i + 1], -top[i], -vertical[i]});
        surfaces.push_back(gmsh::model::geo::addPlaneSurface({loop}));
    }
    for (int i = 0; i < 5; ++i) {
        // Upstream block shrinks toward x = 0 (coefficient 1/r), downstream grows from x = 1.5.
        const double coefficient = i == 0 ? 1.0 / r_up : (i == 4 ? r_down : 1.0);
        gmsh::model::geo::mesh::setTransfiniteCurve(bottom[i], nx[i] + 1, "Progression",
                                                    coefficient);
        gmsh::model::geo::mesh::setTransfiniteCurve(top[i], nx[i] + 1, "Progression", coefficient);
    }
    for (int i = 0; i < 6; ++i) {
        gmsh::model::geo::mesh::setTransfiniteCurve(vertical[i], m.n_normal + 1, "Progression",
                                                    r_y);
    }
    for (int surface : surfaces) {
        gmsh::model::geo::mesh::setTransfiniteSurface(surface);
        gmsh::model::geo::mesh::setRecombine(2, surface);
    }
    gmsh::model::geo::synchronize();
    gmsh::model::addPhysicalGroup(2, surfaces, 1);
    gmsh::model::addPhysicalGroup(1, {bottom[0]}, 2);
    gmsh::model::addPhysicalGroup(1, {bottom[1], bottom[2], bottom[3]}, 3);
    gmsh::model::addPhysicalGroup(1, {bottom[4]}, 4);
    gmsh::model::addPhysicalGroup(1, {vertical[5]}, 5);
    gmsh::model::addPhysicalGroup(1, {top[0], top[1], top[2], top[3], top[4]}, 6);
    gmsh::model::addPhysicalGroup(1, {vertical[0]}, 7);
    gmsh::model::setPhysicalName(2, 1, "Domain");
    gmsh::model::setPhysicalName(1, 2, "UpstreamSymmetry");
    gmsh::model::setPhysicalName(1, 3, "Wall");
    gmsh::model::setPhysicalName(1, 4, "DownstreamSymmetry");
    gmsh::model::setPhysicalName(1, 5, "Right");
    gmsh::model::setPhysicalName(1, 6, "Top");
    gmsh::model::setPhysicalName(1, 7, "Left");
    gmsh::model::geo::synchronize();
    gmsh::option::setNumber("Mesh.RecombineAll", 1);
    gmsh::model::mesh::generate(2);
    return MeshCreator::create_dg_mesh_from_gmsh();
}

// TODO: share with sst_channel (W15 common header)
DynVec interpolate_state(const DView2& coefficients, const DView2& phi, int q) {
    const int n_basis = static_cast<int>(coefficients.extent(0));
    const int n_variables = static_cast<int>(coefficients.extent(1));
    DynVec state(n_variables);
    for (int i = 0; i < n_basis; ++i) {
        for (int variable = 0; variable < n_variables; ++variable) {
            state[variable] += phi(q, i) * coefficients(i, variable);
        }
    }
    return state;
}

// TODO: share with sst_channel (W15 common header)
double state_pressure(const DynVec& state, double gamma) {
    const double rho = state[SSTStateLayout::DENSITY];
    const double u = state[SSTStateLayout::MOMENTUM_X] / rho;
    const double v = state[SSTStateLayout::MOMENTUM_Y] / rho;
    const double energy = state[SSTStateLayout::MEAN_TOTAL_ENERGY];
    return (gamma - 1.0) * (energy - 0.5 * rho * (u * u + v * v));
}

/** L2 projection of a constant conserved U6 state onto one element (the uniform freestream).
 *  Small dense solve, as in sst_channel's project_reference.
 *  TODO: share with sst_channel (W15 common header) */
DView2 project_constant(const std::shared_ptr<DGMesh>& mesh, int elem_id,
                        const std::array<double, SSTStateLayout::N_VARIABLES>& values) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const int n_var = SSTStateLayout::N_VARIABLES;
    const auto& element = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(n_basis * n_basis, 0.0);
    std::vector<double> rhs(n_basis * n_var, 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int v = 0; v < n_var; ++v) {
                rhs[i * n_var + v] += w * phi(q, i) * values[v];
            }
        }
    }
    for (int column = 0; column < n_basis; ++column) {
        for (int row = column + 1; row < n_basis; ++row) {
            const double factor = mass[row * n_basis + column] / mass[column * n_basis + column];
            for (int j = column; j < n_basis; ++j) {
                mass[row * n_basis + j] -= factor * mass[column * n_basis + j];
            }
            for (int v = 0; v < n_var; ++v) {
                rhs[row * n_var + v] -= factor * rhs[column * n_var + v];
            }
        }
    }
    DView2 coefficients("sst_bump_freestream", n_basis, n_var);
    for (int row = n_basis - 1; row >= 0; --row) {
        for (int v = 0; v < n_var; ++v) {
            double value = rhs[row * n_var + v];
            for (int j = row + 1; j < n_basis; ++j) {
                value -= mass[row * n_basis + j] * coefficients(j, v);
            }
            coefficients(row, v) = value / mass[row * n_basis + row];
        }
    }
    return coefficients;
}

struct Freestream {
    double rho = 1.0;
    double u = 0.2;
    double p = 1.0 / 1.4;
    double mu = 0.0;
    double k = 0.0;
    double omega = 0.0;
    [[nodiscard]] double dynamic_pressure() const { return 0.5 * rho * u * u; }
};

/** One no-slip wall face: face-averaged quantities, sorted by x in wall_data(). */
struct WallFace {
    double x = 0.0;
    double y = 0.0;
    double length = 0.0;
    double normal_x = 0.0;  // outward (fluid -> wall) element normal
    double normal_y = 0.0;
    double pressure = 0.0;
    double density = 0.0;
    double tau_x = 0.0;  // x-traction of the fluid on the wall (viscous + turbulent)
    double tau_w = 0.0;  // tangential wall shear tau.t, t = (-n_y, n_x) oriented toward +x
    double cf = 0.0;
    double cp = 0.0;
    double y_plus_1 = 0.0;
};

struct WallIntegrals {
    double cd_p = 0.0;  // int (p - p_inf) n_x ds / (q_inf L), L = 1
    double cd_f = 0.0;  // int tau_x ds / (q_inf L)
};

/**
 * Per-face wall data. tau_x = -(viscous x-momentum flux along the element's outward normal), the
 * sst_channel sign convention (positive for attached flow). The TANGENTIAL wall shear is
 * tau_w = tau.t with t = (-n_y, n_x) (n = outward, fluid -> wall, so t points toward +x): the
 * residual's wall diagnostic supplies only the x-component of the traction, so tau_w = tau_x/t_x,
 * exact when the traction is tangential (the wall-normal viscous stress 4/3 mu du_n/dn vanishes
 * with the wall divergence; O(M^2) small here). Using tau_x itself would under-read cf by the
 * factor cos(theta) (~2.3 % on the bump slopes). cf = tau_w/q_inf, cp = (p - p_inf)/q_inf with
 * the face-averaged interior trace; y+_1 = u_tau h_1/nu_w with u_tau = sqrt(|tau_w|/rho_w),
 * nu_w = mu/rho_w and h_1 = element area / face length (cell-based, p-blind). cd_f stays the
 * x-force int tau_x ds.
 */
std::vector<WallFace> wall_data(const SSTCoupledSolver::State& state,
                                const std::shared_ptr<DGMesh>& mesh,
                                const std::shared_ptr<SSTCoupledResidualOperator>& op,
                                const Freestream& fs, double gamma, WallIntegrals* integrals) {
    std::vector<WallFace> faces;
    const auto space = mesh->get_dg_space();
    const DView1& face_weights = space->get_face_quad()->weights;
    const DView1& volume_weights = space->get_volume_quad()->weights;
    const double q_inf = fs.dynamic_pressure();
    WallIntegrals sums;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Wall") {
            continue;
        }
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto diagnostic = op->compute_wall_momentum_flux_diagnostic(
            face.elem_L, state[face.elem_L], face_data,
            mesh->get_boundary_condition_euler(face.elem_L, face.face_L), space);
        WallFace row;
        row.length = face_data.length(0, 0);
        row.normal_x = face_data.normal(0, 0);
        row.normal_y = face_data.normal(0, 1);
        double weight_sum = 0.0;
        for (int q = 0; q < static_cast<int>(face_weights.extent(0)); ++q) {
            const DynVec s = interpolate_state(state[face.elem_L], face_data.phi, q);
            const double w = face_weights[q];
            row.x += w * face_data.quad_points(q, 0);
            row.y += w * face_data.quad_points(q, 1);
            row.pressure += w * state_pressure(s, gamma);
            row.density += w * s[SSTStateLayout::DENSITY];
            weight_sum += w;
        }
        row.x /= weight_sum;
        row.y /= weight_sum;
        row.pressure /= weight_sum;
        row.density /= weight_sum;
        row.tau_x = -diagnostic.total();
        const double t_x = -row.normal_y;  // t = (-n_y, n_x), t_x > 0 on the lower wall
        row.tau_w = row.tau_x / t_x;
        row.cf = row.tau_w / q_inf;
        row.cp = (row.pressure - fs.p) / q_inf;
        const auto& element = mesh->get_element_data(face.elem_L);
        double area = 0.0;
        for (int q = 0; q < static_cast<int>(volume_weights.extent(0)); ++q) {
            area += volume_weights[q] * std::abs(element.J_det_vol(q, 0));
        }
        const double h1 = area / row.length;
        const double u_tau = std::sqrt(std::abs(row.tau_w) / row.density);
        row.y_plus_1 = u_tau * h1 * row.density / fs.mu;
        sums.cd_p += (row.pressure - fs.p) * row.normal_x * row.length / q_inf;
        sums.cd_f += row.tau_x * row.length / q_inf;
        faces.push_back(row);
    }
    std::sort(faces.begin(), faces.end(),
              [](const WallFace& a, const WallFace& b) { return a.x < b.x; });
    if (integrals != nullptr) {
        *integrals = sums;
    }
    return faces;
}

/** cf at x by linear interpolation between wall-face midpoints (clamped at the ends). */
double cf_at(const std::vector<WallFace>& faces, double x) {
    if (faces.empty()) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (x <= faces.front().x) {
        return faces.front().cf;
    }
    for (std::size_t i = 1; i < faces.size(); ++i) {
        if (x <= faces[i].x) {
            const double t = (x - faces[i - 1].x) / (faces[i].x - faces[i - 1].x);
            return faces[i - 1].cf + t * (faces[i].cf - faces[i - 1].cf);
        }
    }
    return faces.back().cf;
}

constexpr const char* kWallHeader = "x,y,cf,cp,y_plus_1,tau_x,pressure,density,length,tau_w";

void write_wall_rows(std::ostream& out, const std::string& prefix,
                     const std::vector<WallFace>& faces) {
    for (const WallFace& f : faces) {
        out << prefix << f.x << ',' << f.y << ',' << f.cf << ',' << f.cp << ',' << f.y_plus_1 << ','
            << f.tau_x << ',' << f.pressure << ',' << f.density << ',' << f.length << ',' << f.tau_w
            << '\n';
    }
}

/**
 * Profiles at the stations: every volume quadrature point of the element column whose x-range
 * contains the station (no point location / interpolation onto the exact line x = x_s; the
 * point's own x is written). u is normalised by U_inf, k in a_inf^2, omega in a_inf/L.
 */
void write_profiles(const std::string& path, const SSTCoupledSolver::State& state,
                    const std::shared_ptr<DGMesh>& mesh,
                    const std::shared_ptr<SSTCoupledResidualOperator>& op,
                    const std::function<double(const Vec2&)>& wall_distance, const Freestream& fs) {
    op->prepare_residual(state, *mesh);
    const auto space = mesh->get_dg_space();
    const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
    std::ofstream out(path);
    out << "station,x,y,wall_distance,u_over_uinf,k,omega,mu_t_over_mu\n" << std::setprecision(12);
    for (double station : kStations) {
        struct Row {
            double x, y, d, u, k, omega, ratio;
        };
        std::vector<Row> rows;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const DView2 vertices = mesh->get_element_vertices(e);
            double xmin = std::numeric_limits<double>::max();
            double xmax = std::numeric_limits<double>::lowest();
            for (int v = 0; v < static_cast<int>(vertices.extent(0)); ++v) {
                xmin = std::min(xmin, vertices(v, 0));
                xmax = std::max(xmax, vertices(v, 0));
            }
            if (station < xmin || station >= xmax) {
                continue;
            }
            const auto& element = mesh->get_element_data(e);
            for (int q = 0; q < n_q; ++q) {
                const auto p = op->channel_point_data(e, state[e], element, space, q);
                const Vec2 x = row2(element.quad_points_vol, q);
                rows.push_back({x[0], x[1], wall_distance(x), p.velocity_x / fs.u,
                                p.turbulent_kinetic_energy, p.omega,
                                p.turbulent_viscosity / op->molecular_viscosity()});
            }
        }
        std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.y < b.y; });
        for (const Row& r : rows) {
            out << station << ',' << r.x << ',' << r.y << ',' << r.d << ',' << r.u << ',' << r.k
                << ',' << r.omega << ',' << r.ratio << '\n';
        }
    }
}

constexpr const char* kPtcHistoryHeader =
    "step,cfl,step_fraction,rejections,local_limited,jacobian_refreshed,segment_wall_s,"
    "mass_weighted_scaled_l2,max_relative,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_k,"
    "r_rho_log_omega,cf_x0p63,cf_x0p75,cf_x0p87,cd_p,cd_f,k_clipped_solver,"
    "realizability_clipped_solver,negative_k_points,min_k";

struct StepExtras {
    std::array<double, 3> cf{};
    WallIntegrals integrals;
    long long k_clipped = 0;
    long long realizability_clipped = 0;
    int negative_k_points = 0;
    double min_k = 0.0;
};

void write_ptc_history_row(std::ostream& out, long long global_step, const PseudoTransientStep& row,
                           const StepExtras& extra) {
    out << global_step << ',' << row.cfl << ',' << row.step_fraction << ',' << row.rejections << ','
        << row.locally_limited_elements << ',' << (row.jacobian_refreshed ? 1 : 0) << ','
        << row.wall_seconds << ',' << row.residual.scaled_l2 << ',' << row.residual.max_relative;
    for (double value : row.residual.per_equation) {
        out << ',' << value;
    }
    for (double value : extra.cf) {
        out << ',' << value;
    }
    out << ',' << extra.integrals.cd_p << ',' << extra.integrals.cd_f << ',' << extra.k_clipped
        << ',' << extra.realizability_clipped << ',' << extra.negative_k_points << ','
        << extra.min_k << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        const config::YamlConfig config(config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/sst_bump_channel_config.yaml"));
        const std::string output_dir =
            argc > 2 ? argv[2] : config.require<std::string>("output", "dir");
        std::filesystem::create_directories(output_dir);

        // --- physics and nondimensionalisation (rho_inf = a_inf = L = 1) ---
        const double gamma = config.require<double>("physics", "gamma");
        const double mach = config.require<double>("physics", "mach");
        const double reynolds = config.require<double>("physics", "reynolds_per_unit_length");
        const double temperature_rankine = config.require<double>("physics", "temperature_rankine");
        const double prandtl = config.require<double>("physics", "prandtl");
        const double turbulent_prandtl = config.require<double>("physics", "turbulent_prandtl");
        const double penalty = config.get<double>("physics", "penalty_prefactor", 5.0);
        const double omega_ref = config.get<double>("physics", "omega_ref", 1.0);
        const double delta_d1_plus = config.get<double>("physics", "delta_d1_plus", 0.1);
        const double wall_omega_x_min = config.get<double>("physics", "wall_omega_x_min", 0.01);
        const double k_factor = config.require<double>("physics", "freestream_k_factor");
        const double omega_factor = config.require<double>("physics", "freestream_omega_factor");
        if (!(mach > 0.0) || !(reynolds > 0.0) || !(wall_omega_x_min > 0.0)) {
            throw std::invalid_argument("physics.mach, reynolds_per_unit_length and "
                                        "wall_omega_x_min must be positive");
        }
        Freestream fs;
        fs.rho = 1.0;
        fs.p = 1.0 / gamma;  // a_inf = sqrt(gamma p/rho) = 1
        fs.u = mach;
        fs.mu = fs.rho * fs.u * 1.0 / reynolds;
        fs.k = k_factor * 1.0;                     // a_inf^2 = 1
        fs.omega = omega_factor * fs.rho / fs.mu;  // rho a^2/mu
        // D6 wall omega from the x-dependent u_tau estimate (see the file comment).
        const double nu_wall = fs.mu / fs.rho;
        const double u_inf = fs.u;
        const auto omega_wall = [=](const Vec2& x) {
            const double x_eff = std::max(x[0], wall_omega_x_min);
            const double cf_x = 0.0592 * std::pow(reynolds * x_eff, -0.2);
            const double u_tau = u_inf * std::sqrt(0.5 * cf_x);
            return sst_wall_omega(nu_wall, sst_wall_first_distance(nu_wall, u_tau, delta_d1_plus));
        };
        const double omega_wall_crest = omega_wall(Vec2{0.75, 0.0});  // summary only

        // --- mesh ---
        const int order = config.require<int>("mesh", "order");
        BumpMeshParameters mesh_parameters;
        mesh_parameters.n_upstream = config.require<int>("mesh", "n_upstream");
        mesh_parameters.n_lead = config.require<int>("mesh", "n_lead");
        mesh_parameters.n_bump = config.require<int>("mesh", "n_bump");
        mesh_parameters.n_trail = config.require<int>("mesh", "n_trail");
        mesh_parameters.n_downstream = config.require<int>("mesh", "n_downstream");
        mesh_parameters.n_normal = config.require<int>("mesh", "n_normal");
        mesh_parameters.first_cell_height = config.require<double>("mesh", "first_cell_height");
        mesh_parameters.dx_edge = config.require<double>("mesh", "dx_edge");
        mesh_parameters.bump_spline_points = config.get<int>("mesh", "bump_spline_points", 101);
        auto mesh = build_bump_mesh(mesh_parameters);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                                  SSTStateLayout::N_VARIABLES);
        const Vec4 freestream_primitive{fs.rho, fs.u, 0.0, fs.p};
        mesh->set_boundary_condition_euler(
            "Left",
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, freestream_primitive));
        mesh->set_boundary_condition_euler(
            "Right",
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, freestream_primitive));
        const auto symmetry =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, freestream_primitive);
        mesh->set_boundary_condition_euler("UpstreamSymmetry", symmetry);
        mesh->set_boundary_condition_euler("DownstreamSymmetry", symmetry);
        mesh->set_boundary_condition_euler("Top", symmetry);
        // Adiabatic no-slip wall (no set_isothermal_wall_temperature).
        mesh->set_boundary_condition_euler(
            "Wall", std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                             Vec4{fs.rho, 0.0, 0.0, fs.p}));
        const auto wall_distance = make_wall_distance_field(mesh);

        SSTBoundaryProvider turbulence_boundaries = [mesh, fs, omega_wall](int elem_id,
                                                                           int face_id) {
            const std::string tag = mesh->get_face_boundary_tag(elem_id, face_id);
            SSTTurbulenceBoundaryData data;
            const double k_inf = fs.k;
            const double omega_inf = fs.omega;
            if (tag == "Wall") {
                data.k_value = [](const Vec2&) { return 0.0; };
                data.omega_value = omega_wall;
            } else if (tag == "Left") {
                data.k_value = [k_inf](const Vec2&) { return k_inf; };
                data.omega_value = [omega_inf](const Vec2&) { return omega_inf; };
            } else if (tag == "Right" || tag == "Top" || tag == "UpstreamSymmetry" ||
                       tag == "DownstreamSymmetry") {
                // Zero-gradient; freestream values only if the mass flux enters (backflow).
                data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
                data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
                data.k_value = [](const Vec2&) { return 0.0; };
                data.omega_value = [](const Vec2&) { return 0.0; };
                data.k_advective_inflow = [k_inf](const Vec2&) { return k_inf; };
                data.omega_advective_inflow = [omega_inf](const Vec2&) { return omega_inf; };
            } else {
                throw std::runtime_error("unexpected SST boundary tag in bump channel: " + tag);
            }
            return data;
        };
        auto op = std::make_shared<SSTCoupledResidualOperator>(
            gamma, fs.mu, prandtl, turbulent_prandtl, penalty, wall_distance,
            std::move(turbulence_boundaries), 1.0,
            SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA,
            omega_ref, 0.0);
        op->set_model_velocity_gradient(parse_sst_model_velocity_gradient(
            config.get<std::string>("sst", "model_velocity_gradient", "lifted")));
        op->set_k_clip_smoothing(config.get<double>("sst", "k_clip_smoothing", 0.0));
        op->set_switch_smoothing(config.get<double>("sst", "switch_smoothing", 0.0));
        SSTCoupledSolver solver(mesh, op);

        // --- initial state: uniform freestream or restart ---
        const std::string method = config.require<std::string>("solver", "method");
        if (method != "ptc") {
            throw std::invalid_argument("sst_bump_channel supports solver.method: ptc only");
        }
        const std::string restart_in = config.get<std::string>("solver", "restart_in", "");
        const std::string restart_out = config.get<std::string>("solver", "restart_out", "");
        SSTCoupledSolver::State state;
        long long step_offset = 0;
        if (!restart_in.empty()) {
            state = sst_io::read_state(restart_in, &step_offset);
            if (static_cast<int>(state.size()) != mesh->get_n_elements()) {
                throw std::runtime_error("restart_in element count does not match the mesh");
            }
        } else {
            const std::array<double, SSTStateLayout::N_VARIABLES> values{
                fs.rho,
                fs.rho * fs.u,
                0.0,
                fs.p / (gamma - 1.0) + 0.5 * fs.rho * fs.u * fs.u,  // rhoE excludes k
                fs.rho * fs.k,
                fs.rho * std::log(fs.omega / omega_ref)};
            state.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
            for (int e = 0; e < mesh->get_n_elements(); ++e) {
                state.push_back(project_constant(mesh, e, values));
            }
        }

        // --- PTC solve with live output ---
        PseudoTransientConfig ptc;
        ptc.cfl_initial = config.get<double>("solver", "ptc_cfl0", 1.0);
        ptc.cfl_growth_max = config.get<double>("solver", "ptc_cfl_growth_max", ptc.cfl_growth_max);
        ptc.max_steps = config.get<int>("solver", "ptc_max_steps", 50);
        ptc.slow_growth_tolerance = config.get<double>("solver", "ptc_slow_growth_tolerance", 0.0);
        ptc.slow_growth_factor = config.get<double>("solver", "ptc_slow_growth_factor", 1.2);
        ptc.criterion.relative_tol = config.get<double>("solver", "ptc_rel_tol", 1.0e-10);
        ptc.jacobian_max_age = config.get<int>("solver", "ptc_jacobian_max_age", 1);
        ptc.time_limit_seconds = config.get<double>("solver", "ptc_time_limit", 0.0);
        ptc.max_residual_growth =
            config.get<double>("solver", "ptc_max_residual_growth", ptc.max_residual_growth);
        ptc.verbose = config.get<bool>("solver", "ptc_verbose", true);
        {
            // Linear solver of the PTC step: klu (Amesos2 KLU2) | gmres_ilu (Belos
            // GMRES + Ifpack2 RILUK, level ptc_iluk_level) | gmres_block_ilu (Belos GMRES +
            // element-block ILU(0)) | gmres_line (Belos GMRES + line-implicit block Jacobi,
            // ptc_line_coupling_ratio) | jfnk (default; matrix-free GMRES, lagged coloured-FD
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
            ptc.gmres_restart = config.get<int>("solver", "ptc_gmres_restart", ptc.gmres_restart);
            ptc.line_coupling_ratio =
                config.get<double>("solver", "ptc_line_coupling_ratio", ptc.line_coupling_ratio);
            ptc.jfnk_precond_age =
                config.get<int>("solver", "ptc_jfnk_precond_age", ptc.jfnk_precond_age);
            ptc.jfnk_tol = config.get<double>("solver", "ptc_jfnk_tol", ptc.jfnk_tol);
            ptc.jfnk_max_iters =
                config.get<int>("solver", "ptc_jfnk_max_iters", ptc.jfnk_max_iters);
            ptc.jfnk_refresh_iters =
                config.get<int>("solver", "ptc_jfnk_refresh_iters", ptc.jfnk_refresh_iters);
            // Factorisation of the lagged JFNK preconditioner (same coloured-FD Jacobian):
            // klu | block_ilu (default; element-block ILU(0)) | line (line block Jacobi,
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
        }
        if (!restart_in.empty() && std::filesystem::exists(restart_in + ".ptc")) {
            const sst_io::PTCContinuation previous = sst_io::read_continuation(restart_in + ".ptc");
            ptc.cfl_initial = previous.next_cfl;
            ptc.initial_trust = previous.trust;
            ptc.criterion.equation_scales = previous.equation_scales;
            ptc.criterion.preset_reference = previous.reference;
        }
        PseudoTransientProblem problem = solver.make_pseudo_transient_problem();
        std::vector<StepExtras> extras;
        const auto& model = op->model();
        SSTModelActivationCounts last = model.activation_counts();
        SSTModelActivationCounts diagnostic{};  // evaluations made by the per-step diagnostics
        const int live_output_every = config.get<int>("solver", "live_output_every", 1);
        const std::filesystem::path live_dir = std::filesystem::path(output_dir) / "live";
        std::filesystem::create_directories(live_dir);
        const bool live_history_new = !std::filesystem::exists(live_dir / "history.csv");
        const bool live_wall_new = !std::filesystem::exists(live_dir / "wall.csv");
        const bool live_switches_new = !std::filesystem::exists(live_dir / "switches.csv");
        std::ofstream live_history(live_dir / "history.csv", std::ios::app);
        std::ofstream live_wall(live_dir / "wall.csv", std::ios::app);
        std::ofstream live_switches(live_dir / "switches.csv", std::ios::app);
        live_history << std::setprecision(10);
        live_wall << std::setprecision(10);
        if (live_history_new) {
            live_history << "global_step," << kPtcHistoryHeader << '\n' << std::flush;
        }
        if (live_wall_new) {
            live_wall << "global_step," << kWallHeader << '\n' << std::flush;
        }
        // TODO: share with sst_channel (W15 common header) -- W14b switch names and counting.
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
        std::array<long long, 8> final_switch_on{};
        long long final_switch_points = 0;
        // A continued segment's step 0 is the previous segment's last row: not repeated.
        const bool skip_step0 = !restart_in.empty() && !live_history_new;
        problem.on_accepted_record = [&](const PseudoTransientStep& record,
                                         const SSTCoupledSolver::State& s) {
            const int step = record.step;
            const long long global = step_offset + step;
            const SSTModelActivationCounts now = model.activation_counts();
            StepExtras row;
            const auto faces = wall_data(s, mesh, op, fs, gamma, &row.integrals);
            for (std::size_t i = 0; i < kStations.size(); ++i) {
                row.cf[i] = cf_at(faces, kStations[i]);
            }
            if (live_output_every > 0 && (step == 0 || step % live_output_every == 0) &&
                !(step == 0 && skip_step0)) {
                write_wall_rows(live_wall, std::to_string(global) + ",", faces);
                live_wall.flush();
            }
            {
                op->prepare_residual(s, *mesh);
                const auto space = mesh->get_dg_space();
                const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
                std::vector<std::uint8_t> masks;
                masks.reserve(static_cast<std::size_t>(mesh->get_n_elements() * n_q));
                long long mut_near = 0;
                long long prod_near = 0;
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
                }
                for (int bit = 0; bit < 8; ++bit) {
                    long long on = 0;
                    long long flips = 0;
                    for (std::size_t i = 0; i < masks.size(); ++i) {
                        const bool b = ((masks[i] >> bit) & 1u) != 0;
                        on += b ? 1 : 0;
                        if (previous_masks.size() == masks.size() &&
                            b != (((previous_masks[i] >> bit) & 1u) != 0)) {
                            ++flips;
                        }
                    }
                    final_switch_on[bit] = on;
                    if (!(step == 0 && skip_step0)) {
                        live_switches << ',' << on << ',' << flips;
                    }
                }
                final_switch_points = static_cast<long long>(masks.size());
                if (!(step == 0 && skip_step0)) {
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
                write_ptc_history_row(live_history, global, record, row);
                live_history.flush();
            }
        };
        const auto t_start = std::chrono::steady_clock::now();
        const PseudoTransientResult r = PseudoTransientNewtonSolver(ptc).solve(problem, state);
        state = r.state;
        const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();

        sst_io::PTCContinuation continuation;
        continuation.step = step_offset + r.steps;
        continuation.next_cfl = r.next_cfl;
        continuation.trust = r.trust;
        continuation.reference = r.reference;
        continuation.equation_scales = r.equation_scales;
        {
            const std::string history_path = output_dir + "/sst_bump_channel_ptc_history.csv";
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
                write_ptc_history_row(history, step_offset + row.step, row,
                                      extras.at(static_cast<std::size_t>(row.step)));
            }
        }
        if (!restart_out.empty()) {
            sst_io::write_state(restart_out, state, continuation.step);
            sst_io::write_continuation(restart_out + ".ptc", continuation);
        }

        // --- final diagnostics ---
        SSTModelActivationCounts solver_counts = op->model().activation_counts();
        solver_counts.evaluations -= diagnostic.evaluations;
        solver_counts.k_clipped -= diagnostic.k_clipped;
        solver_counts.production_limited -= diagnostic.production_limited;
        solver_counts.omega_realizability_clipped -= diagnostic.omega_realizability_clipped;
        WallIntegrals integrals;
        const auto faces = wall_data(state, mesh, op, fs, gamma, &integrals);
        {
            std::ofstream wall(output_dir + "/wall.csv");
            wall << kWallHeader << '\n' << std::setprecision(12);
            write_wall_rows(wall, "", faces);
        }
        write_profiles(output_dir + "/profiles.csv", state, mesh, op, wall_distance, fs);
        sst_write_vtk_with_omega(mesh, state, SSTOmegaVariable::RHO_LOG_OMEGA, omega_ref,
                                 output_dir + "/bump_final.vtk",
                                 config.get<int>("output", "vtk_resolution_factor", 3));
        double y_plus_max = 0.0;
        for (const WallFace& f : faces) {
            y_plus_max = std::max(y_plus_max, f.y_plus_1);
        }
        const SSTModelActivationCounts total_counts = op->model().activation_counts();
        const sst_io::KScan k_scan = sst_io::scan_k(*mesh, state);
        {
            std::ofstream summary(output_dir + "/summary.csv");
            summary << std::setprecision(12) << "# sst_variant=" << op->model().variant_name()
                    << " (D1)\n"
                    << "# realizability_limiter="
                    << (op->model().realizability() == SSTRealizabilityLimiter::ON ? "ON" : "OFF")
                    << "\n"
                    << "# counts are SOLVER-ONLY (per-step diagnostic evaluations subtracted); "
                       "*_total adds them\n"
                    << "# model_evaluations=" << solver_counts.evaluations << "\n"
                    << "# k_clip_activations=" << solver_counts.k_clipped << " (D7)\n"
                    << "# realizability_limiter_activations="
                    << solver_counts.omega_realizability_clipped << "\n"
                    << "# production_limiter_activations=" << solver_counts.production_limited
                    << "\n"
                    << "# model_evaluations_total=" << total_counts.evaluations << "\n"
                    << "# k_clip_activations_total=" << total_counts.k_clipped << "\n"
                    << "# realizability_limiter_activations_total="
                    << total_counts.omega_realizability_clipped << "\n"
                    << "# production_limiter_activations_total=" << total_counts.production_limited
                    << "\n";
            summary << "# final_switch_on (volume points, last accepted step) points="
                    << final_switch_points;
            for (int bit = 0; bit < 8; ++bit) {
                summary << ' ' << kSwitchNames[bit] << '=' << final_switch_on[bit];
            }
            summary << "\n# ptc_status=" << r.stop_reason
                    << " restart_in=" << (restart_in.empty() ? "none" : restart_in)
                    << " step_offset=" << step_offset << " global_step=" << continuation.step
                    << "\n"
                    << "# nondim: rho_inf=1 a_inf=1 L=1 p_inf=" << fs.p << " U_inf=" << fs.u
                    << " mu=" << fs.mu << " T_inf_rankine=" << temperature_rankine
                    << " (constant mu, no Sutherland)\n"
                    << "# wall omega: u_tau(x) from cf = 0.0592 Re_x^-0.2 at max(x, x_min="
                    << wall_omega_x_min << "), omega_wall(x=0.75)=" << omega_wall_crest
                    << " delta_d1_plus=" << delta_d1_plus << "\n"
                    << "# negative_k_closure_points=" << k_scan.negative << " of " << k_scan.points
                    << " min_k=" << k_scan.min_k << "\n";
            summary << "n_elements,order,steps,converged,wall_s,cd_p,cd_f,cf_x0p63,cf_x0p75,"
                       "cf_x0p87,y_plus_1_max,k_inf,omega_inf,omega_wall_x0p75,mu_t_over_mu_inf\n";
            summary << mesh->get_n_elements() << ',' << order << ',' << r.steps << ','
                    << (r.converged ? 1 : 0) << ',' << seconds << ',' << integrals.cd_p << ','
                    << integrals.cd_f << ',' << cf_at(faces, kStations[0]) << ','
                    << cf_at(faces, kStations[1]) << ',' << cf_at(faces, kStations[2]) << ','
                    << y_plus_max << ',' << fs.k << ',' << fs.omega << ',' << omega_wall_crest
                    << ',' << fs.rho * fs.k / fs.omega / fs.mu << '\n';
        }
        std::cout << "SST bump channel elements=" << mesh->get_n_elements()
                  << " PTC status=" << r.stop_reason << " steps=" << r.steps
                  << " global_step=" << continuation.step << " wall_s=" << seconds
                  << " cd_p=" << integrals.cd_p << " cd_f=" << integrals.cd_f
                  << " cf(0.75)=" << cf_at(faces, 0.75) << " y+_1max=" << y_plus_max
                  << " variant=" << op->model().variant_name()
                  << " k_clips=" << solver_counts.k_clipped
                  << " realizability_clips=" << solver_counts.omega_realizability_clipped << "\n";
    } catch (const std::exception& error) {
        std::cerr << "sst_bump_channel failed: " << error.what() << '\n';
        status = 1;
    }
    gmsh::finalize();
    return status;
}
