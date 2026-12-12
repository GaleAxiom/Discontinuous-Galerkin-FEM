/**
 * @file sst_bump.cpp
 * @brief NASA TMR 2D bump-in-channel with k-omega SST-Vm (steady PTC).
 *
 * Combines the five-block structured TMR bump-in-channel geometry and diagnostics of sa_bump.cpp
 * with the six-state coupled SST-Vm solver of sst_flat_plate.cpp.
 * Case (https://tmbwg.github.io/turbmodels/bump.html, bump_sstv.html):
 *   - Domain x in [-25, 26.5], lower boundary y_w(x), upper boundary y = 5.
 *   - Lower: symmetry (SLIP_WALL) for -25 <= x < 0 ("UpstreamSymmetry") and 1.5 < x <= 26.5
 *     ("DownstreamSymmetry"); viscous adiabatic wall for 0 <= x <= 1.5 ("Wall") carrying the
 *     bump y = 0.05 sin^4(pi x/0.9 - pi/3) on 0.3 <= x <= 1.2 (dgfem/utils/tmr_bump_geometry.hpp).
 *   - Upper y = 5: symmetry ("Top", SLIP_WALL), as on the TMR BC figure.
 *   - Inflow x = -25 ("Left"): TMR total pressure / total temperature,
 *     p0/p_inf = (1 + 0.2 M^2)^3.5 = 1.02828, T0/T_inf = 1 + 0.2 M^2 = 1.008, flow along +x
 *     (bc.inflow: total default, or farfield). Dirichlet k_inf, omega_inf.
 *   - Outflow x = 26.5 ("Right"): OUTFLOW with static p/p_inf = 1; Neumann zero-gradient k, omega
 *     with free-stream advective inflow data.
 *   - M_inf = 0.2, Re = 3e6 per unit length, gamma = 1.4, Pr = 0.72, Pr_t = 0.9;
 *     TMR SST-Vm free stream: k_inf = 9e-9 a_inf^2, omega_inf = 1e-6 rho_inf a_inf^2 / mu_inf
 *     (mu_t/mu = 0.009). Wall: k = 0, D6 wall omega from Delta_d1+ = 0.1.
 *
 * Force coefficients follow the NASA TMR bump convention (reference length L_ref = 1.5):
 *   C_Dp = (1/1.5) int C_p n_x ds,
 *   C_Dv = (1/1.5) int (tau_x / q_inf) ds,
 *   C_D  = C_Dp + C_Dv,
 *   C_L  = (1/1.5) int (C_p n_y + c_f n_x) ds,
 * where n = (n_x, n_y) is the outward element normal (pointing from fluid into the wall).
 *
 * Usage: sst_bump [config.yaml] [output_dir]
 *
 * References: dgfem/examples/turbulence/reference/tmr_bump_sstv_finest.csv (TMR SST-Vm cf, cp).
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
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gmsh.h>

using namespace dgfem;

namespace {

using State = SSTCoupledSolver::State;
using Layout = SSTStateLayout;
constexpr int kNVars = Layout::N_VARIABLES;

constexpr double kXMin = -25.0;
constexpr double kXLeadingEdge = 0.0;
constexpr double kXTrailingEdge = 1.5;
constexpr double kWallRefLength = kXTrailingEdge - kXLeadingEdge;
constexpr double kXMax = 26.5;
constexpr double kYMax = 5.0;
constexpr std::array<double, 3> kStations{0.6321975, 0.75, 0.8678025};

/** Free-stream state in the a_inf-based units of the file comment. */
struct Freestream {
    double gamma = 1.4;
    double rho = 1.0;
    double u = 0.2;
    double p = 1.0 / 1.4;
    double mu = 0.2 / 3.0e6;
    double k = 9.0e-9;
    double omega = 15.0;
    double re = 3.0e6;
};

struct MeshParameters {
    int n_upstream = 18;
    int n_lead = 20;
    int n_bump = 24;
    int n_trail = 20;
    int n_downstream = 18;
    int ny = 28;
    double first_dx_wall = 1.0e-3;
    double first_dy = 6.0e-6;
    int bump_spline_points = 201;
    // Derived, reported in the summary.
    double x_growth_upstream = 1.0;
    double x_growth_lead = 1.0;
    double x_growth_downstream = 1.0;
    double y_growth = 1.0;
    double lead_last_over_bump_dx = 1.0;
};

/**
 * Five transfinite blocks, tags UpstreamSymmetry / Wall / DownstreamSymmetry / Top / Left / Right.
 */
std::shared_ptr<DGMesh> make_bump_mesh(MeshParameters& m) {
    using tmr_bump::geometric_ratio;
    const std::array<double, 6> xs{
        kXMin, kXLeadingEdge, tmr_bump::kBumpStart, tmr_bump::kBumpEnd, kXTrailingEdge, kXMax};
    const std::array<int, 5> nx{m.n_upstream, m.n_lead, m.n_bump, m.n_trail, m.n_downstream};
    m.x_growth_upstream = geometric_ratio(xs[1] - xs[0], m.first_dx_wall, m.n_upstream);
    m.x_growth_lead = geometric_ratio(xs[2] - xs[1], m.first_dx_wall, m.n_lead);
    m.x_growth_downstream = geometric_ratio(xs[5] - xs[4], m.first_dx_wall, m.n_downstream);
    m.y_growth = geometric_ratio(kYMax, m.first_dy, m.ny);
    m.lead_last_over_bump_dx =
        m.first_dx_wall * std::pow(m.x_growth_lead, m.n_lead - 1) / ((xs[3] - xs[2]) / m.n_bump);

    std::vector<std::string> models;
    gmsh::model::list(models);
    if (!models.empty()) {
        gmsh::clear();
    }
    gmsh::model::add("sst_bump");
    namespace geo = gmsh::model::geo;
    std::array<int, 6> bottom_points{};
    std::array<int, 6> top_points{};
    for (int i = 0; i < 6; ++i) {
        bottom_points[i] = geo::addPoint(xs[i], 0.0, 0.0);
        top_points[i] = geo::addPoint(xs[i], kYMax, 0.0);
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
                spline.push_back(geo::addPoint(x, tmr_bump::bump_height(x), 0.0));
            }
            spline.push_back(bottom_points[3]);
            bottom[i] = geo::addSpline(spline);
        } else {
            bottom[i] = geo::addLine(bottom_points[i], bottom_points[i + 1]);
        }
        top[i] = geo::addLine(top_points[i], top_points[i + 1]);
    }
    for (int i = 0; i < 6; ++i) {
        vertical[i] = geo::addLine(bottom_points[i], top_points[i]);
    }
    std::vector<int> surfaces;
    for (int i = 0; i < 5; ++i) {
        const int loop = geo::addCurveLoop({bottom[i], vertical[i + 1], -top[i], -vertical[i]});
        surfaces.push_back(geo::addPlaneSurface({loop}));
    }
    const std::array<double, 5> coefficients{1.0 / m.x_growth_upstream, m.x_growth_lead, 1.0,
                                             1.0 / m.x_growth_lead, m.x_growth_downstream};
    for (int i = 0; i < 5; ++i) {
        geo::mesh::setTransfiniteCurve(bottom[i], nx[i] + 1, "Progression", coefficients[i]);
        geo::mesh::setTransfiniteCurve(top[i], nx[i] + 1, "Progression", coefficients[i]);
    }
    for (int i = 0; i < 6; ++i) {
        geo::mesh::setTransfiniteCurve(vertical[i], m.ny + 1, "Progression", m.y_growth);
    }
    for (int i = 0; i < 5; ++i) {
        geo::mesh::setTransfiniteSurface(
            surfaces[i], "Left",
            {bottom_points[i], bottom_points[i + 1], top_points[i + 1], top_points[i]});
        geo::mesh::setRecombine(2, surfaces[i]);
    }
    geo::synchronize();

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
    geo::synchronize();
    gmsh::option::setNumber("Mesh.RecombineAll", 1);
    gmsh::model::mesh::generate(2);
    return MeshCreator::create_dg_mesh_from_gmsh();
}

MeshParameters read_mesh_parameters(const config::YamlConfig& config, const std::string& section,
                                    double re) {
    MeshParameters m;
    m.n_upstream = config.require<int>(section, "n_upstream");
    m.n_lead = config.require<int>(section, "n_lead");
    m.n_bump = config.require<int>(section, "n_bump");
    m.n_trail = config.require<int>(section, "n_trail");
    m.n_downstream = config.require<int>(section, "n_downstream");
    m.ny = config.require<int>(section, "ny");
    m.first_dx_wall = config.require<double>(section, "first_dx_wall");
    m.bump_spline_points = config.get<int>(section, "bump_spline_points", 201);
    if (m.n_trail != m.n_lead) {
        throw std::invalid_argument(section + ".n_trail must equal n_lead (mirrored grading)");
    }
    m.first_dy = flat_plate::first_cell_height_for_y_plus(
        config.require<double>(section, "target_first_y_plus"), re,
        config.get<double>(section, "cf_for_y_plus", 0.006));
    return m;
}

DView2 project_state(const std::shared_ptr<DGMesh>& mesh, int elem_id,
                     const std::function<std::array<double, kNVars>(const Vec2&)>& values_at) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& element = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(n_basis * n_basis, 0.0);
    std::vector<double> rhs(n_basis * kNVars, 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
        const auto values = values_at(row2(element.quad_points_vol, q));
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int variable = 0; variable < kNVars; ++variable) {
                rhs[i * kNVars + variable] += w * phi(q, i) * values[variable];
            }
        }
    }
    for (int column = 0; column < n_basis; ++column) {
        for (int row = column + 1; row < n_basis; ++row) {
            const double factor = mass[row * n_basis + column] / mass[column * n_basis + column];
            for (int j = column; j < n_basis; ++j) {
                mass[row * n_basis + j] -= factor * mass[column * n_basis + j];
            }
            for (int variable = 0; variable < kNVars; ++variable) {
                rhs[row * kNVars + variable] -= factor * rhs[column * kNVars + variable];
            }
        }
    }
    DView2 coefficients("sst_bump_initial", n_basis, kNVars);
    for (int row = n_basis - 1; row >= 0; --row) {
        for (int variable = 0; variable < kNVars; ++variable) {
            double value = rhs[row * kNVars + variable];
            for (int j = row + 1; j < n_basis; ++j) {
                value -= mass[row * n_basis + j] * coefficients(j, variable);
            }
            coefficients(row, variable) = value / mass[row * n_basis + row];
        }
    }
    return coefficients;
}

double rhs_inf(const State& rhs) {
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

struct WallRow {
    double x = 0.0;
    double length = 0.0;
    double nx = 0.0;
    double ny = -1.0;
    double cf = 0.0;
    double y_plus_1 = 0.0;
    double re_x = 0.0;
    double cp = 0.0;
    double cf_viscous = 0.0;
    double cf_convective = 0.0;
    double tau_x_over_qinf = 0.0;
};

std::vector<WallRow> wall_rows(const State& state, const std::shared_ptr<DGMesh>& mesh,
                               const std::shared_ptr<SSTCoupledResidualOperator>& op,
                               const Freestream& inf) {
    std::vector<WallRow> rows;
    const double q_inf = 0.5 * inf.rho * inf.u * inf.u;
    const auto space = mesh->get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView1& face_weights = space->get_face_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Wall") {
            continue;
        }
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto diagnostic = op->compute_wall_momentum_flux_diagnostic(
            face.elem_L, state[face.elem_L], face_data,
            mesh->get_boundary_condition_euler(face.elem_L, face.face_L), space);
        const double tau_x = -diagnostic.total();
        double x_sum = 0.0;
        double p_sum = 0.0;
        double w_sum = 0.0;
        const int n_face_q = static_cast<int>(face_data.quad_points.extent(0));
        const int n_basis = static_cast<int>(face_data.phi.extent(1));
        for (int q = 0; q < n_face_q; ++q) {
            const double wq = face_weights[q];
            w_sum += wq;
            x_sum += wq * face_data.quad_points(q, 0);
            std::array<double, 4> u_q{};
            for (int i = 0; i < n_basis; ++i) {
                for (int variable = 0; variable < 4; ++variable) {
                    u_q[variable] += face_data.phi(q, i) * state[face.elem_L](i, variable);
                }
            }
            const double rho_q = u_q[Layout::DENSITY];
            const double p_q =
                (inf.gamma - 1.0) * (u_q[Layout::MEAN_TOTAL_ENERGY] -
                                     0.5 *
                                         (u_q[Layout::MOMENTUM_X] * u_q[Layout::MOMENTUM_X] +
                                          u_q[Layout::MOMENTUM_Y] * u_q[Layout::MOMENTUM_Y]) /
                                         rho_q);
            p_sum += wq * p_q;
        }
        const double nx = face_data.normal(0, 0);
        const double ny = face_data.normal(1, 0);
        const double t_x = std::max(1.0e-3, std::abs(ny));
        const double tau_w = tau_x / t_x;
        const auto& element = mesh->get_element_data(face.elem_L);
        double density = 0.0;
        double volume = 0.0;
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
            double rho_q = 0.0;
            for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                rho_q += phi(q, i) * state[face.elem_L](i, Layout::DENSITY);
            }
            density += w * rho_q;
            volume += w;
        }
        density /= volume;
        const DView2 vertices = mesh->get_element_vertices(face.elem_L);
        double height = 0.0;
        for (int v = 0; v < static_cast<int>(vertices.extent(0)); ++v) {
            height = std::max(height, vertices(v, 1) - tmr_bump::bump_height(vertices(v, 0)));
        }
        WallRow row;
        row.x = x_sum / w_sum;
        row.length = face_data.length(0, 0);
        row.nx = nx;
        row.ny = ny;
        row.cf = tau_w / q_inf;
        row.cf_viscous = -diagnostic.shear_viscous_only() / t_x / q_inf;
        row.cf_convective = -diagnostic.convective_shear / t_x / q_inf;
        row.tau_x_over_qinf = tau_x / q_inf;
        const double u_tau = std::sqrt(std::abs(tau_w) / density);
        row.y_plus_1 = height * u_tau * density / op->molecular_viscosity();
        row.re_x = inf.re * row.x;
        row.cp = (p_sum / w_sum - inf.p) / q_inf;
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
    double c_d_p = 0.0;
    double c_d_v = 0.0;
    double c_l = 0.0;
    std::array<double, 3> cf_stations{};
};

WallMetrics wall_metrics(const std::vector<WallRow>& rows) {
    std::vector<flat_plate::WallSample> samples;
    samples.reserve(rows.size());
    double c_d_p = 0.0;
    double c_d_v = 0.0;
    double c_l = 0.0;
    for (const auto& row : rows) {
        samples.push_back({row.x, row.length, row.cf});
        c_d_p += row.cp * row.nx * row.length;
        c_d_v += row.tau_x_over_qinf * row.length;
        // Outward normal (fluid -> wall) has ny < 0; +x tangent is t = (-ny, nx).
        c_l += (row.cp * row.ny + row.cf * row.nx) * row.length;
    }
    c_d_p /= kWallRefLength;
    c_d_v /= kWallRefLength;
    c_l /= kWallRefLength;
    WallMetrics metrics;
    metrics.cf_097 = flat_plate::interpolate_cf(samples, 0.97);
    metrics.cf_190 = flat_plate::interpolate_cf(samples, 1.90);
    metrics.c_d_p = c_d_p;
    metrics.c_d_v = c_d_v;
    metrics.c_d = c_d_p + c_d_v;
    metrics.c_l = c_l;
    for (std::size_t i = 0; i < kStations.size(); ++i) {
        metrics.cf_stations[i] = flat_plate::interpolate_cf(samples, kStations[i]);
    }
    return metrics;
}

void write_wall_rows(std::ostream& out, bool header, const std::string& prefix_name,
                     long long prefix_value, const std::vector<WallRow>& rows) {
    if (header) {
        out << (prefix_name.empty() ? std::string() : prefix_name + ",")
            << "x,cf,y_plus_1,re_x,cp,cf_viscous,cf_convective\n";
    }
    out << std::setprecision(12);
    for (const auto& row : rows) {
        if (!prefix_name.empty()) {
            out << prefix_value << ',';
        }
        out << row.x << ',' << row.cf << ',' << row.y_plus_1 << ',' << row.re_x << ',' << row.cp
            << ',' << row.cf_viscous << ',' << row.cf_convective << '\n';
    }
}

void write_profile(const std::string& path, double x_station, int n_per_element, const State& state,
                   const std::shared_ptr<DGMesh>& mesh, double omega_ref, double mu) {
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
            std::array<double, kNVars> u_q{};
            for (int i = 0; i < static_cast<int>(values.extent(0)); ++i) {
                for (int variable = 0; variable < kNVars; ++variable) {
                    u_q[variable] += values(i) * state[element_id](i, variable);
                }
            }
            const double rho = u_q[Layout::DENSITY];
            const double k = u_q[Layout::DENSITY_K] / rho;
            const double omega = omega_ref * std::exp(u_q[Layout::DENSITY_LOG_OMEGA] / rho);
            points.push_back({y - tmr_bump::bump_height(x_station), u_q[Layout::MOMENTUM_X] / rho,
                              k, omega, rho * std::max(k, 0.0) / (omega * mu)});
        }
    }
    std::sort(points.begin(), points.end(),
              [](const Point& a, const Point& b) { return a.y < b.y; });
    std::ofstream out(path);
    out << "# x = " << x_station
        << "; y = distance above analytic wall; mu_t_over_mu = rho max(k,0)/(omega mu)\n"
        << "y,u,k,omega,mu_t_over_mu\n"
        << std::setprecision(12);
    for (const auto& point : points) {
        out << point.y << ',' << point.u << ',' << point.k << ',' << point.omega << ','
            << point.mu_t_over_mu << '\n';
    }
}

void write_live_field(const std::string& path, const State& state,
                      const std::shared_ptr<DGMesh>& mesh, const Freestream& inf) {
    const auto space = mesh->get_dg_space();
    const DView2& phi = space->get_volume_basis_values();
    const DView1& weights = space->get_volume_quad()->weights;
    const int n_q = static_cast<int>(weights.extent(0));
    const int n_basis = static_cast<int>(phi.extent(1));
    const double q_inf = 0.5 * inf.rho * inf.u * inf.u;
    const std::string tmp = path + ".tmp";
    {
        std::ofstream out(tmp);
        out << std::setprecision(8) << "x,y,rho,u,v,vel_mag,vel_mag_over_uinf,p,cp\n";
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const auto& elem = mesh->get_element_data(e);
            double area = 0.0;
            double xc = 0.0, yc = 0.0;
            std::array<double, 4> u_avg{};
            for (int q = 0; q < n_q; ++q) {
                const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
                area += w;
                xc += w * elem.quad_points_vol(q, 0);
                yc += w * elem.quad_points_vol(q, 1);
                for (int i = 0; i < n_basis; ++i) {
                    const double b = w * phi(q, i);
                    for (int v = 0; v < 4; ++v) {
                        u_avg[v] += b * state[e](i, v);
                    }
                }
            }
            if (!(area > 0.0)) {
                continue;
            }
            xc /= area;
            yc /= area;
            const Vec4 cons{u_avg[0] / area, u_avg[1] / area, u_avg[2] / area, u_avg[3] / area};
            const Vec4 prim = conserved_to_primitive(cons, inf.gamma);
            const double vel_mag = std::hypot(prim[1], prim[2]);
            const double cp = (prim[3] - inf.p) / q_inf;
            out << xc << ',' << yc << ',' << prim[0] << ',' << prim[1] << ',' << prim[2] << ','
                << vel_mag << ',' << (vel_mag / inf.u) << ',' << prim[3] << ',' << cp << '\n';
        }
    }
    std::filesystem::rename(tmp, path);
}

constexpr const char* kPtcHistoryHeader =
    "step,cfl,step_fraction,rejections,local_limited,jacobian_refreshed,segment_wall_s,"
    "mass_weighted_scaled_l2,max_relative,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_k,"
    "r_rho_log_omega,rhs_inf,cf_x0.97,cf_x1.90,c_d,k_clipped_solver,realizability_clipped_solver,"
    "negative_k_points,min_k,cf_x0.6321975,cf_x0.75,cf_x0.8678025,c_d_p,c_d_v,c_l";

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
        << k_clipped << ',' << realizability_clipped << ',' << negative_k_points << ',' << min_k;
    for (double cf : wall.cf_stations) {
        out << ',' << cf;
    }
    out << ',' << wall.c_d_p << ',' << wall.c_d_v << ',' << wall.c_l << '\n';
}

void run_jacobian_check(const PseudoTransientProblem& problem, const State& state,
                        const std::shared_ptr<DGMesh>& mesh, const std::string& output_dir,
                        double fd_eps_rel, unsigned seed, int n_vectors, bool variable_floor,
                        double fd_floor_min) {
    const int n_elem = static_cast<int>(state.size());
    const int n_basis = static_cast<int>(state[0].extent(0));
    const int n_vars = static_cast<int>(state[0].extent(1));
    const std::size_t n_dofs = static_cast<std::size_t>(n_elem) * n_basis * n_vars;
    auto dof = [&](int e, int i, int v) {
        return (static_cast<std::size_t>(e) * n_basis + i) * n_vars + v;
    };
    auto flatten_state = [&](const State& s) {
        std::vector<double> f(n_dofs);
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    f[dof(e, i, v)] = s[e](i, v);
                }
            }
        }
        return f;
    };
    State probe(static_cast<std::size_t>(n_elem));
    for (int e = 0; e < n_elem; ++e) {
        probe[e] = DView2("jacobian_check_probe", n_basis, n_vars);
    }
    auto residual = [&](const std::vector<double>& f) {
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    probe[e](i, v) = f[dof(e, i, v)];
                }
            }
        }
        return flatten_state(problem.rhs(probe));
    };

    const std::vector<double> u = flatten_state(state);
    const std::vector<double> L0 = residual(u);
    std::vector<double> rms(n_vars, 0.0);
    for (std::size_t j = 0; j < n_dofs; ++j) {
        rms[j % n_vars] += u[j] * u[j];
    }
    for (int v = 0; v < n_vars; ++v) {
        rms[v] = std::sqrt(rms[v] / (static_cast<double>(n_dofs) / n_vars));
        if (!(rms[v] > 0.0)) {
            rms[v] = 1.0;
        }
    }
    std::cout << "jacobian_check: assembling coloured FD Jacobian (fd_eps_rel=" << fd_eps_rel
              << " fd_floor_min=" << fd_floor_min << ")\n";
    const auto t0 = std::chrono::steady_clock::now();
    const auto jmatvec =
        ptc_fd_jacobian_matvec(problem, state, fd_eps_rel, variable_floor, fd_floor_min);
    std::cout << "jacobian_check: Jacobian assembled in "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
              << " s\n";

    const std::vector<double> eps_list{1.0e-5, 1.0e-7, 1.0e-9};
    const int n_eps = static_cast<int>(eps_list.size());
    const int n_cols = n_vars + 1;
    const std::array<const char*, kNVars> names{"rho",   "rho_u", "rho_v",
                                                "rho_E", "rho_k", "rho_lw"};
    std::vector<std::vector<double>> err_max(n_eps, std::vector<double>(n_cols, 0.0));
    std::vector<std::vector<double>> kink_max(n_eps, std::vector<double>(n_cols, 0.0));
    std::vector<std::vector<std::vector<double>>> err_var(
        n_eps, std::vector<std::vector<double>>(n_cols, std::vector<double>(n_vars, 0.0)));
    std::vector<std::vector<std::vector<double>>> kink_var = err_var;
    const std::size_t n_ev = static_cast<std::size_t>(n_elem) * n_vars;
    std::vector<std::vector<double>> el_err(n_eps, std::vector<double>(n_ev, 0.0));
    std::vector<std::vector<double>> el_kink = el_err;

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(-1.0, 1.0);
    std::vector<double> jv;
    std::vector<double> up(n_dofs);
    std::vector<double> um(n_dofs);
    for (int k = 0; k < n_vectors; ++k) {
        std::vector<double> vfull(n_dofs);
        for (std::size_t j = 0; j < n_dofs; ++j) {
            vfull[j] = uni(rng) * std::max(std::abs(u[j]), rms[j % n_vars]);
        }
        for (int col = 0; col < n_cols; ++col) {
            std::vector<double> vec = vfull;
            if (col > 0) {
                for (std::size_t j = 0; j < n_dofs; ++j) {
                    if (static_cast<int>(j % n_vars) != col - 1) {
                        vec[j] = 0.0;
                    }
                }
            }
            jmatvec(vec, jv);
            for (int ie = 0; ie < n_eps; ++ie) {
                const double eps = eps_list[ie];
                for (std::size_t j = 0; j < n_dofs; ++j) {
                    up[j] = u[j] + eps * vec[j];
                    um[j] = u[j] - eps * vec[j];
                }
                const std::vector<double> Lp = residual(up);
                const std::vector<double> Lm = residual(um);
                std::vector<double> e2(n_vars, 0.0), k2(n_vars, 0.0), d2(n_vars, 0.0);
                for (std::size_t j = 0; j < n_dofs; ++j) {
                    const int var = static_cast<int>(j % n_vars);
                    const double dp = (Lp[j] - L0[j]) / eps;
                    const double dm = (L0[j] - Lm[j]) / eps;
                    const double ej = jv[j] - dp;
                    const double kj = dp - dm;
                    e2[var] += ej * ej;
                    k2[var] += kj * kj;
                    d2[var] += dp * dp;
                    if (col == 0) {
                        const std::size_t ev =
                            (j / (static_cast<std::size_t>(n_basis) * n_vars)) * n_vars + var;
                        el_err[ie][ev] += ej * ej;
                        el_kink[ie][ev] += kj * kj;
                    }
                }
                double se = 0.0, sk = 0.0, sd = 0.0;
                for (int v = 0; v < n_vars; ++v) {
                    se += e2[v];
                    sk += k2[v];
                    sd += d2[v];
                    const double dn = d2[v] > 0.0 ? std::sqrt(d2[v]) : 1.0;
                    err_var[ie][col][v] = std::max(err_var[ie][col][v], std::sqrt(e2[v]) / dn);
                    kink_var[ie][col][v] = std::max(kink_var[ie][col][v], std::sqrt(k2[v]) / dn);
                }
                const double dn = sd > 0.0 ? std::sqrt(sd) : 1.0;
                err_max[ie][col] = std::max(err_max[ie][col], std::sqrt(se) / dn);
                kink_max[ie][col] = std::max(kink_max[ie][col], std::sqrt(sk) / dn);
            }
        }
    }
    std::cout << std::scientific << std::setprecision(3);
    for (int ie = 0; ie < n_eps; ++ie) {
        for (int col = 0; col < n_cols; ++col) {
            std::cout << "  eps=" << eps_list[ie] << " col=" << std::setw(7)
                      << (col == 0 ? "all" : names[col - 1]) << " rel_err_J=" << err_max[ie][col]
                      << " kink=" << kink_max[ie][col] << "  [";
            for (int v = 0; v < n_vars; ++v) {
                std::cout << (v ? " " : "") << names[v] << ':' << err_var[ie][col][v] << '|'
                          << kink_var[ie][col][v];
            }
            std::cout << "]\n";
        }
    }
    int best = 0;
    for (int ie = 1; ie < n_eps; ++ie) {
        if (err_max[ie][0] < err_max[best][0]) {
            best = ie;
        }
    }
    const auto space = mesh->get_dg_space();
    const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
    const std::string path = output_dir + "/jacobian_check.csv";
    std::ofstream out(path);
    out << std::setprecision(10) << "elem,x,y";
    for (const char* tag : {"jerr_", "kink_"}) {
        for (int v = 0; v < n_vars; ++v) {
            out << ',' << tag << names[v];
        }
    }
    out << '\n';
    for (int e = 0; e < n_elem; ++e) {
        const auto& element = mesh->get_element_data(e);
        double xc = 0.0, yc = 0.0;
        for (int q = 0; q < n_q; ++q) {
            xc += element.quad_points_vol(q, 0) / n_q;
            yc += element.quad_points_vol(q, 1) / n_q;
        }
        out << e << ',' << xc << ',' << yc;
        for (const auto* arr : {&el_err[best], &el_kink[best]}) {
            for (int v = 0; v < n_vars; ++v) {
                out << ',' << std::sqrt((*arr)[static_cast<std::size_t>(e) * n_vars + v]);
            }
        }
        out << '\n';
    }
    std::cout << "jacobian_check: element-wise norms at eps=" << eps_list[best] << " -> " << path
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
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/sst_bump_config.yaml"));
        const std::string output_dir =
            argc > 2 ? argv[2] : config.require<std::string>("output", "dir");
        std::filesystem::create_directories(output_dir);

        // --- physics ---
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
        MeshParameters mesh_parameters = read_mesh_parameters(config, "mesh", inf.re);
        const int order = config.get<int>("mesh", "order", 1);

        // --- optional sequencing source ---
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
            MeshParameters source_parameters =
                read_mesh_parameters(config, "sequence_mesh", inf.re);
            const int source_order = config.require<int>("sequence_mesh", "order");
            gmsh::clear();
            source_mesh = make_bump_mesh(source_parameters);
            source_mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", source_order),
                                             kNVars);
            std::cout << "sequencing source mesh: elements=" << source_mesh->get_n_elements()
                      << " order=" << source_order << " state=" << sequence_from << "\n";
        }
        gmsh::clear();
        auto mesh = make_bump_mesh(mesh_parameters);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), kNVars);
        std::cout << "bump mesh: elements=" << mesh->get_n_elements()
                  << " first_dx_wall=" << mesh_parameters.first_dx_wall
                  << " x_growth_upstream=" << mesh_parameters.x_growth_upstream
                  << " x_growth_lead=" << mesh_parameters.x_growth_lead
                  << " x_growth_downstream=" << mesh_parameters.x_growth_downstream
                  << " lead_last/bump_dx=" << mesh_parameters.lead_last_over_bump_dx
                  << " first_dy=" << mesh_parameters.first_dy
                  << " y_growth=" << mesh_parameters.y_growth << "\n";
        if (mesh_parameters.x_growth_upstream > 2.0 || mesh_parameters.x_growth_downstream > 2.0) {
            std::cout
                << "WARNING: symmetry-block growth ratio > 2; raise n_upstream/n_downstream\n";
        }

        // --- mean-flow boundaries ---
        const Vec4 freestream_primitive{inf.rho, inf.u, 0.0, inf.p};
        const std::string inflow_kind = config.get<std::string>("bc", "inflow", "total");
        std::shared_ptr<BoundaryConditionEuler> inflow;
        if (inflow_kind == "total") {
            const SubsonicInflowTotalData total =
                freestream_total_inflow_data(inf.rho, inf.p, mach, inf.gamma);
            inflow = make_subsonic_inflow_total_bc(total);
            std::cout << "inflow: total p0/p_inf=" << total.total_pressure / inf.p
                      << " T0/T_inf=" << total.total_temperature / (inf.p / inf.rho) << "\n";
        } else if (inflow_kind == "farfield") {
            inflow = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                              freestream_primitive);
            std::cout << "inflow: farfield (Riemann free stream)\n";
        } else {
            throw std::invalid_argument("bc.inflow must be total or farfield, got " + inflow_kind);
        }
        auto outflow =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, freestream_primitive);
        auto symmetry =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, freestream_primitive);
        auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                             Vec4{inf.rho, 0.0, 0.0, inf.p});
        mesh->set_boundary_condition_euler("Left", inflow);
        mesh->set_boundary_condition_euler("Top", symmetry);
        mesh->set_boundary_condition_euler("Right", outflow);
        mesh->set_boundary_condition_euler("UpstreamSymmetry", symmetry);
        mesh->set_boundary_condition_euler("DownstreamSymmetry", symmetry);
        mesh->set_boundary_condition_euler("Wall", wall);
        const auto wall_distance = make_wall_distance_field(mesh);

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
            } else if (tag == "Left") {
                data.k_value = k_free;
                data.omega_value = omega_free;
            } else if (tag == "Right" || tag == "Top" || tag == "UpstreamSymmetry" ||
                       tag == "DownstreamSymmetry") {
                data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
                data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
                data.k_value = [](const Vec2&) { return 0.0; };
                data.omega_value = [](const Vec2&) { return 0.0; };
                data.k_advective_inflow = k_free;
                data.omega_advective_inflow = omega_free;
            } else {
                throw std::runtime_error("unexpected SST boundary face on the bump channel: " +
                                         tag);
            }
            return data;
        };
        auto op = std::make_shared<SSTCoupledResidualOperator>(
            inf.gamma, inf.mu, prandtl, turbulent_prandtl, penalty, wall_distance,
            std::move(turbulence_boundaries),
            config.get<double>("physics", "turbulent_flux_scale", 1.0),
            SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA,
            omega_ref, 0.0);
        {
            const std::string realiz = config.get<std::string>("sst", "realizability", "on");
            if (realiz != "on" && realiz != "off") {
                throw std::invalid_argument("sst.realizability must be on|off");
            }
            op->set_model(SSTFrozenMeanModel(SSTProductionForm::VORTICITY,
                                             realiz == "on" ? SSTRealizabilityLimiter::ON
                                                            : SSTRealizabilityLimiter::OFF));
        }
        if (op->model().production_form() != SSTProductionForm::VORTICITY) {
            throw std::logic_error("sst_bump must run SST-Vm");
        }
        op->set_model_velocity_gradient(parse_sst_model_velocity_gradient(
            config.get<std::string>("sst", "model_velocity_gradient", "lifted")));
        op->set_cross_diffusion_gradient(parse_sst_cross_diffusion_gradient(
            config.get<std::string>("sst", "cross_diffusion_gradient", "lifted_consistent")));
        op->set_k_clip_smoothing(config.get<double>("sst", "k_clip_smoothing", 0.0));
        {
            const SSTNegativeK negative_k =
                parse_sst_negative_k(config.get<std::string>("sst", "negative_k", "sa_neg_style"));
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

        // --- initial state ---
        const std::string method = config.get<std::string>("solver", "method", "ptc");
        if (method != "ptc") {
            throw std::invalid_argument("solver.method must be ptc (sst_bump)");
        }
        const std::string restart_out = config.get<std::string>("solver", "restart_out", "");
        const int restart_every = config.get<int>("solver", "restart_every", 0);
        if (restart_every < 0 || (restart_every > 0 && restart_out.empty())) {
            throw std::invalid_argument(
                "solver.restart_every must be >= 0 and needs solver.restart_out");
        }
        const double ramp_height = config.get<double>("initial", "wall_ramp_height", 0.0);
        State state;
        long long step_offset = 0;
        if (!restart_in.empty()) {
            state = sst_io::read_state(restart_in, &step_offset);
            if (static_cast<int>(state.size()) != mesh->get_n_elements() ||
                static_cast<int>(state[0].extent(1)) != kNVars) {
                throw std::runtime_error("restart_in does not match the mesh / SST state");
            }
        } else if (sequencing) {
            long long source_step = 0;
            const sst_io::ModalState source_state = sst_io::read_state(sequence_from, &source_step);
            if (static_cast<int>(source_state.size()) != source_mesh->get_n_elements() ||
                static_cast<int>(source_state[0].extent(0)) !=
                    source_mesh->get_dg_space()->get_n_dofs() ||
                static_cast<int>(source_state[0].extent(1)) != kNVars) {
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
                if (ramp_height > 0.0 && x[0] >= kXLeadingEdge && x[0] <= kXTrailingEdge) {
                    u *= std::min(1.0, (x[1] - tmr_bump::bump_height(x[0])) / ramp_height);
                }
                const double rho_e = inf.p / (inf.gamma - 1.0) + 0.5 * inf.rho * u * u;
                return std::array<double, kNVars>{
                    inf.rho, inf.rho * u,     0.0,
                    rho_e,   inf.rho * inf.k, inf.rho * std::log(inf.omega / omega_ref)};
            };
            state.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
            for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
                state.push_back(project_state(mesh, element_id, initial));
            }
        }
        const double initial_rhs = rhs_inf(solver.compute_rhs(state));

        // --- PTC config ---
        int completed = 0;
        bool converged = false;
        std::string ptc_status = "n/a";
        sst_io::PTCContinuation continuation;
        continuation.step = step_offset;
        SSTModelActivationCounts diagnostic{};
        const auto t_start = std::chrono::steady_clock::now();

        PseudoTransientConfig ptc;
        ptc.cfl_initial = config.get<double>("solver", "ptc_cfl0", 1.0);
        ptc.cfl_growth_max = config.get<double>("solver", "ptc_cfl_growth_max", ptc.cfl_growth_max);
        ptc.max_steps = config.get<int>("solver", "ptc_max_steps", 200);
        ptc.slow_growth_tolerance = config.get<double>("solver", "ptc_slow_growth_tolerance", 0.0);
        ptc.slow_growth_factor = config.get<double>("solver", "ptc_slow_growth_factor", 1.2);
        ptc.fd_eps_rel = config.get<double>("solver", "ptc_fd_eps_rel", ptc.fd_eps_rel);
        ptc.fd_variable_floor = config.get<bool>("solver", "ptc_fd_variable_floor", true);
        ptc.fd_floor_min = config.get<double>("solver", "ptc_fd_floor_min", ptc.fd_floor_min);
        ptc.fd_element_local_floor = config.get<bool>("solver", "ptc_fd_element_local_floor", true);
        ptc.stagnation_window =
            config.get<int>("solver", "ptc_stagnation_window", ptc.stagnation_window);
        ptc.criterion.relative_tol = config.get<double>("solver", "ptc_rel_tol", 1.0e-10);
        ptc.jacobian_max_age = config.get<int>("solver", "ptc_jacobian_max_age", 1);
        ptc.jacobian_reuse_max_cfl =
            config.get<double>("solver", "ptc_jacobian_reuse_max_cfl", 0.0);
        ptc.time_limit_seconds = config.get<double>("solver", "ptc_time_limit", 0.0);
        ptc.max_residual_growth =
            config.get<double>("solver", "ptc_max_residual_growth", ptc.max_residual_growth);
        ptc.verbose = config.get<bool>("solver", "ptc_verbose", true);
        ptc.constrained = config.get<bool>("solver", "ptc_constrained", false);
        ptc.max_relative_change =
            config.get<double>("solver", "ptc_max_relative_change", ptc.max_relative_change);
        ptc.line_search_max_halvings =
            config.get<int>("solver", "ptc_line_search_max_halvings", ptc.line_search_max_halvings);
        ptc.line_search_min_fraction = config.get<double>("solver", "ptc_line_search_min_fraction",
                                                          ptc.line_search_min_fraction);
        ptc.cfl_increase = config.get<double>("solver", "ptc_cfl_increase", ptc.cfl_increase);
        ptc.cfl_decrease = config.get<double>("solver", "ptc_cfl_decrease", ptc.cfl_decrease);
        {
            const std::string list = config.get<std::string>("solver", "ptc_limited_variables", "");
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
            const std::string linear =
                config.get<std::string>("solver", "ptc_linear_solver", "gmres_block_ilu");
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
            // GMRES_BLOCK_ILU operator from the element blocks (not bitwise; default off).
            ptc.gmres_block_operator =
                config.get<bool>("solver", "ptc_gmres_block_operator", ptc.gmres_block_operator);
            ptc.gmres_ortho = config.get<std::string>("solver", "ptc_gmres_ortho", ptc.gmres_ortho);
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
            ptc.line_coupling_ratio =
                config.get<double>("solver", "ptc_line_coupling_ratio", ptc.line_coupling_ratio);
            ptc.jfnk_precond_age =
                config.get<int>("solver", "ptc_jfnk_precond_age", ptc.jfnk_precond_age);
            ptc.jfnk_tol = config.get<double>("solver", "ptc_jfnk_tol", ptc.jfnk_tol);
            ptc.jfnk_max_iters =
                config.get<int>("solver", "ptc_jfnk_max_iters", ptc.jfnk_max_iters);
            ptc.jfnk_refresh_iters =
                config.get<int>("solver", "ptc_jfnk_refresh_iters", ptc.jfnk_refresh_iters);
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
                config.get<std::string>("solver", "ptc_block_ilu_ordering", "mdf");
            if (ilu_order == "natural") {
                ptc.block_ilu_ordering = PTCBlockIluOrdering::NATURAL;
            } else if (ilu_order == "mdf") {
                ptc.block_ilu_ordering = PTCBlockIluOrdering::MDF;
            } else {
                throw std::invalid_argument("solver.ptc_block_ilu_ordering must be natural | mdf");
            }
            ptc.block_ilu_reorder_age =
                config.get<int>("solver", "ptc_block_ilu_reorder_age", ptc.block_ilu_reorder_age);
            ptc.block_ilu_coarse_level =
                config.get<int>("solver", "ptc_block_ilu_coarse_level", ptc.block_ilu_coarse_level);
            ptc.pmg = config.get<bool>("solver", "ptc_pmg", ptc.pmg);
            ptc.pmg_pre_smooth =
                config.get<int>("solver", "ptc_pmg_pre_smooth", ptc.pmg_pre_smooth);
            ptc.pmg_post_smooth =
                config.get<int>("solver", "ptc_pmg_post_smooth", ptc.pmg_post_smooth);
            ptc.pmg_coarse_gmres_iters =
                config.get<int>("solver", "ptc_pmg_coarse_gmres_iters", ptc.pmg_coarse_gmres_iters);
            ptc.pmg_coarse_tol =
                config.get<double>("solver", "ptc_pmg_coarse_tol", ptc.pmg_coarse_tol);
        }
        if (!restart_in.empty() && std::filesystem::exists(restart_in + ".ptc")) {
            const sst_io::PTCContinuation previous = sst_io::read_continuation(restart_in + ".ptc");
            ptc.cfl_initial = previous.next_cfl;
            ptc.initial_trust = previous.trust;
            ptc.criterion.equation_scales = previous.equation_scales;
            ptc.criterion.preset_reference = previous.reference;
        }

        const double max_log_omega_change =
            config.get<double>("solver", "ptc_max_log_omega_change", 2.0);
        PseudoTransientProblem problem = solver.make_pseudo_transient_problem();
        if (ptc.constrained) {
            const auto space = mesh->get_dg_space();
            const double gamma_val = inf.gamma;
            const double max_rel = ptc.max_relative_change;
            problem.max_admissible_fraction =
                [space, gamma_val, max_rel, max_log_omega_change](const State& u, const State& du) {
                    const DView2& phi = space->get_volume_basis_values();
                    const int n_q = static_cast<int>(phi.extent(0));
                    const int n_basis = static_cast<int>(phi.extent(1));
                    auto ok_at = [&](const std::array<double, kNVars>& uq,
                                     const std::array<double, kNVars>& dq, double a) {
                        std::array<double, kNVars> v{};
                        for (int k = 0; k < kNVars; ++k) {
                            v[k] = uq[k] + a * dq[k];
                        }
                        const double rho0 = uq[Layout::DENSITY];
                        const double rho1 = v[Layout::DENSITY];
                        if (!(rho1 > 0.0) || !std::isfinite(rho1)) {
                            return false;
                        }
                        const auto pressure = [&](const std::array<double, kNVars>& w) {
                            return (gamma_val - 1.0) *
                                   (w[Layout::MEAN_TOTAL_ENERGY] -
                                    0.5 *
                                        (w[Layout::MOMENTUM_X] * w[Layout::MOMENTUM_X] +
                                         w[Layout::MOMENTUM_Y] * w[Layout::MOMENTUM_Y]) /
                                        w[Layout::DENSITY]);
                        };
                        const double p0 = pressure(uq);
                        const double p1 = pressure(v);
                        if (!(p1 > 0.0) || !std::isfinite(p1)) {
                            return false;
                        }
                        if (std::abs(rho1 - rho0) > max_rel * std::abs(rho0)) {
                            return false;
                        }
                        if (std::abs(p1 - p0) > max_rel * std::abs(p0)) {
                            return false;
                        }
                        if (max_log_omega_change > 0.0) {
                            const double lw0 = uq[Layout::DENSITY_LOG_OMEGA] / rho0;
                            const double lw1 = v[Layout::DENSITY_LOG_OMEGA] / rho1;
                            if (!std::isfinite(lw1) || std::abs(lw1 - lw0) > max_log_omega_change) {
                                return false;
                            }
                        }
                        return true;
                    };
                    double alpha = 1.0;
                    for (std::size_t e = 0; e < u.size(); ++e) {
                        for (int q = 0; q < n_q; ++q) {
                            std::array<double, kNVars> uq{};
                            std::array<double, kNVars> dq{};
                            for (int i = 0; i < n_basis; ++i) {
                                const double b = phi(q, i);
                                for (int k = 0; k < kNVars; ++k) {
                                    uq[k] += b * u[e](i, k);
                                    dq[k] += b * du[e](i, k);
                                }
                            }
                            if (!(uq[Layout::DENSITY] > 0.0) || ok_at(uq, dq, alpha)) {
                                continue;
                            }
                            double lo = 0.0;
                            double hi = alpha;
                            for (int it = 0; it < 30; ++it) {
                                const double mid = 0.5 * (lo + hi);
                                if (ok_at(uq, dq, mid)) {
                                    lo = mid;
                                } else {
                                    hi = mid;
                                }
                            }
                            alpha = lo;
                        }
                    }
                    return alpha;
                };
        }

        if (config.get<bool>("solver", "jacobian_check", false)) {
            run_jacobian_check(
                problem, state, mesh, output_dir, ptc.fd_eps_rel,
                static_cast<unsigned>(config.get<int>("solver", "jacobian_check_seed", 12345)),
                config.get<int>("solver", "jacobian_check_vectors", 2), ptc.fd_variable_floor,
                ptc.fd_floor_min);
            gmsh::finalize();
            return 0;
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
        problem.on_accepted_record = [&](const PseudoTransientStep& record, const State& s) {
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
            if (live_wall_every > 0 && (step == 0 || step % live_wall_every == 0)) {
                write_profile((live_dir / "profile.csv").string(),
                              config.get<double>("output", "profile_x", 0.75),
                              config.get<int>("output", "profile_points_per_element", 5), s, mesh,
                              omega_ref, inf.mu);
                write_live_field((live_dir / "field.csv").string(), s, mesh, inf);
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
        if (restart_every > 0) {
            problem.on_checkpoint = [&](int step, const State& s,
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
        {
            const std::string history_path = output_dir + "/sst_bump_ptc_history.csv";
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
        }
        const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        std::cout << "PTC status=" << r.stop_reason << " steps=" << r.steps
                  << " global_step=" << continuation.step << " wall_s=" << seconds
                  << " max_relative="
                  << (r.history.empty() ? 0.0 : r.history.back().residual.max_relative)
                  << " next_cfl=" << r.next_cfl << " rejected=" << r.rejected_steps
                  << " jacobian_refreshes=" << r.jacobian_refreshes << "\n";
        if (!restart_out.empty()) {
            sst_io::write_restart_atomic(restart_out, state, continuation.step, &continuation);
        }

        // --- final outputs ---
        SSTModelActivationCounts solver_counts = op->model().activation_counts();
        solver_counts.evaluations -= diagnostic.evaluations;
        solver_counts.k_clipped -= diagnostic.k_clipped;
        solver_counts.production_limited -= diagnostic.production_limited;
        solver_counts.omega_realizability_clipped -= diagnostic.omega_realizability_clipped;
        const auto final_rhs_state = solver.compute_rhs(state);
        const double final_rhs = rhs_inf(final_rhs_state);
        const auto space = mesh->get_dg_space();
        {
            std::ofstream er(output_dir + "/element_residual.csv");
            er << std::setprecision(10)
               << "elem,x,y,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_k,r_rho_log_omega\n";
            const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
            for (int e = 0; e < mesh->get_n_elements(); ++e) {
                const auto& element = mesh->get_element_data(e);
                double xc = 0.0, yc = 0.0;
                for (int q = 0; q < n_q; ++q) {
                    xc += element.quad_points_vol(q, 0) / n_q;
                    yc += element.quad_points_vol(q, 1) / n_q;
                }
                er << e << ',' << xc << ',' << yc;
                for (int v = 0; v < static_cast<int>(final_rhs_state[e].extent(1)); ++v) {
                    double m = 0.0;
                    for (int i = 0; i < static_cast<int>(final_rhs_state[e].extent(0)); ++i) {
                        m = std::max(m, std::abs(final_rhs_state[e](i, v)));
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
            write_live_field((live_dir / "field.csv").string(), state, mesh, inf);
            op->prepare_residual(state, *mesh);
            const DView2& phi = space->get_volume_basis_values();
            const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
            const int n_basis = static_cast<int>(phi.extent(1));
            const double q_inf = 0.5 * inf.rho * inf.u * inf.u;
            std::ofstream field(output_dir + "/field_points.csv");
            field << std::setprecision(10)
                  << "x,y,rho,u,v,vel_mag,vel_mag_over_uinf,p,cp,k,omega,mu_t_over_mu,"
                     "switch_mask\n";
            for (int e = 0; e < mesh->get_n_elements(); ++e) {
                const auto& element = mesh->get_element_data(e);
                for (int q = 0; q < n_q; ++q) {
                    Vec4 cons{};
                    for (int i = 0; i < n_basis; ++i) {
                        const double b = phi(q, i);
                        for (int v = 0; v < 4; ++v) {
                            cons[v] += b * state[e](i, v);
                        }
                    }
                    const Vec4 prim = conserved_to_primitive(cons, inf.gamma);
                    const double vel_mag = std::hypot(prim[1], prim[2]);
                    const double cp = (prim[3] - inf.p) / q_inf;
                    const auto p = op->channel_point_data(e, state[e], element, space, q);
                    field << element.quad_points_vol(q, 0) << ',' << element.quad_points_vol(q, 1)
                          << ',' << prim[0] << ',' << prim[1] << ',' << prim[2] << ',' << vel_mag
                          << ',' << (vel_mag / inf.u) << ',' << prim[3] << ',' << cp << ','
                          << p.turbulent_kinetic_energy << ',' << p.omega << ','
                          << p.turbulent_viscosity / inf.mu << ','
                          << static_cast<int>(p.switch_mask) << '\n';
                }
            }
        }
        const double x_station = config.get<double>("output", "profile_x", 0.75);
        std::ostringstream profile_name;
        profile_name << output_dir << "/profile_x" << x_station << ".csv";
        write_profile(profile_name.str(), x_station,
                      config.get<int>("output", "profile_points_per_element", 5), state, mesh,
                      omega_ref, inf.mu);
        double max_y_plus_1 = 0.0;
        for (const auto& row : rows) {
            if (row.x > 0.1 && row.x < 1.4) {
                max_y_plus_1 = std::max(max_y_plus_1, row.y_plus_1);
            }
        }
        const sst_io::KScan k_scan = sst_io::scan_k(*mesh, state);
        const std::string variant = op->model().variant_name();
        {
            std::ofstream out(output_dir + "/sst_bump_summary.csv");
            out << std::setprecision(12) << "# sst_variant=" << variant << " (must be SST-Vm)\n"
                << "# realizability_limiter="
                << (op->model().realizability() == SSTRealizabilityLimiter::ON ? "ON" : "OFF")
                << "\n"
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
            out << "mach,re_per_length,mu,k_inf,omega_inf,n_elements,order,n_upstream,n_lead,"
                   "n_bump,n_trail,n_downstream,ny,first_dx_wall,x_growth_upstream,x_growth_lead,"
                   "x_growth_downstream,lead_last_over_bump_dx,first_dy,y_growth,"
                   "max_y_plus_1_0.1_lt_x_lt_1.4,initial_rhs_inf,final_rhs_inf,converged,"
                   "completed_steps,cf_x0.97,c_d,cf_x0.6321975,cf_x0.75,cf_x0.8678025,c_d_p,"
                   "c_d_v,c_l\n";
            const MeshParameters& m = mesh_parameters;
            out << mach << ',' << inf.re << ',' << inf.mu << ',' << inf.k << ',' << inf.omega << ','
                << mesh->get_n_elements() << ',' << order << ',' << m.n_upstream << ',' << m.n_lead
                << ',' << m.n_bump << ',' << m.n_trail << ',' << m.n_downstream << ',' << m.ny
                << ',' << m.first_dx_wall << ',' << m.x_growth_upstream << ',' << m.x_growth_lead
                << ',' << m.x_growth_downstream << ',' << m.lead_last_over_bump_dx << ','
                << m.first_dy << ',' << m.y_growth << ',' << max_y_plus_1 << ',' << initial_rhs
                << ',' << final_rhs << ',' << (converged ? 1 : 0) << ',' << completed << ','
                << metrics.cf_097 << ',' << metrics.c_d << ',' << metrics.cf_stations[0] << ','
                << metrics.cf_stations[1] << ',' << metrics.cf_stations[2] << ',' << metrics.c_d_p
                << ',' << metrics.c_d_v << ',' << metrics.c_l << '\n';
        }
        std::cout << "SST bump variant=" << variant << " elements=" << mesh->get_n_elements()
                  << " steps=" << completed << " rhs_inf=" << final_rhs
                  << " cf(0.6321975)=" << metrics.cf_stations[0]
                  << " cf(0.75)=" << metrics.cf_stations[1]
                  << " cf(0.8678025)=" << metrics.cf_stations[2] << " C_D=" << metrics.c_d
                  << " (C_Dp=" << metrics.c_d_p << " C_Dv=" << metrics.c_d_v
                  << ") C_L=" << metrics.c_l << " max y+_1(0.1<x<1.4)=" << max_y_plus_1
                  << " k_clips=" << solver_counts.k_clipped
                  << " negative_k_points=" << k_scan.negative
                  << " converged=" << (converged ? 1 : 0) << "\n";
        if (!converged) {
            status = 2;
        }
    } catch (const std::exception& error) {
        std::cerr << "sst_bump failed: " << error.what() << '\n';
        status = 1;
    }
    gmsh::finalize();
    return status;
}
