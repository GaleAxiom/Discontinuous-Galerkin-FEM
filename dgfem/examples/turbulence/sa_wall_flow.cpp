/**
 * @file sa_wall_flow.cpp
 * @brief Periodic SA-neg wall flows: Re_tau channel (body-force driven) and plane Couette.
 *
 * Domain [0, dx] x [0, 2 delta] (delta = 1), periodic in x (Left/Right), no-slip isothermal walls
 * at y = 0 (Bottom) and y = 2 delta (Top); one element in x (a 1D problem in 2D). Mesh and units
 * copied from sst_wall_flow_common.hpp: rho_wall = 1, u_tau = 1, delta = 1, mu = 1/Re_tau,
 * p_wall = T_wall (R = 1), wall-normal bilateral-bump grading to mesh.target_first_y_plus.
 *   - case: channel -> constant body force f = physics.body_force_x (default 1, f delta = tau_w =
 * 1) via SANegCoupledResidualOperator::set_body_force_x (momentum f, energy f u).
 *   - case: couette -> no body force, top wall moving at U_w+ (reference CSV header U_w_plus, or
 *     physics.u_wall_plus, or 2 u+_Reichardt(Re_tau)), bottom wall at rest.
 * physics.mach is the Mach number of the reference velocity (channel: bulk U_b+, Couette: U_w+)
 * at the wall temperature; it fixes p_wall = T_wall = (U_ref/M)^2/gamma unless physics.pressure
 * is given. Wall distance: to both walls. SA boundary data: nu_tilde = 0 on both walls.
 *
 * Solver: built as sa_flat_plate.cpp (PTC only, same solver.ptc_* keys, GMRES + MDF block ILU
 * defaults in the configs, constrained PTC with this driver's admissible fraction, restart_in /
 * restart_out + .ptc continuation).
 *
 * Initial condition: reference.csv (tools/sa_channel_1d.py [--couette] output; columns y/delta,
 * y+, u/u_tau, u+, nu_t/nu, nu~/(u_tau delta), ...; half domain [0, 1], mirrored about the
 * centreline, antisymmetric u for Couette) if given, else Reichardt's law
 * u+ = ln(1 + kappa y+)/kappa + 7.8 (1 - exp(-y+/11) - y+/11 exp(-y+/3)) with
 * nu_tilde = kappa u_tau d (1 - d/(2 delta)).
 *
 * Usage: sa_wall_flow [config.yaml] [output_dir]   (default config: sa_channel_config.yaml)
 *
 * Outputs (<out> = output.dir or argv[2]):
 *   live/history.csv: global_step + the sa_flat_plate history columns (dashboard compatible).
 *     Column mapping for this case: cf_x0.97 = bottom-wall tau_w, cf_x1.90 = top-wall tau_w
 *     (tau_w = -(face x-momentum flux), as sa_flat_plate; both = tau_w+ in u_tau = 1 units, the
 *     top one is negative for Couette), c_d = bulk velocity U_b+.
 *   live/wall.csv: global_step,x,cf,y_plus_1,re_x for the bottom wall (cf = tau_w here).
 *   live/profile.csv and final profile.csv: y,u,nu_tilde,mu_t_over_mu,y_plus,u_plus,
 *     nu_t_over_nu at x = dx/2 (y_plus = min(y, 2 delta - y) Re_tau, u_plus = u/u_tau with the
 *     nominal u_tau = 1).
 *   sa_<case>_ptc_history.csv, element_residual.csv, sa_<case>_summary.csv (tau_w, U_b+, u+ at
 *     y+ = 5, 30, 100 and the centreline, and the reference values if a reference is given).
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdlib>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/flat_plate_diagnostics.hpp>
#include <dgfem/diagnostics/sst_steady_state_io.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/reference/mapping.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/solver/element_adjacency.hpp>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/turbulence/sa_neg_coupled_residual.hpp>
#include <dgfem/turbulence/sa_neg_model.hpp>
#include <dgfem/turbulence/sa_neg_state_layout.hpp>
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

using State = std::vector<DView2>;
using Layout = SANegStateLayout;
constexpr int kNVars = Layout::N_VARIABLES;
constexpr double kKappa = 0.41;

// ---- copied verbatim from sa_flat_plate.cpp (project_state ... scan_nu_tilde) ----
/** L2 projection of a pointwise conserved U5 state into the element's DG space. */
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
    DView2 coefficients("sa_wall_flow_initial", n_basis, kNVars);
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

/** Mass-inverted residual, stability rates and the PTC problem (cf. SSTCoupledSolver). */
class SASteadySolver {
public:
    SASteadySolver(std::shared_ptr<DGMesh> mesh, std::shared_ptr<SANegCoupledResidualOperator> op)
        : mesh_(std::move(mesh)), op_(std::move(op)), assembler_(mesh_, op_),
          mass_inverse_blocks_(assembler_.assemble_mass_inverse_blocks()),
          adjacency_(build_face_adjacency(*mesh_)) {}

    [[nodiscard]] State compute_rhs(const State& state) const {
        const State residual = assembler_.assemble(state);
        State rhs(residual.size());
        for (size_t e = 0; e < residual.size(); ++e) {
            rhs[e] = DView2("sa_wall_flow_rhs", residual[e].extent(0), residual[e].extent(1));
            gemm('N', 'N', 1.0, mass_inverse_blocks_[e], residual[e], 0.0, rhs[e]);
        }
        return rhs;
    }

    [[nodiscard]] std::vector<double> stability_rates(const State& state) const {
        op_->prepare_residual(state, *mesh_);
        const auto space = mesh_->get_dg_space();
        std::vector<double> rates(state.size());
        for (int e = 0; e < mesh_->get_n_elements(); ++e) {
            const DView2 vertices = mesh_->get_element_vertices(e);
            const int n_vertices = static_cast<int>(vertices.extent(0));
            double h_elem = std::numeric_limits<double>::max();
            for (int i = 0; i < n_vertices; ++i) {
                for (int j = i + 1; j < n_vertices; ++j) {
                    h_elem = std::min(h_elem, norm(row2(vertices, i) - row2(vertices, j)));
                }
            }
            rates[e] =
                op_->local_stability_rate(e, state[e], mesh_->get_element_data(e), space, h_elem);
        }
        return rates;
    }

    [[nodiscard]] const std::vector<DView2>& mass_inverse_blocks() const noexcept {
        return mass_inverse_blocks_;
    }
    [[nodiscard]] const std::vector<std::vector<int>>& adjacency() const noexcept {
        return adjacency_;
    }

private:
    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<SANegCoupledResidualOperator> op_;
    DGResidualAssembler assembler_;
    std::vector<DView2> mass_inverse_blocks_;
    std::vector<std::vector<int>> adjacency_;
};

/**
 * Step limits at the volume quadrature points. relative = false: positivity of rho and p only
 * (max_step / FD feasibility); relative = true: additionally |d rho| <= r |rho|, |d p| <= r |p|,
 * |d nu_tilde| <= max(r |nu_tilde|, nu_tilde_abs_change).
 */
struct StepLimits {
    double gamma = 1.4;
    bool relative = false;
    double max_relative_change = 0.2;
    double nu_tilde_abs_change = 0.0;
};

bool point_admissible(const std::array<double, kNVars>& u, const std::array<double, kNVars>& du,
                      double alpha, const StepLimits& limits) {
    std::array<double, kNVars> v{};
    for (int k = 0; k < kNVars; ++k) {
        v[k] = u[k] + alpha * du[k];
    }
    const auto pressure = [&](const std::array<double, kNVars>& w) {
        return (limits.gamma - 1.0) *
               (w[Layout::TOTAL_ENERGY] - 0.5 *
                                              (w[Layout::MOMENTUM_X] * w[Layout::MOMENTUM_X] +
                                               w[Layout::MOMENTUM_Y] * w[Layout::MOMENTUM_Y]) /
                                              w[Layout::DENSITY]);
    };
    const double rho0 = u[Layout::DENSITY];
    const double rho1 = v[Layout::DENSITY];
    if (!(rho1 > 0.0) || !std::isfinite(rho1)) {
        return false;
    }
    const double p1 = pressure(v);
    if (!(p1 > 0.0) || !std::isfinite(p1)) {
        return false;
    }
    if (!limits.relative) {
        return true;
    }
    const double r = limits.max_relative_change;
    if (std::abs(rho1 - rho0) > r * std::abs(rho0)) {
        return false;
    }
    const double p0 = pressure(u);
    if (std::abs(p1 - p0) > r * std::abs(p0)) {
        return false;
    }
    const double nu0 = u[Layout::DENSITY_NU_TILDE] / rho0;
    const double nu1 = v[Layout::DENSITY_NU_TILDE] / rho1;
    return std::abs(nu1 - nu0) <= std::max(r * std::abs(nu0), limits.nu_tilde_abs_change);
}

/**
 * Largest alpha in [0, 1] with every volume quadrature point admissible (point_admissible);
 * per point: alpha kept if admissible, else bisection on [0, alpha] (40 iterations). Points with
 * a non-physical base state (rho <= 0 or p <= 0) are skipped.
 */
double admissible_fraction(const State& u, const State& du, const DGSpace& space,
                           const StepLimits& limits) {
    const DView2& phi = space.get_volume_basis_values();
    const int n_q = static_cast<int>(phi.extent(0));
    const int n_basis = static_cast<int>(phi.extent(1));
    double alpha = 1.0;
    for (size_t e = 0; e < u.size(); ++e) {
        for (int q = 0; q < n_q; ++q) {
            std::array<double, kNVars> uq{};
            std::array<double, kNVars> dq{};
            for (int i = 0; i < n_basis; ++i) {
                for (int k = 0; k < kNVars; ++k) {
                    uq[k] += phi(q, i) * u[e](i, k);
                    dq[k] += phi(q, i) * du[e](i, k);
                }
            }
            if (!point_admissible(uq, dq, 0.0, StepLimits{limits.gamma, false, 0.0, 0.0})) {
                continue;
            }
            if (point_admissible(uq, dq, alpha, limits)) {
                continue;
            }
            double lo = 0.0;
            double hi = alpha;
            for (int it = 0; it < 40; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (point_admissible(uq, dq, mid, limits)) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            alpha = lo;
        }
    }
    return alpha;
}

/** Volume-point scan of nu_tilde: count of negative values and the minimum. */
struct NuTildeScan {
    long long points = 0;
    long long negative = 0;
    double min_nu_tilde = std::numeric_limits<double>::max();
};

NuTildeScan scan_nu_tilde(const DGMesh& mesh, const State& s) {
    const auto space = mesh.get_dg_space();
    const DView2& phi = space->get_volume_basis_values();
    NuTildeScan scan;
    for (const auto& block : s) {
        for (int q = 0; q < static_cast<int>(phi.extent(0)); ++q) {
            double rho = 0.0;
            double rho_nu = 0.0;
            for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                rho += phi(q, i) * block(i, Layout::DENSITY);
                rho_nu += phi(q, i) * block(i, Layout::DENSITY_NU_TILDE);
            }
            const double nu = rho_nu / rho;
            ++scan.points;
            scan.negative += nu < 0.0 ? 1 : 0;
            scan.min_nu_tilde = std::min(scan.min_nu_tilde, nu);
        }
    }
    return scan;
}
// ---- end of the sa_flat_plate.cpp copy ----

/** Wall-flow metrics stored in the sa_flat_plate history columns (see the file comment). */
struct WallMetrics {
    double cf_097 = 0.0;  // bottom-wall tau_w
    double cf_190 = 0.0;  // top-wall tau_w
    double c_d = 0.0;     // bulk velocity U_b
};

// ---- copied verbatim from sa_flat_plate.cpp (history header, AV stats, history row) ----
constexpr const char* kPtcHistoryHeader =
    "step,cfl,step_fraction,rejections,local_limited,jacobian_refreshed,segment_wall_s,"
    "mass_weighted_scaled_l2,max_relative,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_nu_tilde,"
    "rhs_inf,cf_x0.97,cf_x1.90,c_d,max_admissible,line_search_halvings,"
    "negative_nu_tilde_points,min_nu_tilde,av_cells,max_av";

/** Artificial-viscosity summary of the last prepare_residual (av.scale = 0 -> zeros). */
struct AvStats {
    int cells = 0;
    double max = 0.0;
};

AvStats av_stats(const SANegCoupledResidualOperator& op) {
    AvStats stats;
    for (double eps : op.artificial_viscosity_field()) {
        if (eps > 0.0) {
            ++stats.cells;
            stats.max = std::max(stats.max, eps);
        }
    }
    return stats;
}

void write_ptc_history_row(std::ostream& out, long long global_step, const PseudoTransientStep& row,
                           double rhs_max, const WallMetrics& wall, const NuTildeScan& scan,
                           const AvStats& av) {
    out << global_step << ',' << row.cfl << ',' << row.step_fraction << ',' << row.rejections << ','
        << row.locally_limited_elements << ',' << (row.jacobian_refreshed ? 1 : 0) << ','
        << row.wall_seconds << ',' << row.residual.scaled_l2 << ',' << row.residual.max_relative;
    for (double value : row.residual.per_equation) {
        out << ',' << value;
    }
    out << ',' << rhs_max << ',' << wall.cf_097 << ',' << wall.cf_190 << ',' << wall.c_d << ','
        << row.max_admissible << ',' << row.line_search_halvings << ',' << scan.negative << ','
        << scan.min_nu_tilde << ',' << av.cells << ',' << av.max << '\n';
}
// ---- end of the sa_flat_plate.cpp copy ----

/** Half-domain 1D reference read from tools/sa_channel_1d.py output. */
struct ReferenceProfile {
    std::vector<double> y;
    std::vector<double> u;
    std::vector<double> nu_tilde;
    double u_wall = std::numeric_limits<double>::quiet_NaN();  // U_w_plus header (Couette)
    double u_bulk = std::numeric_limits<double>::quiet_NaN();  // U_b_plus header
    double u_centre = std::numeric_limits<double>::quiet_NaN();
    bool antisymmetric_u = false;

    static double header_value(const std::string& line, const std::string& key) {
        const std::size_t position = line.find(key);
        if (position == std::string::npos) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return std::stod(line.substr(position + key.size()));
    }

    static ReferenceProfile read(const std::string& path) {
        std::ifstream input(path);
        if (!input) {
            throw std::runtime_error("cannot open SA reference CSV: " + path);
        }
        ReferenceProfile profile;
        std::string line;
        while (std::getline(input, line)) {
            if (line.empty()) {
                continue;
            }
            if (line.front() == '#') {
                for (auto [key, target] :
                     {std::pair<const char*, double*>{"U_w_plus = ", &profile.u_wall},
                      std::pair<const char*, double*>{"U_b_plus = ", &profile.u_bulk},
                      std::pair<const char*, double*>{"u_centre_plus = ", &profile.u_centre}}) {
                    const double value = header_value(line, key);
                    if (std::isfinite(value)) {
                        *target = value;
                    }
                }
                continue;
            }
            std::stringstream fields(line);
            std::string token;
            std::vector<double> row;
            while (std::getline(fields, token, ',')) {
                try {
                    row.push_back(std::stod(token));
                } catch (const std::exception&) {
                    row.clear();  // the CSV header
                    break;
                }
            }
            if (row.size() < 6) {
                continue;
            }
            profile.y.push_back(row[0]);
            profile.u.push_back(row[2]);
            profile.nu_tilde.push_back(row[5]);
        }
        if (profile.y.size() < 2 || std::abs(profile.y.front()) > 1.0e-10 ||
            std::abs(profile.y.back() - 1.0) > 1.0e-10) {
            throw std::runtime_error("SA reference CSV must cover the half domain [0, 1]: " + path);
        }
        for (std::size_t i = 1; i < profile.y.size(); ++i) {
            if (!(profile.y[i] > profile.y[i - 1])) {
                throw std::runtime_error("SA reference CSV y is not increasing: " + path);
            }
        }
        return profile;
    }

    static double interpolate(const std::vector<double>& x, const std::vector<double>& values,
                              double query) {
        query = std::clamp(query, x.front(), x.back());
        const auto upper = std::upper_bound(x.begin(), x.end(), query);
        if (upper == x.begin()) {
            return values.front();
        }
        if (upper == x.end()) {
            return values.back();
        }
        const std::size_t i = static_cast<std::size_t>(upper - x.begin() - 1);
        const double t = (query - x[i]) / (x[i + 1] - x[i]);
        return values[i] + t * (values[i + 1] - values[i]);
    }

    /** {u, nu_tilde} at full-domain y (height 2). */
    [[nodiscard]] std::array<double, 2> at(double y_full, double height) const {
        const double y_half = std::min(y_full, height - y_full);
        const double u_half = interpolate(y, u, y_half);
        return {antisymmetric_u && y_full > height / 2.0 ? u_wall - u_half : u_half,
                interpolate(y, nu_tilde, y_half)};
    }

    /** u+ at a half-domain y+ (Re_tau scaling). */
    [[nodiscard]] double u_plus_at(double y_plus, double re_tau) const {
        return interpolate(y, u, y_plus / re_tau);
    }
};

double reichardt_u_plus(double y_plus) {
    return std::log(1.0 + kKappa * y_plus) / kKappa +
           7.8 * (1.0 - std::exp(-y_plus / 11.0) - (y_plus / 11.0) * std::exp(-y_plus / 3.0));
}

/** Wall faces: centre x, tau_w = -(x-momentum flux) (sa_flat_plate convention), first y+. */
struct WallRow {
    double x = 0.0;
    double length = 0.0;
    double tau_w = 0.0;
    double y_plus_1 = 0.0;
};

std::vector<WallRow> wall_rows(const State& state, const std::shared_ptr<DGMesh>& mesh,
                               const std::shared_ptr<SANegCoupledResidualOperator>& op,
                               const std::string& tag, double height) {
    std::vector<WallRow> rows;
    const auto space = mesh->get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != tag) {
            continue;
        }
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto diagnostic = op->compute_wall_momentum_flux_diagnostic(
            face.elem_L, state[face.elem_L], face_data,
            mesh->get_boundary_condition_euler(face.elem_L, face.face_L), space);
        const double tau_w = -diagnostic.total();
        double x_sum = 0.0;
        const int n_face_q = static_cast<int>(face_data.quad_points.extent(0));
        for (int q = 0; q < n_face_q; ++q) {
            x_sum += face_data.quad_points(q, 0);
        }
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
        double ymin = std::numeric_limits<double>::max();
        double ymax = std::numeric_limits<double>::lowest();
        for (int v = 0; v < static_cast<int>(vertices.extent(0)); ++v) {
            ymin = std::min(ymin, vertices(v, 1));
            ymax = std::max(ymax, vertices(v, 1));
        }
        const double cell = tag == "Top" ? height - ymin : ymax;
        WallRow row;
        row.x = x_sum / n_face_q;
        row.length = face_data.length(0, 0);
        row.tau_w = tau_w;
        const double u_tau = std::sqrt(std::abs(tau_w) / density);
        row.y_plus_1 = cell * u_tau * density / op->molecular_viscosity();
        rows.push_back(row);
    }
    std::sort(rows.begin(), rows.end(),
              [](const WallRow& a, const WallRow& b) { return a.x < b.x; });
    return rows;
}

double mean_tau_w(const std::vector<WallRow>& rows) {
    double sum = 0.0;
    double length = 0.0;
    for (const auto& row : rows) {
        sum += row.tau_w * row.length;
        length += row.length;
    }
    return length > 0.0 ? sum / length : 0.0;
}

void write_wall_rows(std::ostream& out, bool header, const std::string& prefix_name,
                     long long prefix_value, const std::vector<WallRow>& rows, double re_bulk) {
    if (header) {
        out << (prefix_name.empty() ? std::string() : prefix_name + ",") << "x,cf,y_plus_1,re_x\n";
    }
    out << std::setprecision(12);
    for (const auto& row : rows) {
        if (!prefix_name.empty()) {
            out << prefix_value << ',';
        }
        out << row.x << ',' << row.tau_w << ',' << row.y_plus_1 << ',' << re_bulk << '\n';
    }
}

/** Area-averaged streamwise velocity (rho u / rho at the volume points). */
double bulk_velocity(const State& state, const std::shared_ptr<DGMesh>& mesh) {
    const auto space = mesh->get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    double sum = 0.0;
    double area = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& element = mesh->get_element_data(e);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
            double rho = 0.0;
            double rho_u = 0.0;
            for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                rho += phi(q, i) * state[e](i, Layout::DENSITY);
                rho_u += phi(q, i) * state[e](i, Layout::MOMENTUM_X);
            }
            sum += w * rho_u / rho;
            area += w;
        }
    }
    return sum / area;
}

struct ProfilePoint {
    double y, u, nu_tilde, mu_t_over_mu;
};

/** Profile on x = x_station by element point evaluation (as sa_flat_plate's write_profile). */
std::vector<ProfilePoint> sample_profile(double x_station, int n_per_element, const State& state,
                                         const std::shared_ptr<DGMesh>& mesh, double mu) {
    std::vector<ProfilePoint> points;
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
            const double nu_tilde = u_q[Layout::DENSITY_NU_TILDE] / rho;
            points.push_back({y, u_q[Layout::MOMENTUM_X] / rho, nu_tilde,
                              sa_neg_eddy_viscosity(rho, nu_tilde, mu) / mu});
        }
    }
    std::sort(points.begin(), points.end(),
              [](const ProfilePoint& a, const ProfilePoint& b) { return a.y < b.y; });
    return points;
}

void write_profile(const std::string& path, const std::vector<ProfilePoint>& points, double height,
                   double re_tau) {
    std::ofstream out(path);
    out << "# mu_t_over_mu = rho nu_tilde fv1 / mu (0 for nu_tilde < 0); y_plus = min(y, H - y) "
           "Re_tau; u_plus = u / u_tau (nominal u_tau = 1); nu_t_over_nu = mu_t_over_mu (rho = "
           "rho_w = 1 up to O(M^2))\n"
        << "y,u,nu_tilde,mu_t_over_mu,y_plus,u_plus,nu_t_over_nu\n"
        << std::setprecision(12);
    for (const auto& point : points) {
        out << point.y << ',' << point.u << ',' << point.nu_tilde << ',' << point.mu_t_over_mu
            << ',' << std::min(point.y, height - point.y) * re_tau << ',' << point.u << ','
            << point.mu_t_over_mu << '\n';
    }
}

/** u+ at y+ on the bottom half (linear interpolation of the sampled profile). */
double profile_u_plus(const std::vector<ProfilePoint>& points, double y_plus, double re_tau) {
    const double y = y_plus / re_tau;
    for (std::size_t i = 1; i < points.size(); ++i) {
        if (points[i].y >= y && points[i - 1].y <= y && points[i].y > points[i - 1].y) {
            const double t = (y - points[i - 1].y) / (points[i].y - points[i - 1].y);
            return points[i - 1].u + t * (points[i].u - points[i - 1].u);
        }
    }
    return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        const config::YamlConfig config(config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/sa_channel_config.yaml"));
        const std::string output_dir =
            argc > 2 ? argv[2] : config.require<std::string>("output", "dir");
        std::filesystem::create_directories(output_dir);

        const std::string case_name = config.get<std::string>("case", "type", "channel");
        if (case_name != "channel" && case_name != "couette") {
            throw std::invalid_argument("case.type must be channel | couette");
        }
        const bool couette = case_name == "couette";
        const std::string name = "sa_" + case_name;

        // --- physics (u_tau = 1, delta = 1, rho_wall = 1, see the file comment) ---
        const int re_tau = config.require<int>("physics", "re_tau");
        const double height = config.get<double>("mesh", "height", 2.0);
        if (std::abs(height - 2.0) > 1.0e-12) {
            throw std::invalid_argument("sa_wall_flow requires mesh.height = 2 (delta = 1)");
        }
        const int order = config.get<int>("mesh", "order", 2);
        const double target_first_y_plus = config.get<double>("mesh", "target_first_y_plus", 1.0);
        const double grading = config.get<double>("mesh", "bilateral_bump_ratio", 3.0);
        // As sst_wall_flow_common: the bilateral bump's first wall cell is about 2 mesh_dx.
        const double mesh_dx = target_first_y_plus / (2.0 * static_cast<double>(re_tau));
        const double gamma = config.get<double>("physics", "gamma", 1.4);
        const double mu = config.get<double>("physics", "molecular_viscosity", 1.0 / re_tau);
        const double prandtl = config.get<double>("physics", "prandtl", 0.72);
        const double turbulent_prandtl = config.get<double>("physics", "turbulent_prandtl", 0.9);
        const double penalty = config.get<double>("physics", "penalty_prefactor", 5.0);
        const double body_force =
            config.get<double>("physics", "body_force_x", couette ? 0.0 : 1.0);
        if (couette && body_force != 0.0) {
            throw std::invalid_argument("couette needs physics.body_force_x = 0");
        }

        const std::string reference_path = config.get<std::string>("reference", "csv", "");
        ReferenceProfile reference;
        const bool have_reference = !reference_path.empty();
        if (have_reference) {
            reference = ReferenceProfile::read(reference_path);
            reference.antisymmetric_u = couette;
        }
        const double re = static_cast<double>(re_tau);
        double u_wall = config.get<double>("physics", "u_wall_plus", 0.0);
        if (couette && !(u_wall > 0.0)) {
            u_wall = have_reference && std::isfinite(reference.u_wall) ? reference.u_wall
                                                                       : 2.0 * reichardt_u_plus(re);
        }
        if (have_reference && couette) {
            reference.u_wall = u_wall;
        }
        double u_ref = couette
                           ? u_wall
                           : (have_reference && std::isfinite(reference.u_bulk)
                                  ? reference.u_bulk
                                  : config.get<double>("physics", "bulk_velocity_estimate", 15.9));
        const double mach = config.get<double>("physics", "mach", 0.1);
        if (!(mach > 0.0)) {
            throw std::invalid_argument("physics.mach must be positive");
        }
        const double wall_temperature = config.get<double>("physics", "wall_temperature",
                                                           (u_ref / mach) * (u_ref / mach) / gamma);
        const double pressure = config.get<double>("physics", "pressure", wall_temperature);
        const double rho_wall = pressure / wall_temperature;
        const double nu_inf = mu / rho_wall;

        gmsh::clear();
        auto mesh = MeshCreator::create_rectangular_mesh(mesh_dx, false, 0.0, mesh_dx, 0.0, height,
                                                         MeshGrading::BilateralBump, grading);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), kNVars);
        mesh->set_periodic_boundaries("Left", "Right");
        auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                             Vec4{rho_wall, 0.0, 0.0, pressure});
        wall->set_isothermal_wall_temperature(wall_temperature);
        mesh->set_boundary_condition_euler("Bottom", wall);
        if (couette) {
            auto moving = std::make_shared<BoundaryConditionEuler>(
                BCTypeEuler::NO_SLIP_WALL, Vec4{rho_wall, u_wall, 0.0, pressure});
            moving->set_isothermal_wall_temperature(wall_temperature);
            mesh->set_boundary_condition_euler("Top", moving);
        } else {
            mesh->set_boundary_condition_euler("Top", wall);
        }
        std::cout << name << " mesh: elements=" << mesh->get_n_elements() << " dx=" << mesh_dx
                  << " order=" << order << " p_wall=T_wall=" << pressure << " U_ref=" << u_ref
                  << " body_force=" << body_force << (couette ? " U_w=" : "")
                  << (couette ? std::to_string(u_wall) : std::string()) << "\n";
        const auto wall_distance = make_wall_distance_field(mesh);  // both walls

        SANegBoundaryProvider turbulence_boundaries = [mesh](int elem_id, int face_id) {
            const std::string tag = mesh->get_face_boundary_tag(elem_id, face_id);
            if (tag != "Bottom" && tag != "Top") {
                throw std::runtime_error("unexpected SA boundary face in the periodic channel: " +
                                         tag);
            }
            return SANegTurbulenceBoundaryData::wall();
        };
        auto op = std::make_shared<SANegCoupledResidualOperator>(
            gamma, mu, prandtl, turbulent_prandtl, penalty, wall_distance,
            std::move(turbulence_boundaries),
            config.get<double>("physics", "turbulent_flux_scale", 1.0),
            SANegCoupledResidualOperator::kDefaultWallDistanceFloor, SANegModel{});
        op->set_body_force_x(body_force);
        {
            const std::string gradient = config.get<std::string>("sa", "model_gradient", "lifted");
            if (gradient != "lifted" && gradient != "broken") {
                throw std::invalid_argument("sa.model_gradient must be lifted|broken");
            }
            op->set_use_lifted_gradients(gradient == "lifted");
        }
        {
            SANegArtificialViscosity av;
            av.scale = config.get<double>("av", "scale", 0.0);
            av.s0_offset = config.get<double>("av", "s0_offset", 4.0);
            av.kappa = config.get<double>("av", "kappa", 1.0);
            av.sensor_variable = config.get<int>("av", "sensor_variable", 0);
            op->set_artificial_viscosity(av);
        }
        SASteadySolver solver(mesh, op);

        // --- initial state: 1D reference, Reichardt profile, or restart ---
        const std::string method = config.get<std::string>("solver", "method", "ptc");
        if (method != "ptc") {
            throw std::invalid_argument("solver.method must be ptc (sa_wall_flow)");
        }
        const std::string restart_in = config.get<std::string>("solver", "restart_in", "");
        const std::string restart_out = config.get<std::string>("solver", "restart_out", "");
        State state;
        long long step_offset = 0;
        if (!restart_in.empty()) {
            state = sst_io::read_state(restart_in, &step_offset);
            if (static_cast<int>(state.size()) != mesh->get_n_elements() ||
                static_cast<int>(state[0].extent(1)) != kNVars) {
                throw std::runtime_error("restart_in does not match the mesh / SA state");
            }
        } else {
            const double u_centre_analytic = reichardt_u_plus(re);
            const auto initial = [&](const Vec2& x) {
                const double y = x[1];
                const double d = std::min(y, height - y);
                double u = 0.0;
                double nu_tilde = 0.0;
                if (have_reference) {
                    const auto values = reference.at(y, height);
                    u = values[0];
                    nu_tilde = values[1];
                } else {
                    const double u_half = reichardt_u_plus(d * re);
                    u = couette ? (y > height / 2.0 ? u_wall - u_half : u_half) *
                                      (0.5 * u_wall / u_centre_analytic)
                                : u_half;
                    nu_tilde = kKappa * d * (1.0 - 0.5 * d);
                }
                const double rho_e = pressure / (gamma - 1.0) + 0.5 * rho_wall * u * u;
                return std::array<double, kNVars>{rho_wall, rho_wall * u, 0.0, rho_e,
                                                  rho_wall * nu_tilde};
            };
            state.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
            for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
                state.push_back(project_state(mesh, element_id, initial));
            }
        }
        const double initial_rhs = rhs_inf(solver.compute_rhs(state));

        sst_io::PTCContinuation continuation;
        continuation.step = step_offset;
        const auto t_start = std::chrono::steady_clock::now();
        // ---- copied verbatim from sa_flat_plate.cpp (PTC configuration) ----
        PseudoTransientConfig ptc;
        ptc.cfl_initial = config.get<double>("solver", "ptc_cfl0", 1.0);
        ptc.cfl_growth_max = config.get<double>("solver", "ptc_cfl_growth_max", ptc.cfl_growth_max);
        ptc.max_steps = config.get<int>("solver", "ptc_max_steps", 50);
        ptc.slow_growth_tolerance = config.get<double>("solver", "ptc_slow_growth_tolerance", 0.0);
        ptc.slow_growth_factor = config.get<double>("solver", "ptc_slow_growth_factor", 1.2);
        ptc.fd_variable_floor = config.get<bool>("solver", "ptc_fd_variable_floor", true);
        ptc.fd_floor_min = config.get<double>("solver", "ptc_fd_floor_min", ptc.fd_floor_min);
        ptc.criterion.relative_tol = config.get<double>("solver", "ptc_rel_tol", 1.0e-10);
        ptc.jacobian_max_age = config.get<int>("solver", "ptc_jacobian_max_age", 1);
        ptc.time_limit_seconds = config.get<double>("solver", "ptc_time_limit", 0.0);
        ptc.max_residual_growth =
            config.get<double>("solver", "ptc_max_residual_growth", ptc.max_residual_growth);
        ptc.verbose = config.get<bool>("solver", "ptc_verbose", true);
        // Constrained PTC + line search (default ON here); ptc_limited_variables is a
        // comma-separated list of variable indices (only used by the default limiter, which this
        // driver replaces with its own max_admissible_fraction).
        ptc.constrained = config.get<bool>("solver", "ptc_constrained", true);
        ptc.max_relative_change =
            config.get<double>("solver", "ptc_max_relative_change", ptc.max_relative_change);
        ptc.line_search_max_halvings =
            config.get<int>("solver", "ptc_line_search_max_halvings", ptc.line_search_max_halvings);
        ptc.line_search_min_fraction = config.get<double>("solver", "ptc_line_search_min_fraction",
                                                          ptc.line_search_min_fraction);
        ptc.cfl_increase = config.get<double>("solver", "ptc_cfl_increase", ptc.cfl_increase);
        ptc.cfl_decrease = config.get<double>("solver", "ptc_cfl_decrease", ptc.cfl_decrease);
        const double nu_tilde_change_floor =
            config.get<double>("solver", "ptc_nu_tilde_change_floor", 10.0);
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
            // Linear solver of the PTC step: klu | gmres_ilu | gmres_block_ilu | gmres_line |
            // jfnk (default), as sst_flat_plate.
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
        // ---- end of the sa_flat_plate.cpp copy ----

        // --- PTC problem (as sa_flat_plate) ---
        PseudoTransientProblem problem;
        problem.rhs = [&solver](const State& current) { return solver.compute_rhs(current); };
        problem.stability_rates = [&solver](const State& current) {
            return solver.stability_rates(current);
        };
        const auto space = mesh->get_dg_space();
        StepLimits positivity;
        positivity.gamma = gamma;
        StepLimits constrained_limits = positivity;
        constrained_limits.relative = true;
        constrained_limits.max_relative_change = ptc.max_relative_change;
        constrained_limits.nu_tilde_abs_change = nu_tilde_change_floor * nu_inf;
        problem.max_step = [space, positivity](const State& current, const State& delta) {
            return admissible_fraction(current, delta, *space, positivity);
        };
        problem.fd_feasibility = problem.max_step;
        problem.fd_element_feasibility = [space, positivity](const DView2& u_e,
                                                             const DView2& du_e) {
            return admissible_fraction(State{u_e}, State{du_e}, *space, positivity);
        };
        problem.max_admissible_fraction = [space, constrained_limits](const State& current,
                                                                      const State& delta) {
            return admissible_fraction(current, delta, *space, constrained_limits);
        };
        problem.adjacency = solver.adjacency();
        problem.mass_matrices = mass_matrices_from_inverse(solver.mass_inverse_blocks());
        problem.equation_scales = [mass = problem.mass_matrices](const State& u) {
            return conserved_equation_scales(u, mass, {Layout::MOMENTUM_X, Layout::MOMENTUM_Y});
        };

        const double x_station = 0.5 * mesh_dx;
        const int points_per_element = config.get<int>("output", "profile_points_per_element", 5);
        const auto metrics_of = [&](const State& s, std::vector<WallRow>* bottom_out) {
            const std::vector<WallRow> bottom = wall_rows(s, mesh, op, "Bottom", height);
            const std::vector<WallRow> top = wall_rows(s, mesh, op, "Top", height);
            WallMetrics metrics{mean_tau_w(bottom), mean_tau_w(top), bulk_velocity(s, mesh)};
            if (bottom_out != nullptr) {
                *bottom_out = bottom;
            }
            return metrics;
        };

        struct StepExtras {
            double rhs_inf = 0.0;
            WallMetrics wall;
            NuTildeScan scan;
            AvStats av;
        };
        std::vector<StepExtras> extras;
        const int live_wall_every = config.get<int>("solver", "live_wall_every", 1);
        const std::filesystem::path live_dir = std::filesystem::path(output_dir) / "live";
        std::filesystem::create_directories(live_dir);
        const bool live_history_new = !std::filesystem::exists(live_dir / "history.csv");
        const bool live_wall_new = !std::filesystem::exists(live_dir / "wall.csv");
        std::ofstream live_history(live_dir / "history.csv", std::ios::app);
        std::ofstream live_wall(live_dir / "wall.csv", std::ios::app);
        live_history << std::setprecision(10);
        if (live_history_new) {
            live_history << "global_step," << kPtcHistoryHeader << '\n' << std::flush;
        }
        bool live_wall_header = live_wall_new;
        const bool skip_step0 = !restart_in.empty() && !live_history_new;
        problem.on_accepted_record = [&](const PseudoTransientStep& record, const State& s) {
            const int step = record.step;
            const long long global = step_offset + step;
            StepExtras row;
            row.rhs_inf = rhs_inf(solver.compute_rhs(s));
            row.av = av_stats(*op);  // prepare_residual(s) just ran in compute_rhs
            std::vector<WallRow> bottom;
            row.wall = metrics_of(s, &bottom);
            row.scan = scan_nu_tilde(*mesh, s);
            const bool live_step =
                live_wall_every > 0 && (step == 0 || step % live_wall_every == 0);
            if (live_step && !(step == 0 && skip_step0)) {
                write_wall_rows(live_wall, live_wall_header, "global_step", global, bottom,
                                row.wall.c_d * height * rho_wall / mu);
                live_wall_header = false;
                live_wall.flush();
            }
            if (live_step) {
                write_profile((live_dir / "profile.csv").string(),
                              sample_profile(x_station, points_per_element, s, mesh, mu), height,
                              re);
            }
            if (static_cast<int>(extras.size()) != step) {
                throw std::runtime_error("PTC step observer out of order");
            }
            extras.push_back(row);
            if (!(step == 0 && skip_step0)) {
                live_history << global << ',';
                write_ptc_history_row(live_history, global, record, row.rhs_inf, row.wall, row.scan,
                                      row.av);
                live_history.flush();
            }
        };
        const PseudoTransientResult r = PseudoTransientNewtonSolver(ptc).solve(problem, state);
        state = r.state;
        continuation.step = step_offset + r.steps;
        continuation.next_cfl = r.next_cfl;
        continuation.trust = r.trust;
        continuation.reference = r.reference;
        continuation.equation_scales = r.equation_scales;
        {
            const std::string history_path = output_dir + "/" + name + "_ptc_history.csv";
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
                                      extra.wall, extra.scan, extra.av);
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
            sst_io::write_state(restart_out, state, continuation.step);
            sst_io::write_continuation(restart_out + ".ptc", continuation);
        }

        // --- final outputs ---
        const auto final_rhs_state = solver.compute_rhs(state);
        const double final_rhs = rhs_inf(final_rhs_state);
        {
            std::ofstream er(output_dir + "/element_residual.csv");
            er << std::setprecision(10)
               << "elem,x,y,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_nu_tilde\n";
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
        std::vector<WallRow> bottom;
        const WallMetrics metrics = metrics_of(state, &bottom);
        const std::vector<WallRow> top = wall_rows(state, mesh, op, "Top", height);
        {
            std::ofstream wall_out(output_dir + "/wall.csv");
            wall_out << std::setprecision(12) << "wall,x,tau_w,y_plus_1\n";
            for (const auto& row : bottom) {
                wall_out << "bottom," << row.x << ',' << row.tau_w << ',' << row.y_plus_1 << '\n';
            }
            for (const auto& row : top) {
                wall_out << "top," << row.x << ',' << row.tau_w << ',' << row.y_plus_1 << '\n';
            }
        }
        const std::vector<ProfilePoint> profile =
            sample_profile(x_station, points_per_element, state, mesh, mu);
        write_profile(output_dir + "/profile.csv", profile, height, re);
        const std::array<double, 3> y_plus_samples{5.0, 30.0, 100.0};
        std::array<double, 4> u_plus{};
        std::array<double, 4> u_plus_ref{};
        u_plus_ref.fill(std::numeric_limits<double>::quiet_NaN());
        for (int i = 0; i < 3; ++i) {
            u_plus[i] = profile_u_plus(profile, y_plus_samples[i], re);
            if (have_reference) {
                u_plus_ref[i] = reference.u_plus_at(y_plus_samples[i], re);
            }
        }
        u_plus[3] = profile_u_plus(profile, re * (0.5 * height - 1.0e-12), re);
        if (have_reference) {
            u_plus_ref[3] = reference.u.back();
        }
        const NuTildeScan nu_scan = scan_nu_tilde(*mesh, state);
        double y_plus_1 = 0.0;
        for (const auto& row : bottom) {
            y_plus_1 = std::max(y_plus_1, row.y_plus_1);
        }
        {
            std::ofstream out(output_dir + "/" + name + "_summary.csv");
            out << std::setprecision(12) << "# model=SA-neg case=" << case_name << "\n"
                << "# ptc_status=" << r.stop_reason << " constrained=" << (ptc.constrained ? 1 : 0)
                << "\n"
                << "# restart_in=" << (restart_in.empty() ? "none" : restart_in)
                << " reference=" << (have_reference ? reference_path : std::string("none"))
                << " global_step=" << continuation.step << "\n"
                << "# negative_nu_tilde_points=" << nu_scan.negative << " of " << nu_scan.points
                << " min_nu_tilde=" << nu_scan.min_nu_tilde << "\n"
                << "# expected tau_w = " << (couette ? 1.0 : body_force) << " (u_tau = 1)\n";
            out << "re_tau,n_elements,order,first_y_plus,initial_rhs_inf,final_rhs_inf,converged,"
                   "steps,tau_w_bottom,tau_w_top,u_bulk_plus,u_plus_5,u_plus_30,u_plus_100,"
                   "u_plus_centre,ref_u_bulk_plus,ref_u_plus_5,ref_u_plus_30,ref_u_plus_100,"
                   "ref_u_plus_centre\n";
            out << re_tau << ',' << mesh->get_n_elements() << ',' << order << ',' << y_plus_1 << ','
                << initial_rhs << ',' << final_rhs << ',' << (r.converged ? 1 : 0) << ',' << r.steps
                << ',' << metrics.cf_097 << ',' << metrics.cf_190 << ',' << metrics.c_d << ','
                << u_plus[0] << ',' << u_plus[1] << ',' << u_plus[2] << ',' << u_plus[3] << ','
                << (have_reference ? reference.u_bulk : std::numeric_limits<double>::quiet_NaN())
                << ',' << u_plus_ref[0] << ',' << u_plus_ref[1] << ',' << u_plus_ref[2] << ','
                << u_plus_ref[3] << '\n';
        }
        std::cout << name << " elements=" << mesh->get_n_elements() << " steps=" << r.steps
                  << " rhs_inf=" << final_rhs << " tau_w(bottom,top)=" << metrics.cf_097 << ","
                  << metrics.cf_190 << " U_b+=" << metrics.c_d
                  << " u+(5,30,100,centre)=" << u_plus[0] << "," << u_plus[1] << "," << u_plus[2]
                  << "," << u_plus[3] << " first y+=" << y_plus_1
                  << " negative_nu_tilde_points=" << nu_scan.negative
                  << " converged=" << (r.converged ? 1 : 0) << "\n";
    } catch (const std::exception& error) {
        std::cerr << "sa_wall_flow failed: " << error.what() << '\n';
        status = 1;
    }
    gmsh::finalize();
    return status;
}
