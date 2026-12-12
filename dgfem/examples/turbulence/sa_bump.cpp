/**
 * @file sa_bump.cpp
 * @brief NASA TMR 2D bump-in-channel with SA-neg (steady PTC).
 *
 * Copy-adaptation of sa_flat_plate.cpp (same operator, PTC options incl. constrained PTC,
 * restart (incl. solver.restart_every) / mesh-order sequencing, live outputs live/history.csv,
 * live/wall.csv, live/profile.csv with the flat-plate column names). Mesh topology and tags follow
 * w16/bump-channel sst_bump_channel.cpp. Case (https://tmbwg.github.io/turbmodels/bump.html):
 *   - Domain x in [-25, 26.5], lower boundary y_w(x), upper boundary y = 5.
 *   - Lower: symmetry (SLIP_WALL) for -25 <= x < 0 ("UpstreamSymmetry") and 1.5 < x <= 26.5
 *     ("DownstreamSymmetry"); viscous adiabatic wall for 0 <= x <= 1.5 ("Wall") carrying the
 *     bump y = 0.05 sin^4(pi x/0.9 - pi/3) on 0.3 <= x <= 1.2 (dgfem/utils/tmr_bump_geometry.hpp).
 *   - Upper y = 5: symmetry ("Top", SLIP_WALL), as on the TMR BC figure.
 *   - Inflow x = -25 ("Left"): TMR prescribes total pressure / total temperature,
 *     p0/p_inf = (1 + 0.2 M^2)^3.5 = 1.02828, T0/T_inf = 1 + 0.2 M^2 = 1.008, flow along +x.
 *     bc.inflow: total (default) = SUBSONIC_INFLOW_TOTAL with the free stream's p0, T0
 *     (dgfem/boundary/conditions.hpp; outgoing Riemann invariant extrapolated, Blazek Sec. 8.7);
 *     farfield = FAR_FIELD (Riemann) with the free stream. nu_tilde Dirichlet nu_tilde_inf.
 *   - Outflow x = 26.5 ("Right"): OUTFLOW with static p/p_inf = 1 (TMR); zero nu_tilde flux.
 *   - M_inf = 0.2, Re = 3e6 per unit length, T_inf = 540 R, gamma = 1.4, Pr = 0.72, Pr_t = 0.9;
 *     SA free stream nu_tilde_inf = 3 nu_inf (TMR bump_sa.html).
 * Non-dimensionalisation as sa_flat_plate: rho_inf = 1, a_inf = 1, R = 1, L = 1, U_inf = M_inf,
 * p_inf = T_inf = 1/gamma, mu_inf = U_inf/Re (constant, no Sutherland law).
 *
 * Mesh: six-point, five-block structured transfinite quad mesh (gmsh). The wall-tangential
 * spacing at both plate ends (x = 0, 1.5) is mesh.first_dx_wall; the lead [0, 0.3] and trail
 * [1.2, 1.5] blocks grow geometrically from it toward the bump, the bump block [0.3, 1.2] is
 * uniform, and the symmetry blocks grow geometrically from first_dx_wall toward x = -25 / 26.5
 * (ratio printed; keep <= 2). Wall-normal: geometric from the first cell height for
 * mesh.target_first_y_plus with cf = mesh.cf_for_y_plus (0.006 ~ the bump crest) to y = 5.
 *
 * Usage: sa_bump [config.yaml] [output_dir]
 *
 * Outputs: as sa_flat_plate (history columns identical; cf_x0.97 = cf(0.97), cf_x1.90 =
 * cf clamped to the last wall face (the wall ends at 1.5), c_d = (1/1.5) int cf dx along x) plus
 * appended history columns cf_x0.6321975, cf_x0.75, cf_x0.8678025 (TMR comparison stations).
 * wall.csv columns x, cf, y_plus_1, re_x, cp: cf = tangential wall shear / q_inf (signed along
 * +x tangent; traction x-component / t_x), cp = (p_w - p_inf)/q_inf from the interior trace.
 * Profiles (y measured from the analytic wall, y - y_w(x)) at output.profile_x (default 0.75).
 *
 * References: dgfem/examples/turbulence/reference/tmr_bump_sa_finest.csv (TMR SA cf, cp).
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdlib>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/flat_plate_diagnostics.hpp>
#include <dgfem/diagnostics/sst_steady_state_io.hpp>
#include <dgfem/diagnostics/state_transfer.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/reference/mapping.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/solver/element_adjacency.hpp>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/turbulence/sa_neg_coupled_residual.hpp>
#include <dgfem/turbulence/sa_neg_model.hpp>
#include <dgfem/turbulence/sa_neg_state_layout.hpp>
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

using State = std::vector<DView2>;
using Layout = SANegStateLayout;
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
    double nu_tilde = 3.0 * 0.2 / 3.0e6;
    double re = 3.0e6;
};

struct MeshParameters {
    int n_upstream = 24;    // x in [-25, 0], grows from first_dx_wall toward x = -25
    int n_lead = 40;        // x in [0, 0.3], grows from first_dx_wall toward the bump
    int n_bump = 24;        // x in [0.3, 1.2], uniform
    int n_trail = 40;       // x in [1.2, 1.5], mirror of the lead block
    int n_downstream = 24;  // x in [1.5, 26.5], grows from first_dx_wall toward x = 26.5
    int ny = 40;
    double first_dx_wall = 2.0e-5;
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
 * Five transfinite blocks (as w16 sst_bump_channel), tags UpstreamSymmetry / Wall /
 * DownstreamSymmetry / Top / Left / Right. Bottom and top curves of a block run left -> right
 * with the same progression, verticals bottom -> top, so the x-node distribution is the same
 * on the wall and on y = 5 (straight vertical grid lines).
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
    gmsh::model::add("sa_bump");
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
    // gmsh progressions run along the curve (left -> right): blocks whose small cell is at
    // their right end (upstream, trail) use the inverse ratio.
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

/** Mesh parameters from a config section (mesh or sequence_mesh); first_dy from the y+ target. */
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
    DView2 coefficients("sa_bump_initial", n_basis, kNVars);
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
            rhs[e] = DView2("sa_bump_rhs", residual[e].extent(0), residual[e].extent(1));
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

/** Wall faces of the plate: centre x, length, cf, first-cell y+ and Re_x. */
struct WallRow {
    double x = 0.0;
    double length = 0.0;
    double nx = 0.0;
    double ny = -1.0;
    double cf = 0.0;
    double y_plus_1 = 0.0;
    double re_x = 0.0;
    double cp = 0.0;
    double cf_viscous = 0.0;     ///< consistency + SIPG penalty part of cf
    double cf_convective = 0.0;  ///< Rusanov (mirrored-ghost) wall dissipation part of cf
    double tau_x_over_qinf = 0.0;
};

std::vector<WallRow> wall_rows(const State& state, const std::shared_ptr<DGMesh>& mesh,
                               const std::shared_ptr<SANegCoupledResidualOperator>& op,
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
        // Same sign convention as sst_flat_plate: tau_x = -(x-momentum flux) is the traction
        // x-component; on the bump the wall shear along the +x tangent t = (-n_y, n_x) (n the
        // outward element normal, into the wall) is tau_x / t_x.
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
            std::array<double, kNVars> u_q{};
            for (int i = 0; i < n_basis; ++i) {
                for (int variable = 0; variable < kNVars; ++variable) {
                    u_q[variable] += face_data.phi(q, i) * state[face.elem_L](i, variable);
                }
            }
            const double rho_q = u_q[Layout::DENSITY];
            const double p_q =
                (inf.gamma - 1.0) * (u_q[Layout::TOTAL_ENERGY] -
                                     0.5 *
                                         (u_q[Layout::MOMENTUM_X] * u_q[Layout::MOMENTUM_X] +
                                          u_q[Layout::MOMENTUM_Y] * u_q[Layout::MOMENTUM_Y]) /
                                         rho_q);
            p_sum += wq * p_q;
        }
        // face_data.normal is the straight face's constant unit normal, a (2, 1) view
        // (normal(0, 0) = n_x, normal(1, 0) = n_y); t_x = -n_y.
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
        double height = 0.0;  // wall-normal cell height above the analytic wall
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

/**
 * Profile on x = x_station by element point evaluation (as sst_flat_plate): every element whose
 * x-range contains the station is sampled at n_per_element points in its y-range.
 */
void write_profile(const std::string& path, double x_station, int n_per_element, const State& state,
                   const std::shared_ptr<DGMesh>& mesh, double mu) {
    struct Point {
        double y, u, nu_tilde, mu_t_over_mu;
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
            const double nu_tilde = u_q[Layout::DENSITY_NU_TILDE] / rho;
            points.push_back({y - tmr_bump::bump_height(x_station), u_q[Layout::MOMENTUM_X] / rho,
                              nu_tilde, sa_neg_eddy_viscosity(rho, nu_tilde, mu) / mu});
        }
    }
    std::sort(points.begin(), points.end(),
              [](const Point& a, const Point& b) { return a.y < b.y; });
    std::ofstream out(path);
    out << "# x = " << x_station
        << "; y = distance above the analytic wall; mu_t_over_mu = rho nu_tilde fv1 / mu (0 for "
           "nu_tilde < 0)\n"
        << "y,u,nu_tilde,mu_t_over_mu\n"
        << std::setprecision(12);
    for (const auto& point : points) {
        out << point.y << ',' << point.u << ',' << point.nu_tilde << ',' << point.mu_t_over_mu
            << '\n';
    }
}

/**
 * Lightweight 2D cell-center field snapshot (written atomically to live/field.csv) for live
 * pressure (Cp) and velocity-magnitude (|u|/U_inf) contour plots on the bump dashboard.
 */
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
    "mass_weighted_scaled_l2,max_relative,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_nu_tilde,"
    "rhs_inf,cf_x0.97,cf_x1.90,c_d,max_admissible,line_search_halvings,"
    "negative_nu_tilde_points,min_nu_tilde,av_cells,max_av,cf_x0.6321975,cf_x0.75,cf_x0.8678025,"
    "c_d_p,c_d_v,c_l";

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
        << scan.min_nu_tilde << ',' << av.cells << ',' << av.max;
    for (double cf : wall.cf_stations) {
        out << ',' << cf;
    }
    out << ',' << wall.c_d_p << ',' << wall.c_d_v << ',' << wall.c_l << '\n';
}

/**
 * solver.jacobian_check: consistency of the PTC coloured FD Jacobian J with L at `state`. For
 * seeded random v (per-DOF scale max(|u_j|, rms_v(u)), so u + eps v is a relative perturbation),
 * per perturbed variable column c (all, or v restricted to variable c) and eps:
 * D+ = (L(u + eps v) - L(u)) / eps, D- = (L(u) - L(u - eps v)) / eps, and
 * rel_err_J = ||Jv - D+|| / ||D+||, kink = ||D+ - D-|| / ||D+|| (max over the vectors).
 * Smooth + consistent: both -> 0 with eps; kink: kink stays large; inconsistent J (colouring /
 * stencil aliasing): rel_err_J stays large while kink -> 0. Element-wise ||.||_e per output
 * variable (column "all", RMS over the vectors) at the eps with the smallest rel_err_J:
 * output_dir/jacobian_check.csv.
 */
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
              << ")\n";
    const auto t0 = std::chrono::steady_clock::now();
    const auto jmatvec =
        ptc_fd_jacobian_matvec(problem, state, fd_eps_rel, variable_floor, fd_floor_min);
    std::cout << "jacobian_check: Jacobian assembled in "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
              << " s\n";

    const std::vector<double> eps_list{1.0e-3, 1.0e-5, 1.0e-7};
    const int n_eps = static_cast<int>(eps_list.size());
    const int n_cols = n_vars + 1;  // column 0 = all variables, 1 + c = variable c only
    const std::array<const char*, kNVars> names{"rho", "rho_u", "rho_v", "rho_E", "rho_nu_t"};
    // [eps][col] max over vectors; [eps][col][out var] per output variable.
    std::vector<std::vector<double>> err_max(n_eps, std::vector<double>(n_cols, 0.0));
    std::vector<std::vector<double>> kink_max(n_eps, std::vector<double>(n_cols, 0.0));
    std::vector<std::vector<std::vector<double>>> err_var(
        n_eps, std::vector<std::vector<double>>(n_cols, std::vector<double>(n_vars, 0.0)));
    std::vector<std::vector<std::vector<double>>> kink_var = err_var;
    std::vector<int> infeasible(n_eps, 0);
    // Element-wise (column "all") sums of squares over vectors: [eps][(e * n_vars + v)].
    const std::size_t n_ev = static_cast<std::size_t>(n_elem) * n_vars;
    std::vector<std::vector<double>> el_err(n_eps, std::vector<double>(n_ev, 0.0));
    std::vector<std::vector<double>> el_kink = el_err;
    std::vector<std::vector<double>> el_dplus = el_err;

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
                if (problem.max_step) {
                    State delta(static_cast<std::size_t>(n_elem));
                    for (int e = 0; e < n_elem; ++e) {
                        delta[e] = DView2("jacobian_check_delta", n_basis, n_vars);
                        for (int i = 0; i < n_basis; ++i) {
                            for (int v = 0; v < n_vars; ++v) {
                                delta[e](i, v) = -eps * vec[dof(e, i, v)];
                            }
                        }
                    }
                    // Both directions must be admissible (rho, p > 0 at volume points).
                    double a = problem.max_step(state, delta);
                    for (auto& d : delta) {
                        for (int i = 0; i < n_basis; ++i) {
                            for (int v = 0; v < n_vars; ++v) {
                                d(i, v) = -d(i, v);
                            }
                        }
                    }
                    a = std::min(a, problem.max_step(state, delta));
                    if (a < 1.0) {
                        ++infeasible[ie];
                    }
                }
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
                        el_dplus[ie][ev] += dp * dp;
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
    std::cout << "jacobian_check: " << n_vectors << " random vectors (seed " << seed
              << "), max over vectors; rows = perturbed column, per-output-variable "
                 "rel_err_J|kink in brackets\n";
    for (int ie = 0; ie < n_eps; ++ie) {
        for (int col = 0; col < n_cols; ++col) {
            std::cout << "  eps=" << eps_list[ie] << " col=" << std::setw(8)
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
    for (int ie = 0; ie < n_eps; ++ie) {
        std::cout << "jacobian_check summary: eps=" << eps_list[ie]
                  << " rel_err_J(all)=" << err_max[ie][0] << " kink(all)=" << kink_max[ie][0]
                  << " infeasible_probes=" << infeasible[ie] << '\n';
        if (err_max[ie][0] < err_max[best][0]) {
            best = ie;
        }
    }

    const auto space = mesh->get_dg_space();
    const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
    const std::string path = output_dir + "/jacobian_check.csv";
    std::ofstream out(path);
    out << std::setprecision(10) << "elem,x,y";
    for (const char* tag : {"jerr_", "kink_", "dplus_"}) {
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
        for (const auto* arr : {&el_err[best], &el_kink[best], &el_dplus[best]}) {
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
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/sa_bump_config.yaml"));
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
        const double nu_inf = inf.mu / inf.rho;
        inf.nu_tilde = config.get<double>("physics", "nu_tilde_inf_over_nu_inf", 3.0) * nu_inf;
        const double prandtl = config.get<double>("physics", "prandtl", 0.72);
        const double turbulent_prandtl = config.get<double>("physics", "turbulent_prandtl", 0.9);
        const double penalty = config.get<double>("physics", "penalty_prefactor", 5.0);
        if (!(mach > 0.0) || !(inf.re > 0.0)) {
            throw std::invalid_argument("physics.mach, reynolds_per_length > 0");
        }

        // --- mesh ---
        MeshParameters mesh_parameters = read_mesh_parameters(config, "mesh", inf.re);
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

        // --- mean-flow boundaries (primitive {rho, u, v, p}) ---
        const Vec4 freestream_primitive{inf.rho, inf.u, 0.0, inf.p};
        // bc.inflow: "total" (TMR p0/T0 inflow, default) or "farfield" (Riemann free stream).
        const std::string inflow_kind = config.get<std::string>("bc", "inflow", "total");
        std::shared_ptr<BoundaryConditionEuler> inflow;
        if (inflow_kind == "total") {
            // Free-stream totals (R = 1, T_inf = p_inf/rho_inf), with f = 1 + (g-1)/2 M^2:
            // p0 = p f^(g/(g-1)), T0 = T f -> 1.02828 p_inf, 1.008 T_inf at M = 0.2 (TMR).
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
        // TMR: inflow total p/T (bc.inflow, see the file comment), outflow p_inf,
        // top and lower off-wall boundaries symmetry.
        mesh->set_boundary_condition_euler("Left", inflow);
        mesh->set_boundary_condition_euler("Top", symmetry);
        mesh->set_boundary_condition_euler("Right", outflow);
        mesh->set_boundary_condition_euler("UpstreamSymmetry", symmetry);
        mesh->set_boundary_condition_euler("DownstreamSymmetry", symmetry);
        mesh->set_boundary_condition_euler("Wall", wall);  // adiabatic: no isothermal target
        const auto wall_distance = make_wall_distance_field(mesh);  // NO_SLIP_WALL = plate only

        // --- turbulence boundaries ---
        const double nu_tilde_inf = inf.nu_tilde;
        SANegBoundaryProvider turbulence_boundaries = [mesh, nu_tilde_inf](int elem_id,
                                                                           int face_id) {
            const std::string tag = mesh->get_face_boundary_tag(elem_id, face_id);
            if (tag == "Wall") {
                return SANegTurbulenceBoundaryData::wall();
            }
            if (tag == "Left") {
                return SANegTurbulenceBoundaryData::farfield(nu_tilde_inf);
            }
            if (tag == "Right" || tag == "Top" || tag == "UpstreamSymmetry" ||
                tag == "DownstreamSymmetry") {
                return SANegTurbulenceBoundaryData::zero_flux(nu_tilde_inf);
            }
            throw std::runtime_error("unexpected SA boundary face on the bump channel: " + tag);
        };
        auto op = std::make_shared<SANegCoupledResidualOperator>(
            inf.gamma, inf.mu, prandtl, turbulent_prandtl, penalty, wall_distance,
            std::move(turbulence_boundaries),
            // physics.turbulent_flux_scale: 1 = RANS (default); 0 = laminar mean flow.
            config.get<double>("physics", "turbulent_flux_scale", 1.0),
            SANegCoupledResidualOperator::kDefaultWallDistanceFloor, SANegModel{});
        {
            // sa.model_gradient: lifted (default) | broken.
            const std::string gradient = config.get<std::string>("sa", "model_gradient", "lifted");
            if (gradient != "lifted" && gradient != "broken") {
                throw std::invalid_argument("sa.model_gradient must be lifted|broken");
            }
            op->set_use_lifted_gradients(gradient == "lifted");
        }
        {
            // av: Persson-Peraire sensor artificial viscosity (scale = 0 -> off, bit-identical).
            SANegArtificialViscosity av;
            av.scale = config.get<double>("av", "scale", 0.0);
            av.s0_offset = config.get<double>("av", "s0_offset", 4.0);
            av.kappa = config.get<double>("av", "kappa", 1.0);
            av.sensor_variable = config.get<int>("av", "sensor_variable", 0);
            op->set_artificial_viscosity(av);
        }
        SASteadySolver solver(mesh, op);

        // --- initial state: free stream, optional linear no-slip ramp, or restart ---
        const std::string method = config.get<std::string>("solver", "method", "ptc");
        if (method != "ptc") {
            throw std::invalid_argument("solver.method must be ptc (sa_bump)");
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
                throw std::runtime_error("restart_in does not match the mesh / SA state");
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
                return std::array<double, kNVars>{inf.rho, inf.rho * u, 0.0, rho_e,
                                                  inf.rho * inf.nu_tilde};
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
        const auto t_start = std::chrono::steady_clock::now();
        PseudoTransientConfig ptc;
        ptc.cfl_initial = config.get<double>("solver", "ptc_cfl0", 1.0);
        ptc.cfl_growth_max = config.get<double>("solver", "ptc_cfl_growth_max", ptc.cfl_growth_max);
        ptc.max_steps = config.get<int>("solver", "ptc_max_steps", 50);
        ptc.slow_growth_tolerance = config.get<double>("solver", "ptc_slow_growth_tolerance", 0.0);
        ptc.slow_growth_factor = config.get<double>("solver", "ptc_slow_growth_factor", 1.2);
        ptc.fd_eps_rel = config.get<double>("solver", "ptc_fd_eps_rel", ptc.fd_eps_rel);
        ptc.fd_variable_floor = config.get<bool>("solver", "ptc_fd_variable_floor", true);
        ptc.fd_floor_min = config.get<double>("solver", "ptc_fd_floor_min", ptc.fd_floor_min);
        ptc.stagnation_window =
            config.get<int>("solver", "ptc_stagnation_window", ptc.stagnation_window);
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
            // GMRES_BLOCK_ILU operator from the element blocks (not bitwise; default off).
            ptc.gmres_block_operator =
                config.get<bool>("solver", "ptc_gmres_block_operator", ptc.gmres_block_operator);
            ptc.gmres_ortho = config.get<std::string>("solver", "ptc_gmres_ortho", ptc.gmres_ortho);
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

        // --- PTC problem ---
        PseudoTransientProblem problem;
        problem.rhs = [&solver](const State& current) { return solver.compute_rhs(current); };
        problem.stability_rates = [&solver](const State& current) {
            return solver.stability_rates(current);
        };
        const auto space = mesh->get_dg_space();
        StepLimits positivity;
        positivity.gamma = inf.gamma;
        StepLimits constrained_limits = positivity;
        constrained_limits.relative = true;
        constrained_limits.max_relative_change = ptc.max_relative_change;
        constrained_limits.nu_tilde_abs_change = nu_tilde_change_floor * nu_inf;
        // rho > 0, p > 0 at the volume points (Newton step / finite-difference probes).
        problem.max_step = [space, positivity](const State& current, const State& delta) {
            return admissible_fraction(current, delta, *space, positivity);
        };
        problem.fd_feasibility = problem.max_step;
        // admissible_fraction is a minimum over elements (zero deltas never restrict alpha), so
        // its one-element evaluation is exact for the single-element FD probes (O(1) per probe).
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

        // Diagnostic mode: Jacobian / residual-consistency check at the initial (restart) state,
        // no PTC (run_jacobian_check).
        if (const char* eig = std::getenv("DGFEM_EIG_SIGMA")) {
            ptc_report_rightmost_eigenvalues(
                problem, state, ptc.fd_eps_rel, true, std::stod(eig),
                std::getenv("DGFEM_EIG_KRYLOV") ? std::atoi(std::getenv("DGFEM_EIG_KRYLOV")) : 60,
                12, output_dir + "/eigenvector.csv", std::cout, ptc.fd_floor_min);
            gmsh::finalize();
            return 0;
        }
        if (config.get<bool>("solver", "jacobian_check", false)) {
            run_jacobian_check(
                problem, state, mesh, output_dir,
                config.get<double>("solver", "ptc_fd_eps_rel", ptc.fd_eps_rel),
                static_cast<unsigned>(config.get<int>("solver", "jacobian_check_seed", 12345)),
                config.get<int>("solver", "jacobian_check_vectors", 3),
                config.get<bool>("solver", "ptc_fd_variable_floor", true), ptc.fd_floor_min);
            gmsh::finalize();
            return 0;
        }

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
            const std::vector<WallRow> rows = wall_rows(s, mesh, op, inf);
            row.wall = wall_metrics(rows);
            row.scan = scan_nu_tilde(*mesh, s);
            if (live_wall_every > 0 && (step == 0 || step % live_wall_every == 0) &&
                !(step == 0 && skip_step0)) {
                write_wall_rows(live_wall, live_wall_header, "global_step", global, rows);
                live_wall_header = false;
                live_wall.flush();
            }
            // Live velocity / eddy-viscosity profile (overwritten every live_wall_every steps) so
            // the dashboard can show profiles during a segment, not only at its end.
            if (live_wall_every > 0 && (step == 0 || step % live_wall_every == 0)) {
                write_profile((live_dir / "profile.csv").string(),
                              config.get<double>("output", "profile_x", 0.75),
                              config.get<int>("output", "profile_points_per_element", 5), s, mesh,
                              inf.mu);
                write_live_field((live_dir / "field.csv").string(), s, mesh, inf);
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
        // solver.restart_every: every N accepted steps, the end-of-run restart write (same writer,
        // same continuation content), atomically overwriting restart_out.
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
            const std::string history_path = output_dir + "/sa_bump_ptc_history.csv";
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
            sst_io::write_restart_atomic(restart_out, state, continuation.step, &continuation);
        }

        // --- final outputs ---
        const auto final_rhs_state = solver.compute_rhs(state);
        const double final_rhs = rhs_inf(final_rhs_state);
        {
            // Per-element steady residual M^-1 R (max |coefficient| per variable) at the centroid.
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
        const std::vector<WallRow> rows = wall_rows(state, mesh, op, inf);
        const WallMetrics metrics = wall_metrics(rows);
        {
            std::ofstream wall_out(output_dir + "/wall.csv");
            write_wall_rows(wall_out, true, "", 0, rows);
        }
        {
            // Field dump at every volume quadrature point (+ final cell-center live/field.csv).
            write_live_field((live_dir / "field.csv").string(), state, mesh, inf);
            op->prepare_residual(state, *mesh);
            const DView2& phi = space->get_volume_basis_values();
            const int n_q = static_cast<int>(space->get_volume_quad()->weights.extent(0));
            const int n_basis = static_cast<int>(phi.extent(1));
            const double q_inf = 0.5 * inf.rho * inf.u * inf.u;
            std::ofstream field(output_dir + "/field_points.csv");
            field << std::setprecision(10)
                  << "x,y,rho,u,v,vel_mag,vel_mag_over_uinf,p,cp,nu_tilde,mu_t_over_mu,chi,"
                     "production,destruction\n";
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
                    const auto p = op->point_diagnostics(e, state[e], element, space, q);
                    field << element.quad_points_vol(q, 0) << ',' << element.quad_points_vol(q, 1)
                          << ',' << prim[0] << ',' << prim[1] << ',' << prim[2] << ',' << vel_mag
                          << ',' << (vel_mag / inf.u) << ',' << prim[3] << ',' << cp << ','
                          << p.nu_tilde << ',' << p.turbulent_viscosity / inf.mu << ',' << p.chi
                          << ',' << p.production << ',' << p.destruction << '\n';
                }
            }
        }
        const double x_station = config.get<double>("output", "profile_x", 0.75);
        std::ostringstream profile_name;
        profile_name << output_dir << "/profile_x" << x_station << ".csv";
        write_profile(profile_name.str(), x_station,
                      config.get<int>("output", "profile_points_per_element", 5), state, mesh,
                      inf.mu);
        double max_y_plus_1 = 0.0;
        for (const auto& row : rows) {
            if (row.x > 0.1 && row.x < 1.4) {  // plate-end singularities excluded
                max_y_plus_1 = std::max(max_y_plus_1, row.y_plus_1);
            }
        }
        const NuTildeScan nu_scan = scan_nu_tilde(*mesh, state);
        {
            std::ofstream out(output_dir + "/sa_bump_summary.csv");
            out << std::setprecision(12) << "# model=SA-neg\n"
                << "# solver_method=" << method << " constrained=" << (ptc.constrained ? 1 : 0)
                << " max_relative_change=" << ptc.max_relative_change
                << " nu_tilde_change_floor=" << nu_tilde_change_floor << "\n"
                << "# ptc_status=" << ptc_status << "\n"
                << "# restart_in=" << (restart_in.empty() ? "none" : restart_in)
                << " sequence_from=" << (sequencing ? sequence_from : std::string("none"))
                << " step_offset=" << step_offset << " global_step=" << step_offset + completed
                << "\n"
                << "# negative_nu_tilde_points=" << nu_scan.negative << " of " << nu_scan.points
                << " min_nu_tilde=" << nu_scan.min_nu_tilde << "\n"
                << "# wall_distance_floor_activations=" << op->wall_distance_floor_activations()
                << "\n";
            out << "mach,re_per_length,mu,nu_tilde_inf,n_elements,order,n_upstream,n_lead,n_bump,"
                   "n_trail,n_downstream,ny,first_dx_wall,x_growth_upstream,x_growth_lead,"
                   "x_growth_downstream,lead_last_over_bump_dx,first_dy,y_growth,"
                   "max_y_plus_1_0.1_lt_x_lt_1.4,initial_rhs_inf,final_rhs_inf,converged,"
                   "completed_steps,cf_x0.97,c_d,cf_x0.6321975,cf_x0.75,cf_x0.8678025,c_d_p,"
                   "c_d_v,c_l\n";
            const MeshParameters& m = mesh_parameters;
            out << mach << ',' << inf.re << ',' << inf.mu << ',' << inf.nu_tilde << ','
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
        std::cout << "SA bump model=SA-neg elements=" << mesh->get_n_elements()
                  << " steps=" << completed << " rhs_inf=" << final_rhs
                  << " cf(0.6321975)=" << metrics.cf_stations[0]
                  << " cf(0.75)=" << metrics.cf_stations[1]
                  << " cf(0.8678025)=" << metrics.cf_stations[2] << " C_D=" << metrics.c_d
                  << " (C_Dp=" << metrics.c_d_p << " C_Dv=" << metrics.c_d_v
                  << ") C_L=" << metrics.c_l << " max y+_1(0.1<x<1.4)=" << max_y_plus_1
                  << " negative_nu_tilde_points=" << nu_scan.negative
                  << " converged=" << (converged ? 1 : 0) << "\n";
        if (!converged) {
            status = 2;
        }
    } catch (const std::exception& error) {
        std::cerr << "sa_bump failed: " << error.what() << '\n';
        status = 1;
    }
    gmsh::finalize();
    return status;
}
