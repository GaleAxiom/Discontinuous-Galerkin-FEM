/**
 * @file sst_channel.cpp
 * @brief Bounded implicit SST channel driver for the W6 Re_tau=180/550 validation cases.
 *
 * The channel is [0, dx] x [0, 2 delta], periodic in x and no-slip/isothermal at both walls.
 * The streamwise body force is per unit volume and its f*u work is included by the coupled
 * residual.  The checked-in configuration intentionally keeps the default run short; production
 * profile studies should increase solver.max_steps only after the reference initialization and
 * residual history have been inspected.
 *
 * Usage: sst_channel [config.yaml] [output_dir]
 * The reference CSV is written by tools/sst_channel_1d.py --compressible and uses the columns
 * y, u, k, omega, rho, and T documented by that script.  The driver interpolates those fields
 * and L2-projects them into the p=2 DG space.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/turbulence/sst_boundary.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/utils/yaml_config.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>
#include <filesystem>

#include <algorithm>
#include <fstream>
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

struct ReferenceProfile {
    std::vector<double> y;
    std::vector<double> u;
    std::vector<double> k;
    std::vector<double> omega;
    std::vector<double> rho;
    std::vector<double> temperature;

    static ReferenceProfile read(const std::string& path) {
        if (path.empty()) {
            throw std::invalid_argument("reference.csv must be provided for SST channel startup");
        }
        std::ifstream input(path);
        if (!input) {
            throw std::runtime_error("cannot open SST channel reference CSV: " + path);
        }
        ReferenceProfile profile;
        std::string line;
        while (std::getline(input, line)) {
            if (line.empty() || line.front() == '#') {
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
            if (row.size() < 14) {
                continue;
            }
            profile.y.push_back(row[0]);
            profile.u.push_back(row[2]);
            profile.k.push_back(row[4]);
            profile.omega.push_back(row[6]);
            profile.rho.push_back(row[12]);
            profile.temperature.push_back(row[13]);
        }
        if (profile.y.size() < 2) {
            throw std::runtime_error("SST channel reference CSV has fewer than two data rows: " +
                                     path);
        }
        for (std::size_t i = 1; i < profile.y.size(); ++i) {
            if (!(profile.y[i] > profile.y[i - 1]) || profile.omega[i] <= 0.0 ||
                profile.k[i] < 0.0) {
                throw std::runtime_error("SST channel reference CSV is not monotone/admissible");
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

    [[nodiscard]] std::array<double, 5> at(double y_full, double height) const {
        const double y_half = std::clamp(std::min(y_full, height - y_full), y.front(), y.back());
        return {interpolate(y, u, y_half), interpolate(y, k, y_half),
                interpolate(y, omega, y_half), interpolate(y, rho, y_half),
                interpolate(y, temperature, y_half)};
    }
};

// Small dense L2 projection, copied from the existing SST verification driver so the channel
// startup contains the reference profile inside each p=2 element instead of only at centroids.
DView2 project_reference(const std::shared_ptr<DGMesh>& mesh, int elem_id,
                         const ReferenceProfile& reference, double height, double gamma,
                         double pressure, double wall_temperature, double omega_ref) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& element = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(n_basis * n_basis, 0.0);
    std::vector<double> rhs(n_basis * SSTStateLayout::N_VARIABLES, 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
        const auto primitive = reference.at(element.quad_points_vol(q, 0), height);
        const double u = primitive[0];
        const double k = primitive[1];
        const double omega = primitive[2];
        const double rho = pressure / (wall_temperature * primitive[4]);
        const double rho_e = pressure / (gamma - 1.0) + 0.5 * rho * u * u;
        const std::array<double, SSTStateLayout::N_VARIABLES> values{
            rho, rho * u, 0.0, rho_e, rho * k, rho * std::log(omega / omega_ref)};
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
                rhs[i * SSTStateLayout::N_VARIABLES + variable] +=
                    w * phi(q, i) * values[variable];
            }
        }
    }
    for (int column = 0; column < n_basis; ++column) {
        for (int row = column + 1; row < n_basis; ++row) {
            const double factor = mass[row * n_basis + column] / mass[column * n_basis + column];
            for (int j = column; j < n_basis; ++j) {
                mass[row * n_basis + j] -= factor * mass[column * n_basis + j];
            }
            for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
                rhs[row * SSTStateLayout::N_VARIABLES + variable] -=
                    factor * rhs[column * SSTStateLayout::N_VARIABLES + variable];
            }
        }
    }
    DView2 coefficients("sst_channel_reference", n_basis, SSTStateLayout::N_VARIABLES);
    for (int row = n_basis - 1; row >= 0; --row) {
        for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
            double value = rhs[row * SSTStateLayout::N_VARIABLES + variable];
            for (int j = row + 1; j < n_basis; ++j) {
                value -= mass[row * n_basis + j] * coefficients(j, variable);
            }
            coefficients(row, variable) = value / mass[row * n_basis + row];
        }
    }
    return coefficients;
}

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

void write_profile(const std::string& path, const SSTCoupledSolver::State& state,
                   const std::shared_ptr<DGMesh>& mesh, double height, double re_tau,
                   double gamma, double omega_ref) {
    struct Point {
        double y, y_plus, u, k, omega, pressure;
    };
    std::vector<Point> points;
    points.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
    for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
        const DView2 vertices = mesh->get_element_vertices(element_id);
        double y = 0.0;
        for (int vertex = 0; vertex < static_cast<int>(vertices.extent(0)); ++vertex) {
            y += vertices(vertex, 1);
        }
        y /= static_cast<double>(vertices.extent(0));
        const double rho = state[element_id](0, SSTStateLayout::DENSITY);
        const double u = state[element_id](0, SSTStateLayout::MOMENTUM_X) / rho;
        const double k = state[element_id](0, SSTStateLayout::DENSITY_K) / rho;
        const double log_omega = state[element_id](0, SSTStateLayout::DENSITY_LOG_OMEGA) / rho;
        const double energy = state[element_id](0, SSTStateLayout::MEAN_TOTAL_ENERGY);
        const double pressure = (gamma - 1.0) * (energy - 0.5 * rho * u * u);
        const double wall_y = std::min(y, height - y);
        points.push_back({y, re_tau * wall_y, u, k, omega_ref * std::exp(log_omega), pressure});
    }
    std::sort(points.begin(), points.end(), [](const Point& lhs, const Point& rhs) {
        return lhs.y < rhs.y;
    });
    std::ofstream output(path);
    output << "y,y_plus,u_plus,k_plus,omega,pressure\n";
    output << std::setprecision(17);
    for (const auto& point : points) {
        output << point.y << ',' << point.y_plus << ',' << point.u << ',' << point.k << ','
               << point.omega << ',' << point.pressure << '\n';
    }
}

void write_summary(const std::string& path, int re_tau, int n_elements, double first_y_plus,
                   double expected_wall_shear, double bulk_velocity, double initial_rhs,
                   double final_rhs, int completed_steps, double omega_wall) {
    std::ofstream output(path);
    output << "re_tau,n_elements,first_y_plus,expected_tau_w,bulk_velocity,initial_rhs_inf,"
              "final_rhs_inf,completed_steps,omega_wall\n";
    output << std::setprecision(17) << re_tau << ',' << n_elements << ',' << first_y_plus << ','
           << expected_wall_shear << ',' << bulk_velocity << ',' << initial_rhs << ',' << final_rhs
           << ',' << completed_steps << ',' << omega_wall << '\n';
}

double bulk_velocity(const SSTCoupledSolver::State& state, const std::shared_ptr<DGMesh>& mesh,
                     double height) {
    double integral = 0.0;
    for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
        const DView2 vertices = mesh->get_element_vertices(element_id);
        double ymin = std::numeric_limits<double>::max();
        double ymax = std::numeric_limits<double>::lowest();
        for (int vertex = 0; vertex < static_cast<int>(vertices.extent(0)); ++vertex) {
            ymin = std::min(ymin, vertices(vertex, 1));
            ymax = std::max(ymax, vertices(vertex, 1));
        }
        const double rho = state[element_id](0, SSTStateLayout::DENSITY);
        integral += (state[element_id](0, SSTStateLayout::MOMENTUM_X) / rho) * (ymax - ymin);
    }
    return integral / height;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        const config::YamlConfig config(config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/sst_channel_config.yaml"));
        const std::string output_dir = argc > 2 ? argv[2] : config.require<std::string>("output", "dir");
        std::filesystem::create_directories(output_dir);

        const int re_tau = config.require<int>("physics", "re_tau");
        const double height = config.get<double>("mesh", "height", 2.0);
        const double delta = height / 2.0;
        const int order = config.get<int>("mesh", "order", 2);
        const double target_first_y_plus = config.get<double>("mesh", "target_first_y_plus", 3.0);
        const double grading = config.get<double>("mesh", "bilateral_bump_ratio", 3.0);
        // GMSH's bilateral transfinite progression uses mesh_dx as a target scale.  With the
        // checked-in ratio=3 convention the first wall cell is about 2*mesh_dx; halve the target
        // scale so the measured first y+ lands in the requested 2--4 range.
        const double mesh_dx = target_first_y_plus /
                               (2.0 * static_cast<double>(re_tau));
        const double gamma = config.get<double>("physics", "gamma", 1.4);
        const double pressure = config.get<double>("physics", "pressure", 1.0);
        const double wall_temperature = config.get<double>("physics", "wall_temperature", 1.0);
        const double mu = config.get<double>("physics", "molecular_viscosity", 1.0 / re_tau);
        const double prandtl = config.get<double>("physics", "prandtl", 0.72);
        const double turbulent_prandtl = config.get<double>("physics", "turbulent_prandtl", 0.9);
        const double penalty = config.get<double>("physics", "penalty_prefactor", 5.0);
        const double body_force = config.get<double>("physics", "body_force_x", 1.0);
        const double omega_ref = config.get<double>("physics", "omega_ref", 1.0);
        const double delta_d1_plus = config.get<double>("physics", "delta_d1_plus", 0.1);
        const double delta_d1 = delta_d1_plus * mu;
        const double omega_wall = sst_wall_omega(mu, delta_d1);
        const int max_steps = config.get<int>("solver", "max_steps", 4);
        const double dt = config.get<double>("solver", "dt", 1.0e-4);
        const std::string reference_path = config.require<std::string>("reference", "csv");
        const ReferenceProfile reference = ReferenceProfile::read(reference_path);

        gmsh::clear();
        auto mesh = MeshCreator::create_rectangular_mesh(
            mesh_dx, false, 0.0, mesh_dx, 0.0, height, MeshGrading::BilateralBump, grading);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                                  SSTStateLayout::N_VARIABLES);
        mesh->set_periodic_boundaries("Left", "Right");
        auto wall = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::NO_SLIP_WALL, Vec4{pressure / wall_temperature, 0.0, 0.0, pressure});
        wall->set_isothermal_wall_temperature(wall_temperature);
        mesh->set_boundary_condition_euler("Bottom", wall);
        mesh->set_boundary_condition_euler("Top", wall);
        const auto wall_distance = make_wall_distance_field(mesh);
        SSTBoundaryProvider turbulence_boundaries = [mesh, omega_wall](int elem_id, int face_id) {
            const std::string tag = mesh->get_face_boundary_tag(elem_id, face_id);
            if (tag != "Bottom" && tag != "Top") {
                throw std::runtime_error("unexpected SST boundary face in periodic channel: " + tag);
            }
            SSTTurbulenceBoundaryData data;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [omega_wall](const Vec2&) { return omega_wall; };
            return data;
        };
        auto op = std::make_shared<SSTCoupledResidualOperator>(
            gamma, mu, prandtl, turbulent_prandtl, penalty, wall_distance,
            std::move(turbulence_boundaries), 1.0,
            SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
            SSTOmegaVariable::RHO_LOG_OMEGA, omega_ref, body_force);
        SSTCoupledSolver solver(mesh, op);

        SSTCoupledSolver::State state;
        state.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
        for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
            state.push_back(project_reference(mesh, element_id, reference, height, gamma, pressure,
                                              wall_temperature, omega_ref));
        }
        const double initial_rhs = rhs_inf(solver.compute_rhs(state));
        std::vector<double> dts(static_cast<std::size_t>(mesh->get_n_elements()), dt);
        ImplicitEulerNewtonConfig newton;
        newton.max_newton_iters = config.get<int>("solver", "max_newton_iters", 12);
        newton.newton_tol_rel = config.get<double>("solver", "newton_tol_rel", 1.0e-5);
        int completed = 0;
        std::vector<double> residual_history{initial_rhs};
        for (; completed < max_steps; ++completed) {
            state = solver.advance_implicit(state, dts, newton);
            residual_history.push_back(rhs_inf(solver.compute_rhs(state)));
        }
        write_profile(output_dir + "/sst_channel_profile.csv", state, mesh, height,
                      static_cast<double>(re_tau), gamma, omega_ref);
        std::ofstream residuals(output_dir + "/sst_channel_residual_history.csv");
        residuals << "step,rhs_inf\n" << std::setprecision(17);
        for (std::size_t step = 0; step < residual_history.size(); ++step) {
            residuals << step << ',' << residual_history[step] << '\n';
        }

        double first_y_plus = std::numeric_limits<double>::max();
        for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
            const DView2 vertices = mesh->get_element_vertices(element_id);
            double ymin = std::numeric_limits<double>::max();
            double ymax = std::numeric_limits<double>::lowest();
            for (int vertex = 0; vertex < static_cast<int>(vertices.extent(0)); ++vertex) {
                ymin = std::min(ymin, vertices(vertex, 1));
                ymax = std::max(ymax, vertices(vertex, 1));
            }
            first_y_plus = std::min(first_y_plus, ymax * re_tau);
        }
        write_summary(output_dir + "/sst_channel_summary.csv", re_tau, mesh->get_n_elements(),
                      first_y_plus, body_force * delta, bulk_velocity(state, mesh, height),
                      initial_rhs, residual_history.back(), completed, omega_wall);
        std::cout << "SST channel Re_tau=" << re_tau << " elements=" << mesh->get_n_elements()
                  << " first y+=" << first_y_plus << " steps=" << completed
                  << " rhs_inf=" << residual_history.back() << " expected tau_w=" << body_force * delta
                  << "\n";
    } catch (const std::exception& error) {
        std::cerr << "sst_channel failed: " << error.what() << '\n';
        status = 1;
    }
    gmsh::finalize();
    return status;
}
