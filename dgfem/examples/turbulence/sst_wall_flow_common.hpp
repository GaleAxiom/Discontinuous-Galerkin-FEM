/**
 * @file sst_wall_flow_common.hpp
 * @brief Shared driver of the periodic SST wall-bounded flows (sst_channel, sst_couette).
 *
 * Both cases are [0, dx] x [0, 2 delta], periodic in x, no-slip/isothermal at both walls,
 * initialized from (or restarted on) a 1D reference CSV written by tools/sst_channel_1d.py or
 * tools/sst_couette_1d.py (columns y, u, k, omega, rho, T, ...; half domain [0, delta]).
 * WallFlowCase selects the case:
 *   - CHANNEL: body force f (f delta = 1, u_tau = 1), total shear (mu+mu_t) du/dy = tau_w
 * (1-y/delta), reference mirrored about the centreline. Outputs sst_channel_*.csv.
 *   - COUETTE (W15): no body force, top wall moving at U_w (read from the reference CSV header
 *     U_w_plus, bottom wall at rest), total shear = tau_w constant, reference continued
 *     antisymmetrically u(2 delta - y) = U_w - u(y). physics.mach is the WALL Mach number
 *     U_w/sqrt(gamma T_w). Outputs sst_couette_*.csv.
 * The solver / PTC / restart / live-output (history, profiles, switches) options are documented
 * in sst_channel.cpp.
 */
#pragma once

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdint>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/channel_diagnostics.hpp>
#include <dgfem/diagnostics/sst_steady_state_io.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/turbulence/sst_boundary.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/utils/yaml_config.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>
#include <filesystem>

#include <algorithm>
#include <array>
#include <chrono>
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

namespace dgfem::sst_wall_flow {

/** Case selector of the shared driver (see the file comment). */
struct WallFlowCase {
    bool couette = false;
    std::string name = "sst_channel";  // output file prefix and log name
    std::string default_config;        // config used when argv[1] is absent
    double default_body_force = 1.0;   // physics.body_force_x default
};

struct ReferenceProfile {
    std::vector<double> y;
    std::vector<double> u;
    std::vector<double> k;
    std::vector<double> omega;
    std::vector<double> rho;
    std::vector<double> temperature;
    std::vector<double> turbulent_viscosity_ratio;
    std::vector<double> total_shear;
    double mach = std::numeric_limits<double>::quiet_NaN();
    double wall_temperature = std::numeric_limits<double>::quiet_NaN();
    double u_wall = std::numeric_limits<double>::quiet_NaN();  // Couette: U_w_plus header
    double tau_w = std::numeric_limits<double>::quiet_NaN();   // tau_w header (u_tau^2 rho_w)
    bool antisymmetric_u = false;  // Couette: u(2 delta - y) = U_w - u(y)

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
            if (line.empty()) {
                continue;
            }
            if (line.front() == '#') {
                const std::string mach_key = "mach_bulk = ";
                const std::string wall_mach_key = "mach_wall = ";
                const std::string temperature_key = "T_w = ";
                const std::string u_wall_key = "U_w_plus = ";
                const std::string tau_w_key = "# tau_w = ";
                if (const std::size_t position = line.find(mach_key);
                    position != std::string::npos) {
                    profile.mach = std::stod(line.substr(position + mach_key.size()));
                }
                if (const std::size_t position = line.find(wall_mach_key);
                    position != std::string::npos) {
                    profile.mach = std::stod(line.substr(position + wall_mach_key.size()));
                }
                if (const std::size_t position = line.find(u_wall_key);
                    position != std::string::npos) {
                    profile.u_wall = std::stod(line.substr(position + u_wall_key.size()));
                }
                if (line.rfind(tau_w_key, 0) == 0) {
                    profile.tau_w = std::stod(line.substr(tau_w_key.size()));
                }
                if (const std::size_t position = line.find(temperature_key);
                    position != std::string::npos) {
                    profile.wall_temperature =
                        std::stod(line.substr(position + temperature_key.size()));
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
            if (row.size() < 14) {
                continue;
            }
            profile.y.push_back(row[0]);
            profile.u.push_back(row[2]);
            profile.k.push_back(row[4]);
            profile.omega.push_back(row[6]);
            profile.rho.push_back(row[12]);
            profile.temperature.push_back(row[13]);
            profile.turbulent_viscosity_ratio.push_back(row[8]);
            profile.total_shear.push_back(row[11]);
        }
        if (profile.y.size() < 2) {
            throw std::runtime_error("SST channel reference CSV has fewer than two data rows: " +
                                     path);
        }
        if (std::abs(profile.y.front()) > 1.0e-10 || std::abs(profile.y.back() - 1.0) > 1.0e-10) {
            throw std::runtime_error(
                "SST channel reference CSV must cover the normalized half-channel [0,1]");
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

    [[nodiscard]] std::array<double, 7> at(double y_full, double height) const {
        const double y_half = std::clamp(std::min(y_full, height - y_full), y.front(), y.back());
        const double u_half = interpolate(y, u, y_half);
        return {antisymmetric_u && y_full > height / 2.0 ? u_wall - u_half : u_half,
                interpolate(y, k, y_half),
                interpolate(y, omega, y_half),
                interpolate(y, rho, y_half),
                interpolate(y, temperature, y_half),
                interpolate(y, turbulent_viscosity_ratio, y_half),
                interpolate(y, total_shear, y_half)};
    }
};

// Small dense L2 projection, copied from the existing SST verification driver so the channel
// startup contains the reference profile inside each p=2 element instead of only at centroids.
inline DView2 project_reference(const std::shared_ptr<DGMesh>& mesh, int elem_id,
                                const ReferenceProfile& reference, double height, double gamma,
                                double pressure, double wall_temperature, double omega_ref,
                                double perturbation = 0.0) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& element = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(n_basis * n_basis, 0.0);
    std::vector<double> rhs(n_basis * SSTStateLayout::N_VARIABLES, 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
        const auto primitive = reference.at(element.quad_points_vol(q, 1), height);
        // initial.perturbation (W14b): non-equilibrium start, u*(1+p), k*(1-p), omega*(1+p).
        const double u = primitive[0] * (1.0 + perturbation);
        const double k = primitive[1] * (1.0 - perturbation);
        const double omega = primitive[2] * (1.0 + perturbation);
        const double rho = pressure / (wall_temperature * primitive[4]);
        const double rho_e = pressure / (gamma - 1.0) + 0.5 * rho * u * u;
        const std::array<double, SSTStateLayout::N_VARIABLES> values{
            rho, rho * u, 0.0, rho_e, rho * k, rho * std::log(omega / omega_ref)};
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
                rhs[i * SSTStateLayout::N_VARIABLES + variable] += w * phi(q, i) * values[variable];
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

inline double rhs_inf(const SSTCoupledSolver::State& rhs) {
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

inline DynVec interpolate_state(const DView2& coefficients, const DView2& phi, int q) {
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

struct ResidualMetrics {
    std::array<double, SSTStateLayout::N_VARIABLES> normalized{};
    double max = 0.0;
};

inline ResidualMetrics residual_metrics(const SSTCoupledSolver::State& rhs,
                                        const SSTCoupledSolver::State& state,
                                        const std::shared_ptr<DGMesh>& mesh) {
    std::array<double, SSTStateLayout::N_VARIABLES> rhs_squared{};
    std::array<double, SSTStateLayout::N_VARIABLES> state_squared{};
    double volume = 0.0;
    const auto space = mesh->get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    for (std::size_t element = 0; element < rhs.size(); ++element) {
        const auto& element_data = mesh->get_element_data(static_cast<int>(element));
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double weight = weights[q] * std::abs(element_data.J_det_vol(q, 0));
            volume += weight;
            for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
                double rhs_q = 0.0;
                double state_q = 0.0;
                for (int basis = 0; basis < static_cast<int>(phi.extent(1)); ++basis) {
                    rhs_q += phi(q, basis) * rhs[element](basis, variable);
                    state_q += phi(q, basis) * state[element](basis, variable);
                }
                rhs_squared[variable] += weight * rhs_q * rhs_q;
                state_squared[variable] += weight * state_q * state_q;
            }
        }
    }
    ResidualMetrics metrics;
    for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
        metrics.normalized[variable] =
            std::sqrt(rhs_squared[variable]) /
            std::max(std::sqrt(state_squared[variable]), std::sqrt(volume));
        metrics.max = std::max(metrics.max, metrics.normalized[variable]);
    }
    return metrics;
}

inline double state_pressure(const DynVec& state, double gamma) {
    const double rho = state[SSTStateLayout::DENSITY];
    const double u = state[SSTStateLayout::MOMENTUM_X] / rho;
    const double v = state[SSTStateLayout::MOMENTUM_Y] / rho;
    const double energy = state[SSTStateLayout::MEAN_TOTAL_ENERGY];
    return (gamma - 1.0) * (energy - 0.5 * rho * (u * u + v * v));
}

/**
 * Writes the profile rows to output (with the header if header is true); a non-empty
 * prefix_name adds a first column prefix_name with value prefix_value on every row (live output).
 * Returns the total-shear identity's max relative deviation.
 */
inline double write_profile_rows(std::ostream& output, bool header, const std::string& prefix_name,
                                 long long prefix_value, const SSTCoupledSolver::State& state,
                                 const std::shared_ptr<DGMesh>& mesh,
                                 const std::shared_ptr<SSTCoupledResidualOperator>& op,
                                 double height, double re_tau, double gamma, double expected_tau_w,
                                 const ReferenceProfile& reference, bool constant_shear = false,
                                 double* centre_u = nullptr) {
    struct Point {
        double y, y_plus, u_plus, k_plus, omega, omega_plus, mu_t_over_mu, total_shear_over_tau_w,
            pressure, density, temperature, reference_u_plus, reference_k_plus, reference_omega,
            reference_mu_t_over_mu, reference_total_shear;
    };
    std::vector<Point> points;
    points.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
    op->prepare_residual(state, *mesh);  // liftings for channel_point_data
    const auto space = mesh->get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const double molecular_viscosity = op->molecular_viscosity();
    for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
        const auto& element = mesh->get_element_data(element_id);
        double weight_sum = 0.0;
        std::array<double, 16> average{};
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double weight = weights[q] * std::abs(element.J_det_vol(q, 0));
            const DynVec state_q = interpolate_state(state[element_id], phi, q);
            // Same model velocity gradient (lifted or broken) as the residual's volume terms.
            const auto point =
                op->channel_point_data(element_id, state[element_id], element, space, q);
            const double pressure = state_pressure(state_q, gamma);
            const double temperature = pressure / point.density;
            const double wall_y = std::min(row2(element.quad_points_vol, q)[1],
                                           height - row2(element.quad_points_vol, q)[1]);
            const auto reference_q = reference.at(row2(element.quad_points_vol, q)[1], height);
            const std::array<double, 16> values{
                row2(element.quad_points_vol, q)[1],
                re_tau * wall_y,
                point.velocity_x,
                point.turbulent_kinetic_energy,
                point.omega,
                point.omega * molecular_viscosity,
                point.turbulent_viscosity / molecular_viscosity,
                (constant_shear || row2(element.quad_points_vol, q)[1] <= height / 2.0 ? 1.0
                                                                                       : -1.0) *
                    point.total_shear_xy / expected_tau_w,
                pressure,
                point.density,
                temperature,
                reference_q[0],
                reference_q[1],
                reference_q[2],
                reference_q[5],
                reference_q[6]};
            for (std::size_t component = 0; component < average.size(); ++component) {
                average[component] += weight * values[component];
            }
            weight_sum += weight;
        }
        if (weight_sum <= 0.0) {
            continue;
        }
        for (double& value : average) {
            value /= weight_sum;
        }
        points.push_back({average[0], average[1], average[2], average[3], average[4], average[5],
                          average[6], average[7], average[8], average[9], average[10], average[11],
                          average[12], average[13], average[14], average[15]});
    }
    std::sort(points.begin(), points.end(),
              [](const Point& lhs, const Point& rhs) { return lhs.y < rhs.y; });
    const std::string prefix =
        prefix_name.empty() ? std::string() : std::to_string(prefix_value) + ",";
    if (header) {
        output << (prefix_name.empty() ? std::string() : prefix_name + ",");
        output << "y,y_plus,u_plus,k_plus,omega,omega_plus,mu_t_over_mu,total_shear_over_tau_w,"
                  "pressure,density,temperature,reference_u_plus,reference_k_plus,reference_omega,"
                  "reference_mu_t_over_mu,reference_total_shear\n";
    }
    output << std::setprecision(17);
    for (const auto& point : points) {
        output << prefix << point.y << ',' << point.y_plus << ',' << point.u_plus << ','
               << point.k_plus << ',' << point.omega << ',' << point.omega_plus << ','
               << point.mu_t_over_mu << ',' << point.total_shear_over_tau_w << ',' << point.pressure
               << ',' << point.density << ',' << point.temperature << ',' << point.reference_u_plus
               << ',' << point.reference_k_plus << ',' << point.reference_omega << ','
               << point.reference_mu_t_over_mu << ',' << point.reference_total_shear << '\n';
    }
    std::vector<double> wall_distance;
    std::vector<double> shear;
    for (const auto& point : points) {
        wall_distance.push_back(point.y_plus / re_tau);
        shear.push_back(point.total_shear_over_tau_w);
    }
    if (centre_u != nullptr) {  // linear interpolation of the element averages to y = delta
        *centre_u = std::numeric_limits<double>::quiet_NaN();
        for (std::size_t i = 1; i < points.size(); ++i) {
            if (points[i - 1].y <= height / 2.0 && points[i].y >= height / 2.0) {
                const double t = (height / 2.0 - points[i - 1].y) / (points[i].y - points[i - 1].y);
                *centre_u = points[i - 1].u_plus + t * (points[i].u_plus - points[i - 1].u_plus);
            }
        }
    }
    if (constant_shear) {  // Couette: (mu+mu_t) du/dy = tau_w across the whole gap
        double worst = 0.0;
        for (double value : shear) {
            worst = std::max(worst, std::abs(value - 1.0));
        }
        return worst;
    }
    return channel::total_shear_max_relative_deviation(wall_distance, shear, height / 2.0);
}

inline double write_profile(const std::string& path, const SSTCoupledSolver::State& state,
                            const std::shared_ptr<DGMesh>& mesh,
                            const std::shared_ptr<SSTCoupledResidualOperator>& op, double height,
                            double re_tau, double gamma, double expected_tau_w,
                            const ReferenceProfile& reference, bool constant_shear = false,
                            double* centre_u = nullptr) {
    std::ofstream output(path);
    return write_profile_rows(output, true, "", 0, state, mesh, op, height, re_tau, gamma,
                              expected_tau_w, reference, constant_shear, centre_u);
}

struct WallSummary {
    double tau_w = 0.0;
    double bottom_tau_w = 0.0;
    double top_tau_w = 0.0;
    double bottom_laminar = 0.0;
    double bottom_turbulent = 0.0;
    double top_laminar = 0.0;
    double top_turbulent = 0.0;
    // Convective (Rusanov) wall shear; tau_w = laminar + turbulent + convective (full applied
    // boundary flux, adjoint-consistent), laminar + turbulent = the old viscous-only value.
    double bottom_convective = 0.0;
    double top_convective = 0.0;
    int bottom_faces = 0;
    int top_faces = 0;
    double bottom_length = 0.0;  // total wall length, the weight of the face averages
    double top_length = 0.0;
};

inline WallSummary wall_summary(const SSTCoupledSolver::State& state,
                                const std::shared_ptr<DGMesh>& mesh,
                                const std::shared_ptr<SSTCoupledResidualOperator>& op,
                                bool couette = false) {
    WallSummary summary;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Bottom" && face.bc_tag != "Top") {
            continue;
        }
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto diagnostic = op->compute_wall_momentum_flux_diagnostic(
            face.elem_L, state[face.elem_L], face_data,
            mesh->get_boundary_condition_euler(face.elem_L, face.face_L), mesh->get_dg_space());
        const double signed_flux = diagnostic.total();
        // Each diagnostic is a per-face average; weight by the face length (length-weighted mean).
        const double length = face_data.length(0, 0);
        const double laminar = diagnostic.laminar_consistency + diagnostic.laminar_penalty;
        const double turbulent = diagnostic.turbulent_consistency + diagnostic.turbulent_penalty;
        if (face.bc_tag == "Bottom") {
            summary.bottom_tau_w -= length * signed_flux;
            summary.bottom_laminar -= length * laminar;
            summary.bottom_turbulent -= length * turbulent;
            summary.bottom_convective -= length * diagnostic.convective_shear;
            summary.bottom_length += length;
            ++summary.bottom_faces;
        } else {
            summary.top_tau_w -= length * signed_flux;
            summary.top_laminar -= length * laminar;
            summary.top_turbulent -= length * turbulent;
            summary.top_convective -= length * diagnostic.convective_shear;
            summary.top_length += length;
            ++summary.top_faces;
        }
    }
    if (summary.bottom_length > 0.0) {
        summary.bottom_tau_w /= summary.bottom_length;
        summary.bottom_laminar /= summary.bottom_length;
        summary.bottom_turbulent /= summary.bottom_length;
        summary.bottom_convective /= summary.bottom_length;
    }
    if (summary.top_length > 0.0) {
        summary.top_tau_w /= summary.top_length;
        summary.top_laminar /= summary.top_length;
        summary.top_turbulent /= summary.top_length;
        summary.top_convective /= summary.top_length;
    }
    const int n_walls = (summary.bottom_faces > 0) + (summary.top_faces > 0);
    if (n_walls > 0) {
        summary.tau_w = (summary.bottom_tau_w + summary.top_tau_w) / n_walls;
    }
    if (couette) {  // top-wall traction has the opposite sign: tau_w = (bottom - top)/2
        summary.tau_w = 0.5 * (summary.bottom_tau_w - summary.top_tau_w);
    }
    return summary;
}

inline void write_summary(const std::string& path, int re_tau, int n_elements, double first_y_plus,
                          double expected_wall_shear, double wall_shear, double cf,
                          double bulk_velocity, double bulk_mach, double target_mach,
                          double initial_rhs, double final_rhs, double initial_normalized_rhs,
                          double final_normalized_rhs, double residual_tolerance, bool converged,
                          int completed_steps, double omega_wall, const WallSummary& wall,
                          double total_shear_deviation, const std::string& variant,
                          const SSTModelActivationCounts& counts,
                          const SSTModelActivationCounts& total_counts, bool realizability_on,
                          const std::string& extra_header) {
    std::ofstream output(path);
    output
        << "# sst_variant=" << variant << " (D1)\n"
        << "# realizability_limiter=" << (realizability_on ? "ON" : "OFF") << "\n"
        << "# counts below are SOLVER-ONLY (snapshot taken before the profile/wall diagnostics,\n"
        << "# which evaluate the model themselves); *_total_incl_diagnostics adds those\n"
        << "# model_evaluations=" << counts.evaluations << "\n"
        << "# k_clip_activations=" << counts.k_clipped << " (D7)\n"
        << "# realizability_limiter_activations=" << counts.omega_realizability_clipped << "\n"
        << "# production_limiter_activations=" << counts.production_limited << "\n"
        << "# model_evaluations_total_incl_diagnostics=" << total_counts.evaluations << "\n"
        << "# k_clip_activations_total_incl_diagnostics=" << total_counts.k_clipped << "\n"
        << "# realizability_limiter_activations_total_incl_diagnostics="
        << total_counts.omega_realizability_clipped << "\n"
        << "# production_limiter_activations_total_incl_diagnostics="
        << total_counts.production_limited << "\n"
        << extra_header;
    output << "re_tau,n_elements,first_y_plus,expected_tau_w,measured_tau_w,wall_tau_rel_error,"
              "cf,bulk_velocity,bulk_mach,target_mach,bulk_mach_rel_error,initial_rhs_inf,"
              "final_rhs_inf,initial_normalized_rhs,final_normalized_rhs,residual_tolerance,"
              "converged,completed_steps,omega_wall,bottom_tau_w,top_tau_w,bottom_laminar,"
              "bottom_turbulent,top_laminar,top_turbulent,bottom_faces,top_faces,"
              "total_shear_max_rel_dev,bottom_convective,top_convective\n";
    output << std::setprecision(17) << re_tau << ',' << n_elements << ',' << first_y_plus << ','
           << expected_wall_shear << ',' << wall_shear << ','
           << (wall_shear - expected_wall_shear) / expected_wall_shear << ',' << cf << ','
           << bulk_velocity << ',' << bulk_mach << ',' << target_mach << ','
           << (bulk_mach - target_mach) / target_mach << ',' << initial_rhs << ',' << final_rhs
           << ',' << initial_normalized_rhs << ',' << final_normalized_rhs << ','
           << residual_tolerance << ',' << (converged ? 1 : 0) << ',' << completed_steps << ','
           << omega_wall << ',' << wall.bottom_tau_w << ',' << wall.top_tau_w << ','
           << wall.bottom_laminar << ',' << wall.bottom_turbulent << ',' << wall.top_laminar << ','
           << wall.top_turbulent << ',' << wall.bottom_faces << ',' << wall.top_faces << ','
           << total_shear_deviation << ',' << wall.bottom_convective << ',' << wall.top_convective
           << '\n';
}

inline double bulk_velocity(const SSTCoupledSolver::State& state,
                            const std::shared_ptr<DGMesh>& mesh, double& bulk_density) {
    double momentum_integral = 0.0;
    double density_integral = 0.0;
    double volume = 0.0;
    const auto space = mesh->get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
        const auto& element = mesh->get_element_data(element_id);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double weight = weights[q] * std::abs(element.J_det_vol(q, 0));
            const DynVec state_q = interpolate_state(state[element_id], phi, q);
            momentum_integral += weight * state_q[SSTStateLayout::MOMENTUM_X];
            density_integral += weight * state_q[SSTStateLayout::DENSITY];
            volume += weight;
        }
    }
    bulk_density = density_integral / volume;
    return momentum_integral / density_integral;
}

constexpr const char* kPtcHistoryHeader =
    "step,cfl,step_fraction,rejections,local_limited,jacobian_refreshed,segment_wall_s,"
    "mass_weighted_scaled_l2,max_relative,r_rho,r_rho_u,r_rho_v,r_rho_E,r_rho_k,"
    "r_rho_log_omega,tau_w,k_clipped_solver,realizability_clipped_solver,negative_k_points,"
    "min_k,normalized_max";

inline void write_ptc_history_row(std::ostream& out, long long global_step,
                                  const PseudoTransientStep& row, double tau_w, long long k_clipped,
                                  long long realizability_clipped, int negative_k_points,
                                  double min_k, double normalized_max) {
    out << global_step << ',' << row.cfl << ',' << row.step_fraction << ',' << row.rejections << ','
        << row.locally_limited_elements << ',' << (row.jacobian_refreshed ? 1 : 0) << ','
        << row.wall_seconds << ',' << row.residual.scaled_l2 << ',' << row.residual.max_relative;
    for (double value : row.residual.per_equation) {
        out << ',' << value;
    }
    out << ',' << tau_w << ',' << k_clipped << ',' << realizability_clipped << ','
        << negative_k_points << ',' << min_k << ',' << normalized_max << '\n';
}

inline int run(int argc, char** argv, const WallFlowCase& wf) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    const std::string& name = wf.name;
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        const config::YamlConfig config(config::resolve_config_path(argc, argv, wf.default_config));
        const std::string output_dir =
            argc > 2 ? argv[2] : config.require<std::string>("output", "dir");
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
        const double mesh_dx = target_first_y_plus / (2.0 * static_cast<double>(re_tau));
        const double gamma = config.get<double>("physics", "gamma", 1.4);
        const double target_mach = config.get<double>("physics", "mach", 0.1);
        if (target_mach <= 0.0) {
            throw std::invalid_argument("physics.mach must be positive");
        }
        const double pressure = config.get<double>("physics", "pressure", 1.0);
        const double wall_temperature = config.get<double>("physics", "wall_temperature", 1.0);
        const double mu = config.get<double>("physics", "molecular_viscosity", 1.0 / re_tau);
        const double prandtl = config.get<double>("physics", "prandtl", 0.72);
        const double turbulent_prandtl = config.get<double>("physics", "turbulent_prandtl", 0.9);
        const double penalty = config.get<double>("physics", "penalty_prefactor", 5.0);
        const double body_force =
            config.get<double>("physics", "body_force_x", wf.default_body_force);
        const double omega_ref = config.get<double>("physics", "omega_ref", 1.0);
        const double delta_d1_plus = config.get<double>("physics", "delta_d1_plus", 0.1);
        if (std::abs(height - 2.0) > 1.0e-12) {
            throw std::invalid_argument(
                "sst_channel reference coordinates require mesh.height=2 (delta=1)");
        }
        const std::string reference_path = config.require<std::string>("reference", "csv");
        const ReferenceProfile reference = [&] {
            ReferenceProfile profile = ReferenceProfile::read(reference_path);
            profile.antisymmetric_u = wf.couette;
            return profile;
        }();
        // Wall shear the run must reproduce: f delta (channel); the Couette reference's
        // prescribed tau_w = rho_w u_tau^2 (no body force, u_tau taken from the reference).
        if (wf.couette && (body_force != 0.0 || !std::isfinite(reference.tau_w) ||
                           !std::isfinite(reference.u_wall))) {
            throw std::invalid_argument("sst_couette needs physics.body_force_x = 0 and a "
                                        "tools/sst_couette_1d.py reference (tau_w, U_w_plus)");
        }
        const double expected_tau_w = wf.couette ? reference.tau_w : body_force * delta;
        // D6 needs the KINEMATIC viscosity at the wall density (identical to mu only if rho_w = 1).
        // Couette: the f delta = 1 check is applied to tau_w (u_tau = 1) instead.
        channel::check_unit_assumptions(pressure, wall_temperature, expected_tau_w / delta, delta,
                                        mu, static_cast<double>(re_tau));
        const double rho_wall_initial = pressure / wall_temperature;
        const double omega_wall =
            channel::wall_omega(mu, rho_wall_initial, expected_tau_w, delta_d1_plus);
        const int max_steps = config.get<int>("solver", "max_steps", 4);
        const double dt = config.get<double>("solver", "dt", 1.0e-4);
        const double residual_tolerance = config.get<double>("solver", "residual_tol", 0.0);
        const bool require_convergence = config.get<bool>("solver", "require_convergence", false);
        if (residual_tolerance < 0.0) {
            throw std::invalid_argument("solver.residual_tol must be non-negative");
        }
        if (std::isfinite(reference.mach) && std::abs(reference.mach - target_mach) > 1.0e-8) {
            throw std::runtime_error("reference Mach metadata does not match physics.mach");
        }
        if (std::isfinite(reference.wall_temperature) &&
            std::abs(reference.wall_temperature - wall_temperature) /
                    std::max(1.0, std::abs(reference.wall_temperature)) >
                1.0e-8) {
            throw std::runtime_error(
                "reference wall-temperature metadata does not match physics.wall_temperature");
        }

        gmsh::clear();
        auto mesh = MeshCreator::create_rectangular_mesh(mesh_dx, false, 0.0, mesh_dx, 0.0, height,
                                                         MeshGrading::BilateralBump, grading);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                                  SSTStateLayout::N_VARIABLES);
        mesh->set_periodic_boundaries("Left", "Right");
        auto wall = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::NO_SLIP_WALL, Vec4{pressure / wall_temperature, 0.0, 0.0, pressure});
        wall->set_isothermal_wall_temperature(wall_temperature);
        mesh->set_boundary_condition_euler("Bottom", wall);
        if (wf.couette) {  // W15: top wall moving at U_w (bottom at rest)
            auto moving = std::make_shared<BoundaryConditionEuler>(
                BCTypeEuler::NO_SLIP_WALL,
                Vec4{pressure / wall_temperature, reference.u_wall, 0.0, pressure});
            moving->set_isothermal_wall_temperature(wall_temperature);
            mesh->set_boundary_condition_euler("Top", moving);
        } else {
            mesh->set_boundary_condition_euler("Top", wall);
        }
        const auto wall_distance = make_wall_distance_field(mesh);
        SSTBoundaryProvider turbulence_boundaries = [mesh, omega_wall](int elem_id, int face_id) {
            const std::string tag = mesh->get_face_boundary_tag(elem_id, face_id);
            if (tag != "Bottom" && tag != "Top") {
                throw std::runtime_error("unexpected SST boundary face in periodic channel: " +
                                         tag);
            }
            SSTTurbulenceBoundaryData data;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [omega_wall](const Vec2&) { return omega_wall; };
            return data;
        };
        auto op = std::make_shared<SSTCoupledResidualOperator>(
            gamma, mu, prandtl, turbulent_prandtl, penalty, wall_distance,
            std::move(turbulence_boundaries), 1.0,
            SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA,
            omega_ref, body_force);
        // sst.realizability: on (default, spec L4) | off, as in sst_flat_plate.cpp, so the
        // channel/Couette verification can use the same closure settings as the flat plate.
        // Must precede the k-clip / switch smoothing setters (set_model replaces the model).
        {
            const std::string realiz = config.get<std::string>("sst", "realizability", "on");
            if (realiz != "on" && realiz != "off") {
                throw std::invalid_argument("sst.realizability must be on|off");
            }
            op->set_model(SSTFrozenMeanModel(op->model().production_form(),
                                             realiz == "on" ? SSTRealizabilityLimiter::ON
                                                            : SSTRealizabilityLimiter::OFF));
        }
        // sst.model_velocity_gradient (W9): lifted (default) | broken.
        op->set_model_velocity_gradient(parse_sst_model_velocity_gradient(
            config.get<std::string>("sst", "model_velocity_gradient", "lifted")));
        // sst.cross_diffusion_gradient (W47/W48): broken (default, bit-identical) | lifted |
        // lifted_consistent (W48: + grad k_bar and zero-normal-gradient Neumann faces) -- CD_kw in
        // F1/arg1 and in the (1 - F1) source from the lifted grad k, grad ln(omega) (Bassi,
        // Crivellini, Rebay & Savini 2005, Comput. Fluids 34; see SSTCrossDiffusionGradient).
        op->set_cross_diffusion_gradient(parse_sst_cross_diffusion_gradient(
            config.get<std::string>("sst", "cross_diffusion_gradient", "broken")));
        // sst.k_clip_smoothing (W14): smooth D7 clip width in k units; 0 = hard max(k, 0).
        op->set_k_clip_smoothing(config.get<double>("sst", "k_clip_smoothing", 0.0));
        {
            // sst.negative_k (W52): clip (default, bit-identical) | sa_neg_style (see
            // SSTNegativeK). There is no free-stream k here, so sa_neg_style requires an explicit
            // ABSOLUTE sst.k_delta (k units, e.g. 1e-3 u_tau^2); results should be insensitive to it
            // (check with a k_delta sweep). sst.k_clip_smoothing is ignored in this mode.
            const SSTNegativeK negative_k =
                parse_sst_negative_k(config.get<std::string>("sst", "negative_k", "clip"));
            warn_k_clip_smoothing_ignored(negative_k,
                                          config.get<double>("sst", "k_clip_smoothing", 0.0));
            if (negative_k == SSTNegativeK::SA_NEG_STYLE) {
                SSTFrozenMeanModel model = op->model();
                model.set_negative_k(
                    negative_k,
                    config.get<double>("sst", "k_delta", std::numeric_limits<double>::quiet_NaN()));
                op->set_model(model);
                std::cout << "sst.negative_k=sa_neg_style k_delta=" << model.k_delta() << "\n";
            }
        }
        // sst.switch_smoothing (W14c): relative width of the smoothed closure max/min; 0 = exact.
        op->set_switch_smoothing(config.get<double>("sst", "switch_smoothing", 0.0));
        SSTCoupledSolver solver(mesh, op);

        const std::string method = config.get<std::string>("solver", "method", "implicit");
        if (method != "implicit" && method != "ptc") {
            throw std::invalid_argument("solver.method must be implicit or ptc");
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
            state.reserve(static_cast<std::size_t>(mesh->get_n_elements()));
            for (int element_id = 0; element_id < mesh->get_n_elements(); ++element_id) {
                state.push_back(project_reference(
                    mesh, element_id, reference, height, gamma, pressure, wall_temperature,
                    omega_ref, config.get<double>("initial", "perturbation", 0.0)));
            }
        }
        const auto initial_rhs_state = solver.compute_rhs(state);
        const double initial_rhs = rhs_inf(initial_rhs_state);
        const ResidualMetrics initial_metrics = residual_metrics(initial_rhs_state, state, mesh);
        std::vector<double> dts(static_cast<std::size_t>(mesh->get_n_elements()), dt);
        ImplicitEulerNewtonConfig newton;
        newton.max_newton_iters = config.get<int>("solver", "max_newton_iters", 12);
        newton.newton_tol_rel = config.get<double>("solver", "newton_tol_rel", 1.0e-5);
        int completed = 0;
        struct ResidualRecord {
            double raw = 0.0;
            ResidualMetrics metrics;
        };
        std::vector<ResidualRecord> residual_history{{initial_rhs, initial_metrics}};
        bool converged = residual_tolerance > 0.0 && initial_metrics.max <= residual_tolerance;
        std::string ptc_status = "n/a";
        sst_io::PTCContinuation continuation;
        continuation.step = step_offset;
        const auto t_start = std::chrono::steady_clock::now();
        SSTModelActivationCounts diagnostic{};  // PTC per-step diagnostic evaluations
        if (method == "implicit") {
            while (completed < max_steps && !converged) {
                state = solver.advance_implicit(state, dts, newton);
                const auto current_rhs = solver.compute_rhs(state);
                const ResidualMetrics current_metrics = residual_metrics(current_rhs, state, mesh);
                residual_history.push_back({rhs_inf(current_rhs), current_metrics});
                ++completed;
                converged = residual_tolerance > 0.0 && current_metrics.max <= residual_tolerance;
            }
        } else {
            PseudoTransientConfig ptc;
            ptc.cfl_initial = config.get<double>("solver", "ptc_cfl0", 1.0);
            ptc.cfl_growth_max =
                config.get<double>("solver", "ptc_cfl_growth_max", ptc.cfl_growth_max);
            ptc.max_steps = config.get<int>("solver", "ptc_max_steps", 50);
            ptc.criterion.relative_tol = config.get<double>("solver", "ptc_rel_tol", 1.0e-10);
            ptc.jacobian_max_age = config.get<int>("solver", "ptc_jacobian_max_age", 1);
            ptc.time_limit_seconds = config.get<double>("solver", "ptc_time_limit", 0.0);
            ptc.max_residual_growth =
                config.get<double>("solver", "ptc_max_residual_growth", ptc.max_residual_growth);
            ptc.verbose = config.get<bool>("solver", "ptc_verbose", true);
            if (!restart_in.empty() && std::filesystem::exists(restart_in + ".ptc")) {
                const sst_io::PTCContinuation previous =
                    sst_io::read_continuation(restart_in + ".ptc");
                ptc.cfl_initial = previous.next_cfl;
                ptc.initial_trust = previous.trust;
                ptc.criterion.equation_scales = previous.equation_scales;
                ptc.criterion.preset_reference = previous.reference;
            }
            PseudoTransientProblem problem = solver.make_pseudo_transient_problem();
            // Per-step extras, measured on the accepted state: wall shear, closure activation
            // counts of the solve during the step (the extra diagnostic evaluation subtracted),
            // negative-k closure points, and the driver's normalised residual metrics.
            struct StepExtras {
                double tau_w = 0.0;
                long long k_clipped = 0;
                long long realizability_clipped = 0;
                int negative_k_points = 0;
                double min_k = 0.0;
                double rhs_inf = 0.0;
                ResidualMetrics metrics;
            };
            std::vector<StepExtras> extras;
            const auto& model = op->model();
            SSTModelActivationCounts last = model.activation_counts();
            // Live output (flushed after every accepted step and at step 0; appended across
            // restart segments): live/history.csv and, every live_profile_every steps,
            // live/profiles.csv.
            const int live_profile_every = config.get<int>("solver", "live_profile_every", 1);
            const std::filesystem::path live_dir = std::filesystem::path(output_dir) / "live";
            std::filesystem::create_directories(live_dir);
            const bool live_history_new = !std::filesystem::exists(live_dir / "history.csv");
            const bool live_profiles_new = !std::filesystem::exists(live_dir / "profiles.csv");
            std::ofstream live_history(live_dir / "history.csv", std::ios::app);
            std::ofstream live_profiles(live_dir / "profiles.csv", std::ios::app);
            live_history << std::setprecision(10);
            if (live_history_new) {
                live_history << "global_step," << kPtcHistoryHeader << '\n' << std::flush;
            }
            bool live_profile_header = live_profiles_new;
            // W14b closure-switch diagnostics: per accepted step, how many volume points take
            // each branch of every non-smooth switch, how many flipped since the previous step,
            // and how many sit within 1% of the mu_t / production limiter kinks.
            const bool live_switches_new = !std::filesystem::exists(live_dir / "switches.csv");
            std::ofstream live_switches(live_dir / "switches.csv", std::ios::app);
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
            // A continued segment's step 0 is the previous segment's last row: not repeated.
            const bool live_skip_history_step0 = !restart_in.empty() && !live_history_new;
            const bool live_skip_profile_step0 = !restart_in.empty() && !live_profiles_new;
            problem.on_accepted_record = [&](const PseudoTransientStep& record,
                                             const SSTCoupledSolver::State& s) {
                const int step = record.step;
                const SSTModelActivationCounts now = model.activation_counts();
                const auto rhs = solver.compute_rhs(s);
                StepExtras row;
                row.tau_w = wall_summary(s, mesh, op, wf.couette).tau_w;
                const long long global = step_offset + step;
                if (live_profile_every > 0 && (step == 0 || step % live_profile_every == 0) &&
                    !(step == 0 && live_skip_profile_step0)) {
                    (void)write_profile_rows(live_profiles, live_profile_header, "global_step",
                                             global, s, mesh, op, height,
                                             static_cast<double>(re_tau), gamma, expected_tau_w,
                                             reference, wf.couette);
                    live_profile_header = false;
                    live_profiles.flush();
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
                row.rhs_inf = rhs_inf(rhs);
                row.metrics = residual_metrics(rhs, s, mesh);
                if (static_cast<int>(extras.size()) != step) {
                    throw std::runtime_error("PTC step observer out of order");
                }
                extras.push_back(row);
                last = after;
                if (!(step == 0 && live_skip_history_step0)) {
                    live_history << global << ',';
                    write_ptc_history_row(live_history, global, record, row.tau_w, row.k_clipped,
                                          row.realizability_clipped, row.negative_k_points,
                                          row.min_k, row.metrics.max);
                    live_history.flush();
                }
            };
            const PseudoTransientResult r = PseudoTransientNewtonSolver(ptc).solve(problem, state);
            state = r.state;
            completed = r.steps;
            ptc_status = r.stop_reason;
            converged = r.converged;
            for (int i = 1; i < static_cast<int>(extras.size()); ++i) {
                residual_history.push_back({extras[i].rhs_inf, extras[i].metrics});
            }
            continuation.step = step_offset + r.steps;
            continuation.next_cfl = r.next_cfl;
            continuation.trust = r.trust;
            continuation.reference = r.reference;
            continuation.equation_scales = r.equation_scales;
            // History (global step numbers; a continued run appends without its step-0 row).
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
                write_ptc_history_row(history, step_offset + row.step, row, extra.tau_w,
                                      extra.k_clipped, extra.realizability_clipped,
                                      extra.negative_k_points, extra.min_k, extra.metrics.max);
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
            sst_io::write_state(restart_out, state, continuation.step);
            if (method == "ptc") {
                sst_io::write_continuation(restart_out + ".ptc", continuation);
            }
        }
        // Solver-only activation counts: the diagnostics below evaluate the model too.
        SSTModelActivationCounts solver_counts = op->model().activation_counts();
        solver_counts.evaluations -= diagnostic.evaluations;
        solver_counts.k_clipped -= diagnostic.k_clipped;
        solver_counts.production_limited -= diagnostic.production_limited;
        solver_counts.omega_realizability_clipped -= diagnostic.omega_realizability_clipped;
        double centre_u = std::numeric_limits<double>::quiet_NaN();
        const double total_shear_deviation = write_profile(
            output_dir + "/" + name + "_profile.csv", state, mesh, op, height,
            static_cast<double>(re_tau), gamma, expected_tau_w, reference, wf.couette, &centre_u);
        std::ofstream residuals(output_dir + "/" + name + "_residual_history.csv");
        residuals << "step,rhs_inf,normalized_rho,normalized_momentum_x,normalized_momentum_y,"
                     "normalized_energy,normalized_rho_k,normalized_rho_log_omega,normalized_max\n"
                  << std::setprecision(17);
        for (std::size_t step = 0; step < residual_history.size(); ++step) {
            const auto& record = residual_history[step];
            residuals << step << ',' << record.raw;
            for (double value : record.metrics.normalized) {
                residuals << ',' << value;
            }
            residuals << ',' << record.metrics.max << '\n';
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
        const WallSummary wall_diagnostics = wall_summary(state, mesh, op, wf.couette);
        double bulk_density = 0.0;
        const double bulk = bulk_velocity(state, mesh, bulk_density);
        const double bulk_mach = bulk / std::sqrt(gamma * wall_temperature);
        // 1D reference convention (tools/sst_channel_1d.py): cf = tau_w / (0.5 rho_b U_b^2).
        const double cf = channel::skin_friction(wall_diagnostics.tau_w, bulk_density, bulk);
        write_summary(output_dir + "/" + name + "_summary.csv", re_tau, mesh->get_n_elements(),
                      first_y_plus, expected_tau_w, wall_diagnostics.tau_w, cf, bulk, bulk_mach,
                      target_mach, initial_rhs, residual_history.back().raw, initial_metrics.max,
                      residual_history.back().metrics.max, residual_tolerance, converged, completed,
                      omega_wall, wall_diagnostics, total_shear_deviation,
                      op->model().variant_name(), solver_counts, op->model().activation_counts(),
                      op->model().realizability() == SSTRealizabilityLimiter::ON, [&] {
                          const sst_io::KScan k = sst_io::scan_k(*mesh, state);
                          std::ostringstream extra;
                          extra << std::setprecision(10) << "# solver_method=" << method << "\n"
                                << "# ptc_status=" << ptc_status << "\n"
                                << "# restart_in=" << (restart_in.empty() ? "none" : restart_in)
                                << " step_offset=" << step_offset
                                << " global_step=" << step_offset + completed << "\n"
                                << "# negative_k_closure_points=" << k.negative << " of "
                                << k.points << " min_k=" << k.min_k << " at y=" << k.y_min_k
                                << "\n";
                          if (wf.couette) {
                              extra
                                  << "# couette U_w=" << reference.u_wall << " wall_mach="
                                  << reference.u_wall / std::sqrt(gamma * wall_temperature)
                                  << " bottom_tau_w=" << wall_diagnostics.bottom_tau_w
                                  << " top_tau_w=" << wall_diagnostics.top_tau_w
                                  << " u_centre_plus=" << centre_u
                                  << " reference_u_centre_plus=" << reference.at(delta, height)[0]
                                  << " (bulk_* columns: gap averages; target_mach is U_w-based)\n";
                          }
                          return extra.str();
                      }());
        if (wf.couette) {
            std::cout << "SST couette U_w=" << reference.u_wall
                      << " bottom_tau_w=" << wall_diagnostics.bottom_tau_w
                      << " top_tau_w=" << wall_diagnostics.top_tau_w
                      << " u_centre_plus=" << centre_u << " (reference "
                      << reference.at(delta, height)[0] << ")\n";
        }
        std::cout << (wf.couette ? "SST couette Re_tau=" : "SST channel Re_tau=") << re_tau
                  << " elements=" << mesh->get_n_elements() << " first y+=" << first_y_plus
                  << " steps=" << completed << " rhs_inf=" << residual_history.back().raw
                  << " normalized_rhs=" << residual_history.back().metrics.max
                  << " tau_w=" << wall_diagnostics.tau_w << " expected tau_w=" << expected_tau_w
                  << " total_shear_max_rel_dev=" << total_shear_deviation
                  << " variant=" << op->model().variant_name()
                  << " k_clips=" << solver_counts.k_clipped
                  << " realizability_clips=" << solver_counts.omega_realizability_clipped
                  << " bulk_mach=" << bulk_mach << " converged=" << (converged ? 1 : 0) << "\n";
        // Optional assertion of the body-force-balance identity (meaningful at steady state only).
        const double total_shear_tolerance = config.get<double>("solver", "total_shear_tol", 0.0);
        if (total_shear_tolerance > 0.0 && total_shear_deviation > total_shear_tolerance) {
            throw std::runtime_error("SST channel total-shear identity violated: max deviation " +
                                     std::to_string(total_shear_deviation) +
                                     " > solver.total_shear_tol");
        }
        if (require_convergence && !converged) {
            throw std::runtime_error("SST channel did not reach solver.residual_tol within "
                                     "solver.max_steps");
        }
    } catch (const std::exception& error) {
        std::cerr << name << " failed: " << error.what() << '\n';
        status = 1;
    }
    gmsh::finalize();
    return status;
}

}  // namespace dgfem::sst_wall_flow
