/**
 * @file ns_sipg_mms.cpp
 * @brief Verification driver: steady compressible Navier--Stokes manufactured solution
 * (dgfem/diagnostics/ns_manufactured_solution.hpp) at p = 1..3 on n x n quad meshes.
 *
 * Usage: ns_sipg_mms <output_dir> [family=box|heat_conduction|isothermal_wall|adiabatic_wall]
 * [distortion=0] [max_n=16] [mu=0.01] [sigma0=5] [max_order=3] [max_n_p3=8] [theta=1]
 * [min_order=1] [residual_tol_rel=1e-7] [y_stretch=0] [mu_t=0] [min_n=4] [y_cells_factor=1]
 * [steady_solver=legacy|ptc] [jacobian_max_age=1]. steady_solver = ptc uses the W5b
 * pseudo-transient continuation Newton path (NSManufacturedOptions::pseudo_transient;
 * residual_tol_rel is then the normalised per-equation relative drop); legacy is the
 * ImplicitEulerNewton pseudo-step path. y_stretch = beta grades the mesh toward y = 0 (bottom-row
 * aspect ratio up to (e^beta - 1)/beta); mu_t > 0 evaluates the viscous terms with the SST coupled
 * residual at that frozen uniform eddy viscosity (see
 * NSManufacturedOptions::frozen_turbulent_viscosity). Mesh sequence n = 4, 6, 8, 12, 16,
 * ... up to max_n. Writes <output_dir>/<family>_errors.csv (one row per (p, n), with observed L2
 * rates) and, for the finest mesh of each p, <family>_p<p>_n<n>.vtk (primitive solution) and
 * <family>_p<p>_n<n>_error.vtk (U_h - Pi_h U_exact per conserved variable).
 */

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/diagnostics/ns_manufactured_solution.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <filesystem>

#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace dgfem;

namespace {

/** Per-element L2 projection of the exact conserved state, flat n_elem x (n_basis * 4). */
DView2 project_exact(const std::shared_ptr<DGMesh>& mesh, const NSManufacturedSolution& solution) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    DView2 out("exact_projection", mesh->get_n_elements(), n_basis * 4);
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        std::vector<double> M(n_basis * n_basis, 0.0);
        std::vector<double> b(n_basis * 4, 0.0);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
            const Vec4 U = solution.conserved(row2(elem.quad_points_vol, q));
            for (int i = 0; i < n_basis; ++i) {
                for (int j = 0; j < n_basis; ++j) {
                    M[i * n_basis + j] += w * phi(q, i) * phi(q, j);
                }
                for (int v = 0; v < 4; ++v) {
                    b[i * 4 + v] += w * phi(q, i) * U[v];
                }
            }
        }
        // Gaussian elimination (SPD, no pivoting needed).
        for (int c = 0; c < n_basis; ++c) {
            for (int r = c + 1; r < n_basis; ++r) {
                const double f = M[r * n_basis + c] / M[c * n_basis + c];
                for (int k = c; k < n_basis; ++k) {
                    M[r * n_basis + k] -= f * M[c * n_basis + k];
                }
                for (int v = 0; v < 4; ++v) {
                    b[r * 4 + v] -= f * b[c * 4 + v];
                }
            }
        }
        for (int r = n_basis - 1; r >= 0; --r) {
            for (int v = 0; v < 4; ++v) {
                double s = b[r * 4 + v];
                for (int k = r + 1; k < n_basis; ++k) {
                    s -= M[r * n_basis + k] * out(e, k * 4 + v);
                }
                out(e, r * 4 + v) = s / M[r * n_basis + r];
            }
        }
    }
    return out;
}

NSManufacturedFamily parse_family(const std::string& name) {
    if (name == "box") {
        return NSManufacturedFamily::Box;
    }
    if (name == "heat_conduction") {
        return NSManufacturedFamily::HeatConduction;
    }
    if (name == "isothermal_wall") {
        return NSManufacturedFamily::IsothermalWall;
    }
    if (name == "adiabatic_wall") {
        return NSManufacturedFamily::AdiabaticWall;
    }
    throw std::invalid_argument("unknown family " + name);
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    if (argc < 2) {
        std::cerr << "usage: " << argv[0]
                  << " <output_dir> [box|heat_conduction|isothermal_wall|adiabatic_wall] "
                     "[distortion] [max_n] [mu] [sigma0] [max_order] [max_n_p3] [theta] "
                     "[min_order] [residual_tol_rel] [y_stretch] [mu_t] [min_n] [y_cells_factor] "
                     "[legacy|ptc] [jacobian_max_age]"
                  << std::endl;
        return 2;
    }
    const std::filesystem::path out(argv[1]);
    const NSManufacturedFamily family = parse_family(argc > 2 ? argv[2] : "box");
    const double distortion = argc > 3 ? std::stod(argv[3]) : 0.0;
    const int max_n = argc > 4 ? std::stoi(argv[4]) : 16;
    const double mu = argc > 5 ? std::stod(argv[5]) : NSManufacturedOptions{}.mu;
    const double sigma0 = argc > 6 ? std::stod(argv[6]) : NSManufacturedOptions{}.penalty_prefactor;
    const int max_order = argc > 7 ? std::stoi(argv[7]) : 3;
    // p = 3 on n >= 12 costs minutes per solve (colored FD Jacobian), so its sequence stops here.
    const int max_n_p3 = argc > 8 ? std::stoi(argv[8]) : 8;
    // SIPG symmetry parameter theta: 1 = SIPG (default), 0 = IIPG, -1 = NIPG.
    const double theta = argc > 9 ? std::stod(argv[9]) : 1.0;
    const int min_order = argc > 10 ? std::stoi(argv[10]) : 1;
    const double residual_tol_rel =
        argc > 11 ? std::stod(argv[11]) : NSManufacturedOptions{}.residual_tol_rel;
    const double y_stretch = argc > 12 ? std::stod(argv[12]) : 0.0;
    const double mu_t = argc > 13 ? std::stod(argv[13]) : 0.0;
    const int min_n = argc > 14 ? std::stoi(argv[14]) : 4;
    const int y_cells_factor = argc > 15 ? std::stoi(argv[15]) : 1;
    const bool use_ptc = argc > 16 && std::string(argv[16]) == "ptc";
    const int jacobian_max_age = argc > 17 ? std::stoi(argv[17]) : 1;
    // Mesh sequence 4, 6, 8, 12, 16, 24, ... (ratio 1.5 / 1.33 steps keep the p = 3 cost down).
    std::vector<int> sizes;
    for (int n = 4; n <= max_n; n = (n % 3 == 0) ? n * 4 / 3 : n * 3 / 2) {
        if (n >= min_n) {
            sizes.push_back(n);
        }
    }
    std::filesystem::create_directories(out);
    const std::string stem = to_string(family) + (distortion > 0.0 ? "_distorted" : "") +
                             (y_stretch > 0.0 ? "_stretched" : "") +
                             (mu_t > 0.0 ? "_frozen_sst" : "") + (use_ptc ? "_ptc" : "");

    std::ofstream csv(out / (stem + "_errors.csv"));
    csv << "family,distortion,p,n,h,n_dofs,converged,pseudo_steps,initial_residual,final_residual,"
           "err_rho,err_rhou,err_rhov,err_rhoE,err_total,rate_rho,rate_rhou,rate_rhov,rate_rhoE,"
           "rate_total,seconds,err_velocity,err_T,rate_velocity,rate_T,max_aspect_ratio,y_stretch,"
           "mu_t,steady_solver,jacobian_refreshes,residual_evaluations,stop_reason,floor_reached,"
           "final_max_relative\n";
    csv << std::scientific << std::setprecision(8);
    std::cout << std::scientific << std::setprecision(4);

    for (int p = min_order; p <= max_order; ++p) {
        NSManufacturedResult previous;
        bool have_previous = false;
        std::vector<int> order_sizes;
        for (int n : sizes) {
            if (p < 3 || n <= max_n_p3) {
                order_sizes.push_back(n);
            }
        }
        for (int n : order_sizes) {
            NSManufacturedOptions opts;
            opts.family = family;
            opts.cells_per_side = n;
            opts.order = p;
            opts.distortion = distortion;
            opts.mu = mu;
            opts.penalty_prefactor = sigma0;
            opts.symmetry = theta;
            opts.residual_tol_rel = residual_tol_rel;
            opts.y_stretch = y_stretch;
            opts.y_cells_factor = y_cells_factor;
            opts.frozen_turbulent_viscosity = mu_t;
            opts.pseudo_transient = use_ptc;
            opts.ptc_jacobian_max_age = jacobian_max_age;
            const auto t0 = std::chrono::steady_clock::now();
            const NSManufacturedResult r = run_ns_manufactured_solution(opts);
            const double seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::array<double, 5> rate{};
            rate.fill(std::nan(""));
            if (have_previous) {
                for (int v = 0; v < 4; ++v) {
                    rate[v] =
                        std::log(previous.l2_error[v] / r.l2_error[v]) / std::log(previous.h / r.h);
                }
                rate[4] = std::log(previous.l2_error_total / r.l2_error_total) /
                          std::log(previous.h / r.h);
            }
            csv << to_string(family) << "," << distortion << "," << p << "," << n << "," << r.h
                << "," << r.n_dofs << "," << (r.converged ? 1 : 0) << "," << r.pseudo_steps << ","
                << r.initial_residual << "," << r.final_residual;
            for (int v = 0; v < 4; ++v) {
                csv << "," << r.l2_error[v];
            }
            csv << "," << r.l2_error_total;
            for (double value : rate) {
                csv << "," << value;
            }
            double rate_velocity = std::nan("");
            double rate_T = std::nan("");
            if (have_previous) {
                rate_velocity = std::log(previous.l2_error_velocity / r.l2_error_velocity) /
                                std::log(previous.h / r.h);
                rate_T = std::log(previous.l2_error_temperature / r.l2_error_temperature) /
                         std::log(previous.h / r.h);
            }
            csv << "," << seconds << "," << r.l2_error_velocity << "," << r.l2_error_temperature
                << "," << rate_velocity << "," << rate_T << "," << r.max_aspect_ratio << ","
                << y_stretch << "," << mu_t << "," << (use_ptc ? "ptc" : "legacy") << ","
                << r.jacobian_refreshes << "," << r.residual_evaluations << ","
                << (use_ptc ? r.stop_reason : std::string("legacy")) << "," << r.floor_reached
                << "," << r.final_max_relative << "\n";
            csv.flush();
            std::cout << "RESULT family=" << to_string(family) << " p=" << p << " n=" << n
                      << " converged=" << r.converged << " stop=" << r.stop_reason
                      << " max_rel=" << r.final_max_relative << " steps=" << r.pseudo_steps
                      << " res=" << r.final_residual << " err_total=" << r.l2_error_total
                      << " err_rhoE=" << r.l2_error[3] << " rate_total=" << rate[4]
                      << " rate_rhoE=" << rate[3] << " err_vel=" << r.l2_error_velocity
                      << " err_T=" << r.l2_error_temperature << " rate_vel=" << rate_velocity
                      << " AR=" << r.max_aspect_ratio << " t=" << seconds << "s" << std::endl;

            if (!r.failure.empty()) {
                std::cout << "FAILURE " << r.failure << std::endl;
            }
            if (!r.recovered_newton_failure.empty()) {
                std::cout << "RECOVERED " << r.recovered_newton_failure << std::endl;
            }
            if (n == order_sizes.back() && r.failure.empty()) {
                const std::string base =
                    (out / (stem + "_p" + std::to_string(p) + "_n" + std::to_string(n))).string();
                VTKWriter::write_euler_solution(r.mesh, r.state, base, 1.4, 2 * p + 1);
                NSManufacturedSolution exact(family, opts.gamma, opts.mu, opts.prandtl);
                const DView2 projected = project_exact(r.mesh, exact);
                DView2 error("error", r.state.extent(0), r.state.extent(1));
                for (int e = 0; e < static_cast<int>(r.state.extent(0)); ++e) {
                    for (int k = 0; k < static_cast<int>(r.state.extent(1)); ++k) {
                        error(e, k) = r.state(e, k) - projected(e, k);
                    }
                }
                VTKWriter::write_flat_matrix_solution(
                    r.mesh, error, {"err_rho", "err_rhou", "err_rhov", "err_rhoE"}, base + "_error",
                    2 * p + 1);
            }
            previous = r;
            have_previous = true;
        }
    }
    return 0;
}
