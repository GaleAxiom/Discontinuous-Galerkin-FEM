/**
 * @file sa_neg_mms_study.cpp
 * @brief Steady manufactured-solution order-of-accuracy sweeps of the coupled SA-neg
 *        discretisation (copy-adaptation of sst_mms_study.cpp).
 *
 * Usage (one (family, order) per call; each mesh is one steady solve appended to the CSV, so a
 * sweep can be split across calls to stay under the 10-minute run cap):
 *   sa_neg_mms_study <out_dir> family=positive|crossing order=P cells=4,8,16
 *                    [mu=1e-3] [nt0=5e-3] [nt_amp=0.3] [nt_offset=0.2] [wall_offset=0.3]
 *                    [rho_amp=0.1] [vel_amp=0.1] [ft2=0|1] [distortion=0.08] [cfl=0.8]
 *                    [tol=1e-10] [penalty=5] [lifted=1|0] [check=25] [max_steps=..]
 *                    [max_seconds=540] [tag=name]
 *                    [solver=ptc|explicit] [ptc_cfl0=10] [ptc_max_steps=200] [ptc_verbose=0|1]
 *
 * solver=ptc (default): Newton pseudo-transient continuation (PseudoTransientNewtonSolver, GMRES +
 * block ILU with MDF ordering, as sa_flat_plate) from the projected exact solution; "steps" in
 * the CSV are then Newton steps and plateau is always 0. solver=explicit: the SSPRK3 local-time-
 * step march (cfl, check, max_steps; plateau detection).
 *
 * Output: <out_dir>/<tag>.csv (one row per mesh: L2 errors of every conserved column and of the
 * specific nu_tilde, projection errors, observed rates against the previous row of this call,
 * convergence flags, exact nu_tilde range and negative fraction), history_<tag>_n<N>.csv.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <dgfem/diagnostics/sa_neg_manufactured_solution.hpp>
#include <filesystem>

#include <array>
#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace dgfem;

namespace {

std::vector<int> parse_ints(const std::string& text) {
    std::vector<int> values;
    std::stringstream stream(text);
    std::string item;
    while (std::getline(stream, item, ',')) {
        values.push_back(std::stoi(item));
    }
    return values;
}

std::map<std::string, std::string> parse_options(int argc, char** argv, int first) {
    std::map<std::string, std::string> options;
    for (int a = first; a < argc; ++a) {
        const std::string arg = argv[a];
        const auto eq = arg.find('=');
        if (eq == std::string::npos) {
            throw std::invalid_argument("expected key=value, got " + arg);
        }
        options[arg.substr(0, eq)] = arg.substr(eq + 1);
    }
    return options;
}

double rate(double e_coarse, double e_fine, double h_coarse, double h_fine) {
    if (!(e_coarse > 0.0) || !(e_fine > 0.0)) {
        return std::nan("");
    }
    return std::log(e_coarse / e_fine) / std::log(h_coarse / h_fine);
}

int run(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: sa_neg_mms_study <out_dir> family=positive|crossing order=P "
                     "cells=4,8,16 [key=value ...]\n";
        return 2;
    }
    const std::string out_dir = argv[1];
    std::filesystem::create_directories(out_dir);
    const auto opt = parse_options(argc, argv, 2);
    const auto get = [&opt](const std::string& key, const std::string& fallback) {
        return opt.count(key) ? opt.at(key) : fallback;
    };

    SANegManufacturedSteadyOptions options;
    const std::string family = get("family", "positive");
    options.solution.family = parse_sa_neg_manufactured_family(family);
    options.solution.molecular_viscosity = std::stod(get("mu", "1e-3"));
    options.solution.nu_tilde0 = std::stod(get("nt0", "5e-3"));
    options.solution.nu_tilde_amplitude = std::stod(get("nt_amp", "0.3"));
    options.solution.nu_tilde_offset = std::stod(get("nt_offset", "0.2"));
    options.solution.wall_offset = std::stod(get("wall_offset", "0.3"));
    options.solution.rho_amplitude = std::stod(get("rho_amp", "0.1"));
    options.solution.velocity_amplitude = std::stod(get("vel_amp", "0.1"));
    options.solution.include_ft2 = get("ft2", "0") == "1";
    options.distortion = std::stod(get("distortion", "0.08"));
    options.cfl = std::stod(get("cfl", "0.8"));
    options.residual_tolerance = std::stod(get("tol", "1e-10"));
    options.penalty_prefactor = std::stod(get("penalty", "5"));
    options.lifted_model_gradients = get("lifted", "1") == "1";
    options.check_interval = std::stoi(get("check", "25"));
    options.max_steps = std::stoi(get("max_steps", "2000000"));
    options.max_wall_seconds = std::stod(get("max_seconds", "540"));
    options.order = std::stoi(get("order", "1"));
    const std::string solver = get("solver", "ptc");
    if (solver == "ptc") {
        options.solver = SANegManufacturedSolver::PTC;
    } else if (solver == "explicit") {
        options.solver = SANegManufacturedSolver::EXPLICIT;
    } else {
        throw std::invalid_argument("solver must be ptc | explicit, got " + solver);
    }
    options.ptc_cfl0 = std::stod(get("ptc_cfl0", "10"));
    options.ptc_max_steps = std::stoi(get("ptc_max_steps", "200"));
    options.ptc_verbose = get("ptc_verbose", "0") == "1";
    const std::string tag = get("tag", "sa_" + family + "_p" + std::to_string(options.order));

    const std::string csv_path = out_dir + "/" + tag + ".csv";
    const bool new_file = !std::filesystem::exists(csv_path);
    std::ofstream csv(csv_path, std::ios::app);
    csv.precision(12);
    static const std::array<const char*, 6> names = {"rho",   "rho_u",  "rho_v",
                                                     "rho_E", "rho_nt", "nt"};
    if (new_file) {
        csv << "family,order,n_cells,h,n_dofs,steps,min_dt,wall_seconds,converged,plateau,"
               "normalised_residual";
        for (const char* n : names) {
            csv << ",err_" << n;
        }
        for (const char* n : names) {
            csv << ",proj_" << n;
        }
        for (const char* n : names) {
            csv << ",rate_" << n;
        }
        csv << ",nt_min,nt_max,negative_fraction\n";
    }
    bool have_previous = false;
    std::array<double, 6> previous{};
    double previous_h = 0.0;
    for (const int n : parse_ints(get("cells", "4,8"))) {
        options.cells_per_side = n;
        options.history_file = out_dir + "/history_" + tag + "_n" + std::to_string(n) + ".csv";
        const auto r = run_sa_neg_manufactured_steady(options);
        std::array<double, 6> err{};
        std::array<double, 6> proj{};
        for (int v = 0; v < 5; ++v) {
            err[v] = r.l2_error[v];
            proj[v] = r.l2_projection_error[v];
        }
        err[5] = r.l2_error_nu_tilde;
        proj[5] = r.l2_projection_error_nu_tilde;
        csv << family << ',' << r.order << ',' << n << ',' << r.h << ',' << r.n_dofs << ','
            << r.n_steps << ',' << r.min_dt << ',' << r.wall_seconds << ',' << r.converged << ','
            << r.plateau << ',' << r.normalised_residual;
        for (double e : err) {
            csv << ',' << e;
        }
        for (double e : proj) {
            csv << ',' << e;
        }
        for (int v = 0; v < 6; ++v) {
            csv << ','
                << (have_previous ? rate(previous[v], err[v], previous_h, r.h) : std::nan(""));
        }
        csv << ',' << r.nu_tilde_min << ',' << r.nu_tilde_max << ',' << r.negative_fraction << '\n';
        csv.flush();
        std::printf("%s n=%d steps=%d t=%.1fs conv=%d plateau=%d r=%.2e err_rho=%.3e "
                    "err_rhoE=%.3e err_nt=%.3e rate_nt=%.2f neg_frac=%.2f\n",
                    tag.c_str(), n, r.n_steps, r.wall_seconds, static_cast<int>(r.converged),
                    static_cast<int>(r.plateau), r.normalised_residual, err[0], err[3], err[5],
                    have_previous ? rate(previous[5], err[5], previous_h, r.h) : std::nan(""),
                    r.negative_fraction);
        std::fflush(stdout);
        previous = err;
        previous_h = r.h;
        have_previous = true;
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        return run(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "sa_neg_mms_study: " << error.what() << '\n';
        return 1;
    }
}
