/**
 * @file sst_mms_study.cpp
 * @brief W7b steady manufactured-solution sweeps of the coupled SST discretisation (Gate 3 k
 *        alone / omega alone on a frozen mean flow, Gate 5 all six variables).
 *
 * Usage (one (case, variable, order) per call; each mesh is one steady solve, appended to the CSV
 * so a sweep can be split across calls to stay under the 10-minute run cap):
 *   sst_mms_study <out_dir> case=k_only|omega_only|all variable=log|rho order=P cells=4,8,16
 *                 [mu=1e-3] [k0=0.04] [omega0=5] [wall_offset=0.3] [distortion=0.08] [cfl=0.8]
 *                 [tol=1e-10] [iter_frac=0] [penalty=5] [rho_amp=0.1] [vel_amp=0.1]
 * [linear_velocity=0|1] [omit_grad=0] [max_steps=..] [max_seconds=540] [vtk=0|1] [tag=name]
 * [grad_override=none|exact|lifted] (DIAGNOSTIC ONLY, frozen mean: velocity gradient fed to the
 * SST strain/vorticity) [model_grad=lifted|broken] (sst.model_velocity_gradient, W9)
 *
 * mode=unsteady [t_final=0.02] [max_dt=0] reproduces the W7 time-accurate gate
 * (run_sst_manufactured, wall_offset default 0.45) and writes err vs projection error per mesh.
 *
 * Output: <out_dir>/<tag>.csv (one row per mesh: errors of every conserved column and of the
 * specific k and phi5, projection errors, convergence flags, closure ranges), history_*.csv (the
 * pseudo-time residual/error history) and err_*.vtu (error field) if vtk=1.
 * Plot: examples/verification/plot_sst_mms.py <out_dir>.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <dgfem/diagnostics/sst_manufactured_solution.hpp>
#include <filesystem>

#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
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

int run(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: sst_mms_study <out_dir> case=.. variable=.. order=.. cells=..\n";
        return 2;
    }
    const std::string out_dir = argv[1];
    std::filesystem::create_directories(out_dir);
    const auto opt = parse_options(argc, argv, 2);
    const auto get = [&opt](const std::string& key, const std::string& fallback) {
        return opt.count(key) ? opt.at(key) : fallback;
    };

    SSTManufacturedSteadyOptions options;
    const std::string which = get("case", "all");
    options.solution.which = which == "k_only"       ? SSTManufacturedCase::K_ONLY
                             : which == "omega_only" ? SSTManufacturedCase::OMEGA_ONLY
                                                     : SSTManufacturedCase::ALL;
    const std::string variable = get("variable", "log");
    options.solution.omega_variable =
        variable == "rho" ? SSTOmegaVariable::RHO_OMEGA : SSTOmegaVariable::RHO_LOG_OMEGA;
    options.solution.molecular_viscosity = std::stod(get("mu", "1e-3"));
    options.solution.k0 = std::stod(get("k0", "0.04"));
    options.solution.rho_amplitude = std::stod(get("rho_amp", "0.1"));
    options.solution.velocity_amplitude = std::stod(get("vel_amp", "0.1"));
    options.solution.linear_velocity = get("linear_velocity", "0") == "1";
    options.solution.test_omit_gradient_term = std::stod(get("omit_grad", "0"));
    options.solution.omega0 = std::stod(get("omega0", "5"));
    options.solution.wall_offset = std::stod(get("wall_offset", "0.3"));
    options.distortion = std::stod(get("distortion", "0.08"));
    options.cfl = std::stod(get("cfl", "0.8"));
    options.residual_tolerance = std::stod(get("tol", "1e-10"));
    options.max_wall_seconds = std::stod(get("max_seconds", "540"));
    options.max_steps = std::stoi(get("max_steps", "2000000"));
    options.check_interval = std::stoi(get("check", "25"));
    options.order = std::stoi(get("order", "1"));
    options.iteration_error_fraction = std::stod(get("iter_frac", "0"));
    options.penalty_prefactor = std::stod(get("penalty", "5"));
    // sst.model_velocity_gradient (W9): lifted (default) | broken (behaviour before W9).
    options.model_velocity_gradient =
        dgfem::parse_sst_model_velocity_gradient(get("model_grad", "lifted"));
    // DIAGNOSTIC ONLY (W7c even-p study): model velocity gradient override (frozen mean only).
    const std::string grad_override = get("grad_override", "none");
    if (grad_override == "exact") {
        options.grad_override = dgfem::SSTManufacturedGradOverride::EXACT;
    } else if (grad_override == "lifted") {
        options.grad_override = dgfem::SSTManufacturedGradOverride::LIFTED;
    } else if (grad_override != "none") {
        std::cerr << "grad_override must be none|exact|lifted\n";
        return 1;
    }
    const bool vtk = get("vtk", "0") == "1";
    const std::string tag =
        get("tag", which + "_" + variable + "_p" + std::to_string(options.order));

    if (get("mode", "steady") == "unsteady") {
        // Reproduction of the W7 time-accurate gate (run_sst_manufactured): error at t_final of the
        // unsteady MMS vs the projection error, to explain the old p = 1 rates.
        SSTManufacturedOptions u;
        u.solution = options.solution;
        u.solution.wall_offset = std::stod(get("wall_offset", "0.45"));
        u.order = options.order;
        u.distortion = options.distortion;
        u.model_velocity_gradient = options.model_velocity_gradient;
        u.t_final = std::stod(get("t_final", "0.02"));
        u.cfl = std::stod(get("cfl", "0.2"));
        u.max_dt = std::stod(get("max_dt", "0"));
        std::ofstream ucsv(out_dir + "/" + tag + ".csv", std::ios::app);
        ucsv.precision(12);
        ucsv << "case,variable,order,n_cells,h,t_final,dt,steps,err_k,err_phi5,proj_rho_k,"
                "proj_rho_5,err_rho_k,err_rho_5\n";
        for (const int n : parse_ints(get("cells", "2,4"))) {
            u.cells_per_side = n;
            const auto r = run_sst_manufactured(u);
            ucsv << which << ',' << variable << ',' << r.order << ',' << n << ',' << r.h << ','
                 << u.t_final << ',' << r.dt << ',' << r.n_steps << ',' << r.l2_error_k << ','
                 << r.l2_error_phi5 << ',' << r.l2_projection_error[4] << ','
                 << r.l2_projection_error[5] << ',' << r.l2_error[4] << ',' << r.l2_error[5]
                 << '\n';
            std::printf("unsteady %s n=%d t=%.3g steps=%d err_rho_k=%.4e proj=%.4e "
                        "err_rho_5=%.4e proj=%.4e\n",
                        tag.c_str(), n, u.t_final, r.n_steps, r.l2_error[4],
                        r.l2_projection_error[4], r.l2_error[5], r.l2_projection_error[5]);
            std::fflush(stdout);
        }
        return 0;
    }

    const std::string csv_path = out_dir + "/" + tag + ".csv";
    const bool new_file = !std::filesystem::exists(csv_path);
    std::ofstream csv(csv_path, std::ios::app);
    csv.precision(12);
    if (new_file) {
        csv << "case,variable,order,n_cells,h,n_dofs,steps,min_dt,wall_seconds,converged,plateau,"
               "normalised_residual,error_change,err_rho,err_rho_u,err_rho_v,err_rho_E,err_rho_k,"
               "err_rho_5,err_k,err_phi5,proj_rho,proj_rho_u,proj_rho_v,proj_rho_E,proj_rho_k,"
               "proj_rho_5,F1_min,F1_max,mu_t_ratio_min,mu_t_ratio_max,arg_ratio_min,"
               "cd_ratio_min,viscosity_limiter_ratio_min,production_limiter_ratio_min,"
               "realizability_ratio_min,production_limited,realizability_clipped,k_clipped,"
               "evaluations,iteration_error_ratio,stopped_by_iteration_error\n";
    }
    for (const int n : parse_ints(get("cells", "4,8"))) {
        options.cells_per_side = n;
        const std::string stem = tag + "_n" + std::to_string(n);
        options.history_file = out_dir + "/history_" + stem + ".csv";
        options.vtk_error_file = vtk ? out_dir + "/err_" + stem : std::string();
        const auto s = run_sst_manufactured_steady(options);
        const auto& r = s.errors;
        csv << which << ',' << variable << ',' << r.order << ',' << n << ',' << r.h << ','
            << s.n_dofs << ',' << r.n_steps << ',' << r.dt << ',' << r.wall_seconds << ','
            << s.converged << ',' << s.plateau << ',' << s.normalised_residual << ','
            << s.error_change;
        for (double e : r.l2_error) {
            csv << ',' << e;
        }
        csv << ',' << r.l2_error_k << ',' << r.l2_error_phi5;
        for (double e : r.l2_projection_error) {
            csv << ',' << e;
        }
        csv << ',' << r.F1_min << ',' << r.F1_max << ',' << r.mu_t_ratio_min << ','
            << r.mu_t_ratio_max << ',' << r.arg_ratio_min << ',' << r.cd_ratio_min << ','
            << r.viscosity_limiter_ratio_min << ',' << r.production_limiter_ratio_min << ','
            << r.realizability_ratio_min << ',' << r.production_limited << ','
            << r.realizability_clipped << ',' << r.k_clipped << ',' << r.evaluations << ','
            << s.iteration_error_ratio << ',' << s.stopped_by_iteration_error << '\n';
        csv.flush();
        std::printf("%s n=%d steps=%d t=%.1fs conv=%d plateau=%d r=%.2e dErr=%.1e err_k=%.3e "
                    "err_phi5=%.3e err_rho=%.3e err_rhoE=%.3e iter/disc=%.1e\n",
                    tag.c_str(), n, r.n_steps, r.wall_seconds, static_cast<int>(s.converged),
                    static_cast<int>(s.plateau), s.normalised_residual, s.error_change,
                    r.l2_error_k, r.l2_error_phi5, r.l2_error[0], r.l2_error[3],
                    s.iteration_error_ratio);
        std::fflush(stdout);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    try {
        return run(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "sst_mms_study: " << error.what() << '\n';
        return 1;
    }
}
