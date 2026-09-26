/**
 * @file sst_logomega_verification.cpp
 * @brief W4 log-omega verification driver: T4 near-wall exact solution and T3 equivalence.
 *
 * Usage:
 *   sst_logomega_verification near_wall   <out_dir> [orders=1,2] [cells=2,4,8,16,32]
 *   sst_logomega_verification equivalence <out_dir> [orders=1,2] [cells=4,8,16] [case=both]
 *
 * near_wall: both O8 variants (F1 = 0 literal -> beta2; F1 forced to 1 -> beta1); variables
 *   log (BR2-lifted gradient, default), log_broken (broken gradient, O1 comparison), rho_omega;
 * writes rates.csv, profile_<variant>_<var>_p<p>_n<N>.csv and VTK (conserved fields + omega +
 * log_omega) for every run. equivalence: ADVECTION_DECAY (exact solution) and FULL cases; writes
 * equivalence.csv. Plot: examples/verification/plot_sst_logomega.py <out_root>.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <dgfem/diagnostics/sst_log_omega_verification.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <filesystem>

#include <chrono>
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

double seconds_since(const std::chrono::steady_clock::time_point& t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

void run_near_wall(const std::string& out_dir, const std::map<std::string, std::string>& opt) {
    const std::vector<int> orders = parse_ints(opt.count("orders") ? opt.at("orders") : "1,2");
    const std::vector<int> cells = parse_ints(opt.count("cells") ? opt.at("cells") : "2,4,8,16,32");
    const std::vector<std::string> variables =
        opt.count("variables") ? [&] {
            std::vector<std::string> out;
            std::stringstream stream(opt.at("variables"));
            std::string item;
            while (std::getline(stream, item, ',')) {
                out.push_back(item);
            }
            return out;
        }()
                               : std::vector<std::string>{"log", "log_broken", "rho_omega"};
    std::ofstream csv(out_dir + "/rates.csv");
    csv.precision(12);
    csv << "variant,variable,order,n_cells,h1,y0,h1_over_y0,omega_wall,l2_err_log_omega,"
           "rate_log_omega,l2_err_omega_rel,rate_omega,max_err_log_omega,wall_trace_deficit,"
           "newton_iterations,converged,initial_residual,final_residual,F1_min,F1_max\n";
    for (const bool forced : {false, true}) {
        const std::string variant = forced ? "F1_forced_1_beta1" : "F1_literal_0_beta2";
        for (const std::string& var : variables) {
            for (int p : orders) {
                double prev_lw = NAN;
                double prev_w = NAN;
                double prev_h = NAN;
                for (int n : cells) {
                    SSTNearWallParameters prm;
                    prm.n_cells = n;
                    prm.order = p;
                    prm.force_F1_one = forced;
                    // log: BR2-lifted gradient in Gamma |grad lw|^2 (default, O1);
                    // log_broken: broken gradient (O1 comparison); rho_omega: the old path.
                    prm.omega_variable = var == "rho_omega" ? SSTOmegaVariable::RHO_OMEGA
                                                            : SSTOmegaVariable::RHO_LOG_OMEGA;
                    prm.gradient_source = var == "log_broken"
                                              ? SSTLogOmegaGradientSource::BROKEN
                                              : SSTLogOmegaGradientSource::BR2_LIFTED;
                    const auto t0 = std::chrono::steady_clock::now();
                    SSTNearWallResult r;
                    try {
                        r = run_sst_near_wall(prm);
                    } catch (const std::exception& error) {
                        std::printf("[near_wall %s %s p=%d N=%d] FAILED: %s\n", variant.c_str(),
                                    var.c_str(), p, n, error.what());
                        continue;
                    }
                    const double rate_lw =
                        std::isnan(prev_lw)
                            ? NAN
                            : std::log(prev_lw / r.l2_error_log_omega) / std::log(prev_h / r.h1);
                    const double rate_w = std::isnan(prev_w)
                                              ? NAN
                                              : std::log(prev_w / r.l2_error_omega_relative) /
                                                    std::log(prev_h / r.h1);
                    std::printf("[near_wall %s %-9s p=%d N=%3d] h1=%.3e h1/y0=%7.3f "
                                "L2(lw)=%.3e rate %6.3f  L2(omega)/|omega|=%.3e rate %6.3f  "
                                "wall deficit %.3f  Newton %d%s |R| %.2e -> %.2e  F1 [%g,%g]  "
                                "%.1fs\n",
                                variant.c_str(), var.c_str(), p, n, r.h1, r.h1 / r.y0,
                                r.l2_error_log_omega, rate_lw, r.l2_error_omega_relative, rate_w,
                                r.wall_trace_deficit, r.newton_iterations,
                                r.converged ? "" : " (NOT converged)", r.initial_residual,
                                r.final_residual, r.F1_min, r.F1_max, seconds_since(t0));
                    std::fflush(stdout);
                    csv << variant << ',' << var << ',' << p << ',' << n << ',' << r.h1 << ','
                        << r.y0 << ',' << r.h1 / r.y0 << ',' << r.omega_wall << ','
                        << r.l2_error_log_omega << ',' << rate_lw << ','
                        << r.l2_error_omega_relative << ',' << rate_w << ','
                        << r.max_error_log_omega << ',' << r.wall_trace_deficit << ','
                        << r.newton_iterations << ',' << (r.converged ? 1 : 0) << ','
                        << r.initial_residual << ',' << r.final_residual << ',' << r.F1_min << ','
                        << r.F1_max << '\n';
                    csv.flush();
                    const std::string stem = out_dir + "/profile_" + variant + "_" + var + "_p" +
                                             std::to_string(p) + "_n" + std::to_string(n);
                    std::ofstream prof(stem + ".csv");
                    prof.precision(15);
                    prof << "y,log_omega,log_omega_exact,omega,omega_exact\n";
                    for (const auto& s : r.profile) {
                        prof << s.y << ',' << s.log_omega << ',' << s.log_omega_exact << ','
                             << s.omega << ',' << s.omega_exact << '\n';
                    }
                    sst_write_vtk_with_omega(r.mesh, r.state, prm.omega_variable, prm.omega_ref,
                                             stem, 4);
                    prev_lw = r.l2_error_log_omega;
                    prev_w = r.l2_error_omega_relative;
                    prev_h = r.h1;
                }
            }
        }
    }
}

void run_equivalence(const std::string& out_dir, const std::map<std::string, std::string>& opt) {
    const std::vector<int> orders = parse_ints(opt.count("orders") ? opt.at("orders") : "1,2");
    const std::vector<int> cells = parse_ints(opt.count("cells") ? opt.at("cells") : "4,8,16");
    const std::string which = opt.count("case") ? opt.at("case") : "both";
    std::ofstream csv(out_dir + "/equivalence.csv");
    csv.precision(12);
    csv << "case,order,n_cells,h,n_steps,dt,omega_difference,rate_difference,k_difference,"
           "rate_k_difference,omega_error_log,rate_error_log,omega_error_rho_omega,"
           "rate_error_rho_omega,realizability_activations,seconds\n";
    for (const auto kind : {SSTEquivalenceCase::ADVECTION_DECAY, SSTEquivalenceCase::FULL}) {
        const std::string name = kind == SSTEquivalenceCase::FULL ? "full" : "advection_decay";
        if (which != "both" && which != name) {
            continue;
        }
        for (int p : orders) {
            SSTEquivalenceResult prev;
            bool have_prev = false;
            for (int n : cells) {
                SSTEquivalenceParameters prm;
                prm.which = kind;
                prm.n_cells = n;
                prm.order = p;
                if (opt.count("velocity_scale")) {
                    prm.velocity_x *= std::stod(opt.at("velocity_scale"));
                    prm.velocity_y *= std::stod(opt.at("velocity_scale"));
                }
                if (opt.count("wall_distance")) {
                    prm.wall_distance = std::stod(opt.at("wall_distance"));
                }
                const auto t0 = std::chrono::steady_clock::now();
                const auto r = run_sst_equivalence(prm);
                const auto rate = [&](double a, double b) {
                    return have_prev && a > 0.0 && b > 0.0 ? std::log(a / b) / std::log(2.0) : NAN;
                };
                const double r_d = rate(prev.omega_difference, r.omega_difference);
                const double r_k = rate(prev.k_difference, r.k_difference);
                const double r_el = rate(prev.omega_error_log, r.omega_error_log);
                const double r_er = rate(prev.omega_error_rho_omega, r.omega_error_rho_omega);
                const double secs = seconds_since(t0);
                std::printf("[equivalence %-15s p=%d N=%3d] steps %5d  |w_log - w_rw| %.3e "
                            "rate %6.3f  |k_log - k_rw| %.3e rate %6.3f  err log %.3e rate %6.3f "
                            " err rho*omega %.3e rate %6.3f  realizability %lld  %.1fs\n",
                            name.c_str(), p, n, r.n_steps, r.omega_difference, r_d, r.k_difference,
                            r_k, r.omega_error_log, r_el, r.omega_error_rho_omega, r_er,
                            static_cast<long long>(r.realizability_activations), secs);
                std::fflush(stdout);
                csv << name << ',' << p << ',' << n << ',' << r.h << ',' << r.n_steps << ',' << r.dt
                    << ',' << r.omega_difference << ',' << r_d << ',' << r.k_difference << ','
                    << r_k << ',' << r.omega_error_log << ',' << r_el << ','
                    << r.omega_error_rho_omega << ',' << r_er << ',' << r.realizability_activations
                    << ',' << secs << '\n';
                csv.flush();
                prev = r;
                have_prev = true;
            }
        }
    }
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    int status = 0;
    try {
        if (argc < 3) {
            throw std::invalid_argument(
                "usage: sst_logomega_verification near_wall|equivalence <out_dir> [key=value]");
        }
        const std::string mode = argv[1];
        const std::string out_dir = argv[2];
        std::filesystem::create_directories(out_dir);
        const auto options = parse_options(argc, argv, 3);
        std::printf("SST log-omega verification (%s); model TMR %s, omega_ref = 1, D6 wall "
                    "omega\n",
                    mode.c_str(), SSTFrozenMeanModel{}.variant_name());
        if (mode == "near_wall") {
            run_near_wall(out_dir, options);
        } else if (mode == "equivalence") {
            run_equivalence(out_dir, options);
        } else {
            throw std::invalid_argument("unknown mode " + mode);
        }
    } catch (const std::exception& error) {
        std::cerr << "sst_logomega_verification failed: " << error.what() << "\n";
        status = 1;
    }
    return status;
}
