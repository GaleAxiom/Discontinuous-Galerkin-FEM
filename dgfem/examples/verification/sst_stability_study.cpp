/**
 * @file sst_stability_study.cpp
 * @brief Measures the explicit SSPRK3 stability limit dt_crit of the coupled SST operator.
 *
 * Case: SSTDecayingTurbulenceCase (uniform mean flow, uniform k0/omega0, fully periodic), whose
 * exact solution is spatially uniform. A deterministic relative perturbation of amplitude
 * `perturbation` (default 1e-10) is added to every DG coefficient, and the run is advanced
 * n_steps SSPRK3 steps. The perturbation is measured each step as
 *
 *   dev = max( |rho - <rho>|/<rho>, |u - <u>|/|U|, |v - <v>|/|U|, |p - <p>|/<p>,
 *              |k - <k>|/<k>, |omega - <omega>|/<omega> )     (max over volume quad points)
 *
 * A step size is UNSTABLE when dev exceeds growth_limit * dev(0) (default 100) at any step,
 * when dev(n) / dev(n/2) > 2 (still growing at the end), or when the state becomes invalid
 * (exception / NaN). dt_crit is bracketed geometrically starting from the analytic estimate and
 * then bisected (in log dt) until dt_unstable / dt_stable < 1 + rel_tol.
 *
 * Each row also carries analytic estimates (rates in the code's normalization, dt = 1/rate):
 *   acoustic  (2p+1)(|u|+c)/h                                   (EulerWeakFormulation)
 *   viscous   max(sigma0,1)(p+1)^4 nu_max/h^2 with nu_max = max(4/3 (mu+mu_t)/rho,
 *             gamma (mu/Pr + mu_t/Pr_t)/rho, (mu + sigma_k mu_t)/rho, (mu + sigma_w mu_t)/rho)
 *             (NavierStokesWeakFormulation's form, extended with the turbulent coefficients)
 *   source    max(beta* omega, 2 beta omega)  (log path: max(beta* omega, beta omega))
 *   estimate  1 / (acoustic + viscous + source)
 * and, when the solver provides it, SSTCoupledSolver::max_stable_dt(state), whose default
 * cfl = 0.8 is the calibrated conservative estimate (the raw cfl = 1 estimate is also reported
 * by passing it explicitly where needed).
 *
 * Usage: sst_stability_study out.csv [key=value ...]
 *   k0=1e-8,0.01,0.1,1,10  dx=0.25,0.125  order=1,2  steps=200  flux_scale=1
 *   perturbation=1e-10  growth_limit=100  rel_tol=0.03
 *   omega_variable=rho_omega|rho_log_omega (default: the operator default)
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/sst_decaying_turbulence.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <filesystem>

#include <algorithm>
#include <chrono>
#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <gmsh.h>

using namespace dgfem;

namespace {

std::vector<double> parse_list(const std::string& text) {
    std::vector<double> values;
    std::stringstream stream(text);
    std::string item;
    while (std::getline(stream, item, ',')) {
        values.push_back(std::stod(item));
    }
    return values;
}

struct Options {
    std::vector<double> k0{1.0e-8, 0.01, 0.1, 1.0, 10.0};
    std::vector<double> dx{0.25, 0.125};
    std::vector<double> order{1, 2};
    int steps = 200;
    double flux_scale = 1.0;
    double perturbation = 1.0e-10;
    double growth_limit = 100.0;
    double rel_tol = 0.03;
    SSTOmegaVariable omega_variable = SSTDecayingTurbulenceParameters{}.omega_variable;
};

struct Estimates {
    double mu_t = 0.0;
    double acoustic_rate = 0.0;
    double viscous_rate = 0.0;
    double source_rate = 0.0;
    [[nodiscard]] double dt_estimate() const {
        return 1.0 / (acoustic_rate + viscous_rate + source_rate);
    }
};

Estimates analytic_estimates(const SSTDecayingTurbulenceParameters& prm) {
    const double omega_factor = prm.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA ? 1.0 : 2.0;
    Estimates e;
    const double rho = prm.density;
    e.mu_t = rho * prm.k0 / prm.omega0;  // S = 0 -> no SST limiter: mu_t = rho k/omega
    const double speed = std::hypot(prm.velocity_x, prm.velocity_y);
    const double c = std::sqrt(prm.gamma * prm.pressure / rho);
    const int p = prm.order;
    const double h = prm.dx;
    e.acoustic_rate = (2.0 * p + 1.0) * (speed + c) / h;
    // Blending as in the case: F1 = expected_F1.
    const double F1 = prm.expected_F1;
    const double sigma_k = F1 * 0.85 + (1.0 - F1) * 1.0;
    const double sigma_w = F1 * 0.5 + (1.0 - F1) * 0.856;
    const double mu = prm.molecular_viscosity;
    const double nu =
        std::max({4.0 / 3.0 * (mu + e.mu_t) / rho,
                  prm.gamma * (mu / prm.prandtl + e.mu_t / prm.turbulent_prandtl) / rho,
                  (mu + sigma_k * e.mu_t) / rho, (mu + sigma_w * e.mu_t) / rho});
    const double p1 = p + 1.0;
    e.viscous_rate = std::max(prm.penalty_prefactor, 1.0) * p1 * p1 * p1 * p1 * nu / (h * h);
    const double beta =
        F1 * SSTFrozenMeanModel::beta_inner() + (1.0 - F1) * SSTFrozenMeanModel::beta_outer();
    e.source_rate = std::max(SSTFrozenMeanModel::beta_star(), omega_factor * beta) * prm.omega0;
    return e;
}

/** Deterministic hash in [-1, 1] of (element, basis, variable). */
double hash_unit(int e, int i, int v) {
    std::uint64_t x = static_cast<std::uint64_t>(e) * 0x9E3779B97F4A7C15ULL ^
                      static_cast<std::uint64_t>(i + 1) * 0xC2B2AE3D27D4EB4FULL ^
                      static_cast<std::uint64_t>(v + 7) * 0x165667B19E3779F9ULL;
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb3fe1a85ec53ULL;
    x ^= x >> 33;
    return 2.0 * (static_cast<double>(x >> 11) / static_cast<double>(1ULL << 53)) - 1.0;
}

double relative_deviation(const SSTDecaySample& s, const SSTDecayingTurbulenceParameters& prm) {
    const double speed = std::hypot(prm.velocity_x, prm.velocity_y);
    return std::max({s.rho_max_deviation / prm.density, s.u_max_deviation / speed,
                     s.v_max_deviation / speed, s.p_max_deviation / prm.pressure,
                     s.k_max_deviation / s.k_mean, s.omega_max_deviation / s.omega_mean});
}

struct Trial {
    bool stable = false;
    int steps_run = 0;
    double dev0 = 0.0;
    double dev_max_ratio = 0.0;
    double mu_t_end = 0.0;
};

Trial run_trial(const SSTDecayingTurbulenceCase& decay, double dt, const Options& options) {
    const auto& prm = decay.parameters();
    SSTCoupledSolver::State state = decay.initial_state();
    const std::vector<double> scales{
        prm.density, prm.density * std::max(std::abs(prm.velocity_x), 0.1),
        prm.density * std::max(std::abs(prm.velocity_y), 0.1), prm.pressure / (prm.gamma - 1.0),
        prm.density * prm.k0,
        // relative omega perturbation = absolute log-omega one
        prm.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA ? prm.density
                                                              : prm.density * prm.omega0};
    for (int e = 0; e < static_cast<int>(state.size()); ++e) {
        for (int i = 0; i < static_cast<int>(state[e].extent(0)); ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                state[e](i, v) += options.perturbation * scales[v] * hash_unit(e, i, v);
            }
        }
    }
    Trial trial;
    trial.dev0 = relative_deviation(decay.sample(state, 0.0), prm);
    const std::vector<double> dts(state.size(), dt);
    double dev_half = trial.dev0;
    try {
        for (int step = 1; step <= options.steps; ++step) {
            state = decay.solver().advance(state, dts);
            const SSTDecaySample s = decay.sample(state, step * dt);
            const double dev = relative_deviation(s, prm);
            trial.steps_run = step;
            if (!std::isfinite(dev)) {
                return trial;
            }
            trial.dev_max_ratio = std::max(trial.dev_max_ratio, dev / trial.dev0);
            if (trial.dev_max_ratio > options.growth_limit) {
                return trial;
            }
            if (step == options.steps / 2) {
                dev_half = dev;
            }
            if (step == options.steps) {
                trial.mu_t_end = prm.density * s.k_mean / s.omega_mean;
                trial.stable = dev <= 2.0 * dev_half;
            }
        }
    } catch (const std::exception&) {
        trial.stable = false;
    }
    return trial;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        if (argc < 2) {
            throw std::invalid_argument("usage: sst_stability_study out.csv [key=value ...]");
        }
        const std::string out_path = argv[1];
        Options options;
        for (int a = 2; a < argc; ++a) {
            const std::string arg = argv[a];
            const auto eq = arg.find('=');
            if (eq == std::string::npos) {
                throw std::invalid_argument("expected key=value, got " + arg);
            }
            const std::string key = arg.substr(0, eq);
            const std::string value = arg.substr(eq + 1);
            if (key == "k0") {
                options.k0 = parse_list(value);
            } else if (key == "dx") {
                options.dx = parse_list(value);
            } else if (key == "order") {
                options.order = parse_list(value);
            } else if (key == "steps") {
                options.steps = std::stoi(value);
            } else if (key == "flux_scale") {
                options.flux_scale = std::stod(value);
            } else if (key == "perturbation") {
                options.perturbation = std::stod(value);
            } else if (key == "growth_limit") {
                options.growth_limit = std::stod(value);
            } else if (key == "rel_tol") {
                options.rel_tol = std::stod(value);
            } else if (key == "omega_variable") {
                if (value != "rho_omega" && value != "rho_log_omega") {
                    throw std::invalid_argument("omega_variable must be rho_omega|rho_log_omega");
                }
                options.omega_variable = value == "rho_log_omega" ? SSTOmegaVariable::RHO_LOG_OMEGA
                                                                  : SSTOmegaVariable::RHO_OMEGA;
            } else {
                throw std::invalid_argument("unknown option " + key);
            }
        }
        const std::filesystem::path out_file(out_path);
        if (out_file.has_parent_path()) {
            std::filesystem::create_directories(out_file.parent_path());
        }
        std::printf("omega variable: %s\n", sst_omega_variable_name(options.omega_variable));
        std::ofstream out(out_path);
        out << "k0,mu_t,mu_t_end,dx,order,steps,flux_scale,dt_stable,dt_unstable,dt_crit,"
               "dt_acoustic,dt_viscous,dt_source,dt_estimate,ratio_crit_over_estimate,"
               "dt_solver_estimate,ratio_crit_over_solver,trials,seconds\n";
        out.precision(8);

        for (double dx : options.dx) {
            for (double order_value : options.order) {
                for (double k0 : options.k0) {
                    SSTDecayingTurbulenceParameters prm;
                    prm.dx = dx;
                    prm.order = static_cast<int>(order_value);
                    prm.k0 = k0;
                    prm.turbulent_flux_scale = options.flux_scale;
                    prm.omega_variable = options.omega_variable;
                    const auto t0 = std::chrono::steady_clock::now();
                    const SSTDecayingTurbulenceCase decay(prm);
                    const Estimates est = analytic_estimates(prm);
                    const double dt_solver = decay.solver().max_stable_dt(decay.initial_state());

                    // Bracket geometrically from the analytic estimate, then bisect in log dt.
                    int trials = 0;
                    double mu_t_end = 0.0;
                    double dt = est.dt_estimate();
                    double dt_stable = 0.0;
                    double dt_unstable = 0.0;
                    Trial first = run_trial(decay, dt, options);
                    ++trials;
                    if (first.stable) {
                        dt_stable = dt;
                        mu_t_end = first.mu_t_end;
                        while (dt_unstable == 0.0) {
                            dt *= 2.0;
                            const Trial t = run_trial(decay, dt, options);
                            ++trials;
                            if (t.stable) {
                                dt_stable = dt;
                                mu_t_end = t.mu_t_end;
                            } else {
                                dt_unstable = dt;
                            }
                        }
                    } else {
                        dt_unstable = dt;
                        while (dt_stable == 0.0) {
                            dt *= 0.5;
                            const Trial t = run_trial(decay, dt, options);
                            ++trials;
                            if (t.stable) {
                                dt_stable = dt;
                                mu_t_end = t.mu_t_end;
                            } else {
                                dt_unstable = dt;
                            }
                        }
                    }
                    while (dt_unstable / dt_stable > 1.0 + options.rel_tol) {
                        dt = std::sqrt(dt_stable * dt_unstable);
                        const Trial t = run_trial(decay, dt, options);
                        ++trials;
                        if (t.stable) {
                            dt_stable = dt;
                            mu_t_end = t.mu_t_end;
                        } else {
                            dt_unstable = dt;
                        }
                    }
                    const double dt_crit = std::sqrt(dt_stable * dt_unstable);
                    const double seconds =
                        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
                            .count();
                    std::printf("dx=%-6g p=%d k0=%-8g mu_t=%-10.3e dt_crit=%.4e "
                                "(acoustic %.3e viscous %.3e est %.3e ratio %.3f solver %.3e "
                                "ratio %.3f) %d trials %.1fs\n",
                                dx, prm.order, k0, est.mu_t, dt_crit, 1.0 / est.acoustic_rate,
                                1.0 / est.viscous_rate, est.dt_estimate(),
                                dt_crit / est.dt_estimate(), dt_solver, dt_crit / dt_solver, trials,
                                seconds);
                    std::fflush(stdout);
                    out << k0 << ',' << est.mu_t << ',' << mu_t_end << ',' << dx << ',' << prm.order
                        << ',' << options.steps << ',' << options.flux_scale << ',' << dt_stable
                        << ',' << dt_unstable << ',' << dt_crit << ',' << 1.0 / est.acoustic_rate
                        << ',' << 1.0 / est.viscous_rate << ',' << 1.0 / est.source_rate << ','
                        << est.dt_estimate() << ',' << dt_crit / est.dt_estimate() << ','
                        << dt_solver << ',' << dt_crit / dt_solver << ',' << trials << ','
                        << seconds << '\n';
                    out.flush();
                }
            }
        }
    } catch (const std::exception& error) {
        std::cerr << "sst_stability_study failed: " << error.what() << "\n";
        status = 1;
    }
    gmsh::finalize();
    return status;
}
