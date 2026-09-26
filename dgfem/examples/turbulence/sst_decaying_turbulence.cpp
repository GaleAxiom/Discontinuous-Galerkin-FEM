/**
 * @file sst_decaying_turbulence.cpp
 * @brief Decaying homogeneous turbulence: analytic verification of the coupled SST sources.
 *
 * Uniform mean state (rho, u, v, p) with a nonzero uniform velocity and uniform k = k0,
 * omega = omega0 on a fully periodic square. With all gradients zero the SST system reduces to
 *
 *   d omega/dt = -beta omega^2   ->  omega(t) = omega0 / (1 + beta omega0 t)
 *   d k/dt     = -beta* k omega  ->  k(t) = k0 (1 + beta omega0 t)^(-beta* / beta)
 *
 * and the mean state must stay exactly uniform. Two blending variants are run -- a small constant
 * wall distance (F1 -> 1, beta1) and a large one (F1 -> 0, beta2) -- each with SSPRK3 and with the
 * point-implicit SSPRK3 path, followed by a dt, dt/2, dt/4, dt/8 temporal convergence study.
 *
 * Usage: sst_decaying_turbulence [config.yaml] [out_dir]
 * Outputs (out_dir, default from the config):
 *   sst_decay_{inner,outer}_{ssprk3,point_implicit}.csv  time histories
 *   sst_decay_convergence.csv                            final-time errors and observed orders
 *   sst_decay_inner_ssprk3_{initial,final}.vtk           U6 fields + omega, log(omega/omega_ref)
 * turbulence.omega_variable (rho_omega | rho_log_omega, default rho_log_omega) and
 * turbulence.omega_ref select the transported omega variable (W4, T1).
 * Plot with: python3 examples/turbulence/plot_sst_decay.py <out_dir>
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/sst_decaying_turbulence.hpp>
#include <dgfem/diagnostics/sst_log_omega_verification.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/vtk_writer.hpp>
#include <dgfem/utils/yaml_config.hpp>
#include <filesystem>

#include <algorithm>
#include <chrono>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <gmsh.h>

using namespace dgfem;

namespace {

struct Variant {
    std::string name;
    double wall_distance;
    double expected_F1;
};

struct Integrator {
    std::string name;
    SSTDecayIntegrator kind;
};

void write_history(const std::string& path, const std::vector<SSTDecaySample>& samples) {
    std::ofstream out(path);
    out << "t,k_num,k_exact,omega_num,omega_exact,k_rel_error,omega_rel_error,"
           "k_max_dev,omega_max_dev,rho_max_dev,u_max_dev,v_max_dev,p_max_dev,"
           "rho_mean_drift,u_mean_drift,v_mean_drift,p_mean_drift,F1_min,F1_max,beta_min,"
           "beta_max,production_k_max,log_omega_num,log_omega_exact\n";
    out.precision(17);
    for (const auto& s : samples) {
        out << s.t << ',' << s.k_mean << ',' << s.k_exact << ',' << s.omega_mean << ','
            << s.omega_exact << ',' << s.k_rel_error << ',' << s.omega_rel_error << ','
            << s.k_max_deviation << ',' << s.omega_max_deviation << ',' << s.rho_max_deviation
            << ',' << s.u_max_deviation << ',' << s.v_max_deviation << ',' << s.p_max_deviation
            << ',' << s.rho_mean_drift << ',' << s.u_mean_drift << ',' << s.v_mean_drift << ','
            << s.p_mean_drift << ',' << s.F1_min << ',' << s.F1_max << ',' << s.beta_min << ','
            << s.beta_max << ',' << s.production_k_max << ',' << s.log_omega_mean << ','
            << s.log_omega_exact << '\n';
    }
}

void write_vtk(const SSTDecayingTurbulenceCase& decay, const SSTCoupledSolver::State& state,
               const std::string& filename, int resolution_factor) {
    // Six conserved fields plus omega and ln(omega/omega_ref), decoded for the omega variable.
    sst_write_vtk_with_omega(decay.mesh(), state, decay.parameters().omega_variable,
                             decay.parameters().omega_ref, filename, resolution_factor);
}

/** Run-wide extrema of the per-sample diagnostics. */
struct RunSummary {
    double F1_min = 1.0e300;
    double F1_max = -1.0e300;
    double max_k_dev = 0.0;
    double max_omega_dev = 0.0;
    double max_mean_dev = 0.0;    // max over rho, u, v, p spatial deviations
    double max_mean_drift = 0.0;  // max |mean - initial| over rho, u, v, p
    double max_production = 0.0;
    double max_abs_k_err = 0.0;
    double max_abs_omega_err = 0.0;
};

RunSummary summarize(const std::vector<SSTDecaySample>& samples) {
    RunSummary r;
    for (const auto& s : samples) {
        r.F1_min = std::min(r.F1_min, s.F1_min);
        r.F1_max = std::max(r.F1_max, s.F1_max);
        r.max_k_dev = std::max(r.max_k_dev, s.k_max_deviation);
        r.max_omega_dev = std::max(r.max_omega_dev, s.omega_max_deviation);
        r.max_mean_dev = std::max({r.max_mean_dev, s.rho_max_deviation, s.u_max_deviation,
                                   s.v_max_deviation, s.p_max_deviation});
        r.max_mean_drift =
            std::max({r.max_mean_drift, std::abs(s.rho_mean_drift), std::abs(s.u_mean_drift),
                      std::abs(s.v_mean_drift), std::abs(s.p_mean_drift)});
        r.max_production = std::max(r.max_production, s.production_k_max);
        r.max_abs_k_err = std::max(r.max_abs_k_err, std::abs(s.k_rel_error));
        r.max_abs_omega_err = std::max(r.max_abs_omega_err, std::abs(s.omega_rel_error));
    }
    return r;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        config::YamlConfig cfg(config::resolve_config_path(
            argc, argv, DGFEM_EXAMPLE_CONFIG_DIR "/sst_decaying_turbulence_config.yaml"));
        const std::string out_dir =
            argc > 2 ? std::string(argv[2]) : cfg.require<std::string>("output", "dir");
        std::filesystem::create_directories(out_dir);

        SSTDecayingTurbulenceParameters base;
        base.use_triangles = cfg.require<bool>("mesh", "use_triangles");
        base.order = cfg.require<int>("mesh", "order");
        base.dx = cfg.require<double>("mesh", "dx");
        base.gamma = cfg.require<double>("mean_flow", "gamma");
        base.density = cfg.require<double>("mean_flow", "rho");
        base.velocity_x = cfg.require<double>("mean_flow", "u");
        base.velocity_y = cfg.require<double>("mean_flow", "v");
        base.pressure = cfg.require<double>("mean_flow", "p");
        base.k0 = cfg.require<double>("turbulence", "k0");
        base.omega0 = cfg.require<double>("turbulence", "omega0");
        base.molecular_viscosity = cfg.require<double>("turbulence", "molecular_viscosity");
        base.prandtl = cfg.require<double>("turbulence", "prandtl");
        base.turbulent_prandtl = cfg.require<double>("turbulence", "turbulent_prandtl");
        base.penalty_prefactor = cfg.require<double>("turbulence", "penalty_prefactor");
        const std::string omega_variable =
            cfg.get<std::string>("turbulence", "omega_variable", "rho_log_omega");
        if (omega_variable != "rho_omega" && omega_variable != "rho_log_omega") {
            throw std::invalid_argument("turbulence.omega_variable must be rho_omega or "
                                        "rho_log_omega");
        }
        base.omega_variable = omega_variable == "rho_log_omega" ? SSTOmegaVariable::RHO_LOG_OMEGA
                                                                : SSTOmegaVariable::RHO_OMEGA;
        base.omega_ref = cfg.get<double>("turbulence", "omega_ref", 1.0);
        const double t_final = cfg.require<double>("time", "t_final");
        const int config_n_steps = cfg.require<int>("time", "n_steps");
        const bool use_stable_dt = cfg.get<bool>("time", "use_stable_dt", false);
        const double stable_cfl = cfg.get<double>("time", "cfl", 0.5);
        const int sample_every = cfg.require<int>("time", "sample_every");
        const int levels = cfg.require<int>("time", "refinement_levels");
        const int vtk_resolution = cfg.require<int>("vtk", "resolution_factor");

        const std::vector<Variant> variants{
            {"inner", cfg.require<double>("blending", "wall_distance_inner"), 1.0},
            {"outer", cfg.require<double>("blending", "wall_distance_outer"), 0.0}};
        const std::vector<Integrator> integrators{
            {"ssprk3", SSTDecayIntegrator::SSPRK3},
            {"point_implicit", SSTDecayIntegrator::PointImplicitSSPRK3}};

        std::printf("=== SST decaying homogeneous turbulence ===\n");
        std::printf("beta* = %.4f, beta1 = %.4f, beta2 = %.4f; k0 = %g, omega0 = %g, "
                    "(u,v) = (%g,%g), t_final = %g (beta* omega0 t = %.2f)\n",
                    SSTFrozenMeanModel::beta_star(), SSTFrozenMeanModel::beta_inner(),
                    SSTFrozenMeanModel::beta_outer(), base.k0, base.omega0, base.velocity_x,
                    base.velocity_y, t_final,
                    SSTFrozenMeanModel::beta_star() * base.omega0 * t_final);
        std::printf("mesh: dx = %g (%s), p = %d; %s; output: %s\n", base.dx,
                    base.use_triangles ? "triangles" : "quads", base.order,
                    use_stable_dt ? "dt from SSTCoupledSolver::max_stable_dt" : "fixed dt",
                    out_dir.c_str());

        std::ofstream conv(out_dir + "/sst_decay_convergence.csv");
        conv << "variant,integrator,n_steps,dt,k_rel_error,omega_rel_error,order_k,order_omega\n";
        conv.precision(17);

        for (const auto& variant : variants) {
            SSTDecayingTurbulenceParameters prm = base;
            prm.wall_distance = variant.wall_distance;
            prm.expected_F1 = variant.expected_F1;
            const SSTDecayingTurbulenceCase decay(prm);
            // Fixed step from the config by default. With time.use_stable_dt the base step is
            // cfl * max_stable_dt of the initial state, rounded down to divide t_final; the
            // initial state is the most restrictive one here (omega and mu_t = rho k/omega only
            // decrease), so the step stays inside the estimate for the whole run.
            int n_steps = config_n_steps;
            if (use_stable_dt) {
                const double dt_stable =
                    decay.solver().max_stable_dt(decay.initial_state(), stable_cfl);
                n_steps = static_cast<int>(std::ceil(t_final / dt_stable));
                std::printf("max_stable_dt(cfl = %g) = %.6g -> n_steps = %d\n", stable_cfl,
                            dt_stable, n_steps);
            }
            std::printf("base dt = %g (n_steps = %d)\n", t_final / n_steps, n_steps);
            const SSTFrozenMeanModel& model = decay.solver().residual_operator()->model();
            std::printf("model: TMR %s (gamma1 = %.7f, gamma2 = %.7f, k-production limiter "
                        "%g beta* rho omega k in the k equation only)\n",
                        model.variant_name(), SSTFrozenMeanModel::gamma_inner(),
                        SSTFrozenMeanModel::gamma_outer(),
                        SSTFrozenMeanModel::production_limiter_factor());
            std::printf("omega variable: %s, omega_ref = %g\n",
                        sst_omega_variable_name(prm.omega_variable), prm.omega_ref);
            std::ofstream(out_dir + "/sst_decay_model.txt")
                << "variant " << model.variant_name() << '\n'
                << "omega_variable " << sst_omega_variable_name(prm.omega_variable) << '\n'
                << "omega_ref " << prm.omega_ref << '\n';
            std::printf("\n--- variant %s: d = %g, analytic beta = %.6f (expected F1 = %g), "
                        "%d elements ---\n",
                        variant.name.c_str(), variant.wall_distance, decay.analytic_beta(),
                        variant.expected_F1, decay.mesh()->get_n_elements());

            for (const auto& integrator : integrators) {
                const auto t0 = std::chrono::steady_clock::now();
                decay.solver().reset_step_control_stats();
                SSTCoupledSolver::State final_state;
                const auto samples =
                    decay.run(integrator.kind, t_final, n_steps, sample_every, &final_state);
                const double seconds =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                const std::string stem =
                    out_dir + "/sst_decay_" + variant.name + "_" + integrator.name;
                write_history(stem + ".csv", samples);
                if (variant.name == "inner" && integrator.kind == SSTDecayIntegrator::SSPRK3) {
                    write_vtk(decay, decay.initial_state(), stem + "_initial", vtk_resolution);
                    write_vtk(decay, final_state, stem + "_final", vtk_resolution);
                }
                const auto& last = samples.back();
                const RunSummary r = summarize(samples);
                std::printf("[%s/%s] %.2fs  final: k = %.10e (exact %.10e, rel %.3e), "
                            "omega = %.10e (exact %.10e, rel %.3e)\n",
                            variant.name.c_str(), integrator.name.c_str(), seconds, last.k_mean,
                            last.k_exact, last.k_rel_error, last.omega_mean, last.omega_exact,
                            last.omega_rel_error);
                std::printf("    run-wide: F1 in [%.17g, %.17g]; max|rel err| k %.3e omega "
                            "%.3e; max spatial dev k %.2e omega %.2e mean(rho,u,v,p) %.2e; "
                            "max mean drift %.2e; max |P_k| %.2e\n",
                            r.F1_min, r.F1_max, r.max_abs_k_err, r.max_abs_omega_err, r.max_k_dev,
                            r.max_omega_dev, r.max_mean_dev, r.max_mean_drift, r.max_production);
                const auto& stats = decay.solver().step_control_stats();
                std::printf("    step control: %d steps, step fraction limited %d/%d (min %.3g); "
                            "closure evaluations %lld, k clipped %lld, production limited %lld, "
                            "omega realizability clipped %lld\n",
                            stats.steps, stats.step_fraction_limited,
                            stats.step_fraction_evaluations, stats.min_step_fraction,
                            static_cast<long long>(stats.closure_evaluations),
                            static_cast<long long>(stats.k_clipped),
                            static_cast<long long>(stats.production_limited),
                            static_cast<long long>(stats.omega_realizability_clipped));
                if (r.max_mean_dev > 1.0e-8 || r.max_k_dev > 1.0e-8 * base.k0) {
                    std::printf("    WARNING: the uniform state was not preserved -- round-off "
                                "perturbations grew, dt is above the explicit stability limit "
                                "of the spatial operator; the ODE comparison is meaningless\n");
                }

                // Temporal convergence at fixed t_final.
                double previous_k = 0.0;
                double previous_omega = 0.0;
                std::printf("    convergence (%s):\n      %8s %12s %14s %14s %8s %8s\n",
                            integrator.name.c_str(), "n_steps", "dt", "k_rel_err", "omega_rel_err",
                            "order_k", "order_w");
                for (int level = 0; level < levels; ++level) {
                    const int n = n_steps << level;
                    const auto run = decay.run(integrator.kind, t_final, n, n);
                    const double ek = std::abs(run.back().k_rel_error);
                    const double ew = std::abs(run.back().omega_rel_error);
                    const double order_k = level > 0 ? std::log2(previous_k / ek) : NAN;
                    const double order_w = level > 0 ? std::log2(previous_omega / ew) : NAN;
                    std::printf("      %8d %12.6g %14.6e %14.6e %8.4f %8.4f\n", n, t_final / n, ek,
                                ew, order_k, order_w);
                    conv << variant.name << ',' << integrator.name << ',' << n << ',' << t_final / n
                         << ',' << run.back().k_rel_error << ',' << run.back().omega_rel_error
                         << ',' << order_k << ',' << order_w << '\n';
                    previous_k = ek;
                    previous_omega = ew;
                }
            }
        }
        std::printf("\nWrote CSV/VTK to %s\n", out_dir.c_str());
    } catch (const std::exception& error) {
        std::cerr << "sst_decaying_turbulence failed: " << error.what() << "\n";
        status = 1;
    }
    gmsh::finalize();
    return status;
}
