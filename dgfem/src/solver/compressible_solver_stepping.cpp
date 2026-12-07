/**
 * @file compressible_solver_stepping.cpp
 * @brief CompressibleDGSolverBase's three solve-driving entry points: time_step_ssp_rk3 (one
 * scalar-dt step), solve_to_steady_state (local-time-stepping pseudo-transient), and
 * run_time_integration (the time-accurate driver built on time_step_ssp_rk3). Split out of
 * compressible_solver_base.cpp by concern -- see that file's header comment; every function
 * here is byte-identical to before the split, just relocated.
 */
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/weak_forms/euler_weak_formulation.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"

#include <cmath>
#include <cstdlib>
#include <optional>

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace dgfem {

using Stage = DGSolverBase::Stage;

namespace {
// Rejected-step retries (each halving dt) before a solve gives up and throws.
constexpr int kMaxStepRetries = 10;
}  // namespace

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::time_step_ssp_rk3(const StateVector& u_n, double dt) const {
    ResidualContext ctx = make_residual_context();
    // Physical-time step: the integrator must reject (not silently shorten) a step that would
    // need its increment scaled down to stay realizable -- run_time_integration then halves dt.
    ctx.time_accurate = true;
    // ctx.rhs_at_u_n is mandatory (ResidualContext's doc comment) -- this IS stage 1's residual,
    // computed once here rather than redundantly inside step().
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);
    // Delegates through the (lazily-defaulted) TimeIntegrator with a uniform per-element dt --
    // ONE implementation of the RK3 update formula shared by this scalar-dt time-accurate path
    // and the new local-dt solve_to_steady_state path below, rather than two that could drift
    // apart. Bit-identical to the previous direct SSP_RK::step_rk3 call.
    if (!time_integrator_) {
        time_integrator_ = std::make_shared<SSPRK3TimeIntegrator>();
    }
    std::vector<double> dt_uniform(u_n.size(), dt);
    return time_integrator_->step(u_n, dt_uniform, ctx);
}

std::vector<DView2> CompressibleDGSolverBase::solve_to_steady_state(
    std::function<DynVec(const Vec2&)> initial_condition, int max_steps, double residual_tol,
    int save_every, double target_cfl) {
    if (!time_integrator_) {
        time_integrator_ = std::make_shared<SSPRK3TimeIntegrator>();
    }
    if (!timestep_controller_) {
        timestep_controller_ = std::make_shared<LocalTimestepController>();
    }

    step_stats_ = StepControlStats{};
    compute_mass_matrix_inverse_blocks();
    StateVector u_current = project_initial_condition(std::move(initial_condition));
    std::vector<DView2> saved_frames;
    saved_frames.push_back(flatten_frames({u_current})[0]);

    ResidualContext ctx = make_residual_context();

    // Per-equation normalized residuals (diagnostic only -- the combined residual_norm below,
    // derived from these, remains the sole convergence/divergence gate, so this cannot change
    // stopping behavior). A single combined L2 norm across variables of wildly different raw
    // scale can be dominated by whichever variable happens to have the largest absolute
    // magnitude, and says
    // nothing about whether the OTHER equations have actually converged -- confirmed via
    // external review as the standard reason production RANS codes report per-equation
    // normalized residuals rather than one raw combined number. residual_ref[v] is the max of
    // variable v's own raw residual over the first kReferenceWindowSteps steps (not just step 0),
    // robust to whatever an initial condition happens to produce; kReferenceFloor prevents a
    // near-zero reference (e.g. rho*v in a shear-free IC) from making that variable's normalized
    // residual meaningless/exploding.
    const int n_vars = weak_form_->get_n_vars();
    constexpr int kReferenceWindowSteps = 10;
    constexpr double kReferenceFloor = 1e-12;
    std::vector<double> residual_ref(n_vars, 0.0);
    std::optional<SteadyResidualMonitor> monitor;
    steady_history_.clear();
    if (steady_criterion_) {
        monitor.emplace(*steady_criterion_);
    }

    for (int step = 0; step < max_steps; ++step) {
        std::vector<double> rates = compute_local_stability_rates(u_current);
        std::vector<double> dt_local = timestep_controller_->compute_dt(rates, target_cfl);

        StateVector residual = assemble_residual(u_current);
        std::vector<double> residual_norm_per_var(n_vars, 0.0);
        for (const auto& r_elem : residual) {
            for (int i = 0; i < static_cast<int>(r_elem.extent(0)); ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    residual_norm_per_var[v] += r_elem(i, v) * r_elem(i, v);
                }
            }
        }
        double residual_norm = 0.0;
        for (int v = 0; v < n_vars; ++v) {
            residual_norm_per_var[v] = std::sqrt(residual_norm_per_var[v]);
            residual_norm += residual_norm_per_var[v] * residual_norm_per_var[v];
        }
        residual_norm = std::sqrt(residual_norm);

        if (residual_callback_) {
            residual_callback_(step, residual_norm, residual_norm_per_var);
        }

        if (step < kReferenceWindowSteps) {
            for (int v = 0; v < n_vars; ++v) {
                residual_ref[v] = std::max(residual_ref[v], residual_norm_per_var[v]);
            }
        }

        if ((step % std::max(save_every, 1)) == 0) {
            std::ostringstream oss;
            oss << "Pseudo-step " << step << " / " << max_steps
                << ", residual_norm = " << residual_norm
                << ", min_dt = " << *std::min_element(dt_local.begin(), dt_local.end())
                << ", max_dt = " << *std::max_element(dt_local.begin(), dt_local.end());
            log(Stage::TimeStep, oss.str());

            std::ostringstream oss_norm;
            oss_norm << "  normalized per-var residuals (var[v] / max over first "
                     << kReferenceWindowSteps << " steps): ";
            for (int v = 0; v < n_vars; ++v) {
                double ref = std::max(residual_ref[v], kReferenceFloor);
                oss_norm << "var[" << v << "]=" << (residual_norm_per_var[v] / ref);
                if (v + 1 < n_vars) {
                    oss_norm << ", ";
                }
            }
            log(Stage::TimeStep, oss_norm.str());

            saved_frames.push_back(flatten_frames({u_current})[0]);
        }

        if (!is_finite_strict(residual_norm)) {
            // See is_finite_strict's comment: without this explicit (fast-math-immune) check, a
            // diverged (NaN) residual_norm could otherwise be miscompiled into satisfying
            // `residual_norm < residual_tol` below and get reported as false convergence.
            throw std::runtime_error(
                "solve_to_steady_state: residual_norm is not finite (state has diverged) at "
                "step " +
                std::to_string(step) + " -- not converged.");
        }

        if (residual_norm < residual_tol) {
            log(Stage::TimeStep, "Converged: residual_norm below residual_tol at step " +
                                     std::to_string(step) + ".");
            step_stats_.steady_converged = true;
            break;
        }
        if (monitor) {
            const SteadyResidualRecord& rec = monitor->record(step, residual_norm_per_var);
            steady_history_.push_back(rec);
            if (rec.converged) {
                std::ostringstream msg;
                msg << "Converged: normalised steady criterion met at step " << step
                    << " (max relative residual " << rec.max_relative << ").";
                log(Stage::TimeStep, msg.str());
                step_stats_.steady_converged = true;
                break;
            }
        }

        // `residual` above is exactly assemble_residual(u_current) -- the same, expensive
        // assembly every integrator's own first stage needs as rhs_func(u_current). ctx.rhs_at_u_n
        // is mandatory (ResidualContext's doc comment); mass-inverting the already-assembled
        // residual (cheap: small per-element dense solves, not another quadrature-loop assembly)
        // avoids a redundant full residual assembly every single step.
        ctx.rhs_at_u_n = apply_mass_inv(residual);
        // An integrator reporting converged=false (unconverged Newton solve) is rejected: its
        // state is discarded and the pseudo-step retried with every local dt halved, a bounded
        // number of times, before giving up with an exception.
        std::vector<double> dt_try = dt_local;
        for (int attempt = 0;; ++attempt) {
            StateVector u_trial = time_integrator_->step(u_current, dt_try, ctx);
            const auto diag = time_integrator_->last_step_diagnostics();
            if (diag) {
                step_stats_.admissibility_limited_stages += diag->admissibility_limited_stages;
            }
            if (!diag || diag->converged) {
                u_current = std::move(u_trial);
                break;
            }
            ++step_stats_.rejected_steps;
            if (attempt >= kMaxStepRetries) {
                throw std::runtime_error(
                    "solve_to_steady_state: pseudo-step " + std::to_string(step) + " rejected " +
                    std::to_string(attempt + 1) +
                    " times (time integrator did not converge, newton_iters = " +
                    std::to_string(diag->newton_iters) + ") -- not converged.");
            }
            log(Stage::TimeStep, "Pseudo-step " + std::to_string(step) +
                                     " rejected (time integrator did not converge); retrying "
                                     "with local dt/2");
            for (double& value : dt_try) {
                value *= 0.5;
            }
        }

        // Diagnostic-only: if the active integrator reports per-step Newton/line-search
        // diagnostics (currently only ImplicitEulerNewtonTimeIntegrator), surface them at the
        // same cadence as the residual log above -- otherwise a degrading inner solve (rising
        // iteration count, a shrinking line-search alpha, an outright non-convergence) is
        // completely invisible until the outer residual itself blows up. Purely additive: no
        // effect on control flow, no behavior change for integrators that don't report this.
        if ((step % std::max(save_every, 1)) == 0) {
            if (auto diag = time_integrator_->last_step_diagnostics()) {
                std::ostringstream oss_diag;
                oss_diag << "  [integrator diagnostics] converged="
                         << (diag->converged ? "true" : "false")
                         << ", newton_iters=" << diag->newton_iters
                         << ", min_line_search_alpha=" << diag->min_line_search_alpha
                         << ", krylov_iters=" << diag->krylov_iters << ", linear_solve_converged="
                         << (diag->linear_solve_converged ? "true" : "false")
                         << ", admissibility_limited_stages=" << diag->admissibility_limited_stages;
                log(Stage::TimeStep, oss_diag.str());
            }
        }
    }

    if (!step_stats_.steady_converged) {
        step_stats_.reached_max_steps = true;
        log(Stage::TimeStep,
            "WARNING: solve_to_steady_state reached max_steps = " + std::to_string(max_steps) +
                " without the residual dropping below residual_tol -- NOT "
                "converged (see step_control_stats().reached_max_steps).");
    }

    saved_frames.push_back(flatten_frames({u_current})[0]);
    return saved_frames;
}

PseudoTransientResult CompressibleDGSolverBase::solve_to_steady_state_ptc(
    std::function<DynVec(const Vec2&)> initial_condition, const PseudoTransientConfig& config) {
    if (limiter_enabled_) {
        throw std::invalid_argument(
            "solve_to_steady_state_ptc: the slope limiter must be disabled for a Newton solve");
    }
    step_stats_ = StepControlStats{};
    compute_mass_matrix_inverse_blocks();
    const StateVector u0 = project_initial_condition(std::move(initial_condition));

    PseudoTransientProblem problem;
    problem.rhs = [this](const StateVector& u) { return apply_mass_inv(assemble_residual(u)); };
    problem.stability_rates = [this](const StateVector& u) {
        return compute_local_stability_rates(u);
    };
    problem.max_step = [this](const StateVector& u, const StateVector& delta) {
        return compute_max_physical_step(u, delta);
    };
    // Element-local (exact for single-element FD probes, see compressible_solver_base.cpp).
    problem.fd_element_feasibility = [this](const DView2& u_e, const DView2& du_e) {
        return compute_max_physical_step(StateVector{u_e}, StateVector{du_e});
    };
    problem.adjacency = build_element_adjacency_list();
    // Physical L2 residual norms and conserved-variable scales (momentum components share
    // ||rho |u| ||), see pseudo_transient_newton.hpp.
    problem.mass_matrices = mass_matrices_from_inverse(M_inv_blocks_);
    problem.equation_scales = [mass = problem.mass_matrices](const StateVector& u) {
        return conserved_equation_scales(u, mass, {1, 2});
    };

    // Diagnostic (W32): DGFEM_JACOBIAN_CHECK=1 reports FD-Jacobian consistency at u0 first.
    if (const char* check = std::getenv("DGFEM_JACOBIAN_CHECK");
        check && std::string(check) == "1") {
        ptc_report_jacobian_consistency(problem, u0, config.fd_eps_rel, config.fd_variable_floor, 3,
                                        std::cout);
    }
    PseudoTransientConfig run_config = config;
    if (const char* verbose = std::getenv("DGFEM_PTC_VERBOSE");
        verbose && std::string(verbose) == "1") {
        run_config.verbose = true;
    }
    if (const char* cfl_max = std::getenv("DGFEM_PTC_CFL_MAX")) {
        try {
            size_t parsed = 0;
            const double value = std::stod(cfl_max, &parsed);
            if (parsed != std::string(cfl_max).size() || !std::isfinite(value) || !(value > 0.0)) {
                throw std::invalid_argument("not a positive finite number");
            }
            run_config.cfl_max = value;
        } catch (const std::exception&) {
            log(Stage::TimeStep,
                std::string("WARNING: ignoring invalid DGFEM_PTC_CFL_MAX='") + cfl_max + "'");
        }
    }
    const PseudoTransientNewtonSolver solver(run_config);
    PseudoTransientResult result = solver.solve(problem, u0);
    step_stats_.rejected_steps = result.rejected_steps;
    step_stats_.steady_converged = result.converged;
    step_stats_.reached_max_steps = result.status == PTCStatus::MAX_STEPS;
    {
        std::ostringstream msg;
        msg << "PTC steady solve: " << result.stop_reason << " after " << result.steps
            << " pseudo-steps, " << result.jacobian_refreshes << " Jacobian refreshes, "
            << result.residual_evaluations << " residual evaluations, " << result.orders_dropped
            << " orders, " << result.wall_seconds << " s";
        log(Stage::TimeStep, msg.str());
    }
    return result;
}

DView2 CompressibleDGSolverBase::flatten_state(const StateVector& state) const {
    return flatten_frames({state})[0];
}

std::vector<DView2>
CompressibleDGSolverBase::run_time_integration(std::function<DynVec(const Vec2&)> initial_condition,
                                               double T_final, double dt, int save_every) {
    if (dt <= 0.0) {
        throw std::invalid_argument("Time step dt must be positive");
    }
    if (T_final <= 0.0) {
        throw std::invalid_argument("T_final must be positive");
    }
    diverged_ = false;
    step_stats_ = StepControlStats{};

    std::ostringstream intro;
    intro << "Starting " << solver_label_ << " integration (T_final = " << T_final
          << ", dt = " << dt << ", save_every = " << save_every << ")";
    log(Stage::Setup, intro.str());

    begin_stage(Stage::Setup);
    const auto mass_start = std::chrono::high_resolution_clock::now();
    compute_mass_matrix_inverse_blocks();
    const auto mass_end = std::chrono::high_resolution_clock::now();
    end_stage(Stage::Setup);

    {
        std::ostringstream msg;
        msg << "Mass matrix inverse blocks computed in " << std::fixed << std::setprecision(4)
            << std::chrono::duration<double>(mass_end - mass_start).count() << " s";
        log(Stage::Setup, msg.str());
    }

    begin_stage(Stage::Projection);
    const auto proj_start = std::chrono::high_resolution_clock::now();
    StateVector u_current = project_initial_condition(initial_condition);
    const auto proj_end = std::chrono::high_resolution_clock::now();
    end_stage(Stage::Projection);

    {
        std::ostringstream msg;
        msg << "Initial state projected in " << std::fixed << std::setprecision(4)
            << std::chrono::duration<double>(proj_end - proj_start).count() << " s";
        log(Stage::Projection, msg.str());
    }

    begin_stage(Stage::TimeStep);

    std::vector<StateVector> raw_frames;
    raw_frames.push_back(u_current);

    double t = 0.0;
    int step = 0;
    const int n_steps_target = static_cast<int>(std::ceil(T_final / dt));

    double max_cfl_encountered = compute_max_cfl(u_current, dt);
    double total_timestep_time = 0.0;

    {
        auto [rho_min, rho_max] = compute_density_range(u_current);
        std::ostringstream msg;
        msg << "Initial CFL number = " << std::fixed << std::setprecision(4) << max_cfl_encountered
            << ", rho in [" << rho_min << ", " << rho_max << "]";
        log(Stage::TimeStep, msg.str());
    }
    if (max_cfl_encountered > 1.0) {
        log(Stage::TimeStep, "WARNING: Initial CFL exceeds 1.0; results may be unstable.");
    }

    // Stop once T_final is reached to within round-off (10 * 0.1 accumulates to
    // 0.9999999999999999, which must not trigger an extra 1e-16 sliver step), and clip the last
    // step so the run ends exactly at T_final instead of overshooting by up to one dt.
    const double t_tol = 1e-12 * T_final;
    while (T_final - t > t_tol) {
        if (step % save_every == 0 && step > 0) {
            raw_frames.push_back(u_current);
        }

        if (step % 10 == 0) {
            auto [rho_min, rho_max] = compute_density_range(u_current);
            double current_cfl = compute_max_cfl(u_current, dt);
            max_cfl_encountered = std::max(max_cfl_encountered, current_cfl);

            std::ostringstream progress;
            progress << std::fixed << std::setprecision(3);
            progress << "Step " << step << " / " << n_steps_target << ", t = " << t << " (rho in ["
                     << rho_min << ", " << rho_max << "], CFL = " << current_cfl << ")";
            log(Stage::TimeStep, progress.str());

            if (current_cfl > 1.0 && step % 50 == 0) {
                std::ostringstream warn;
                warn << "WARNING: CFL = " << current_cfl << " > 1.0 at step " << step;
                log(Stage::TimeStep, warn.str());
            }
        }

        const auto step_start = std::chrono::high_resolution_clock::now();
        // Rejected steps (integrator reports converged=false: an SSPRK3 stage needed its
        // increment scaled below the requested dt to stay realizable, or an implicit solve did
        // not converge) are retried from the same state with dt halved, a bounded number of
        // times. The next step starts again from the nominal dt.
        double dt_step = std::min(dt, T_final - t);
        bool step_failed = false;
        for (int attempt = 0;; ++attempt) {
            StateVector u_trial;
            std::optional<StepDiagnostics> diag;
            try {
                u_trial = time_step_ssp_rk3(u_current, dt_step);
                diag = time_integrator_->last_step_diagnostics();
            } catch (const NonPhysicalStateError& e) {
                // A stage reached a non-physical state (e.g. p <= 0 at a face trace): treat it
                // as a rejected step, exactly like an unconverged/limited one.
                log(Stage::TimeStep,
                    std::string("Step attempt hit a non-physical state: ") + e.what());
                diag = StepDiagnostics{};
                diag->converged = false;
            }
            if (diag) {
                step_stats_.admissibility_limited_stages += diag->admissibility_limited_stages;
            }
            if (!diag || diag->converged) {
                u_current = std::move(u_trial);
                break;
            }
            ++step_stats_.rejected_steps;
            if (diag->admissibility_limited_stages > 0) {
                ++step_stats_.admissibility_rejections;
            }
            if (attempt >= kMaxStepRetries) {
                // Same contract as a non-finite state below: flag divergence and stop, so the
                // caller sees has_diverged() rather than a silently accepted bad step.
                std::ostringstream err;
                err << "ERROR: step at t = " << t << " rejected " << attempt + 1
                    << " times (last dt = " << dt_step
                    << ", min admissibility alpha = " << diag->min_admissibility_alpha
                    << "); aborting integration.";
                log(Stage::TimeStep, err.str());
                step_failed = true;
                break;
            }
            std::ostringstream msg;
            msg << "Step " << step << " at t = " << t << " rejected with dt = " << dt_step
                << (diag->admissibility_limited_stages > 0
                        ? " (realizability limiter needed alpha = " +
                              std::to_string(diag->min_admissibility_alpha) + " < 1)"
                        : " (integrator did not converge)")
                << "; retrying with dt/2";
            log(Stage::TimeStep, msg.str());
            dt_step *= 0.5;
        }
        const auto step_end = std::chrono::high_resolution_clock::now();
        total_timestep_time += std::chrono::duration<double>(step_end - step_start).count();
        if (step_failed) {
            diverged_ = true;
            break;
        }

        t += dt_step;
        step++;
        increment_steps();

        const bool all_ok =
            std::all_of(u_current.begin(), u_current.end(), [](const DView2& elem_coeffs) {
                return all_finite_and_bounded(elem_coeffs, kSolutionMagnitudeCeiling);
            });

        if (!all_ok) {
            diverged_ = true;
            log(Stage::TimeStep,
                "ERROR: Solution contains non-finite (NaN or Inf) values; aborting integration.");
            break;
        }
    }

    step_stats_.final_time = t;
    if (step_stats_.rejected_steps > 0 || step_stats_.admissibility_limited_stages > 0) {
        std::ostringstream msg;
        msg << "Step control: " << step_stats_.rejected_steps << " rejected step attempt(s) ("
            << step_stats_.admissibility_rejections << " from the realizability limiter), "
            << step_stats_.admissibility_limited_stages << " limited stage(s).";
        log(Stage::TimeStep, msg.str());
    }

    // Always push the true final state (converged or diverged-and-broken-out-of) after the
    // loop. The in-loop push above only ever appends the state as of the *previous* iteration
    // (before that iteration's update), so it never pushes what u_current holds right now --
    // there's no risk of double-pushing here. Guarding this on `step % save_every != 0` (as it
    // used to be) meant the real final frame was silently dropped whenever save_every evenly
    // divided the step count, which it does for the default save_every=1.
    raw_frames.push_back(u_current);

    end_stage(Stage::TimeStep);

    increment_output_frames(static_cast<int>(raw_frames.size()));

    {
        std::ostringstream summary;
        summary << solver_label_ << " completed with " << raw_frames.size() << " frames and "
                << step << " steps. Total stepping time = " << std::fixed << std::setprecision(4)
                << total_timestep_time << " s (avg " << std::setprecision(6)
                << (step > 0 ? total_timestep_time / step : 0.0) << " s/step).";
        log(Stage::TimeStep, summary.str());
    }

    {
        std::ostringstream msg;
        msg << "Maximum CFL encountered = " << std::fixed << std::setprecision(4)
            << max_cfl_encountered;
        if (max_cfl_encountered > 1.0) {
            msg << " (WARNING: > 1.0)";
        }
        log(Stage::TimeStep, msg.str());
    }

    begin_stage(Stage::Output);
    auto flattened = flatten_frames(raw_frames);
    end_stage(Stage::Output);

    log(Stage::Output, "Flattened solution frames for post-processing.");

    return flattened;
}

}  // namespace dgfem
