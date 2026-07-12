#include "dgfem/reference/mapping.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/eigensystems/euler_eigensystem.hpp"
#include "dgfem/profiling.hpp"
#include "dgfem/reconstruction/persson_peraire_indicator.hpp"
#include "dgfem/time_integration/time_stepping.hpp"
#include "dgfem/reconstruction/weno_reconstruction.hpp"

#include <cmath>

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace dgfem {

namespace {

// This project's Release build uses -ffast-math (see dgfem/CMakeLists.txt), which implies
// -ffinite-math-only: the compiler is then permitted to assume no NaN/Inf ever occurs, and can
// legally miscompile ANY NaN-sensitive check -- not just std::isfinite/isnan, but even the
// classic `x != x` idiom (GCC's own docs for -ffinite-math-only say as much). A diverged
// solve_to_steady_state state (residual_norm == NaN) must never be allowed to silently satisfy
// `residual_norm < residual_tol` and get reported as "Converged" -- empirically observed to
// happen before this fix was added. `#pragma clang optimize off` disables optimization
// (including fast-math) for this one function, making its floating-point comparisons behave
// per strict IEEE-754 semantics regardless of the rest of the project's build flags.
#pragma clang optimize off
bool is_finite_strict(double x) {
    return x == x && x != std::numeric_limits<double>::infinity() &&
           x != -std::numeric_limits<double>::infinity();
}
#pragma clang optimize on

}  // namespace

using Stage = DGSolverBase::Stage;

CompressibleDGSolverBase::CompressibleDGSolverBase(std::shared_ptr<DGMesh> mesh,
                                                   std::shared_ptr<EulerWeakFormulation> weak_form,
                                                   std::string solver_label)
    : DGSolverBase(std::move(mesh), solver_label), weak_form_(std::move(weak_form)),
      gamma_(weak_form_->get_gamma()), solver_label_(std::move(solver_label)) {
    assembler_ = std::make_shared<DGAssembler>(mesh_, weak_form_);

    std::ostringstream oss;
    oss << "Gamma = " << gamma_ << ", variables = " << weak_form_->get_n_vars();
    log(Stage::Setup, oss.str());
}

Teuchos::RCP<const TpetraCrsMatrix> CompressibleDGSolverBase::get_system_matrix() const {
    return assembler_->get_system_matrix();
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::assemble_residual(const StateVector& u_coeffs) const {
    DGFEM_SCOPED_TIMER("assemble_residual");
    increment_rhs_evaluations();
    assembler_->assemble_euler_residual(u_coeffs, residual_buffer_);
    return residual_buffer_;
}

void CompressibleDGSolverBase::compute_mass_matrix_inverse_blocks() {
    int n_elem = mesh_->get_n_elements();
    // Pre-size then index-write rather than push_back inside the loop: push_back is not
    // index-safe under any real parallel backend, even though it's fine on Serial.
    M_inv_blocks_.assign(n_elem, DView2{});

    Kokkos::parallel_for("compute_mass_inv_blocks", n_elem, [&](const int elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);
        DView2 M_local = weak_form_->compute_mass_integral(elem_data, mesh_->get_dg_space());
        M_inv_blocks_[elem_id] = invert_dense(M_local);
    });
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::apply_mass_inv(const StateVector& vec) const {
    DGFEM_SCOPED_TIMER("apply_mass_inv");
    StateVector result(vec.size());
    for (size_t elem_id = 0; elem_id < vec.size(); ++elem_id) {
        const DView2& M_inv = M_inv_blocks_[elem_id];
        const DView2& v = vec[elem_id];
        result[elem_id] = DView2("mass_inv_result", v.extent(0), v.extent(1));
        gemm('N', 'N', 1.0, M_inv, v, 0.0, result[elem_id]);
    }
    return result;
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::project_initial_condition(std::function<DynVec(const Vec2&)> u0_func) {
    int n_elem = mesh_->get_n_elements();
    int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    int n_vars = weak_form_->get_n_vars();

    auto dg_space = mesh_->get_dg_space();
    auto mapping = dg_space->get_mapping();

    StateVector F_proj;
    F_proj.reserve(n_elem);

    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);

        DView2 vertices = mesh_->get_element_vertices(elem_id);

        const DView1& weights = dg_space->get_volume_quad()->weights;
        const DView2& phi = dg_space->get_volume_basis_values();
        const DView2& J_det = elem_data.J_det_vol;

        int n_quad = static_cast<int>(weights.size());
        DView2 F_local("F_local", n_basis, n_vars);

        for (int q = 0; q < n_quad; ++q) {
            Vec2 xi_q = row2(dg_space->get_volume_quad()->points, q);
            Vec2 x_q = mapping->map_to_physical(vertices, xi_q);
            DynVec U_q = u0_func(x_q);
            double w_q = weights[q] * std::abs(J_det(q, 0));

            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    F_local(i, v) += w_q * phi(q, i) * U_q[v];
                }
            }
        }

        F_proj.push_back(F_local);
    }

    return apply_mass_inv(F_proj);
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::time_step_ssp_rk3(const StateVector& u_n, double dt) const {
    ResidualContext ctx;
    ctx.rhs_func = [this](const StateVector& u) { return apply_mass_inv(assemble_residual(u)); };
    if (limiter_enabled_) {
        ctx.limiter_func = [this](const StateVector& u) {
            int n_vars = weak_form_->get_n_vars();
            auto troubled = troubled_cell_indicator_->detect_troubled_cells(
                u, neighbor_connectivity_, element_dx_, n_vars, gamma_);
            return reconstruction_technique_->apply(u, troubled, neighbor_connectivity_,
                                                    element_dx_, n_vars, gamma_);
        };
    }
    ctx.source_jacobian_diag_func = [this](const StateVector& u) {
        return compute_source_jacobian_diag(u);
    };
    ctx.max_physical_step = [this](const StateVector& u, const StateVector& delta) {
        return compute_max_physical_step(u, delta);
    };
    ctx.element_adjacency = build_element_adjacency_list();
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

void CompressibleDGSolverBase::set_time_integrator(std::shared_ptr<TimeIntegrator> integrator) {
    time_integrator_ = std::move(integrator);
}

void CompressibleDGSolverBase::set_timestep_controller(
    std::shared_ptr<TimestepController> controller) {
    timestep_controller_ = std::move(controller);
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

    compute_mass_matrix_inverse_blocks();
    StateVector u_current = project_initial_condition(std::move(initial_condition));
    std::vector<DView2> saved_frames;
    saved_frames.push_back(flatten_frames({u_current})[0]);

    ResidualContext ctx;
    ctx.rhs_func = [this](const StateVector& u) { return apply_mass_inv(assemble_residual(u)); };
    if (limiter_enabled_) {
        ctx.limiter_func = [this](const StateVector& u) {
            int n_vars = weak_form_->get_n_vars();
            auto troubled = troubled_cell_indicator_->detect_troubled_cells(
                u, neighbor_connectivity_, element_dx_, n_vars, gamma_);
            return reconstruction_technique_->apply(u, troubled, neighbor_connectivity_,
                                                    element_dx_, n_vars, gamma_);
        };
    }
    ctx.source_jacobian_diag_func = [this](const StateVector& u) {
        return compute_source_jacobian_diag(u);
    };
    ctx.max_physical_step = [this](const StateVector& u, const StateVector& delta) {
        return compute_max_physical_step(u, delta);
    };
    ctx.element_adjacency = build_element_adjacency_list();

    // Per-equation normalized residuals (diagnostic only -- the combined residual_norm below,
    // derived from these, remains the sole convergence/divergence gate, so this cannot change
    // stopping behavior). A single combined L2 norm across variables of wildly different raw
    // scale (e.g. k-omega SST's rho*omega ~ O(10-100) near a wall vs rho*k ~ O(1e-3)) is
    // dominated by whichever variable happens to have the largest absolute magnitude, and says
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
            break;
        }

        // `residual` above is exactly assemble_residual(u_current) -- the same, expensive
        // assembly every integrator's own first stage needs as rhs_func(u_current). ctx.rhs_at_u_n
        // is mandatory (ResidualContext's doc comment); mass-inverting the already-assembled
        // residual (cheap: small per-element dense solves, not another quadrature-loop assembly)
        // avoids a redundant full residual assembly every single step.
        ctx.rhs_at_u_n = apply_mass_inv(residual);
        u_current = time_integrator_->step(u_current, dt_local, ctx);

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
                         << ", krylov_iters=" << diag->krylov_iters;
                log(Stage::TimeStep, oss_diag.str());
            }
        }
    }

    saved_frames.push_back(flatten_frames({u_current})[0]);
    return saved_frames;
}

void CompressibleDGSolverBase::set_limiter_enabled(bool enabled) {
    if (enabled) {
        auto dg_space = mesh_->get_dg_space();
        if (mesh_->get_element_type() != "quad" || dg_space->get_basis()->get_order() != 1) {
            throw std::invalid_argument(
                "set_limiter_enabled(true): the minmod limiter currently only supports "
                "order-1 quad elements; got element_type='" +
                mesh_->get_element_type() +
                "', order=" + std::to_string(dg_space->get_basis()->get_order()));
        }
        build_neighbor_connectivity();
        if (!troubled_cell_indicator_ || !reconstruction_technique_) {
            int n_vars = weak_form_->get_n_vars();
            troubled_cell_indicator_ = std::make_shared<PerssonPeraireIndicator>(
                std::make_shared<EulerXDirectionEigensystem>(n_vars));
            reconstruction_technique_ = std::make_shared<WenoReconstruction>(
                std::make_shared<EulerXDirectionEigensystem>(n_vars));
        }
    }
    limiter_enabled_ = enabled;
}

void CompressibleDGSolverBase::set_reconstruction_technique(
    std::shared_ptr<TroubledCellIndicator> indicator,
    std::shared_ptr<ReconstructionTechnique> technique) {
    troubled_cell_indicator_ = std::move(indicator);
    reconstruction_technique_ = std::move(technique);
}

void CompressibleDGSolverBase::build_neighbor_connectivity() const {
    NeighborConnectivityResult result = dgfem::build_neighbor_connectivity(mesh_);
    neighbor_connectivity_ = std::move(result.connectivity);
    element_dx_ = std::move(result.element_dx);
}

std::vector<double>
CompressibleDGSolverBase::compute_local_stability_rates(const StateVector& u_coeffs) const {
    int n_elem = mesh_->get_n_elements();
    auto dg_space = mesh_->get_dg_space();
    std::vector<double> rates(n_elem);

    // Not parallelized (unlike the old compute_max_cfl): compute_local_stability_rate calls
    // through the weak-form virtual chain, which isn't currently guaranteed thread-safe/const
    // across all overrides the way the tight numeric loop it replaces was. Called once per RK
    // step (not per RK stage), so the cost is small relative to the residual assembly it's
    // paired with.
    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        DView2 vertices = mesh_->get_element_vertices(elem_id);
        int n_verts = static_cast<int>(vertices.extent(0));

        double h_elem = std::numeric_limits<double>::max();
        for (int i = 0; i < n_verts; ++i) {
            for (int j = i + 1; j < n_verts; ++j) {
                double dist = norm(row2(vertices, i) - row2(vertices, j));
                h_elem = std::min(h_elem, dist);
            }
        }

        const auto& elem_data = mesh_->get_element_data(elem_id);
        rates[elem_id] = weak_form_->compute_local_stability_rate(elem_id, u_coeffs[elem_id],
                                                                  elem_data, dg_space, h_elem);
    }
    return rates;
}

std::vector<DynVec>
CompressibleDGSolverBase::compute_source_jacobian_diag(const StateVector& u_coeffs) const {
    int n_elem = mesh_->get_n_elements();
    auto dg_space = mesh_->get_dg_space();
    std::vector<DynVec> diag;
    diag.reserve(n_elem);
    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);
        diag.push_back(weak_form_->compute_source_jacobian_diag(elem_id, u_coeffs[elem_id],
                                                                elem_data, dg_space));
    }
    return diag;
}

double CompressibleDGSolverBase::compute_max_cfl(const StateVector& u_coeffs, double dt) const {
    // Density/pressure validity check kept as its own fast parallel pass (the old
    // compute_max_cfl's short-circuit-to-infinity behavior on a non-finite/negative state,
    // needed before compute_local_stability_rate's own quadrature-point evaluations would
    // otherwise produce NaN rates silently).
    int n_elem = mesh_->get_n_elements();
    auto dg_space = mesh_->get_dg_space();
    const DView2& phi = dg_space->get_volume_basis_values();
    int n_quad = static_cast<int>(phi.extent(0));
    int invalid_found = 0;

    Kokkos::parallel_reduce(
        "compute_max_cfl_validity", n_elem,
        [&](const int elem_id, int& local_invalid) {
            const DView2& u_elem = u_coeffs[elem_id];
            DView2 U_quad("U_quad", n_quad, static_cast<int>(u_elem.extent(1)));
            gemm('N', 'N', 1.0, phi, u_elem, 0.0, U_quad);
            for (int q = 0; q < n_quad; ++q) {
                double rho = U_quad(q, 0);
                double rho_u = U_quad(q, 1);
                double rho_v = U_quad(q, 2);
                double E = U_quad(q, 3);
                if (rho <= 0.0 || !std::isfinite(rho)) {
                    local_invalid = 1;
                    return;
                }
                double kinetic = 0.5 * ((rho_u * rho_u + rho_v * rho_v) / (rho * rho));
                double p = (gamma_ - 1.0) * (E - rho * kinetic);
                if (p <= 0.0 || !std::isfinite(p)) {
                    local_invalid = 1;
                    return;
                }
            }
        },
        Kokkos::Sum<int, Kokkos::HostSpace>(invalid_found));

    if (invalid_found > 0) {
        return std::numeric_limits<double>::infinity();
    }

    std::vector<double> rates = compute_local_stability_rates(u_coeffs);
    double max_rate = 0.0;
    for (double rate : rates) {
        max_rate = std::max(max_rate, rate);
    }
    return dt * max_rate;
}

std::pair<double, double>
CompressibleDGSolverBase::compute_density_range(const StateVector& u_coeffs) const {
    auto dg_space = mesh_->get_dg_space();
    const DView2& phi = dg_space->get_volume_basis_values();
    int n_quad = static_cast<int>(phi.extent(0));

    double rho_min = std::numeric_limits<double>::infinity();
    double rho_max = std::numeric_limits<double>::lowest();

    Kokkos::parallel_reduce(
        "compute_density_range", u_coeffs.size(),
        [&](const size_t idx, double& local_min, double& local_max) {
            const auto& elem_coeffs = u_coeffs[idx];
            DView2 U_quad("U_quad", n_quad, static_cast<int>(elem_coeffs.extent(1)));
            gemm('N', 'N', 1.0, phi, elem_coeffs, 0.0, U_quad);
            for (int q = 0; q < n_quad; ++q) {
                double rho = U_quad(q, 0);
                if (!std::isfinite(rho)) {
                    continue;
                }
                local_min = std::min(local_min, rho);
                local_max = std::max(local_max, rho);
            }
        },
        Kokkos::Min<double, Kokkos::HostSpace>(rho_min),
        Kokkos::Max<double, Kokkos::HostSpace>(rho_max));

    if (!std::isfinite(rho_min) || !std::isfinite(rho_max)) {
        double nan_value = std::numeric_limits<double>::quiet_NaN();
        return {nan_value, nan_value};
    }

    return {rho_min, rho_max};
}

double CompressibleDGSolverBase::compute_max_physical_step(const StateVector& u,
                                                           const StateVector& delta) const {
    DGFEM_SCOPED_TIMER("compute_max_physical_step");
    // CAVEAT for a future KOmegaSSTLogWeakFormulation user (index 5 = rho*psi, psi=ln(omega)):
    // the ">= 0" floor below on every index >= 4 is correct for raw-omega k-omega SST (index 5 =
    // rho*omega) and Spalart-Allmaras (index 4 = rho*nu_tilde), but would be WRONG for the log
    // variant, where psi legitimately goes negative (omega=exp(psi) stays positive regardless of
    // psi's sign) -- this function has no way to know which weak-form variant is active. Not an
    // issue for the currently-in-scope stages (Euler/laminar NS/SA all have index>=4 mean "must
    // be >=0"), but revisit this generic rule (e.g. thread the weak form's realizability
    // predicate through instead of hardcoding it here) before wiring this up for log-omega k-omega.
    constexpr double kFractionToBoundary = 0.5;
    auto dg_space = mesh_->get_dg_space();
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(phi.extent(0));

    auto is_feasible = [&](double alpha) -> bool {
        for (size_t e = 0; e < u.size(); ++e) {
            const DView2& u_elem = u[e];
            const DView2& d_elem = delta[e];
            const int n_vars = static_cast<int>(u_elem.extent(1));

            // Fast path: an all-zero delta for this element cannot change its physicality at any
            // alpha (rho_new=rho+alpha*0=rho, etc.) -- skip the quadrature reconstruction below
            // entirely. This matters enormously for FD-Jacobian epsilon-selection
            // (implicit_euler_newton_time_integrator.cpp's choose_feasible_eps), which probes a
            // single-DOF (hence single-element) delta up to twice per Jacobian column: without
            // this check, a feasibility probe touching one element still re-scanned every
            // element in the mesh, an O(n_elem) cost paid O(n_dofs) times per Jacobian.
            bool any_nonzero = false;
            for (int i = 0; i < static_cast<int>(d_elem.extent(0)) && !any_nonzero; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    if (d_elem(i, v) != 0.0) {
                        any_nonzero = true;
                        break;
                    }
                }
            }
            if (!any_nonzero) {
                continue;
            }

            DView2 U_quad("mps_U_quad", n_quad, n_vars);
            DView2 D_quad("mps_D_quad", n_quad, n_vars);
            gemm('N', 'N', 1.0, phi, u_elem, 0.0, U_quad);
            gemm('N', 'N', 1.0, phi, d_elem, 0.0, D_quad);

            for (int q = 0; q < n_quad; ++q) {
                const double rho = U_quad(q, 0);
                const double rho_u = U_quad(q, 1);
                const double rho_v = U_quad(q, 2);
                const double E = U_quad(q, 3);
                const double d_rho = D_quad(q, 0);
                const double d_rho_u = D_quad(q, 1);
                const double d_rho_v = D_quad(q, 2);
                const double d_E = D_quad(q, 3);

                const double rho_new = rho + alpha * d_rho;
                if (!std::isfinite(rho_new) || !(rho_new >= kFractionToBoundary * rho)) {
                    return false;
                }

                const double kinetic = 0.5 * (rho_u * rho_u + rho_v * rho_v) / rho;
                const double p = (gamma_ - 1.0) * (E - rho * kinetic);
                const double rho_u_new = rho_u + alpha * d_rho_u;
                const double rho_v_new = rho_v + alpha * d_rho_v;
                const double E_new = E + alpha * d_E;
                const double kinetic_new =
                    0.5 * (rho_u_new * rho_u_new + rho_v_new * rho_v_new) / rho_new;
                const double p_new = (gamma_ - 1.0) * (E_new - rho_new * kinetic_new);
                if (!std::isfinite(p_new) || !(p_new >= kFractionToBoundary * p)) {
                    return false;
                }

                // Turbulence transport variables (rho*k, rho*omega, rho*nu_tilde, ...): an
                // ABSOLUTE floor of 0, not a tau-scaled relative one -- the base value can
                // legitimately already be ~0 (e.g. Spalart-Allmaras's exact nu_tilde=0 wall BC),
                // where a relative margin would be vacuous.
                for (int v = 4; v < n_vars; ++v) {
                    const double val_new = U_quad(q, v) + alpha * D_quad(q, v);
                    if (!std::isfinite(val_new) || !(val_new >= 0.0)) {
                        return false;
                    }
                }
            }
        }
        return true;
    };

    if (is_feasible(1.0)) {
        return 1.0;
    }

    double lo = 0.0, hi = 1.0;
    constexpr int kMaxBisections = 30;
    for (int i = 0; i < kMaxBisections; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (is_feasible(mid)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

std::vector<std::vector<int>> CompressibleDGSolverBase::build_element_adjacency_list() const {
    if (neighbor_connectivity_.empty()) {
        build_neighbor_connectivity();
    }
    std::vector<std::vector<int>> adjacency(neighbor_connectivity_.size());
    for (size_t e = 0; e < neighbor_connectivity_.size(); ++e) {
        std::vector<int>& out = adjacency[e];
        for (const ElementNeighbor& n : neighbor_connectivity_[e]) {
            if (n.neighbor_id < 0 || n.neighbor_id == static_cast<int>(e)) {
                continue;
            }
            if (std::find(out.begin(), out.end(), n.neighbor_id) == out.end()) {
                out.push_back(n.neighbor_id);
            }
        }
    }
    return adjacency;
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

    while (t < T_final) {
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
        u_current = time_step_ssp_rk3(u_current, dt);
        const auto step_end = std::chrono::high_resolution_clock::now();
        total_timestep_time += std::chrono::duration<double>(step_end - step_start).count();

        t += dt;
        step++;
        increment_steps();

        const bool all_ok =
            std::all_of(u_current.begin(), u_current.end(),
                        [](const DView2& elem_coeffs) { return all_finite(elem_coeffs); });

        if (!all_ok) {
            diverged_ = true;
            log(Stage::TimeStep,
                "ERROR: Solution contains non-finite (NaN or Inf) values; aborting integration.");
            break;
        }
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

std::vector<DView2>
CompressibleDGSolverBase::flatten_frames(const std::vector<StateVector>& frames) const {
    std::vector<DView2> flat_frames;
    flat_frames.reserve(frames.size());

    for (const auto& frame : frames) {
        int n_elem = static_cast<int>(frame.size());
        if (n_elem == 0) {
            flat_frames.emplace_back();
            continue;
        }

        int n_basis = static_cast<int>(frame[0].extent(0));
        int n_vars = static_cast<int>(frame[0].extent(1));

        DView2 flat_frame("flat_frame", n_elem, n_basis * n_vars);
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    flat_frame(e, i * n_vars + v) = frame[e](i, v);
                }
            }
        }

        flat_frames.push_back(flat_frame);
    }

    return flat_frames;
}

}  // namespace dgfem
