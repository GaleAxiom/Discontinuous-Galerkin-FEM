#include "dgfem/reference/mapping.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/solver/time_stepping.hpp"

#include <cmath>

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <utility>

namespace dgfem {

using Stage = DGSolverBase::Stage;

namespace {

// Vector-space helpers for StateVector = std::vector<Eigen::MatrixXd> (block per element).
using SV = std::vector<Eigen::MatrixXd>;

double sv_dot(const SV& a, const SV& b) {
    double s = 0.0;
    for (size_t e = 0; e < a.size(); ++e) {
        s += (a[e].array() * b[e].array()).sum();
    }
    return s;
}

double sv_norm(const SV& a) {
    return std::sqrt(sv_dot(a, a));
}

SV sv_zero_like(const SV& a) {
    SV r(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        r[e] = Eigen::MatrixXd::Zero(a[e].rows(), a[e].cols());
    }
    return r;
}

// r = a*x + b*y
SV sv_lin(double a, const SV& x, double b, const SV& y) {
    SV r(x.size());
    for (size_t e = 0; e < x.size(); ++e) {
        r[e] = a * x[e] + b * y[e];
    }
    return r;
}

// y += a*x
void sv_axpy(double a, const SV& x, SV& y) {
    for (size_t e = 0; e < x.size(); ++e) {
        y[e] += a * x[e];
    }
}

// Identity "preconditioner" (no-op), used when no better one is available.
SV identity_pinv(const SV& v) {
    return v;
}

// Right-preconditioned, matrix-free BiCGStab solving Aop(x) = b starting from x = 0, with
// preconditioner application y = Pinv(v) approximating (A^-1) v. Reports whether the
// requested tolerance was actually reached (converged_out) and the achieved relative
// residual (final_resid_out = ||r|| / ||b||) so callers can detect and react to failure
// instead of silently trusting a possibly-garbage result (see imex_euler_step).
template <typename Op, typename Precond>
SV bicgstab(Op&& Aop, Precond&& Pinv, const SV& b, double tol, int max_iter, int& iters_out,
            bool& converged_out, double& final_resid_out) {
    SV x = sv_zero_like(b);
    SV r = b;  // residual with x0 = 0
    SV r0 = r;
    SV p = sv_zero_like(b);
    SV v = sv_zero_like(b);
    double rho_old = 1.0, alpha = 1.0, omega = 1.0;
    const double bnorm = std::max(sv_norm(b), 1e-30);
    iters_out = 0;
    converged_out = false;
    final_resid_out = sv_norm(r) / bnorm;

    for (int k = 0; k < max_iter; ++k) {
        iters_out = k + 1;
        const double rho = sv_dot(r0, r);
        if (std::abs(rho) < 1e-300) {
            break;
        }
        const double beta = (rho / rho_old) * (alpha / omega);
        for (size_t e = 0; e < p.size(); ++e) {
            p[e] = r[e] + beta * (p[e] - omega * v[e]);
        }
        SV y = Pinv(p);
        v = Aop(y);
        alpha = rho / sv_dot(r0, v);
        SV s = sv_lin(1.0, r, -alpha, v);
        final_resid_out = sv_norm(s) / bnorm;
        if (final_resid_out < tol) {
            sv_axpy(alpha, y, x);
            converged_out = true;
            break;
        }
        SV z = Pinv(s);
        SV t = Aop(z);
        const double tt = sv_dot(t, t);
        omega = (tt > 1e-300) ? sv_dot(t, s) / tt : 0.0;
        sv_axpy(alpha, y, x);
        sv_axpy(omega, z, x);
        r = sv_lin(1.0, s, -omega, t);
        final_resid_out = sv_norm(r) / bnorm;
        if (final_resid_out < tol) {
            converged_out = true;
            break;
        }
        if (std::abs(omega) < 1e-300) {
            break;
        }
        rho_old = rho;
    }
    return x;
}

}  // namespace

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

const Eigen::SparseMatrix<double>& CompressibleDGSolverBase::get_system_matrix() const {
    return assembler_->get_system_matrix();
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::assemble_residual(const StateVector& u_coeffs) const {
    increment_rhs_evaluations();
    assembler_->assemble_euler_residual(u_coeffs, residual_buffer_);

    return residual_buffer_;
}

void CompressibleDGSolverBase::compute_mass_matrix_inverse_blocks() {
    int n_elem = mesh_->get_n_elements();
    M_inv_blocks_.clear();
    M_inv_blocks_.reserve(n_elem);

    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);
        Eigen::MatrixXd M_local =
            weak_form_->compute_mass_integral(elem_data, mesh_->get_dg_space());
        M_inv_blocks_.push_back(M_local.inverse());
    }
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::apply_mass_inv(const StateVector& vec) const {
    StateVector result(vec.size());
    for (size_t elem_id = 0; elem_id < vec.size(); ++elem_id) {
        result[elem_id] = M_inv_blocks_[elem_id] * vec[elem_id];
    }
    return result;
}

CompressibleDGSolverBase::StateVector CompressibleDGSolverBase::project_initial_condition(
    std::function<Eigen::Vector4d(const Eigen::Vector2d&)> u0_func) {
    int n_elem = mesh_->get_n_elements();
    int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    int n_vars = weak_form_->get_n_vars();

    auto dg_space = mesh_->get_dg_space();
    auto mapping = dg_space->get_mapping();

    StateVector F_proj(n_elem, Eigen::MatrixXd::Zero(n_basis, n_vars));

    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);

        Eigen::MatrixXd vertices_local(mesh_->get_elements().cols(), 2);
        for (int i = 0; i < mesh_->get_elements().cols(); ++i) {
            vertices_local.row(i) = mesh_->get_vertices().row(mesh_->get_elements()(elem_id, i));
        }

        const Eigen::VectorXd& weights = dg_space->get_volume_quad()->weights;
        const Eigen::MatrixXd& phi = dg_space->get_volume_basis_values();
        const Eigen::VectorXd& J_det = elem_data.at("J_det_vol");

        int n_quad = weights.size();
        Eigen::MatrixXd F_local = Eigen::MatrixXd::Zero(n_basis, n_vars);

        for (int q = 0; q < n_quad; ++q) {
            Eigen::Vector2d xi_q = dg_space->get_volume_quad()->points.row(q);
            Eigen::Vector2d x_q = mapping->map_to_physical(vertices_local, xi_q);
            Eigen::Vector4d U_q = u0_func(x_q);
            double w_q = weights[q] * std::abs(J_det[q]);

            for (int i = 0; i < n_basis; ++i) {
                F_local.row(i) += w_q * phi(q, i) * U_q.transpose();
            }
        }

        F_proj[elem_id] = F_local;
    }

    return apply_mass_inv(F_proj);
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::time_step_ssp_rk3(const StateVector& u_n, double dt) const {
    std::function<StateVector(const StateVector&)> rhs_func = [this](const StateVector& u) {
        return apply_mass_inv(assemble_residual(u));
    };
    return SSP_RK::step_rk3<StateVector>(u_n, dt, rhs_func);
}

void CompressibleDGSolverBase::ensure_element_coloring() const {
    if (!element_colors_.empty()) {
        return;
    }
    const int n_elem = mesh_->get_n_elements();
    element_colors_.assign(n_elem, -1);
    int max_color = -1;
    std::vector<bool> used;
    for (int e = 0; e < n_elem; ++e) {
        std::fill(used.begin(), used.end(), false);
        for (const auto& nf : mesh_->get_element_neighbors(e)) {
            const int nbr = nf.first;
            if (nbr >= 0 && nbr < n_elem && element_colors_[nbr] >= 0) {
                const int c = element_colors_[nbr];
                if (c >= static_cast<int>(used.size())) {
                    used.resize(c + 1, false);
                }
                used[c] = true;
            }
        }
        int c = 0;
        while (c < static_cast<int>(used.size()) && used[c]) {
            ++c;
        }
        element_colors_[e] = c;
        max_color = std::max(max_color, c);
    }
    n_element_colors_ = max_color + 1;

    std::ostringstream oss;
    oss << "Built element coloring for IMEX block-Jacobi preconditioner: " << n_element_colors_
        << " colors over " << n_elem << " elements.";
    log(Stage::Setup, oss.str());
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::imex_euler_step(const StateVector& u_n, double dt) const {
    // Explicit right-hand side: dt * M^{-1} * R_full(u_n)  (convection + viscous at u_n).
    StateVector rhs = apply_mass_inv(assemble_residual(u_n));
    for (auto& block : rhs) {
        block *= dt;
    }

    // Baseline viscous residual for the matrix-free viscous Jacobian.
    StateVector R_visc_U;
    assembler_->assemble_viscous_residual(u_n, R_visc_U);
    const double u_norm = sv_norm(u_n);

    // Apply A = I - dt * M^{-1} * J_visc, with J_visc*v approximated by a directional
    // derivative of the viscous residual: J_visc*v ~ (R_visc(u_n + eps*v) - R_visc(u_n))/eps.
    auto A_op = [&](const StateVector& v) -> StateVector {
        const double v_norm = sv_norm(v);
        if (v_norm < 1e-300) {
            return v;  // A(0) = 0
        }
        const double eps = 1.0e-7 * (1.0 + u_norm) / v_norm;
        StateVector u_pert = sv_lin(1.0, u_n, eps, v);
        StateVector R_pert;
        assembler_->assemble_viscous_residual(u_pert, R_pert);
        StateVector dR(R_pert.size());
        for (size_t e = 0; e < R_pert.size(); ++e) {
            dR[e] = (R_pert[e] - R_visc_U[e]) / eps;
        }
        StateVector Jv = apply_mass_inv(dR);  // M^{-1} J_visc v
        return sv_lin(1.0, v, -dt, Jv);       // v - dt * M^{-1} J_visc v
    };

    // Block-Jacobi preconditioner: for each element, extract its own local diagonal block of
    // A_op via finite-difference probes, using a graph coloring so same-colored elements never
    // share a face. This is essential, not optional: a naive "perturb every element the same
    // way" probe would exactly cancel the SIPG jump terms (jump = self - neighbor, and both
    // sides would move identically), erasing precisely the penalty stiffness that dominates
    // this operator's conditioning and is the reason unpreconditioned BiCGStab was observed to
    // fail to converge (hitting the iteration cap) and in some cases diverge outright on
    // meshes larger than the ~80-250 element scale the existing gtests happened to use.
    ensure_element_coloring();
    const int n_elem = static_cast<int>(u_n.size());
    const int n_basis = static_cast<int>(u_n[0].rows());
    const int n_vars = static_cast<int>(u_n[0].cols());
    const int n_local = n_basis * n_vars;

    std::vector<Eigen::MatrixXd> block(n_elem, Eigen::MatrixXd::Identity(n_local, n_local));
    for (int c = 0; c < n_element_colors_; ++c) {
        for (int j = 0; j < n_local; ++j) {
            StateVector probe = sv_zero_like(u_n);
            for (int e = 0; e < n_elem; ++e) {
                if (element_colors_[e] == c) {
                    probe[e](j % n_basis, j / n_basis) = 1.0;
                }
            }
            StateVector response = A_op(probe);
            for (int e = 0; e < n_elem; ++e) {
                if (element_colors_[e] == c) {
                    Eigen::Map<Eigen::VectorXd> col(response[e].data(), n_local);
                    block[e].col(j) = col;
                }
            }
        }
    }

    std::vector<Eigen::PartialPivLU<Eigen::MatrixXd>> block_lu(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        block_lu[e].compute(block[e]);
    }

    auto Pinv = [&](const StateVector& v) -> StateVector {
        StateVector result(v.size());
        for (int e = 0; e < n_elem; ++e) {
            Eigen::Map<const Eigen::VectorXd> flat(v[e].data(), n_local);
            Eigen::VectorXd solved = block_lu[e].solve(flat);
            result[e] = Eigen::Map<const Eigen::MatrixXd>(solved.data(), n_basis, n_vars);
        }
        return result;
    };

    int iters = 0;
    bool converged = false;
    double final_resid = 0.0;
    StateVector dU = bicgstab(A_op, Pinv, rhs, 1.0e-7, 200, iters, converged, final_resid);

    // Safety guard: never trust an unconverged or blown-up correction. If the (preconditioned)
    // solve still failed to reach tolerance, or produced a correction far larger than the
    // explicit residual it's supposed to only mildly correct, reject it and fall back to the
    // plain explicit residual (equivalent to a bounded forward-Euler sub-step) instead of
    // silently injecting garbage into the solution -- this is what let the earlier failure go
    // undetected in the first place.
    //
    // The block-Jacobi preconditioner above is a *local* preconditioner: it captures each
    // element's own SIPG penalty/viscous stiffness but not the coupling to its neighbors. That
    // makes it very effective when dt*mu/h^2 is moderate (observed: 12-13 BiCGStab iterations
    // to 1e-7 at dt=1e-3 on a dx=0.1 mesh with mu=0.05), but it can still fail to converge
    // within the iteration cap if dt is pushed large enough that the implicit system is
    // dominated by long-range (neighbor-to-neighbor) coupling a purely local preconditioner
    // can't see (observed: non-convergence at dt=1e-2 on the same mesh, block norm ~8x
    // larger). That's an inherent limitation of block-Jacobi, not a bug -- a fully robust fix
    // for arbitrarily large dt would need a multigrid-type preconditioner. Until then, this
    // guard is the backstop: it trades away the larger-dt benefit for that one step rather
    // than risk correctness.
    const double rhs_norm = sv_norm(rhs);
    const double dU_norm = sv_norm(dU);
    const bool blew_up = dU_norm > 10.0 * std::max(rhs_norm, 1e-30);
    if (!converged || blew_up) {
        std::ostringstream oss;
        oss << "WARNING: IMEX viscous solve "
            << (converged ? "converged but produced a suspiciously large correction"
                          : "did not converge")
            << " (iters=" << iters << ", relative residual=" << final_resid
            << ", ||dU||/||rhs||=" << dU_norm / std::max(rhs_norm, 1e-30)
            << "). Falling back to the explicit update for this step.";
        log(Stage::TimeStep, oss.str());
        dU = rhs;
    }

    return sv_lin(1.0, u_n, 1.0, dU);  // u_n + dU
}

double CompressibleDGSolverBase::compute_max_cfl(const StateVector& u_coeffs, double dt) const {
    int n_elem = mesh_->get_n_elements();
    double max_cfl = 0.0;

    auto dg_space = mesh_->get_dg_space();
    const Eigen::MatrixXd& phi = dg_space->get_volume_basis_values();
    int n_quad = phi.rows();

    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        Eigen::MatrixXd vertices_local(mesh_->get_elements().cols(), 2);
        for (int i = 0; i < mesh_->get_elements().cols(); ++i) {
            vertices_local.row(i) = mesh_->get_vertices().row(mesh_->get_elements()(elem_id, i));
        }

        double h_elem = std::numeric_limits<double>::max();
        for (int i = 0; i < vertices_local.rows(); ++i) {
            for (int j = i + 1; j < vertices_local.rows(); ++j) {
                double dist = (vertices_local.row(i) - vertices_local.row(j)).norm();
                h_elem = std::min(h_elem, dist);
            }
        }

        double max_wave_speed = 0.0;
        Eigen::MatrixXd U_quad = phi * u_coeffs[elem_id];

        for (int q = 0; q < n_quad; ++q) {
            double rho = U_quad(q, 0);
            double rho_u = U_quad(q, 1);
            double rho_v = U_quad(q, 2);
            double E = U_quad(q, 3);

            if (rho <= 0.0 || !std::isfinite(rho)) {
                return std::numeric_limits<double>::infinity();
            }

            double u = rho_u / rho;
            double v = rho_v / rho;
            double kinetic = 0.5 * (u * u + v * v);
            double p = (gamma_ - 1.0) * (E - rho * kinetic);

            if (p <= 0.0 || !std::isfinite(p)) {
                return std::numeric_limits<double>::infinity();
            }

            double c = std::sqrt(std::max(gamma_ * p / rho, 0.0));
            double vel_mag = std::sqrt(u * u + v * v);
            double wave_speed = vel_mag + c;

            max_wave_speed = std::max(max_wave_speed, wave_speed);
        }

        double cfl_elem = dt * max_wave_speed / h_elem;
        max_cfl = std::max(max_cfl, cfl_elem);
    }

    return max_cfl;
}

std::pair<double, double>
CompressibleDGSolverBase::compute_density_range(const StateVector& u_coeffs) const {
    auto dg_space = mesh_->get_dg_space();
    const Eigen::MatrixXd& phi = dg_space->get_volume_basis_values();
    int n_quad = phi.rows();

    double rho_min = std::numeric_limits<double>::infinity();
    double rho_max = std::numeric_limits<double>::lowest();

    for (const auto& elem_coeffs : u_coeffs) {
        Eigen::MatrixXd U_quad = phi * elem_coeffs;
        for (int q = 0; q < n_quad; ++q) {
            double rho = U_quad(q, 0);
            if (!std::isfinite(rho)) {
                continue;
            }
            rho_min = std::min(rho_min, rho);
            rho_max = std::max(rho_max, rho);
        }
    }

    if (!std::isfinite(rho_min) || !std::isfinite(rho_max)) {
        double nan_value = std::numeric_limits<double>::quiet_NaN();
        return {nan_value, nan_value};
    }

    return {rho_min, rho_max};
}

std::vector<Eigen::MatrixXd> CompressibleDGSolverBase::run_time_integration(
    std::function<Eigen::Vector4d(const Eigen::Vector2d&)> initial_condition, double T_final,
    double dt, int save_every) {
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
        u_current = use_imex_ ? imex_euler_step(u_current, dt) : time_step_ssp_rk3(u_current, dt);
        const auto step_end = std::chrono::high_resolution_clock::now();
        total_timestep_time += std::chrono::duration<double>(step_end - step_start).count();
        t += dt;
        step++;
        increment_steps();

        bool has_nan = false;
        for (const auto& elem_coeffs : u_current) {
            if (elem_coeffs.hasNaN()) {
                has_nan = true;
                break;
            }
        }

        if (has_nan) {
            log(Stage::TimeStep, "ERROR: Solution contains NaN values; aborting integration.");
            break;
        }
    }

    if (step % save_every != 0) {
        raw_frames.push_back(u_current);
    }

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

std::vector<Eigen::MatrixXd>
CompressibleDGSolverBase::flatten_frames(const std::vector<StateVector>& frames) const {
    std::vector<Eigen::MatrixXd> flat_frames;
    flat_frames.reserve(frames.size());

    for (const auto& frame : frames) {
        int n_elem = static_cast<int>(frame.size());
        if (n_elem == 0) {
            flat_frames.emplace_back();
            continue;
        }

        int n_basis = frame[0].rows();
        int n_vars = frame[0].cols();

        Eigen::MatrixXd flat_frame(n_elem, n_basis * n_vars);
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
