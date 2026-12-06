/**
 * @file pseudo_transient_newton.cpp
 * @brief Pseudo-transient continuation Newton steady solver (see pseudo_transient_newton.hpp).
 */

#include "dgfem/solver/pseudo_transient_newton.hpp"

#include "dgfem/profiling.hpp"
#include "dgfem/time_integration/colored_fd_jacobian.hpp"
#include "dgfem/time_integration/newton_integrator_detail.hpp"
#include "dgfem/trilinos_types.hpp"

#include <Amesos2.hpp>
#include <BelosLinearProblem.hpp>
#include <BelosPseudoBlockGmresSolMgr.hpp>
#include <BelosTpetraAdapter.hpp>
#include <Ifpack2_RILUK.hpp>
#include <cmath>
#include <cstdlib>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

namespace dgfem {

using namespace newton_detail;

namespace {

/** y = alpha f(x) + beta y, column by column, for a flat-vector map f (JFNK operators). */
class FlatFunctionOperator : public TpetraOperator {
public:
    using Function = std::function<void(const std::vector<double>&, std::vector<double>&)>;
    FlatFunctionOperator(Teuchos::RCP<const TpetraMap> map, Function f)
        : map_(std::move(map)), f_(std::move(f)) {}
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override { return map_; }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override { return map_; }
    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y,
               Teuchos::ETransp /*mode*/ = Teuchos::NO_TRANS,
               TpetraScalar alpha = Teuchos::ScalarTraits<TpetraScalar>::one(),
               TpetraScalar beta = Teuchos::ScalarTraits<TpetraScalar>::zero()) const override {
        const size_t n = X.getLocalLength();
        std::vector<double> x(n);
        std::vector<double> y(n);
        for (size_t col = 0; col < X.getNumVectors(); ++col) {
            {
                auto xv = X.getLocalViewHost(Tpetra::Access::ReadOnly);
                for (size_t i = 0; i < n; ++i) {
                    x[i] = xv(i, col);
                }
            }
            f_(x, y);
            auto yv = Y.getLocalViewHost(Tpetra::Access::ReadWrite);
            for (size_t i = 0; i < n; ++i) {
                yv(i, col) = alpha * y[i] + (beta == 0.0 ? 0.0 : beta * yv(i, col));
            }
        }
    }

private:
    Teuchos::RCP<const TpetraMap> map_;
    Function f_;
};

/**
 * Persistent linear solver for (diag(shift) - J) x = b on a fixed ElementBlockJacobian pattern:
 * the CRS matrix, the KLU2 solver object (symbolic factorisation computed once) or the RILUK
 * preconditioner (initialize() = symbolic phase, computed once) live across refreshes.
 */
class ShiftedJacobianLinearSolver {
public:
    ShiftedJacobianLinearSolver(const ElementBlockJacobian& pattern,
                                const PseudoTransientConfig& config)
        : config_(config) {
        matrix_ = pattern.make_crs_pattern();
        map_ = matrix_->getRowMap();
        rhs_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
        sol_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
    }

    /** New values A = diag(shift) - J, then numeric factorisation (symbolic reused). */
    void refactor(const ElementBlockJacobian& jacobian, const std::vector<double>& shift) {
        {
            DGFEM_SCOPED_TIMER("ptc_fill_matrix");
            jacobian.fill_shifted_negative(*matrix_, shift);
        }
        DGFEM_SCOPED_TIMER("ptc_factorization");
        if (config_.linear_solver != PTCLinearSolver::GMRES_ILU) {
            if (klu_.is_null()) {
                klu_ = Amesos2::create<TpetraCrsMatrix, TpetraMultiVector>("klu2", matrix_, sol_,
                                                                           rhs_);
                klu_->symbolicFactorization();
                ++symbolic_;
            }
            klu_->numericFactorization();
        } else {
            if (ilu_.is_null()) {
                ilu_ = Teuchos::rcp(new Ifpack2::RILUK<TpetraRowMatrix>(
                    Teuchos::rcp_implicit_cast<const TpetraRowMatrix>(matrix_)));
                Teuchos::ParameterList params;
                params.set("fact: iluk level-of-fill", config_.iluk_level);
                ilu_->setParameters(params);
                ilu_->initialize();
                ++symbolic_;
            }
            ilu_->compute();
        }
        ++numeric_;
    }

    /** x = A^{-1} b; returns the Krylov iteration count (0 for KLU2). */
    int solve(const std::vector<double>& b, std::vector<double>& x) {
        DGFEM_SCOPED_TIMER("ptc_linear_solve");
        const size_t n = b.size();
        {
            auto view = rhs_->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (size_t i = 0; i < n; ++i) {
                view(i, 0) = b[i];
            }
        }
        sol_->putScalar(0.0);
        int iterations = 0;
        if (config_.linear_solver != PTCLinearSolver::GMRES_ILU) {
            klu_->solve();
        } else {
            using LinearProblem =
                Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>;
            using SolverManager =
                Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator>;
            auto problem = Teuchos::rcp(new LinearProblem(
                Teuchos::rcp_implicit_cast<const TpetraOperator>(matrix_), sol_, rhs_));
            problem->setRightPrec(ilu_);
            if (!problem->setProblem()) {
                throw std::runtime_error("PTC: Belos setProblem failed");
            }
            auto params = Teuchos::rcp(new Teuchos::ParameterList());
            params->set("Maximum Iterations", config_.gmres_max_iters);
            params->set("Num Blocks", config_.gmres_restart);
            params->set("Convergence Tolerance", config_.gmres_tol);
            SolverManager manager(problem, params);
            const Belos::ReturnType status = manager.solve();
            iterations = manager.getNumIters();
            if (status != Belos::Converged && manager.achievedTol() > 1.0e-3) {
                throw std::runtime_error("PTC: GMRES did not converge");
            }
        }
        x.resize(n);
        auto view = sol_->getLocalViewHost(Tpetra::Access::ReadOnly);
        for (size_t i = 0; i < n; ++i) {
            x[i] = view(i, 0);
        }
        for (double value : x) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("PTC: non-finite linear solution");
            }
        }
        return iterations;
    }

    /**
     * JFNK: x ~ A^{-1} b by GMRES on the matrix-free operator `matvec` (y = A v), right-
     * preconditioned by the last KLU2 factorisation (lagged). Returns the iteration count.
     */
    int solve_jfnk(const std::vector<double>& b, std::vector<double>& x,
                   const FlatFunctionOperator::Function& matvec) {
        DGFEM_SCOPED_TIMER("ptc_jfnk_solve");
        const size_t n = b.size();
        {
            auto view = rhs_->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (size_t i = 0; i < n; ++i) {
                view(i, 0) = b[i];
            }
        }
        sol_->putScalar(0.0);
        if (prec_rhs_.is_null()) {
            prec_rhs_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
            prec_sol_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
        }
        auto prec = Teuchos::rcp(new FlatFunctionOperator(
            map_, [this](const std::vector<double>& in, std::vector<double>& out) {
                DGFEM_SCOPED_TIMER("ptc_jfnk_precond");
                {
                    auto view = prec_rhs_->getLocalViewHost(Tpetra::Access::OverwriteAll);
                    for (size_t i = 0; i < in.size(); ++i) {
                        view(i, 0) = in[i];
                    }
                }
                klu_->solve(prec_sol_.get(), prec_rhs_.get());
                auto view = prec_sol_->getLocalViewHost(Tpetra::Access::ReadOnly);
                out.resize(in.size());
                for (size_t i = 0; i < in.size(); ++i) {
                    out[i] = view(i, 0);
                }
            }));
        auto op = Teuchos::rcp(new FlatFunctionOperator(map_, matvec));
        using LinearProblem = Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        using SolverManager =
            Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        auto problem = Teuchos::rcp(
            new LinearProblem(Teuchos::rcp_implicit_cast<const TpetraOperator>(op), sol_, rhs_));
        problem->setRightPrec(Teuchos::rcp_implicit_cast<const TpetraOperator>(prec));
        if (!problem->setProblem()) {
            throw std::runtime_error("PTC: Belos setProblem failed");
        }
        auto params = Teuchos::rcp(new Teuchos::ParameterList());
        params->set("Maximum Iterations", config_.jfnk_max_iters);
        params->set("Num Blocks", config_.jfnk_max_iters);
        params->set("Convergence Tolerance", config_.jfnk_tol);
        SolverManager manager(problem, params);
        const Belos::ReturnType status = manager.solve();
        const int iterations = manager.getNumIters();
        last_achieved_ = manager.achievedTol();
        if (status != Belos::Converged && !(manager.achievedTol() < 0.5)) {
            throw std::runtime_error("PTC: JFNK GMRES did not converge (achieved " +
                                     std::to_string(manager.achievedTol()) + ")");
        }
        x.resize(n);
        auto view = sol_->getLocalViewHost(Tpetra::Access::ReadOnly);
        for (size_t i = 0; i < n; ++i) {
            x[i] = view(i, 0);
            if (!std::isfinite(x[i])) {
                throw std::runtime_error("PTC: non-finite linear solution");
            }
        }
        return iterations;
    }

    [[nodiscard]] double last_achieved_tol() const noexcept { return last_achieved_; }
    [[nodiscard]] int numeric_factorizations() const noexcept { return numeric_; }
    [[nodiscard]] int symbolic_factorizations() const noexcept { return symbolic_; }

private:
    PseudoTransientConfig config_;
    Teuchos::RCP<TpetraCrsMatrix> matrix_;
    Teuchos::RCP<const TpetraMap> map_;
    Teuchos::RCP<TpetraMultiVector> rhs_;
    Teuchos::RCP<TpetraMultiVector> sol_;
    Teuchos::RCP<Amesos2::Solver<TpetraCrsMatrix, TpetraMultiVector>> klu_;
    Teuchos::RCP<Ifpack2::RILUK<TpetraRowMatrix>> ilu_;
    Teuchos::RCP<TpetraMultiVector> prec_rhs_;
    Teuchos::RCP<TpetraMultiVector> prec_sol_;
    double last_achieved_ = 0.0;
    int numeric_ = 0;
    int symbolic_ = 0;
};

bool all_finite(const std::vector<double>& v) {
    return std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); });
}

}  // namespace

PseudoTransientNewtonSolver::PseudoTransientNewtonSolver(PseudoTransientConfig config)
    : config_(std::move(config)) {
    if (!(config_.cfl_initial > 0.0) || !(config_.cfl_min > 0.0) ||
        !(config_.cfl_max >= config_.cfl_min) || !(config_.cfl_growth_max >= 1.0) ||
        !(config_.cfl_cut_on_reject > 0.0 && config_.cfl_cut_on_reject < 1.0) ||
        config_.newton_iters_per_step < 1 || config_.jacobian_max_age < 1 ||
        config_.jfnk_precond_age < 1 || config_.jfnk_max_iters < 1 ||
        !(config_.jfnk_tol > 0.0 && config_.jfnk_tol < 1.0) || config_.max_steps < 0) {
        throw std::invalid_argument("PseudoTransientConfig: invalid parameters");
    }
    if (!(config_.cfl_min_growth >= 1.0 && config_.cfl_min_growth <= config_.cfl_growth_max)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: cfl_min_growth must be in [1, cfl_growth_max]");
    }
    if (config_.local_trust_attempts < 0) {
        throw std::invalid_argument("PseudoTransientConfig: local_trust_attempts must be >= 0");
    }
    if (!(config_.slow_growth_tolerance >= 0.0) ||
        (config_.slow_growth_tolerance > 0.0 &&
         (!(config_.slow_growth_factor >= 1.0) ||
          !(config_.slow_growth_factor <= config_.cfl_growth_max)))) {
        throw std::invalid_argument(
            "PseudoTransientConfig: slow_growth_tolerance >= 0 and slow_growth_factor in [1, "
            "cfl_growth_max] required");
    }
    if (!(config_.max_cumulative_growth >= 0.0) || !std::isfinite(config_.max_cumulative_growth) ||
        (config_.max_cumulative_growth > 0.0 && config_.max_cumulative_growth < 1.0)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: max_cumulative_growth must be 0 (off) or >= 1");
    }
    if (!(config_.max_residual_growth >= 1.0) || !std::isfinite(config_.max_residual_growth)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: max_residual_growth must be finite and >= 1");
    }
    if (config_.stagnation_window < 0 || config_.stagnation_window == 1 ||
        !(config_.stagnation_improvement > 0.0 && config_.stagnation_improvement < 1.0) ||
        !(config_.stagnation_cfl_fraction >= 0.0 && config_.stagnation_cfl_fraction <= 1.0) ||
        !(config_.floor_max_relative > 0.0)) {
        throw std::invalid_argument("PseudoTransientConfig: invalid stagnation parameters");
    }
    // Logging-only diagnostic switch for drivers that do not expose verbose: config_ (and so the
    // solve) is unchanged.
    log_ = config_.verbose || std::getenv("DGFEM_PTC_VERBOSE") != nullptr;
}

PseudoTransientResult PseudoTransientNewtonSolver::solve(const PseudoTransientProblem& problem,
                                                         const State& initial) const {
    using clock = std::chrono::steady_clock;
    const auto t_start = clock::now();
    auto elapsed = [&t_start]() {
        return std::chrono::duration<double>(clock::now() - t_start).count();
    };
    if (!problem.rhs || !problem.stability_rates) {
        throw std::invalid_argument("PseudoTransientProblem: rhs and stability_rates are required");
    }
    if (initial.empty()) {
        throw std::invalid_argument("PseudoTransientNewtonSolver: empty state");
    }
    const int n_elem = static_cast<int>(initial.size());
    const int n_basis = static_cast<int>(initial[0].extent(0));
    const int n_vars = static_cast<int>(initial[0].extent(1));
    const int n_local = n_basis * n_vars;
    const int n_dofs = n_elem * n_local;
    if (static_cast<int>(problem.adjacency.size()) != n_elem) {
        throw std::invalid_argument("PseudoTransientProblem: adjacency size mismatch");
    }
    const auto feasibility = problem.fd_feasibility ? problem.fd_feasibility : problem.max_step;

    PseudoTransientResult result;
    SteadyConvergenceCriterion criterion = config_.criterion;
    if (criterion.equation_scales.empty() && problem.equation_scales) {
        criterion.equation_scales = problem.equation_scales(initial);
    }
    result.equation_scales = criterion.equation_scales;
    if (!problem.mass_matrices.empty() &&
        static_cast<int>(problem.mass_matrices.size()) != static_cast<int>(initial.size())) {
        throw std::invalid_argument("PseudoTransientProblem: mass_matrices size mismatch");
    }
    SteadyResidualMonitor monitor(criterion);
    auto norms = [&problem](const std::vector<double>& flat, int n_vars) {
        return problem.mass_matrices.empty() ? SteadyResidualMonitor::per_equation_l2(flat, n_vars)
                                             : SteadyResidualMonitor::per_equation_mass_l2(
                                                   flat, n_vars, problem.mass_matrices);
    };

    StateVector u_state = initial;
    std::vector<double> u = flatten(initial, n_basis, n_vars);
    StateVector pert_state;
    StateVector delta_state_scratch;
    int last_delta_dof = -1;
    NewtonScratch scratch{pert_state, delta_state_scratch, last_delta_dof};

    auto eval_rhs = [&](const std::vector<double>& flat) {
        unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
        ++result.residual_evaluations;
        return flatten(problem.rhs(scratch.pert_state), n_basis, n_vars);
    };

    std::vector<double> F = eval_rhs(u);
    if (!all_finite(F)) {
        throw std::runtime_error("PseudoTransientNewtonSolver: non-finite initial residual");
    }
    const SteadyResidualRecord* rec = &monitor.record(0, norms(F, n_vars));
    {
        PseudoTransientStep row;
        row.step = 0;
        row.cfl = config_.cfl_initial;
        row.residual = *rec;
        row.residual_evaluations = result.residual_evaluations;
        row.wall_seconds = elapsed();
        result.history.push_back(row);
    }
    if (problem.on_accepted_step) {
        problem.on_accepted_step(0, u_state);
    }
    if (problem.on_accepted_record) {
        problem.on_accepted_record(result.history.back(), u_state);
    }

    const ElementColoring coloring = make_distance2_coloring(problem.adjacency);
    ElementBlockJacobian jacobian(problem.adjacency, n_basis, n_vars);
    std::unique_ptr<ShiftedJacobianLinearSolver> linear;
    bool jacobian_valid = false;
    int jacobian_age = 0;
    bool force_refresh = false;

    double cfl = config_.cfl_initial;
    std::vector<double> trust(n_elem, 1.0);
    if (!config_.initial_trust.empty()) {
        if (static_cast<int>(config_.initial_trust.size()) != n_elem) {
            throw std::invalid_argument("PseudoTransientConfig: initial_trust size mismatch");
        }
        for (double t : config_.initial_trust) {
            if (!(t > 0.0 && t <= 1.0)) {
                throw std::invalid_argument("PseudoTransientConfig: initial_trust not in (0, 1]");
            }
        }
        trust = config_.initial_trust;
    }
    std::vector<double> shift(n_dofs, 0.0);
    std::vector<double> delta;
    const bool jfnk = config_.linear_solver == PTCLinearSolver::JFNK;
    bool need_factor = true;  // JFNK: the lagged preconditioner must be refactored
    // JFNK matrix-free operator y = diag(shift) v - [L(u + eps v) - L(u)] / eps at the current
    // (u, F = L(u)); eps = sqrt(eps_mach) (1 + ||u||) / ||v||, shrunk until u + eps v is an
    // admissible FD probe (fd_feasibility).
    std::vector<double> jfnk_probe(n_dofs);
    const FlatFunctionOperator::Function jfnk_matvec = [&](const std::vector<double>& v,
                                                           std::vector<double>& y) {
        y.assign(v.size(), 0.0);
        const double v_norm = l2_norm(v);
        if (!(v_norm > 0.0)) {
            return;
        }
        double eps =
            std::sqrt(std::numeric_limits<double>::epsilon()) * (1.0 + l2_norm(u)) / v_norm;
        if (feasibility) {
            for (int j = 0; j < n_dofs; ++j) {
                jfnk_probe[j] = eps * v[j];
            }
            const StateVector probe_view = unflatten(jfnk_probe, n_elem, n_basis, n_vars);
            const double a = std::clamp(feasibility(u_state, probe_view), 0.0, 1.0);
            if (a < 1.0) {
                eps *= std::max(0.5 * a, 1.0e-3);
            }
        }
        for (int j = 0; j < n_dofs; ++j) {
            jfnk_probe[j] = u[j] + eps * v[j];
        }
        const std::vector<double> F_pert = eval_rhs(jfnk_probe);
        for (int j = 0; j < n_dofs; ++j) {
            y[j] = shift[j] * v[j] - (F_pert[j] - F[j]) / eps;
        }
    };

    auto refresh_jacobian = [&]() {
        DGFEM_SCOPED_TIMER("ptc_jacobian");
        const FlatResidualFunction residual = [&](const std::vector<double>& probe) {
            return eval_rhs(probe);
        };
        assemble_colored_fd_jacobian(u, u_state, F, residual, coloring, problem.adjacency,
                                     feasibility, FDJacobianOptions{config_.fd_eps_rel}, scratch,
                                     jacobian);
        if (!linear) {
            linear = std::make_unique<ShiftedJacobianLinearSolver>(jacobian, config_);
        }
        jacobian_valid = true;
        need_factor = true;
        jacobian_age = 0;
        force_refresh = false;
        ++result.jacobian_refreshes;
    };

    if (rec->converged) {
        result.converged = true;
        result.status = PTCStatus::CONVERGED;
        result.stop_reason = "converged";
    }

    double best_rhat = rec->scaled_l2;
    for (int step = 1; step <= config_.max_steps && !result.converged; ++step) {
        if (config_.time_limit_seconds > 0.0 && elapsed() > config_.time_limit_seconds) {
            result.status = PTCStatus::TIME_LIMIT;
            result.stop_reason = "time_limit";
            break;
        }
        const std::vector<double> rates = problem.stability_rates(u_state);
        if (static_cast<int>(rates.size()) != n_elem) {
            throw std::runtime_error("PTC: stability_rates size mismatch");
        }
        bool refreshed_this_step = false;
        const int max_age = jfnk ? config_.jfnk_precond_age : config_.jacobian_max_age;
        if (!jacobian_valid || force_refresh || jacobian_age >= max_age) {
            refresh_jacobian();
            refreshed_this_step = true;
        }

        const double rhat_old = rec->scaled_l2;
        int rejections = 0;
        int local_limited = 0;
        int linear_iters = 0;
        bool accepted = false;
        double alpha = 1.0;
        double cfl_used = cfl;
        double min_dt = 0.0;
        double max_dt = 0.0;
        std::vector<double> u_new;
        std::vector<double> F_new;
        while (!accepted) {
            if (rejections > config_.max_rejections_per_step) {
                break;
            }
            cfl_used = cfl;
            std::vector<double> dt(n_elem);
            for (int e = 0; e < n_elem; ++e) {
                if (!(rates[e] > 0.0) || !std::isfinite(rates[e])) {
                    throw std::runtime_error("PTC: non-positive stability rate");
                }
                dt[e] = cfl * trust[e] / rates[e];
            }
            min_dt = *std::min_element(dt.begin(), dt.end());
            max_dt = *std::max_element(dt.begin(), dt.end());

            bool failed = false;
            std::string why;
            try {
                // Local trust region: repeat the (cheap) linear solve with the offending
                // elements' pseudo-time steps cut.
                for (int attempt = 0;; ++attempt) {
                    for (int e = 0; e < n_elem; ++e) {
                        const double s = 1.0 / dt[e];
                        for (int k = 0; k < n_local; ++k) {
                            shift[static_cast<size_t>(e) * n_local + k] = s;
                        }
                    }
                    if (!jfnk) {
                        linear->refactor(jacobian, shift);
                        linear_iters += linear->solve(F, delta);
                    } else {
                        if (need_factor) {
                            linear->refactor(jacobian, shift);
                            need_factor = false;
                        }
                        linear_iters += linear->solve_jfnk(F, delta, jfnk_matvec);
                    }
                    if (!problem.element_max_step || attempt >= config_.local_trust_attempts) {
                        break;
                    }
                    const StateVector delta_view = unflatten(delta, n_elem, n_basis, n_vars);
                    const std::vector<double> alpha_e =
                        problem.element_max_step(u_state, delta_view);
                    bool any = false;
                    for (int e = 0; e < n_elem; ++e) {
                        if (alpha_e[e] < 1.0) {
                            const double factor = std::max(0.5 * alpha_e[e], 1.0e-3);
                            trust[e] *= factor;
                            dt[e] *= factor;
                            any = true;
                            ++local_limited;
                        }
                    }
                    if (!any) {
                        break;
                    }
                }
                // Chord Newton iterations within the pseudo-step (first one done above).
                std::vector<double> u_k = u;
                alpha = 1.0;
                for (int it = 0; it < config_.newton_iters_per_step; ++it) {
                    if (it > 0) {
                        std::vector<double> G(n_dofs);
                        for (int e = 0; e < n_elem; ++e) {
                            for (int k = 0; k < n_local; ++k) {
                                const size_t j = static_cast<size_t>(e) * n_local + k;
                                G[j] = (u_k[j] - u[j]) / dt[e] - F_new[j];
                            }
                        }
                        std::vector<double> minus_G(n_dofs);
                        for (int j = 0; j < n_dofs; ++j) {
                            minus_G[j] = -G[j];
                        }
                        if (l2_norm(G) <= config_.inner_newton_tol_rel * l2_norm(F)) {
                            break;
                        }
                        linear_iters += jfnk ? linear->solve_jfnk(minus_G, delta, jfnk_matvec)
                                             : linear->solve(minus_G, delta);
                    }
                    const StateVector base_view = unflatten(u_k, n_elem, n_basis, n_vars);
                    const StateVector delta_view = unflatten(delta, n_elem, n_basis, n_vars);
                    double a = problem.max_step ? problem.max_step(base_view, delta_view) : 1.0;
                    a = std::clamp(a, 0.0, 1.0);
                    if (a < config_.min_step_fraction) {
                        failed = true;
                        why = "step fraction " + std::to_string(a);
                        break;
                    }
                    alpha = std::min(alpha, a);
                    for (int j = 0; j < n_dofs; ++j) {
                        u_k[j] += a * delta[j];
                    }
                    F_new = eval_rhs(u_k);
                    if (!all_finite(F_new)) {
                        failed = true;
                        why = "non-finite residual";
                        break;
                    }
                }
                u_new = std::move(u_k);
            } catch (const std::exception& error) {
                failed = true;
                why = error.what();
            }
            if (!failed) {
                const double rhat_trial = monitor.scaled_l2(norms(F_new, n_vars));
                if (rhat_trial > config_.max_residual_growth * rhat_old) {
                    failed = true;
                    why = "residual growth";
                } else if (config_.max_cumulative_growth > 0.0 &&
                           rhat_trial > config_.max_cumulative_growth * best_rhat) {
                    failed = true;
                    why = "cumulative residual growth";
                }
            }
            if (failed) {
                ++rejections;
                ++result.rejected_steps;
                if (log_) {
                    std::cout << "PTC step " << step << " rejected (" << why << ") at CFL " << cfl
                              << std::endl;
                }
                cfl = std::max(cfl * config_.cfl_cut_on_reject, config_.cfl_min);
                need_factor = true;  // JFNK: refactor the preconditioner at the new shift
                if (jacobian_age > 0) {
                    refresh_jacobian();
                    refreshed_this_step = true;
                }
                continue;
            }
            accepted = true;
        }
        if (!accepted) {
            result.status = PTCStatus::REJECTIONS;
            result.stop_reason = "rejections";
            break;
        }

        u = std::move(u_new);
        F = std::move(F_new);
        u_state = unflatten(u, n_elem, n_basis, n_vars);
        rec = &monitor.record(step, norms(F, n_vars));
        best_rhat = std::min(best_rhat, rec->scaled_l2);
        const bool stale = !refreshed_this_step;
        ++jacobian_age;
        ++result.steps;

        const double rhat_new = rec->scaled_l2;
        const double ratio = rhat_new / rhat_old;
        if (!jfnk && stale && ratio > config_.jacobian_refresh_ratio) {
            force_refresh = true;
        }
        // JFNK: the Newton direction does not depend on the lagged preconditioner, only the
        // GMRES iteration count does -- refresh when it degrades.
        if (jfnk && linear_iters > config_.jfnk_refresh_iters) {
            force_refresh = true;
        }
        const double growth = pseudo_transient_cfl_growth(config_, ratio, alpha, local_limited);
        cfl = std::clamp(cfl_used * growth, config_.cfl_min, config_.cfl_max);
        for (double& t : trust) {
            t = std::min(1.0, 2.0 * t);
        }

        PseudoTransientStep row;
        row.step = step;
        row.cfl = cfl_used;
        row.min_dt = min_dt;
        row.max_dt = max_dt;
        row.step_fraction = alpha;
        row.rejections = rejections;
        row.locally_limited_elements = local_limited;
        row.jacobian_refreshed = refreshed_this_step;
        row.linear_iterations = linear_iters;
        row.residual_evaluations = result.residual_evaluations;
        row.jacobian_refreshes = result.jacobian_refreshes;
        row.wall_seconds = elapsed();
        row.residual = *rec;
        result.history.push_back(row);
        result.linear_iterations += linear_iters;
        if (log_) {
            std::cout << std::scientific << std::setprecision(3) << "PTC " << step
                      << " cfl=" << cfl_used << " rel=" << rec->max_relative << " rms=" << rhat_new
                      << " alpha=" << alpha << " rej=" << rejections << " loc=" << local_limited
                      << " jac=" << refreshed_this_step << " lin=" << linear_iters
                      << " evals=" << result.residual_evaluations << " t=" << row.wall_seconds
                      << std::endl;
        }
        if (problem.on_accepted_step) {
            problem.on_accepted_step(step, u_state);
        }
        if (problem.on_accepted_record) {
            problem.on_accepted_record(result.history.back(), u_state);
        }
        if (rec->converged) {
            result.converged = true;
            result.status = PTCStatus::CONVERGED;
            result.stop_reason = "converged";
        } else if (config_.stagnation_window > 0 && step > config_.stagnation_window) {
            // Stagnation in the Newton regime (file comment).
            const int w = config_.stagnation_window;
            const auto& h = result.history;  // h[k].step == k
            bool newton_regime = true;
            double best_recent = std::numeric_limits<double>::infinity();
            for (int k = step - w + 1; k <= step; ++k) {
                newton_regime =
                    newton_regime && h[k].cfl >= config_.stagnation_cfl_fraction * config_.cfl_max;
                best_recent = std::min(best_recent, h[k].residual.max_relative);
            }
            double best_before = std::numeric_limits<double>::infinity();
            for (int k = 0; k <= step - w; ++k) {
                best_before = std::min(best_before, h[k].residual.max_relative);
            }
            if (newton_regime && best_recent > config_.stagnation_improvement * best_before) {
                const double best = std::min(best_recent, best_before);
                if (best <= config_.floor_max_relative) {
                    result.floor_reached = true;
                    result.status = PTCStatus::FLOOR_REACHED;
                    result.stop_reason = "floor";
                } else {
                    result.status = PTCStatus::STAGNATED;
                    result.stop_reason = "stagnated";
                }
                if (log_) {
                    std::cout << "PTC stop: " << result.stop_reason << " (best max_relative "
                              << best << " over the last " << w << " Newton-regime steps)"
                              << std::endl;
                }
                break;
            }
        }
    }
    if (result.stop_reason.empty()) {
        result.status = PTCStatus::MAX_STEPS;
        result.stop_reason = "max_steps";
    }
    result.state = unflatten(u, n_elem, n_basis, n_vars);
    if (linear) {
        result.numeric_factorizations = linear->numeric_factorizations();
        result.symbolic_factorizations = linear->symbolic_factorizations();
    }
    result.orders_dropped = monitor.orders_dropped();
    result.next_cfl = cfl;
    result.trust = trust;
    result.reference = monitor.measured_reference();
    result.wall_seconds = elapsed();
    return result;
}

void PseudoTransientResult::write_csv(const std::string& path) const {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("PseudoTransientResult: cannot write " + path);
    }
    const size_t n = history.empty() ? 0 : history.front().residual.per_equation.size();
    out << "step,cfl,min_dt,max_dt,step_fraction,rejections,local_limited,jacobian_refreshed,"
           "linear_iters,residual_evals,jacobian_refreshes,wall_s,total_l2,scaled_l2,max_relative,"
           "normalized_rms";
    for (size_t v = 0; v < n; ++v) {
        out << ",r_" << v;
    }
    for (size_t v = 0; v < n; ++v) {
        out << ",rhat_" << v;
    }
    out << "\n" << std::scientific << std::setprecision(10);
    for (const auto& row : history) {
        out << row.step << "," << row.cfl << "," << row.min_dt << "," << row.max_dt << ","
            << row.step_fraction << "," << row.rejections << "," << row.locally_limited_elements
            << "," << (row.jacobian_refreshed ? 1 : 0) << "," << row.linear_iterations << ","
            << row.residual_evaluations << "," << row.jacobian_refreshes << "," << row.wall_seconds
            << "," << row.residual.total_l2 << "," << row.residual.scaled_l2 << ","
            << row.residual.max_relative << "," << row.residual.normalized_rms;
        for (double value : row.residual.per_equation) {
            out << "," << value;
        }
        for (double value : row.residual.normalized) {
            out << "," << value;
        }
        out << "\n";
    }
}

std::vector<DView2> mass_matrices_from_inverse(const std::vector<DView2>& inverse) {
    std::vector<DView2> mass;
    mass.reserve(inverse.size());
    for (const DView2& block : inverse) {
        mass.push_back(invert_dense(block));
    }
    return mass;
}

double pseudo_transient_cfl_growth(const PseudoTransientConfig& config, double ratio, double alpha,
                                   int local_limited) {
    double growth = std::pow(1.0 / std::max(ratio, 1.0e-300), config.ser_exponent);
    growth = std::clamp(growth, 1.0 / config.cfl_growth_max, config.cfl_growth_max);
    const bool clean = alpha >= 1.0 && local_limited == 0;
    if (clean && ratio <= 1.0) {
        // Clean step that did not raise the residual: grow at least geometrically, so a
        // slowly decaying residual (SER ratio ~ 1) does not freeze the CFL near CFL0.
        growth = std::max(growth, config.cfl_min_growth);
    } else if (clean && config.slow_growth_tolerance > 0.0 &&
               ratio <= 1.0 + config.slow_growth_tolerance) {
        // W18: a clean step with only a slow residual rise (physical transient) keeps growing.
        growth = std::max(growth, config.slow_growth_factor);
    }
    if (alpha < 1.0) {
        growth = std::min(growth, std::max(alpha, 1.0 / config.cfl_growth_max));
    }
    return growth;
}

std::vector<double> conserved_equation_scales(const std::vector<DView2>& state,
                                              const std::vector<DView2>& mass,
                                              const std::vector<int>& momentum_components,
                                              const std::vector<int>& density_scaled) {
    if (state.empty() || mass.size() != state.size()) {
        throw std::invalid_argument("conserved_equation_scales: state / mass size mismatch");
    }
    const int n_basis = static_cast<int>(state[0].extent(0));
    const int n_vars = static_cast<int>(state[0].extent(1));
    const std::vector<double> flat = flatten(state, n_basis, n_vars);
    const std::vector<double> norms =
        SteadyResidualMonitor::per_equation_mass_l2(flat, n_vars, mass);
    std::vector<double> scales = norms;
    double momentum_sq = 0.0;
    for (int v : momentum_components) {
        momentum_sq += norms.at(v) * norms.at(v);
    }
    for (int v : momentum_components) {
        scales.at(v) = std::sqrt(momentum_sq);
    }
    for (int v : density_scaled) {
        scales.at(v) = norms.at(0);
    }
    for (double& value : scales) {
        if (!(value > 0.0)) {
            value = norms.at(0);
        }
    }
    return scales;
}

}  // namespace dgfem
