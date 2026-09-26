/**
 * @file sst_decaying_turbulence.cpp
 * @brief Decaying homogeneous turbulence verification case for the coupled six-state SST path.
 */

#include "dgfem/diagnostics/sst_decaying_turbulence.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/turbulence/sst_frozen_mean_model.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"
#include "dgfem/utils/mesh_creation.hpp"
#include "dgfem/weak_forms/euler_weak_formulation.hpp"

#include <cmath>

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dgfem {
namespace {

constexpr int kVars = SSTStateLayout::N_VARIABLES;

/** L2 projection of a constant 6-vector onto one element's DG basis (small dense solve). */
DView2 project_constant(const std::shared_ptr<DGMesh>& mesh, int elem_id,
                        const std::array<double, kVars>& values) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& elem = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(static_cast<size_t>(n_basis * n_basis), 0.0);
    std::vector<double> rhs(static_cast<size_t>(n_basis * kVars), 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int v = 0; v < kVars; ++v) {
                rhs[i * kVars + v] += w * phi(q, i) * values[v];
            }
        }
    }
    for (int c = 0; c < n_basis; ++c) {
        for (int r = c + 1; r < n_basis; ++r) {
            const double factor = mass[r * n_basis + c] / mass[c * n_basis + c];
            for (int k = c; k < n_basis; ++k) {
                mass[r * n_basis + k] -= factor * mass[c * n_basis + k];
            }
            for (int v = 0; v < kVars; ++v) {
                rhs[r * kVars + v] -= factor * rhs[c * kVars + v];
            }
        }
    }
    DView2 coefficients("sst_decay_initial", n_basis, kVars);
    for (int r = n_basis - 1; r >= 0; --r) {
        for (int v = 0; v < kVars; ++v) {
            double value = rhs[r * kVars + v];
            for (int k = r + 1; k < n_basis; ++k) {
                value -= mass[r * n_basis + k] * coefficients(k, v);
            }
            coefficients(r, v) = value / mass[r * n_basis + r];
        }
    }
    return coefficients;
}

/** Primitive point values plus the model evaluation at one volume quadrature point. */
struct PointValues {
    double rho = 0.0;
    double u = 0.0;
    double v = 0.0;
    double p = 0.0;
    double k = 0.0;
    double omega = 0.0;
    double log_omega = 0.0;
    SSTFrozenMeanEvaluation evaluation;
};

}  // namespace

SSTDecayingTurbulenceCase::SSTDecayingTurbulenceCase(
    const SSTDecayingTurbulenceParameters& parameters)
    : parameters_(parameters) {
    const auto& prm = parameters_;
    if (prm.k0 <= 0.0 || prm.omega0 <= 0.0 || prm.omega_ref <= 0.0 || prm.density <= 0.0 ||
        prm.pressure <= 0.0 || prm.wall_distance <= 0.0 || prm.expected_F1 < 0.0 ||
        prm.expected_F1 > 1.0) {
        throw std::invalid_argument("SST decaying turbulence: invalid parameters");
    }
    mesh_ = MeshCreator::create_rectangular_mesh(prm.dx, prm.use_triangles, prm.xmin, prm.xmax,
                                                 prm.ymin, prm.ymax);
    mesh_->initialize_dg_space(
        std::make_shared<DGSpace>(prm.use_triangles ? "triangle" : "quad", prm.order), kVars);
    mesh_->set_periodic_boundaries("Left", "Right");
    mesh_->set_periodic_boundaries("Bottom", "Top");

    // Fully periodic: every face is an interior (paired) face, so the boundary provider is never
    // called. It throws to make an unexpected boundary face loud rather than silently supplied.
    SSTBoundaryProvider no_boundaries = [](int, int) -> SSTTurbulenceBoundaryData {
        throw std::logic_error("SST decaying turbulence mesh must be fully periodic");
    };
    const double d = prm.wall_distance;
    operator_ = std::make_shared<SSTCoupledResidualOperator>(
        prm.gamma, prm.molecular_viscosity, prm.prandtl, prm.turbulent_prandtl,
        prm.penalty_prefactor, [d](const Vec2&) { return d; }, std::move(no_boundaries),
        prm.turbulent_flux_scale, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        prm.omega_variable, prm.omega_ref);
    solver_ = std::make_unique<SSTCoupledSolver>(mesh_, operator_);
}

SSTCoupledSolver::State SSTDecayingTurbulenceCase::initial_state() const {
    const auto& prm = parameters_;
    const Vec4 mean = primitive_to_conserved(
        Vec4{prm.density, prm.velocity_x, prm.velocity_y, prm.pressure}, prm.gamma);
    const std::array<double, kVars> values{mean[0],
                                           mean[1],
                                           mean[2],
                                           mean[3],
                                           prm.density * prm.k0,
                                           prm.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA
                                               ? prm.density * std::log(prm.omega0 / prm.omega_ref)
                                               : prm.density * prm.omega0};
    SSTCoupledSolver::State state;
    state.reserve(mesh_->get_n_elements());
    for (int e = 0; e < mesh_->get_n_elements(); ++e) {
        state.push_back(project_constant(mesh_, e, values));
    }
    return state;
}

double SSTDecayingTurbulenceCase::analytic_beta() const noexcept {
    const double F1 = parameters_.expected_F1;
    return F1 * SSTFrozenMeanModel::beta_inner() + (1.0 - F1) * SSTFrozenMeanModel::beta_outer();
}

double SSTDecayingTurbulenceCase::exact_omega(double t) const noexcept {
    const double omega0 = parameters_.omega0;
    return omega0 / (1.0 + analytic_beta() * omega0 * t);
}

double SSTDecayingTurbulenceCase::exact_k(double t) const noexcept {
    const double beta = analytic_beta();
    return parameters_.k0 *
           std::pow(1.0 + beta * parameters_.omega0 * t, -SSTFrozenMeanModel::beta_star() / beta);
}

SSTDecaySample SSTDecayingTurbulenceCase::sample(const SSTCoupledSolver::State& state,
                                                 double t) const {
    const auto& prm = parameters_;
    const auto space = mesh_->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int n_q = static_cast<int>(weights.extent(0));
    // Same closure configuration as the solver (production form, realizability), separate
    // counters so that sampling does not pollute the solver's activation counts.
    const SSTFrozenMeanModel& solver_model = operator_->model();
    const SSTFrozenMeanModel model(solver_model.production_form(), solver_model.realizability());
    const bool log_path = prm.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA;

    std::vector<PointValues> points;
    std::vector<double> point_weights;
    points.reserve(static_cast<size_t>(mesh_->get_n_elements() * n_q));
    for (int e = 0; e < mesh_->get_n_elements(); ++e) {
        const auto& elem = mesh_->get_element_data(e);
        const DView2& c = state[e];
        for (int q = 0; q < n_q; ++q) {
            std::array<double, kVars> U{};
            std::array<Vec2, kVars> G{};
            for (int i = 0; i < n_basis; ++i) {
                const Vec2 grad_phi = row2(elem.dphi_dx_vol, q * n_basis + i);
                for (int v = 0; v < kVars; ++v) {
                    U[v] += phi(q, i) * c(i, v);
                    G[v] += c(i, v) * grad_phi;
                }
            }
            PointValues point;
            point.rho = U[SSTStateLayout::DENSITY];
            point.u = U[SSTStateLayout::MOMENTUM_X] / point.rho;
            point.v = U[SSTStateLayout::MOMENTUM_Y] / point.rho;
            point.p =
                (prm.gamma - 1.0) * (U[SSTStateLayout::MEAN_TOTAL_ENERGY] -
                                     0.5 * point.rho * (point.u * point.u + point.v * point.v));
            point.k = U[SSTStateLayout::DENSITY_K] / point.rho;
            const double phi5 = U[SSTStateLayout::DENSITY_OMEGA] / point.rho;
            point.omega = log_path ? prm.omega_ref * std::exp(phi5) : phi5;
            point.log_omega = log_path ? phi5 : std::log(phi5 / prm.omega_ref);

            // Same primitive-gradient and strain/vorticity construction as the residual.
            const Vec2 grad_rho = G[SSTStateLayout::DENSITY];
            Vec2 grad_u = G[SSTStateLayout::MOMENTUM_X] - point.u * grad_rho;
            Vec2 grad_v = G[SSTStateLayout::MOMENTUM_Y] - point.v * grad_rho;
            grad_u /= point.rho;
            grad_v /= point.rho;
            Vec2 grad_k = G[SSTStateLayout::DENSITY_K] - point.k * grad_rho;
            Vec2 grad_phi5 = G[SSTStateLayout::DENSITY_OMEGA] - phi5 * grad_rho;
            grad_k /= point.rho;
            grad_phi5 /= point.rho;
            if (log_path) {
                SSTLogOmegaState log_state;
                log_state.density = point.rho;
                log_state.turbulent_kinetic_energy = point.k;
                log_state.log_omega = phi5;
                log_state.omega_ref = prm.omega_ref;
                log_state.molecular_viscosity = prm.molecular_viscosity;
                log_state.wall_distance = prm.wall_distance;
                log_state.strain_xx = grad_u[0];
                log_state.strain_yy = grad_v[1];
                log_state.strain_xy = 0.5 * (grad_u[1] + grad_v[0]);
                log_state.vorticity = std::abs(grad_v[0] - grad_u[1]);
                log_state.grad_turbulent_kinetic_energy = grad_k;
                log_state.grad_log_omega = grad_phi5;
                point.evaluation = model.evaluate_log_omega(log_state).closure;
                points.push_back(point);
                point_weights.push_back(weights[q] * std::abs(elem.J_det_vol(q, 0)));
                continue;
            }
            const Vec2 grad_omega = grad_phi5;
            SSTFrozenMeanState model_state;
            model_state.density = point.rho;
            model_state.turbulent_kinetic_energy = point.k;
            model_state.specific_dissipation_rate = point.omega;
            model_state.molecular_viscosity = prm.molecular_viscosity;
            model_state.wall_distance = prm.wall_distance;
            model_state.strain_rate = std::sqrt(
                std::max(0.0, grad_u[0] * grad_u[0] + grad_v[1] * grad_v[1] +
                                  0.5 * (grad_u[1] + grad_v[0]) * (grad_u[1] + grad_v[0])));
            model_state.vorticity = std::abs(grad_v[0] - grad_u[1]);
            model_state.velocity_divergence = grad_u[0] + grad_v[1];
            model_state.grad_turbulent_kinetic_energy = grad_k;
            model_state.grad_specific_dissipation_rate = grad_omega;
            point.evaluation = model.evaluate(model_state);
            points.push_back(point);
            point_weights.push_back(weights[q] * std::abs(elem.J_det_vol(q, 0)));
        }
    }

    double area = 0.0;
    std::array<double, 7> sums{};  // rho, u, v, p, k, omega, log omega
    for (size_t n = 0; n < points.size(); ++n) {
        const auto& pt = points[n];
        const double w = point_weights[n];
        area += w;
        sums[0] += w * pt.rho;
        sums[1] += w * pt.u;
        sums[2] += w * pt.v;
        sums[3] += w * pt.p;
        sums[4] += w * pt.k;
        sums[5] += w * pt.omega;
        sums[6] += w * pt.log_omega;
    }
    std::array<double, 7> means{};
    for (int i = 0; i < 7; ++i) {
        means[i] = sums[i] / area;
    }

    SSTDecaySample s;
    s.t = t;
    s.k_mean = means[4];
    s.omega_mean = means[5];
    s.k_exact = exact_k(t);
    s.omega_exact = exact_omega(t);
    s.log_omega_mean = means[6];
    s.log_omega_exact = std::log(s.omega_exact / prm.omega_ref);
    s.k_rel_error = (s.k_mean - s.k_exact) / s.k_exact;
    s.omega_rel_error = (s.omega_mean - s.omega_exact) / s.omega_exact;
    s.rho_mean_drift = means[0] - prm.density;
    s.u_mean_drift = means[1] - prm.velocity_x;
    s.v_mean_drift = means[2] - prm.velocity_y;
    s.p_mean_drift = means[3] - prm.pressure;
    s.F1_min = std::numeric_limits<double>::infinity();
    s.F1_max = -std::numeric_limits<double>::infinity();
    s.beta_min = std::numeric_limits<double>::infinity();
    s.beta_max = -std::numeric_limits<double>::infinity();
    for (const auto& pt : points) {
        s.rho_max_deviation = std::max(s.rho_max_deviation, std::abs(pt.rho - means[0]));
        s.u_max_deviation = std::max(s.u_max_deviation, std::abs(pt.u - means[1]));
        s.v_max_deviation = std::max(s.v_max_deviation, std::abs(pt.v - means[2]));
        s.p_max_deviation = std::max(s.p_max_deviation, std::abs(pt.p - means[3]));
        s.k_max_deviation = std::max(s.k_max_deviation, std::abs(pt.k - means[4]));
        s.omega_max_deviation = std::max(s.omega_max_deviation, std::abs(pt.omega - means[5]));
        s.F1_min = std::min(s.F1_min, pt.evaluation.coefficients.F1);
        s.F1_max = std::max(s.F1_max, pt.evaluation.coefficients.F1);
        s.beta_min = std::min(s.beta_min, pt.evaluation.coefficients.beta);
        s.beta_max = std::max(s.beta_max, pt.evaluation.coefficients.beta);
        s.production_k_max =
            std::max(s.production_k_max, std::abs(pt.evaluation.sources.production_k));
    }
    return s;
}

std::vector<SSTDecaySample>
SSTDecayingTurbulenceCase::run(SSTDecayIntegrator integrator, double t_final, int n_steps,
                               int sample_every, SSTCoupledSolver::State* final_state) const {
    if (n_steps <= 0 || sample_every <= 0 || !(t_final > 0.0)) {
        throw std::invalid_argument("SST decaying turbulence run: invalid step parameters");
    }
    const double dt = t_final / n_steps;
    const std::vector<double> dts(static_cast<size_t>(mesh_->get_n_elements()), dt);
    SSTCoupledSolver::State state = initial_state();
    std::vector<SSTDecaySample> samples;
    samples.push_back(sample(state, 0.0));
    for (int step = 1; step <= n_steps; ++step) {
        state = integrator == SSTDecayIntegrator::SSPRK3
                    ? solver_->advance(state, dts)
                    : solver_->advance_point_implicit(state, dts);
        if (step % sample_every == 0 || step == n_steps) {
            // t = step*dt (not accumulated) so the final sample sits exactly at t_final.
            samples.push_back(sample(state, step == n_steps ? t_final : step * dt));
        }
    }
    if (final_state != nullptr) {
        *final_state = std::move(state);
    }
    return samples;
}

}  // namespace dgfem
