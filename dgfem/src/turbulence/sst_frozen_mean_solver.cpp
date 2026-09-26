/**
 * @file sst_frozen_mean_solver.cpp
 * @brief Frozen-mean k/omega residual assembly and SSPRK3 driver.
 */

#include "dgfem/turbulence/sst_frozen_mean_solver.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/time_integration/point_implicit_time_integrator.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace dgfem {
namespace {
constexpr double kTurbulenceFloor = 1.0e-12;
constexpr double kFractionToBoundary = 0.5;

void add_column(DView2& destination, int column_index, const DView1& contribution) {
    for (int i = 0; i < static_cast<int>(destination.extent(0)); ++i) {
        destination(i, column_index) += contribution[i];
    }
}

void copy_column(DView1& destination, const DView2& source, int column_index) {
    for (int i = 0; i < static_cast<int>(source.extent(0)); ++i) {
        destination[i] = source(i, column_index);
    }
}
}  // namespace

SSTFrozenMeanSolver::SSTFrozenMeanSolver(std::shared_ptr<DGMesh> mesh,
                                         SSTFrozenMeanTransport::MeanField mean_field,
                                         BoundaryProvider boundary_provider,
                                         double penalty_prefactor, SSTFrozenMeanModel model)
    : mesh_(std::move(mesh)), transport_(penalty_prefactor, model),
      mean_field_(std::move(mean_field)), boundary_provider_(std::move(boundary_provider)) {
    if (!mesh_ || !mesh_->get_dg_space() || !mean_field_) {
        throw std::invalid_argument("SST frozen-mean solver requires a mesh and mean field");
    }

    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    mass_inverse_blocks_.reserve(mesh_->get_n_elements());
    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        const DView2 mass = transport_.compute_density_weighted_mass_integral(
            mesh_->get_element_data(elem_id), mesh_->get_dg_space(), mean_field_);
        if (static_cast<int>(mass.extent(0)) != n_basis) {
            throw std::runtime_error("SST density-weighted mass has an unexpected size");
        }
        mass_inverse_blocks_.push_back(invert_dense(mass));
    }
}

DView1 SSTFrozenMeanSolver::column(const DView2& state, int variable) {
    DView1 result("sst_state_column", state.extent(0));
    copy_column(result, state, variable);
    return result;
}

void SSTFrozenMeanSolver::validate_state(const State& state, const char* name) const {
    if (static_cast<int>(state.size()) != mesh_->get_n_elements()) {
        throw std::invalid_argument(std::string("SST ") + name +
                                    " must contain one view per mesh element");
    }
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    for (const DView2& element : state) {
        if (static_cast<int>(element.extent(0)) != n_basis || element.extent(1) != 2) {
            throw std::invalid_argument(std::string("SST ") + name +
                                        " views must have shape (n_basis, 2)");
        }
    }
}

SSTFrozenMeanSolver::State
SSTFrozenMeanSolver::assemble_spatial_residual(const State& state) const {
    validate_state(state, "state");
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    State residual(mesh_->get_n_elements());
    for (DView2& element : residual) {
        element = DView2("sst_spatial_residual", n_basis, 2);
    }

    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        const auto local = transport_.compute_volume_residual(
            mesh_->get_element_data(elem_id), mesh_->get_dg_space(), column(state[elem_id], 0),
            column(state[elem_id], 1), mean_field_);
        add_column(residual[elem_id], 0, local.turbulent_kinetic_energy);
        add_column(residual[elem_id], 1, local.specific_dissipation_rate);
    }

    for (const auto& face : mesh_->get_interior_faces()) {
        const auto local = transport_.compute_interior_face_residual(
            face.elem_L, face.face_L, face.elem_R, face.face_R, mesh_,
            column(state[face.elem_L], 0), column(state[face.elem_L], 1),
            column(state[face.elem_R], 0), column(state[face.elem_R], 1), mean_field_,
            face.permutation);
        add_column(residual[face.elem_L], 0, local.turbulent_kinetic_energy_L);
        add_column(residual[face.elem_L], 1, local.specific_dissipation_rate_L);
        add_column(residual[face.elem_R], 0, local.turbulent_kinetic_energy_R);
        add_column(residual[face.elem_R], 1, local.specific_dissipation_rate_R);
    }

    for (const auto& [elem_id, face_id] : mesh_->get_boundary_faces()) {
        const SSTFrozenMeanBoundaryData boundary =
            boundary_provider_ ? boundary_provider_(elem_id, face_id) : SSTFrozenMeanBoundaryData{};
        const auto local = transport_.compute_boundary_face_residual(
            elem_id, face_id, mesh_, column(state[elem_id], 0), column(state[elem_id], 1),
            mean_field_, boundary);
        add_column(residual[elem_id], 0, local.turbulent_kinetic_energy);
        add_column(residual[elem_id], 1, local.specific_dissipation_rate);
    }
    return residual;
}

SSTFrozenMeanSolver::State SSTFrozenMeanSolver::compute_rhs(const State& state) const {
    const State residual = assemble_spatial_residual(state);
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    State rhs(mesh_->get_n_elements());
    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        rhs[elem_id] = DView2("sst_rhs", n_basis, 2);
        for (int variable = 0; variable < 2; ++variable) {
            const DView1 residual_column = column(residual[elem_id], variable);
            DView1 rhs_column("sst_rhs_column", n_basis);
            gemv('N', -1.0, mass_inverse_blocks_[elem_id], residual_column, 0.0, rhs_column);
            for (int i = 0; i < n_basis; ++i) {
                rhs[elem_id](i, variable) = rhs_column[i];
            }
        }
    }
    return rhs;
}

std::vector<DynVec> SSTFrozenMeanSolver::source_jacobian_diag(const State& state) const {
    validate_state(state, "state");
    const auto dg_space = mesh_->get_dg_space();
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(phi.extent(0));
    std::vector<DynVec> jacobian(mesh_->get_n_elements(), DynVec(2));
    for (DynVec& element : jacobian) {
        element[0] = 0.0;
        element[1] = 0.0;
    }

    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);
        const DView1 k_coefficients = column(state[elem_id], 0);
        const DView1 omega_coefficients = column(state[elem_id], 1);
        for (int q = 0; q < n_quad; ++q) {
            double k = 0.0;
            double omega = 0.0;
            Vec2 grad_k{0.0, 0.0};
            Vec2 grad_omega{0.0, 0.0};
            for (int basis = 0; basis < static_cast<int>(phi.extent(1)); ++basis) {
                const Vec2 grad_basis =
                    row2(elem_data.dphi_dx_vol, q * static_cast<int>(phi.extent(1)) + basis);
                k += k_coefficients[basis] * phi(q, basis);
                omega += omega_coefficients[basis] * phi(q, basis);
                grad_k += k_coefficients[basis] * grad_basis;
                grad_omega += omega_coefficients[basis] * grad_basis;
            }
            SSTFrozenMeanState model_state;
            const auto fields = mean_field_(row2(elem_data.quad_points_vol, q));
            model_state.density = fields.density;
            model_state.turbulent_kinetic_energy = k;
            model_state.specific_dissipation_rate = omega;
            model_state.molecular_viscosity = fields.molecular_viscosity;
            model_state.wall_distance = fields.wall_distance;
            model_state.strain_rate = fields.strain_rate;
            model_state.vorticity = fields.vorticity;
            model_state.velocity_divergence = fields.velocity_divergence;
            model_state.grad_turbulent_kinetic_energy = grad_k;
            model_state.grad_specific_dissipation_rate = grad_omega;
            const auto evaluation = transport_.model().evaluate(model_state);
            // Only pointwise destruction is represented here. Production and cross-diffusion are
            // left explicit because their Jacobians are state/gradient coupled rather than
            // diagonal. Taking the strongest local rate gives a conservative element estimate.
            jacobian[elem_id][0] =
                std::min(jacobian[elem_id][0], -SSTFrozenMeanModel::beta_star() * omega);
            jacobian[elem_id][1] =
                std::min(jacobian[elem_id][1], -2.0 * evaluation.coefficients.beta * omega);
        }
    }
    return jacobian;
}

bool SSTFrozenMeanSolver::admissible_trial(const State& state, const State& delta,
                                           double alpha) const {
    validate_state(state, "base state");
    validate_state(delta, "state increment");
    const auto dg_space = mesh_->get_dg_space();
    // Every point where the transport evaluates the closure: the volume quadrature points and
    // the face-quadrature traces of every local face (a DG polynomial can violate a bound on
    // the element boundary while staying admissible at the interior points).
    std::vector<const DView2*> tables{&dg_space->get_volume_basis_values()};
    for (const DView2& phi_face : dg_space->get_face_basis_values()) {
        tables.push_back(&phi_face);
    }
    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        for (const DView2* table : tables) {
            const DView2& phi = *table;
            for (int q = 0; q < static_cast<int>(phi.extent(0)); ++q) {
                double candidate_k = 0.0;
                double base_omega = 0.0;
                double candidate_omega = 0.0;
                for (int basis = 0; basis < static_cast<int>(phi.extent(1)); ++basis) {
                    const double basis_value = phi(q, basis);
                    base_omega += basis_value * state[elem_id](basis, 1);
                    candidate_k +=
                        basis_value * (state[elem_id](basis, 0) + alpha * delta[elem_id](basis, 0));
                    candidate_omega +=
                        basis_value * (state[elem_id](basis, 1) + alpha * delta[elem_id](basis, 1));
                }
                // D7: k only has to be finite (the closure clips k_bar = max(k, 0)).
                if (!is_finite_strict(candidate_k) || !is_finite_strict(base_omega) ||
                    !is_finite_strict(candidate_omega) || base_omega <= kTurbulenceFloor ||
                    candidate_omega < kFractionToBoundary * base_omega ||
                    candidate_omega <= kTurbulenceFloor) {
                    return false;
                }
            }
        }
    }
    return true;
}

double SSTFrozenMeanSolver::max_admissible_step(const State& state, const State& delta) const {
    if (!admissible_trial(state, delta, 0.0)) {
        throw std::invalid_argument("SST frozen-mean base state is not admissible");
    }
    if (admissible_trial(state, delta, 1.0)) {
        return 1.0;
    }
    double lower = 0.0;
    double upper = 1.0;
    for (int iteration = 0; iteration < 60; ++iteration) {
        const double midpoint = 0.5 * (lower + upper);
        if (admissible_trial(state, delta, midpoint)) {
            lower = midpoint;
        } else {
            upper = midpoint;
        }
    }
    return lower;
}

SSTFrozenMeanSolver::State SSTFrozenMeanSolver::advance(const State& state,
                                                        const std::vector<double>& dt) const {
    validate_state(state, "state");
    if (dt.size() != state.size()) {
        throw std::invalid_argument("SST frozen-mean timestep vector size mismatch");
    }
    for (double value : dt) {
        if (!is_finite_strict(value) || value <= 0.0) {
            throw std::invalid_argument("SST frozen-mean timesteps must be finite and positive");
        }
    }

    SSPRK3TimeIntegrator integrator;
    ResidualContext context;
    context.rhs_func = [this](const State& current) { return compute_rhs(current); };
    context.rhs_at_u_n = compute_rhs(state);
    context.max_physical_step = [this](const State& current, const State& delta) {
        const double alpha = max_admissible_step(current, delta);
        stats_.record_step_fraction(alpha);
        return alpha;
    };
    State next = integrator.step(state, dt, context);
    ++stats_.steps;
    stats_.set_closure_counts(transport_.model().activation_counts());
    return next;
}

SSTFrozenMeanSolver::State
SSTFrozenMeanSolver::advance_point_implicit(const State& state,
                                            const std::vector<double>& dt) const {
    validate_state(state, "state");
    if (dt.size() != state.size()) {
        throw std::invalid_argument("SST frozen-mean timestep vector size mismatch");
    }
    for (double value : dt) {
        if (!is_finite_strict(value) || value <= 0.0) {
            throw std::invalid_argument("SST frozen-mean timesteps must be finite and positive");
        }
    }

    PointImplicitTimeIntegrator integrator;
    ResidualContext context;
    context.rhs_func = [this](const State& current) { return compute_rhs(current); };
    context.rhs_at_u_n = compute_rhs(state);
    context.source_jacobian_diag_func = [this](const State& current) {
        return source_jacobian_diag(current);
    };
    context.max_physical_step = [this](const State& current, const State& delta) {
        const double alpha = max_admissible_step(current, delta);
        stats_.record_step_fraction(alpha);
        return alpha;
    };
    State next = integrator.step(state, dt, context);
    ++stats_.steps;
    stats_.set_closure_counts(transport_.model().activation_counts());
    return next;
}

void SSTFrozenMeanSolver::reset_step_control_stats() const {
    stats_ = SSTStepControlStats{};
    transport_.model().reset_activation_counts();
}

}  // namespace dgfem
