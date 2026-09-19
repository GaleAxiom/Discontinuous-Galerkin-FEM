/**
 * @file scalar_advection_diffusion_solver.cpp
 * @brief Stationary solver wrapper for the generic scalar SIPG operator.
 */

#include "dgfem/solver/scalar_advection_diffusion_solver.hpp"

#include <Amesos2.hpp>
#include <cmath>

#include <sstream>
#include <stdexcept>

namespace dgfem {

using Stage = DGSolverBase::Stage;

ScalarAdvectionDiffusionDGSolver::ScalarAdvectionDiffusionDGSolver(
    std::shared_ptr<DGMesh> mesh,
    ScalarAdvectionDiffusionWeakFormulation::VelocityField advection_velocity,
    ScalarAdvectionDiffusionWeakFormulation::DiffusionCoefficient diffusion_coefficient,
    double penalty_prefactor, ScalarDiffusionBoundaryType diffusion_boundary)
    : DGSolverBase(std::move(mesh), "ScalarAdvectionDiffusion"),
      weak_form_(std::make_shared<ScalarAdvectionDiffusionWeakFormulation>(
          std::move(advection_velocity), std::move(diffusion_coefficient), penalty_prefactor,
          diffusion_boundary)) {
    assembler_ = std::make_shared<DGAssembler>(mesh_, weak_form_);
}

ScalarAdvectionDiffusionDGSolver::ScalarAdvectionDiffusionDGSolver(
    std::shared_ptr<DGMesh> mesh, const Vec2& advection_velocity, double diffusion,
    double penalty_prefactor, ScalarDiffusionBoundaryType diffusion_boundary)
    : ScalarAdvectionDiffusionDGSolver(
          std::move(mesh), [advection_velocity](const Vec2&) { return advection_velocity; },
          [diffusion](const Vec2&) { return diffusion; }, penalty_prefactor, diffusion_boundary) {}

DView1 ScalarAdvectionDiffusionDGSolver::compute_source_integral(
    int elem_id, const std::function<double(const Vec2&)>& source) const {
    const auto dg_space = mesh_->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    DView1 result("scalar_source", n_basis);
    if (!source) {
        return result;
    }

    const auto& elem_data = mesh_->get_element_data(elem_id);
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const auto mapping = dg_space->get_mapping();
    const DView2 vertices = mesh_->get_element_vertices(elem_id);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 xi = row2(dg_space->get_volume_quad()->points, q);
        const Vec2 x = mapping->map_to_physical(vertices, xi);
        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        const double value = source(x);
        for (int i = 0; i < n_basis; ++i) {
            result[i] += weight * value * phi(q, i);
        }
    }
    return result;
}

DView1 ScalarAdvectionDiffusionDGSolver::solve(std::function<double(const Vec2&)> source,
                                               std::function<double(const Vec2&)> boundary) {
    begin_stage(Stage::Assembly);
    assembler_->assemble(nullptr, std::move(boundary));
    if (source) {
        for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
            assembler_->add_to_rhs(elem_id, compute_source_integral(elem_id, source));
        }
    }
    end_stage(Stage::Assembly);

    const auto matrix = assembler_->get_system_matrix();
    const auto rhs = assembler_->get_rhs();
    if (matrix->getGlobalNumRows() == 0) {
        throw std::runtime_error("Scalar advection-diffusion system matrix is empty");
    }

    begin_stage(Stage::Solve);
    auto solution = Teuchos::rcp(new TpetraMultiVector(rhs->getMap(), 1));
    solution->putScalar(0.0);
    auto solver = Amesos2::create<TpetraCrsMatrix, TpetraMultiVector>(
        "klu2", matrix, solution, Teuchos::rcp_const_cast<TpetraMultiVector>(rhs));
    try {
        solver->symbolicFactorization().numericFactorization().solve();
    } catch (const std::exception& error) {
        throw std::runtime_error(std::string("Scalar advection-diffusion solve failed: ") +
                                 error.what());
    }
    end_stage(Stage::Solve);

    assembler_->distribute_solution(*solution);
    increment_output_frames();
    return tpetra_to_view(*solution);
}

Teuchos::RCP<const TpetraCrsMatrix> ScalarAdvectionDiffusionDGSolver::get_system_matrix() const {
    return assembler_->get_system_matrix();
}

Teuchos::RCP<const TpetraMultiVector> ScalarAdvectionDiffusionDGSolver::get_rhs() const noexcept {
    return assembler_->get_rhs();
}

std::map<std::string, double> ScalarAdvectionDiffusionDGSolver::compute_error(
    std::function<double(const Vec2&)> exact_solution,
    std::function<Vec2(const Vec2&)> exact_gradient) const {
    if (!exact_solution) {
        throw std::invalid_argument("An exact scalar solution is required for error evaluation");
    }

    double l2_squared = 0.0;
    double h1_seminorm_squared = 0.0;
    const auto dg_space = mesh_->get_dg_space();
    const auto mapping = dg_space->get_mapping();
    const auto solution = mesh_->get_solution();
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();

    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);
        const DView1 coefficients = solution->get_element_coeffs(elem_id, 0);
        const DView2 vertices = mesh_->get_element_vertices(elem_id);
        const int n_basis = dg_space->get_basis()->get_n_basis();
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const Vec2 xi = row2(dg_space->get_volume_quad()->points, q);
            const Vec2 x = mapping->map_to_physical(vertices, xi);
            double numerical = 0.0;
            Vec2 numerical_gradient{0.0, 0.0};
            for (int i = 0; i < n_basis; ++i) {
                numerical += coefficients[i] * phi(q, i);
                numerical_gradient +=
                    coefficients[i] * row2(elem_data.dphi_dx_vol, q * n_basis + i);
            }
            const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
            l2_squared += weight * std::pow(numerical - exact_solution(x), 2.0);
            if (exact_gradient) {
                const Vec2 difference = numerical_gradient - exact_gradient(x);
                h1_seminorm_squared += weight * dot(difference, difference);
            }
        }
    }

    return {{"L2", std::sqrt(l2_squared)}, {"H1", std::sqrt(l2_squared + h1_seminorm_squared)}};
}

}  // namespace dgfem
