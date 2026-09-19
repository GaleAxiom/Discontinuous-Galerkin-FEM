/**
 * @file scalar_advection_diffusion_solver.hpp
 * @brief Stationary solver wrapper for the generic scalar SIPG operator.
 */

#pragma once

#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/weak_forms/scalar_advection_diffusion_weak_formulation.hpp"

#include <functional>
#include <map>

namespace dgfem {

/**
 * @brief Assembles and solves the stationary scalar advection-diffusion problem.
 *
 * This deliberately remains separate from the compressible solver hierarchy.  It exists to
 * verify the variable-coefficient SIPG layer with manufactured solutions and is also the
 * natural spatial-operator harness for later frozen-mean turbulence transport tests.
 */
class ScalarAdvectionDiffusionDGSolver : public DGSolverBase {
public:
    ScalarAdvectionDiffusionDGSolver(
        std::shared_ptr<DGMesh> mesh,
        ScalarAdvectionDiffusionWeakFormulation::VelocityField advection_velocity,
        ScalarAdvectionDiffusionWeakFormulation::DiffusionCoefficient diffusion_coefficient,
        double penalty_prefactor = 10.0,
        ScalarDiffusionBoundaryType diffusion_boundary = ScalarDiffusionBoundaryType::DIRICHLET);

    ScalarAdvectionDiffusionDGSolver(
        std::shared_ptr<DGMesh> mesh, const Vec2& advection_velocity, double diffusion,
        double penalty_prefactor = 10.0,
        ScalarDiffusionBoundaryType diffusion_boundary = ScalarDiffusionBoundaryType::DIRICHLET);

    [[nodiscard]] DView1 solve(std::function<double(const Vec2&)> source = nullptr,
                               std::function<double(const Vec2&)> boundary = nullptr);

    [[nodiscard]] Teuchos::RCP<const TpetraCrsMatrix> get_system_matrix() const override;
    [[nodiscard]] Teuchos::RCP<const TpetraMultiVector> get_rhs() const noexcept;

    [[nodiscard]] std::map<std::string, double>
    compute_error(std::function<double(const Vec2&)> exact_solution,
                  std::function<Vec2(const Vec2&)> exact_gradient = nullptr) const;

private:
    [[nodiscard]] DView1
    compute_source_integral(int elem_id, const std::function<double(const Vec2&)>& source) const;

    std::shared_ptr<ScalarAdvectionDiffusionWeakFormulation> weak_form_;
};

}  // namespace dgfem
