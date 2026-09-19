/**
 * @file sst_boundary.hpp
 * @brief Explicit boundary contract for the two SST transport variables.
 */

#pragma once

#include "dgfem/weak_forms/scalar_advection_diffusion_weak_formulation.hpp"

#include <functional>

namespace dgfem {

/**
 * @brief Diffusive and inflow data for k and omega on one coupled SST boundary face.
 *
 * Values are primitive k and omega. The coupled residual combines these data with the mean-flow
 * BoundaryConditionEuler object and converts them to conservative rho*k and rho*omega traces using
 * the selected mean ghost density. Missing data are rejected; an absent callback must never
 * silently turn a turbulence boundary into zero turbulence.
 */
struct SSTTurbulenceBoundaryData {
    ScalarDiffusionBoundaryType k_diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    ScalarDiffusionBoundaryType omega_diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    double k_robin_alpha = 0.0;
    double omega_robin_alpha = 0.0;
    std::function<double(const Vec2&)> k_value;
    std::function<double(const Vec2&)> omega_value;
    std::function<double(const Vec2&)> k_advective_inflow;
    std::function<double(const Vec2&)> omega_advective_inflow;

    void validate() const;
    [[nodiscard]] double evaluate_k(const Vec2& x) const;
    [[nodiscard]] double evaluate_omega(const Vec2& x) const;
    [[nodiscard]] double evaluate_k_inflow(const Vec2& x) const;
    [[nodiscard]] double evaluate_omega_inflow(const Vec2& x) const;
};

using SSTBoundaryProvider =
    std::function<SSTTurbulenceBoundaryData(int elem_id, int face_id)>;

}  // namespace dgfem
