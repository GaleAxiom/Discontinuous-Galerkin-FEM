/**
 * @file sst_coupled_residual.hpp
 * @brief Standalone six-state SST residual operator.
 */

#pragma once

#include "dgfem/solver/dg_residual_operator.hpp"
#include "dgfem/turbulence/sst_boundary.hpp"
#include "dgfem/turbulence/sst_frozen_mean_model.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include <atomic>
#include <functional>
#include <memory>

namespace dgfem {

/**
 * @brief U6 residual operator that keeps the existing four-state path independent.
 *
 * This first coupled operator assembles the existing laminar mean-flow residual for variables
 * 0--3 and conservative rho*k/rho*omega advection, variable-coefficient SIPG diffusion, and SST
 * sources for variables 4--5. Turbulent momentum stress and heat flux are intentionally not part
 * of this first transport gate; they are added only after this path passes its conservation and
 * zero-state tests.
 */
class SSTCoupledResidualOperator final : public DGResidualOperator {
public:
    using WallDistanceField = std::function<double(const Vec2&)>;

    /**
     * Default wall-distance floor d_min. The spec (sst_model_specification.md, "Blending and
     * eddy viscosity") makes the floor an implementation parameter to be recorded in diagnostics
     * and tests. The residual evaluates the closure at wall-face quadrature points where the
     * geometric distance is exactly zero; there d = max(d(x), d_min) drives F1, F2 -> 1 (the
     * correct near-wall limits) while keeping 500 nu/(d^2 omega) finite.
     */
    static constexpr double kDefaultWallDistanceFloor = 1.0e-8;

    /**
     * @param wall_distance Required pointwise wall distance d(x) >= 0 (for example
     *        make_wall_distance_field(mesh) from dgfem/diagnostics/wall_distance.hpp). An empty
     *        field is rejected; there is no silent default. Values below wall_distance_floor
     *        (including d = 0 on wall faces) are raised to the floor and counted.
     * @param wall_distance_floor Positive floor d_min (see kDefaultWallDistanceFloor).
     */
    SSTCoupledResidualOperator(double gamma = 1.4, double molecular_viscosity = 1.0e-3,
                               double prandtl = 0.72, double turbulent_prandtl = 0.9,
                               double penalty_prefactor = 5.0, WallDistanceField wall_distance = {},
                               SSTBoundaryProvider boundary_provider = {},
                               double turbulent_flux_scale = 1.0,
                               double wall_distance_floor = kDefaultWallDistanceFloor);

    [[nodiscard]] int get_n_vars() const noexcept override { return 6; }

    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& state,
                                         const ElementData& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const override;

    [[nodiscard]] DView2
    boundary_face_residual(int elem_id, int face_id, const DView2& state, const FaceData& face_data,
                           std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                           std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] double gamma() const noexcept { return gamma_; }
    [[nodiscard]] double molecular_viscosity() const noexcept { return molecular_viscosity_; }
    [[nodiscard]] double turbulent_prandtl() const noexcept { return turbulent_prandtl_; }
    [[nodiscard]] double turbulent_flux_scale() const noexcept { return turbulent_flux_scale_; }
    [[nodiscard]] double wall_distance_floor() const noexcept { return wall_distance_floor_; }
    /** Number of closure evaluations (volume and face points) at which the floor was applied. */
    [[nodiscard]] long wall_distance_floor_activations() const noexcept {
        return wall_distance_floor_activations_->load(std::memory_order_relaxed);
    }

    /**
     * @brief Conservative diagonal destruction-rate estimate for point-implicit SSPRK stages.
     *
     * Production and cross-diffusion remain explicit. The returned entries are non-positive
     * estimates for the pointwise k and omega destruction derivatives in variables 4 and 5;
     * mean-flow entries are zero.
     */
    [[nodiscard]] DynVec source_jacobian_diag(int elem_id, const DView2& state,
                                              const ElementData& elem_data,
                                              std::shared_ptr<DGSpace> dg_space) const;

private:
    struct PointData;
    struct TurbulentFlux;

    [[nodiscard]] PointData evaluate_point(const DynVec& state, const GradUDyn& gradient,
                                           const Vec2& x) const;
    [[nodiscard]] double floored_wall_distance(const Vec2& x) const;
    [[nodiscard]] TurbulentFlux turbulent_flux(const PointData& point) const;
    [[nodiscard]] DView2 extract_mean(const DView2& state) const;
    [[nodiscard]] DynVec mean_ghost(const DynVec& state, const Vec2& normal, const Vec2& x,
                                    const std::shared_ptr<BoundaryConditionEuler>& bc) const;
    [[nodiscard]] SSTTurbulenceBoundaryData boundary_data(int elem_id, int face_id) const;

    static void validate_state_shape(const DView2& state);

    double gamma_;
    double molecular_viscosity_;
    double turbulent_prandtl_;
    double penalty_prefactor_;
    double turbulent_flux_scale_;
    WallDistanceField wall_distance_;
    SSTBoundaryProvider boundary_provider_;
    double wall_distance_floor_;
    std::shared_ptr<std::atomic<long>> wall_distance_floor_activations_ =
        std::make_shared<std::atomic<long>>(0);
    NavierStokesWeakFormulation laminar_form_;
    SSTFrozenMeanModel model_;
};

}  // namespace dgfem
