/**
 * @file dg_residual_operator.hpp
 * @brief State-width-independent residual interface for nonlinear DG operators.
 */

#pragma once

#include "dgfem/core/mesh_data.hpp"

#include <memory>
#include <tuple>
#include <vector>

namespace dgfem {

class BoundaryConditionEuler;
class DGMesh;
class DGSpace;

/**
 * @brief Nonlinear element/face residual interface independent of Euler's four-state hierarchy.
 *
 * The returned residual uses the same convention as the compressible DG path: callers apply the
 * ordinary element mass inverse to obtain the time derivative. The interface intentionally carries
 * the element and face ids so a residual can obtain explicit model-specific boundary data without
 * downcasting through `EulerWeakFormulation`.
 */
class DGResidualOperator {
public:
    virtual ~DGResidualOperator() = default;

    [[nodiscard]] virtual int get_n_vars() const noexcept = 0;

    /**
     * Optional pre-pass over the whole state, called by DGResidualAssembler::assemble before any
     * element or face residual (for terms that need neighbour traces inside a volume integral,
     * e.g. BR2-lifted gradients). The default does nothing.
     */
    virtual void prepare_residual(const std::vector<DView2>& /*state*/,
                                  const DGMesh& /*mesh*/) const {}

    [[nodiscard]] virtual DView2 volume_residual(int elem_id, const DView2& state,
                                                 const ElementData& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const = 0;

    [[nodiscard]] virtual std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const = 0;

    [[nodiscard]] virtual DView2
    boundary_face_residual(int elem_id, int face_id, const DView2& state, const FaceData& face_data,
                           std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                           std::shared_ptr<DGSpace> dg_space) const = 0;
};

}  // namespace dgfem
