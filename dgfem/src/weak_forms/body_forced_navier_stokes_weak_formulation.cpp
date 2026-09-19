/**
 * @file body_forced_navier_stokes_weak_formulation.cpp
 * @brief Implementation of BodyForcedNavierStokesWeakFormulation.
 */

#include "dgfem/weak_forms/body_forced_navier_stokes_weak_formulation.hpp"

#include "dgfem/core/space.hpp"
#include "dgfem/weak_forms/body_force_source.hpp"

namespace dgfem {

DView2
BodyForcedNavierStokesWeakFormulation::volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                       const ElementData& elem_data,
                                                       std::shared_ptr<DGSpace> dg_space) const {
    DView2 R =
        NavierStokesWeakFormulation::volume_residual(elem_id, u_coeffs_elem, elem_data, dg_space);
    add_constant_body_force_source(R, u_coeffs_elem, dg_space, elem_data, force_x_);
    return R;
}

}  // namespace dgfem
