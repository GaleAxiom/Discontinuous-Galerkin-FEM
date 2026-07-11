/**
 * @file body_forced_navier_stokes_weak_formulation.cpp
 * @brief Implementation of BodyForcedNavierStokesWeakFormulation.
 */

#include "dgfem/weak_forms/body_forced_navier_stokes_weak_formulation.hpp"

#include "dgfem/core/space.hpp"

#include <algorithm>

namespace dgfem {

DView2
BodyForcedNavierStokesWeakFormulation::volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                       const ElementData& elem_data,
                                                       std::shared_ptr<DGSpace> dg_space) const {
    DView2 R =
        NavierStokesWeakFormulation::volume_residual(elem_id, u_coeffs_elem, elem_data, dg_space);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& J_det = elem_data.J_det_vol;
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(weights.extent(0));

    // Same constant-volumetric-source mechanism as BodyForcedKOmegaSSTWeakFormulation, minus the
    // turbulence closure -- see that class's own comment for the sign-convention rationale.
    for (int q = 0; q < n_quad; ++q) {
        double rho_q = 0.0, rho_u_q = 0.0;
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            rho_q += phi_val * u_coeffs_elem(i, 0);
            rho_u_q += phi_val * u_coeffs_elem(i, 1);
        }
        const double u_q = rho_u_q / std::max(rho_q, 1e-12);
        const double w = weights[q] * std::abs(J_det(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            R(i, 1) += w * phi_val * force_x_;
            R(i, 3) += w * phi_val * force_x_ * u_q;
        }
    }
    return R;
}

}  // namespace dgfem
