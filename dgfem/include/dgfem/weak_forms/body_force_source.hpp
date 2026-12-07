/**
 * @file body_force_source.hpp
 * @brief Shared constant-volumetric-body-force source term, added to the momentum/energy
 * residual by the body-forced Navier--Stokes weak formulation to drive a periodic channel without
 * an explicit inflow/outflow boundary.
 */
#pragma once

#include "dgfem/core/mesh_data.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/kokkos_math.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"

#include <algorithm>
#include <memory>

namespace dgfem {

/// Adds a constant force_x per unit mass to the momentum (index 1) and its work-rate contribution
/// to the energy (index 3) equation, at every volume quadrature point of one element. Mutates R
/// in place; it only touches the momentum and energy equations.
inline void add_constant_body_force_source(const DView2& R, const DView2& u_coeffs_elem,
                                           const std::shared_ptr<DGSpace>& dg_space,
                                           const ElementData& elem_data, double force_x) {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& J_det = elem_data.J_det_vol;
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(weights.extent(0));

    for (int q = 0; q < n_quad; ++q) {
        double rho_q = 0.0, rho_u_q = 0.0;
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            rho_q += phi_val * u_coeffs_elem(i, 0);
            rho_u_q += phi_val * u_coeffs_elem(i, 1);
        }
        const double u_q = rho_u_q / std::max(rho_q, kDensityFloor);
        const double w = weights[q] * std::abs(J_det(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            R(i, 1) += w * phi_val * force_x;
            R(i, 3) += w * phi_val * force_x * u_q;
        }
    }
}

}  // namespace dgfem
