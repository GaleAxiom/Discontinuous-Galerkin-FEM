/**
 * @file body_forced_k_omega_sst_weak_formulation.cpp
 * @brief Implementation of BodyForcedKOmegaSSTWeakFormulation.
 */

#include "dgfem/weak_forms/body_forced_k_omega_sst_weak_formulation.hpp"

#include "dgfem/core/space.hpp"

#include <algorithm>

namespace dgfem {

BodyForcedKOmegaSSTWeakFormulation::BodyForcedKOmegaSSTWeakFormulation(
    double gamma, double dynamic_viscosity, double prandtl, double penalty_prefactor,
    std::vector<double> wall_distance, double force_x, SSTModelConstants constants)
    : KOmegaSSTWeakFormulation(gamma, dynamic_viscosity, prandtl, penalty_prefactor,
                               std::move(wall_distance), constants),
      force_x_(force_x) {}

DView2
BodyForcedKOmegaSSTWeakFormulation::volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                    const std::map<std::string, DView2>& elem_data,
                                                    std::shared_ptr<DGSpace> dg_space) const {
    DView2 R =
        KOmegaSSTWeakFormulation::volume_residual(elem_id, u_coeffs_elem, elem_data, dg_space);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& J_det = elem_data.at("J_det_vol");
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(weights.extent(0));

    // A constant volumetric source term (not a flux divergence) contributes +phi_i*source dV to
    // the weak-form residual directly, with no integration-by-parts/sign-convention subtlety --
    // unlike the flux terms elsewhere in this codebase, this is the single universally-standard
    // form for a zeroth-order source in a Galerkin residual, dU/dt = ... + source.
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
