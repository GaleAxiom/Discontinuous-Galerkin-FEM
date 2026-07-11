/**
 * @file body_forced_navier_stokes_weak_formulation.hpp
 * @brief Plain (laminar, no turbulence model) compressible Navier-Stokes with a constant
 * volumetric body force in x -- the laminar counterpart of BodyForcedKOmegaSSTWeakFormulation,
 * for a periodic, pressure-gradient-driven channel flow validated against the exact analytic
 * Poiseuille profile rather than a turbulence-model log-law.
 */

#pragma once

#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

namespace dgfem {

/**
 * @brief Identical to NavierStokesWeakFormulation, plus a constant volumetric force force_x in
 * the x-momentum equation (and its work term force_x*u in the energy equation) -- same mechanism
 * and rationale as BodyForcedKOmegaSSTWeakFormulation::volume_residual, just without any
 * turbulence closure on top. For a periodic channel, force_x*delta (delta = half-channel-height)
 * gives the exact wall shear stress at steady state, and the fully-developed profile is the
 * classic laminar Poiseuille parabola u(y) = (force_x/(2*mu))*y*(height-y).
 */
class BodyForcedNavierStokesWeakFormulation : public NavierStokesWeakFormulation {
public:
    BodyForcedNavierStokesWeakFormulation(double gamma, double dynamic_viscosity, double prandtl,
                                          double penalty_prefactor, double force_x)
        : NavierStokesWeakFormulation(gamma, dynamic_viscosity, prandtl, penalty_prefactor),
          force_x_(force_x) {}

    [[nodiscard]] std::string get_type() const override { return "BodyForcedNavierStokes"; }
    [[nodiscard]] double get_force_x() const noexcept { return force_x_; }

    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                         const std::map<std::string, DView2>& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;

private:
    double force_x_;
};

}  // namespace dgfem
