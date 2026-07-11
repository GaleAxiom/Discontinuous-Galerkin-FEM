/**
 * @file body_forced_k_omega_sst_weak_formulation.hpp
 * @brief KOmegaSSTWeakFormulation with a uniform volumetric body force driving the mean flow,
 * for pressure-gradient-driven (as opposed to moving-wall-driven) turbulent flows.
 */

#pragma once

#include "dgfem/weak_forms/k_omega_sst_weak_formulation.hpp"

namespace dgfem {

/**
 * @brief Adds a uniform, constant body force per unit volume in the x-direction to the mean-flow
 * momentum equation, plus its corresponding pressure-work term in the energy equation -- the
 * standard technique (Kim, Moin & Moser 1987) for driving a periodic turbulent channel flow
 * without an explicit streamwise-varying pressure field: decomposing p = -G*x + p'(x,y,t), the
 * mean pressure gradient's contribution reduces to a constant volumetric force +G in the momentum
 * equation and +G*u (rate of work done by that force) in the energy equation, everywhere in the
 * domain. Both walls are then stationary no-slip walls (unlike Couette flow's moving-wall drive).
 */
class BodyForcedKOmegaSSTWeakFormulation : public KOmegaSSTWeakFormulation {
public:
    BodyForcedKOmegaSSTWeakFormulation(double gamma, double dynamic_viscosity, double prandtl,
                                       double penalty_prefactor, std::vector<double> wall_distance,
                                       double force_x,
                                       SSTModelConstants constants = SSTModelConstants());

    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                         const std::map<std::string, DView2>& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] double get_force_x() const noexcept { return force_x_; }

private:
    double force_x_;
};

}  // namespace dgfem
