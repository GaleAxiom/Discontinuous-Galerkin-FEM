/**
 * @file body_forced_spalart_allmaras_weak_formulation.hpp
 * @brief SpalartAllmarasWeakFormulation with a uniform volumetric body force driving the mean
 * flow, for pressure-gradient-driven (as opposed to moving-wall-driven) turbulent flows -- the
 * Spalart-Allmaras counterpart of BodyForcedKOmegaSSTWeakFormulation.
 */

#pragma once

#include "dgfem/weak_forms/spalart_allmaras_weak_formulation.hpp"

namespace dgfem {

/**
 * @brief Identical body-force addition to BodyForcedKOmegaSSTWeakFormulation (same Kim, Moin &
 * Moser 1987 technique -- see that class's doc comment for the full derivation), just built on
 * top of SpalartAllmarasWeakFormulation instead. The body force only ever touches the mean-flow
 * momentum/energy residual (indices 1, 3); it has nothing to do with nu_tilde's own transport
 * equation, so there is no interaction with the SA-specific residual to account for here.
 */
class BodyForcedSpalartAllmarasWeakFormulation : public SpalartAllmarasWeakFormulation {
public:
    BodyForcedSpalartAllmarasWeakFormulation(double gamma, double dynamic_viscosity, double prandtl,
                                             double penalty_prefactor,
                                             std::vector<double> wall_distance, double force_x,
                                             SAModelConstants constants = SAModelConstants());

    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                         const std::map<std::string, DView2>& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] double get_force_x() const noexcept { return force_x_; }

private:
    double force_x_;
};

}  // namespace dgfem
