/**
 * @file sa_neg_state_layout.hpp
 * @brief Five-variable conservative state contract for the coupled SA-neg path, and the
 *        boundary data of the transported rho*nu_tilde.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"
#include "dgfem/weak_forms/scalar_advection_diffusion_weak_formulation.hpp"

#include <functional>

namespace dgfem {

/** Semantic indices of U5 = (rho, rho u, rho v, rho E, rho nu_tilde). rho E excludes any
 *  turbulent energy (SA has none). nu_tilde = (rho nu_tilde)/rho is never clipped (SA-neg). */
struct SANegStateLayout {
    static constexpr int DENSITY = 0;
    static constexpr int MOMENTUM_X = 1;
    static constexpr int MOMENTUM_Y = 2;
    static constexpr int TOTAL_ENERGY = 3;
    static constexpr int DENSITY_NU_TILDE = 4;
    static constexpr int N_VARIABLES = 5;
};

/**
 * @brief Diffusive and inflow data for nu_tilde on one coupled SA-neg boundary face (the
 *        one-variable analogue of SSTTurbulenceBoundaryData).
 *
 * - Diffusive (SIPG) datum, selected by diffusion_type: DIRICHLET -> nu_tilde_b (any finite sign);
 *   NEUMANN -> flux g = D d(nu_tilde)/dn; ROBIN -> g in g - alpha nu_tilde.
 * - Advective inflow datum (used only where the mean mass flux enters). Absent: a DIRICHLET value
 *   is reused; NEUMANN/ROBIN reached by inflow without inflow data is rejected.
 */
struct SANegTurbulenceBoundaryData {
    ScalarDiffusionBoundaryType diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    double robin_alpha = 0.0;
    std::function<double(const Vec2&)> value;
    std::function<double(const Vec2&)> advective_inflow;

    void validate() const;
    [[nodiscard]] double evaluate_diffusion_data(const Vec2& x) const;
    [[nodiscard]] double evaluate_inflow(const Vec2& x) const;

    /** No-slip wall: Dirichlet nu_tilde = 0 (imposed weakly by SIPG). */
    [[nodiscard]] static SANegTurbulenceBoundaryData wall();
    /** Far field / inflow: Dirichlet and inflow nu_tilde = nu_tilde_inf (TMR: 3 nu_inf). */
    [[nodiscard]] static SANegTurbulenceBoundaryData farfield(double nu_tilde_inf);
    /** Symmetry / outflow: zero diffusive flux; backflow (if any) takes nu_tilde_backflow. */
    [[nodiscard]] static SANegTurbulenceBoundaryData zero_flux(double nu_tilde_backflow);
};

using SANegBoundaryProvider = std::function<SANegTurbulenceBoundaryData(int elem_id, int face_id)>;

/** TMR free-stream value nu_tilde_inf = 3 nu_inf (nu_inf = mu_inf/rho_inf). */
[[nodiscard]] inline double sa_neg_farfield_nu_tilde(double nu_inf) noexcept {
    return 3.0 * nu_inf;
}

}  // namespace dgfem
