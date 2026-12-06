/**
 * @file sst_boundary.hpp
 * @brief Explicit boundary contract for the two SST transport variables.
 */

#pragma once

#include "dgfem/weak_forms/scalar_advection_diffusion_weak_formulation.hpp"

#include <functional>

namespace dgfem {

/**
 * @brief Diffusive and inflow data for k and omega on one coupled SST boundary face.
 *
 * Two independent data sets, following the spec's boundary data contract:
 *
 * - Diffusive (SIPG) data, selected by *_diffusion_type. For DIRICHLET, k_value/omega_value are
 *   the primitive boundary values (k >= 0, omega > 0). For NEUMANN they are the prescribed
 *   diffusive flux g = Gamma dphi/dn, and for ROBIN the datum g in g - alpha*phi; flux data only
 *   need to be finite, so a zero-flux (zero-gradient) boundary is g = 0 for k and for omega.
 * - Advective inflow data *_advective_inflow (primitive k >= 0, omega > 0), used as the upwind
 *   ghost only where the mean flow enters the domain (beta.n < 0). Where the mean flow leaves,
 *   the residual uses the interior trace (extrapolation). If an inflow callback is absent, a
 *   DIRICHLET value is reused as the inflow value; a NEUMANN/ROBIN boundary reached by inflow
 *   without inflow data is rejected, because a flux datum is not a state.
 *
 * The coupled residual's advective flux is the continuity mass flux through the face times the
 * upwinded primitive k/omega (the ghost value where the mass flux enters, R1 in the spec). Missing
 * data are rejected; an absent callback must never silently turn a turbulence boundary into zero
 * turbulence.
 */
struct SSTTurbulenceBoundaryData {
    ScalarDiffusionBoundaryType k_diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    ScalarDiffusionBoundaryType omega_diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    double k_robin_alpha = 0.0;
    double omega_robin_alpha = 0.0;
    std::function<double(const Vec2&)> k_value;
    std::function<double(const Vec2&)> omega_value;
    std::function<double(const Vec2&)> k_advective_inflow;
    std::function<double(const Vec2&)> omega_advective_inflow;

    void validate() const;
    /** Dirichlet k value (finite, non-negative). */
    [[nodiscard]] double evaluate_k(const Vec2& x) const;
    /** Dirichlet omega value (finite, positive). */
    [[nodiscard]] double evaluate_omega(const Vec2& x) const;
    /** Diffusive datum for k: evaluate_k for DIRICHLET, a finite flux datum otherwise. */
    [[nodiscard]] double evaluate_k_diffusion_data(const Vec2& x) const;
    /** Diffusive datum for omega: evaluate_omega for DIRICHLET, a finite flux datum otherwise. */
    [[nodiscard]] double evaluate_omega_diffusion_data(const Vec2& x) const;
    /** Advective inflow k (finite, non-negative); see the struct comment for the fallback. */
    [[nodiscard]] double evaluate_k_inflow(const Vec2& x) const;
    /** Advective inflow omega (finite, positive); see the struct comment for the fallback. */
    [[nodiscard]] double evaluate_omega_inflow(const Vec2& x) const;
};

using SSTBoundaryProvider = std::function<SSTTurbulenceBoundaryData(int elem_id, int face_id)>;

/**
 * Wall value of omega (decision D6, TMR SST): omega_wall = 10 * 6 nu/(beta1 Delta_d1^2).
 *
 * Delta_d1 is a FIXED physical first distance (Delta_d1+ = 0.1, see sst_wall_first_distance),
 * never derived from the mesh size, so the wall datum does not change under h/p refinement. The
 * exact near-wall solution omega = 6 nu/(beta1 (y + y0)^2) then has y0 = Delta_d1/sqrt(10).
 * On the log-omega path the residual imposes ln(omega_wall/omega_ref) (spec L6).
 */
[[nodiscard]] double sst_wall_omega(double nu, double delta_d1);

/**
 * Exact near-wall omega consistent with the D6 wall value (decision D6, spec log-omega chapter):
 * omega(d) = 6 nu/(beta1 (d + y0)^2) with y0 = sqrt(6 nu/(beta1 omega_wall)) = Delta_d1/sqrt(10),
 * so omega(0) = omega_wall. Used by the projected wall treatment (SSTOmegaWallTreatment).
 */
[[nodiscard]] double sst_near_wall_omega(double nu, double omega_wall, double wall_distance);

/** D6 first distance Delta_d1 = delta_d1_plus nu/u_tau (default Delta_d1+ = 0.1); pass an
 *  estimated u_tau (a factor-2 error moves c_f by < 0.15 %, tools/sst_channel_1d.py). */
[[nodiscard]] double sst_wall_first_distance(double nu, double u_tau, double delta_d1_plus = 0.1);

}  // namespace dgfem
