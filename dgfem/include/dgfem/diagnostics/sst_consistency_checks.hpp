/**
 * @file sst_consistency_checks.hpp
 * @brief Discrete consistency checks of the coupled six-state SST operator (W4).
 *
 * Free-stream preservation of the specific turbulence scalars (spec L11 R1 / L12): with a
 * varying density, a uniform velocity, pressure, k and omega (or log omega) are an exact
 * solution of the continuous transport part, and the specific scalars phi = (rho phi)/rho stay
 * spatially uniform. Discretely this holds only if the rho k and rho omega advective fluxes are
 * built from the continuity mass flux (phi times the discrete mass flux). The check evaluates
 * dphi/dt = (d(rho phi)/dt - phi d rho/dt)/rho at every volume quadrature point from
 * M^{-1} R(U) and reports its spread; for a uniform phi the pointwise sources are uniform too
 * (F1 saturated, zero gradients), so the spread must vanish to round-off.
 */

#pragma once

#include "dgfem/turbulence/sst_coupled_solver.hpp"

#include <functional>
#include <memory>
#include <vector>

namespace dgfem {

class DGMesh;

/** L2 projection of a scalar function onto the DG basis of one element. */
[[nodiscard]] std::vector<double> sst_project_scalar(const DGMesh& mesh, int elem_id,
                                                     const std::function<double(const Vec2&)>& f);

/** Uniform u, v, p and specific scalars on a spatially varying density. */
struct SSTVaryingDensityState {
    double gamma = 1.4;
    /// rho(x, y) = density_mean (1 + density_amplitude sin(2 pi x) sin(2 pi y)).
    double density_mean = 1.0;
    double density_amplitude = 0.2;
    double velocity_x = 0.3;
    double velocity_y = 0.1;
    double pressure = 1.0 / 1.4;
    double k = 0.04;
    /// Stored specific value of column 5 (omega on the rho*omega path).
    double column5_specific = 2.0;
};

/**
 * Six-state DG coefficients with rho the element-wise L2 projection of the smooth density and
 * the other columns built coefficient-wise from it (rho u = u rho, rho E = p/(gamma-1) +
 * |u|^2 rho/2, rho k = k rho, column 5 = phi5 rho), so that every quadrature point carries
 * exactly the uniform u, v, p, k, phi5.
 */
[[nodiscard]] SSTCoupledSolver::State
sst_varying_density_state(const DGMesh& mesh, const SSTVaryingDensityState& parameters);

/** Specific rates at one volume quadrature point. */
struct SSTSpecificRatePoint {
    Vec2 x{0.0, 0.0};
    double density = 0.0;
    double density_rate = 0.0;
    double k_rate = 0.0;        ///< (d(rho k)/dt - k d rho/dt)/rho
    double column5_rate = 0.0;  ///< (d(U5)/dt - (U5/rho) d rho/dt)/rho
};

/** Range of the specific rates over all volume quadrature points. */
struct SSTSpecificRateSpread {
    double k_rate_min = 0.0;
    double k_rate_max = 0.0;
    double column5_rate_min = 0.0;
    double column5_rate_max = 0.0;
    double max_abs_density_rate = 0.0;
    int n_points = 0;
    [[nodiscard]] double k_spread() const noexcept { return k_rate_max - k_rate_min; }
    [[nodiscard]] double column5_spread() const noexcept {
        return column5_rate_max - column5_rate_min;
    }
};

/** Evaluates M^{-1} R(state) and the specific rates at every volume quadrature point. */
[[nodiscard]] SSTSpecificRateSpread
sst_specific_rate_spread(const SSTCoupledSolver& solver, const SSTCoupledSolver::State& state,
                         std::vector<SSTSpecificRatePoint>* points = nullptr);

}  // namespace dgfem
