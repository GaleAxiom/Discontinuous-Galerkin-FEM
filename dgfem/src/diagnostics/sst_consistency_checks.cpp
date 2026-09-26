/**
 * @file sst_consistency_checks.cpp
 * @brief Discrete consistency checks of the coupled six-state SST operator (W4).
 */

#include "dgfem/diagnostics/sst_consistency_checks.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cmath>

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace dgfem {

std::vector<double> sst_project_scalar(const DGMesh& mesh, int elem_id,
                                       const std::function<double(const Vec2&)>& f) {
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& elem = mesh.get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(static_cast<size_t>(n_basis * n_basis), 0.0);
    std::vector<double> rhs(static_cast<size_t>(n_basis), 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
        const double value = f(row2(elem.quad_points_vol, q));
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            rhs[i] += w * phi(q, i) * value;
        }
    }
    // Symmetric positive definite: Gaussian elimination without pivoting.
    for (int c = 0; c < n_basis; ++c) {
        for (int r = c + 1; r < n_basis; ++r) {
            const double factor = mass[r * n_basis + c] / mass[c * n_basis + c];
            for (int k = c; k < n_basis; ++k) {
                mass[r * n_basis + k] -= factor * mass[c * n_basis + k];
            }
            rhs[r] -= factor * rhs[c];
        }
    }
    std::vector<double> coefficients(static_cast<size_t>(n_basis), 0.0);
    for (int r = n_basis - 1; r >= 0; --r) {
        double value = rhs[r];
        for (int k = r + 1; k < n_basis; ++k) {
            value -= mass[r * n_basis + k] * coefficients[k];
        }
        coefficients[r] = value / mass[r * n_basis + r];
    }
    return coefficients;
}

SSTCoupledSolver::State sst_varying_density_state(const DGMesh& mesh,
                                                  const SSTVaryingDensityState& prm) {
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto density = [&prm](const Vec2& x) {
        return prm.density_mean * (1.0 + prm.density_amplitude * std::sin(2.0 * M_PI * x[0]) *
                                             std::sin(2.0 * M_PI * x[1]));
    };
    const double speed_squared = prm.velocity_x * prm.velocity_x + prm.velocity_y * prm.velocity_y;
    SSTCoupledSolver::State state;
    state.reserve(mesh.get_n_elements());
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const std::vector<double> rho = sst_project_scalar(mesh, e, density);
        DView2 coefficients("sst_varying_density_state", n_basis, SSTStateLayout::N_VARIABLES);
        for (int i = 0; i < n_basis; ++i) {
            coefficients(i, SSTStateLayout::DENSITY) = rho[i];
            coefficients(i, SSTStateLayout::MOMENTUM_X) = prm.velocity_x * rho[i];
            coefficients(i, SSTStateLayout::MOMENTUM_Y) = prm.velocity_y * rho[i];
            coefficients(i, SSTStateLayout::MEAN_TOTAL_ENERGY) = 0.5 * speed_squared * rho[i];
            coefficients(i, SSTStateLayout::DENSITY_K) = prm.k * rho[i];
            coefficients(i, SSTStateLayout::DENSITY_OMEGA) = prm.column5_specific * rho[i];
        }
        // p/(gamma-1) is the constant function: add its projection (exact for any basis).
        const std::vector<double> internal = sst_project_scalar(
            mesh, e, [&prm](const Vec2&) { return prm.pressure / (prm.gamma - 1.0); });
        for (int i = 0; i < n_basis; ++i) {
            coefficients(i, SSTStateLayout::MEAN_TOTAL_ENERGY) += internal[i];
        }
        state.push_back(coefficients);
    }
    return state;
}

SSTSpecificRateSpread sst_specific_rate_spread(const SSTCoupledSolver& solver,
                                               const SSTCoupledSolver::State& state,
                                               std::vector<SSTSpecificRatePoint>* points) {
    const auto mesh = solver.mesh();
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView2& phi = space->get_volume_basis_values();
    const int n_q = static_cast<int>(phi.extent(0));
    const SSTCoupledSolver::State rhs = solver.compute_rhs(state);

    SSTSpecificRateSpread spread;
    spread.k_rate_min = std::numeric_limits<double>::infinity();
    spread.k_rate_max = -std::numeric_limits<double>::infinity();
    spread.column5_rate_min = std::numeric_limits<double>::infinity();
    spread.column5_rate_max = -std::numeric_limits<double>::infinity();
    if (points != nullptr) {
        points->clear();
    }
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        for (int q = 0; q < n_q; ++q) {
            double U[SSTStateLayout::N_VARIABLES] = {};
            double dU[SSTStateLayout::N_VARIABLES] = {};
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                    U[v] += phi(q, i) * state[e](i, v);
                    dU[v] += phi(q, i) * rhs[e](i, v);
                }
            }
            const double rho = U[SSTStateLayout::DENSITY];
            const double rho_rate = dU[SSTStateLayout::DENSITY];
            const double k = U[SSTStateLayout::DENSITY_K] / rho;
            const double phi5 = U[SSTStateLayout::DENSITY_OMEGA] / rho;
            SSTSpecificRatePoint point;
            point.x = row2(elem.quad_points_vol, q);
            point.density = rho;
            point.density_rate = rho_rate;
            point.k_rate = (dU[SSTStateLayout::DENSITY_K] - k * rho_rate) / rho;
            point.column5_rate = (dU[SSTStateLayout::DENSITY_OMEGA] - phi5 * rho_rate) / rho;
            spread.k_rate_min = std::min(spread.k_rate_min, point.k_rate);
            spread.k_rate_max = std::max(spread.k_rate_max, point.k_rate);
            spread.column5_rate_min = std::min(spread.column5_rate_min, point.column5_rate);
            spread.column5_rate_max = std::max(spread.column5_rate_max, point.column5_rate);
            spread.max_abs_density_rate = std::max(spread.max_abs_density_rate, std::abs(rho_rate));
            ++spread.n_points;
            if (points != nullptr) {
                points->push_back(point);
            }
        }
    }
    return spread;
}

}  // namespace dgfem
