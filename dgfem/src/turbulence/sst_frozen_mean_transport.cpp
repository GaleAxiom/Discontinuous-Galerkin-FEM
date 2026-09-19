/**
 * @file sst_frozen_mean_transport.cpp
 * @brief Frozen-mean SST volume residual implementation.
 */

#include "dgfem/turbulence/sst_frozen_mean_transport.hpp"

#include "dgfem/core/space.hpp"

#include <cmath>

#include <stdexcept>

namespace dgfem {

SSTFrozenMeanVolumeResidual SSTFrozenMeanTransport::compute_volume_residual(
    const ElementData& elem_data, std::shared_ptr<DGSpace> dg_space,
    const DView1& turbulent_kinetic_energy_coefficients,
    const DView1& specific_dissipation_rate_coefficients, const MeanField& mean_field) const {
    if (!dg_space || !mean_field) {
        throw std::invalid_argument("SST frozen-mean transport requires a space and mean field");
    }

    const int n_basis = dg_space->get_basis()->get_n_basis();
    if (static_cast<int>(turbulent_kinetic_energy_coefficients.extent(0)) != n_basis ||
        static_cast<int>(specific_dissipation_rate_coefficients.extent(0)) != n_basis) {
        throw std::invalid_argument("SST coefficient vectors do not match the DG basis");
    }

    SSTFrozenMeanVolumeResidual residual{DView1("sst_k_volume_residual", n_basis),
                                         DView1("sst_omega_volume_residual", n_basis)};
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& gradients = elem_data.dphi_dx_vol;
    const int n_quad = weights.extent(0);

    for (int q = 0; q < n_quad; ++q) {
        const Vec2 x = row2(elem_data.quad_points_vol, q);
        const SSTFrozenMeanTransportFields fields = mean_field(x);
        double k = 0.0;
        double omega = 0.0;
        Vec2 grad_k{0.0, 0.0};
        Vec2 grad_omega{0.0, 0.0};
        for (int j = 0; j < n_basis; ++j) {
            const double basis_value = phi(q, j);
            const Vec2 grad_basis = row2(gradients, q * n_basis + j);
            k += turbulent_kinetic_energy_coefficients[j] * basis_value;
            omega += specific_dissipation_rate_coefficients[j] * basis_value;
            grad_k += turbulent_kinetic_energy_coefficients[j] * grad_basis;
            grad_omega += specific_dissipation_rate_coefficients[j] * grad_basis;
        }

        SSTFrozenMeanState model_state;
        model_state.density = fields.density;
        model_state.turbulent_kinetic_energy = k;
        model_state.specific_dissipation_rate = omega;
        model_state.molecular_viscosity = fields.molecular_viscosity;
        model_state.wall_distance = fields.wall_distance;
        model_state.strain_rate = fields.strain_rate;
        model_state.vorticity = fields.vorticity;
        model_state.grad_turbulent_kinetic_energy = grad_k;
        model_state.grad_specific_dissipation_rate = grad_omega;
        const SSTFrozenMeanEvaluation evaluation = model_.evaluate(model_state);

        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            const Vec2 grad_test = row2(gradients, q * n_basis + i);
            const double test = phi(q, i);
            const double advective_k = fields.density * k * dot(fields.velocity, grad_test);
            const double advective_omega = fields.density * omega * dot(fields.velocity, grad_test);
            const double diffusive_k = evaluation.coefficients.diffusion_k * dot(grad_test, grad_k);
            const double diffusive_omega =
                evaluation.coefficients.diffusion_omega * dot(grad_test, grad_omega);
            residual.turbulent_kinetic_energy[i] +=
                weight * (-advective_k + diffusive_k - evaluation.sources.source_k() * test);
            residual.specific_dissipation_rate[i] +=
                weight *
                (-advective_omega + diffusive_omega - evaluation.sources.source_omega() * test);
        }
    }

    return residual;
}

DView2
SSTFrozenMeanTransport::compute_density_weighted_mass_integral(const ElementData& elem_data,
                                                               std::shared_ptr<DGSpace> dg_space,
                                                               const MeanField& mean_field) const {
    if (!dg_space || !mean_field) {
        throw std::invalid_argument("SST density-weighted mass requires a space and mean field");
    }

    const int n_basis = dg_space->get_basis()->get_n_basis();
    DView2 mass("sst_density_weighted_mass", n_basis, n_basis);
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double density = mean_field(row2(elem_data.quad_points_vol, q)).density;
        if (!std::isfinite(density) || density <= 0.0) {
            throw std::invalid_argument("SST mass density must be finite and positive");
        }
        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0)) * density;
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass(i, j) += weight * phi(q, i) * phi(q, j);
            }
        }
    }
    return mass;
}

}  // namespace dgfem
