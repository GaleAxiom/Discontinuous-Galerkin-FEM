/**
 * @file sst_frozen_mean_transport.cpp
 * @brief Frozen-mean SST volume residual implementation.
 */

#include "dgfem/turbulence/sst_frozen_mean_transport.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"

#include <cmath>

#include <stdexcept>

namespace dgfem {

SSTFrozenMeanTransport::SSTFrozenMeanTransport(double penalty_prefactor, SSTFrozenMeanModel model)
    : model_(model), penalty_prefactor_(penalty_prefactor) {
    if (!is_finite_strict(penalty_prefactor_) || penalty_prefactor_ <= 0.0) {
        throw std::invalid_argument("SST SIPG penalty prefactor must be positive");
    }
}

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
        model_state.velocity_divergence = fields.velocity_divergence;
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
        if (!is_finite_strict(density) || density <= 0.0) {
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

SSTFrozenMeanFaceResidual SSTFrozenMeanTransport::compute_interior_face_residual(
    int elem_L, int face_L, int elem_R, int face_R, std::shared_ptr<DGMesh> mesh,
    const DView1& turbulent_kinetic_energy_L, const DView1& specific_dissipation_rate_L,
    const DView1& turbulent_kinetic_energy_R, const DView1& specific_dissipation_rate_R,
    const MeanField& mean_field, const IView1& permutation) const {
    if (!mesh || !mesh->get_dg_space() || !mean_field) {
        throw std::invalid_argument("SST face residual requires a mesh, space, and mean field");
    }
    auto dg_space = mesh->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    for (const DView1& coefficients : {turbulent_kinetic_energy_L, specific_dissipation_rate_L,
                                       turbulent_kinetic_energy_R, specific_dissipation_rate_R}) {
        if (static_cast<int>(coefficients.extent(0)) != n_basis) {
            throw std::invalid_argument("SST face coefficient vectors do not match the DG basis");
        }
    }

    SSTFrozenMeanFaceResidual residual{
        DView1("sst_k_face_residual_L", n_basis), DView1("sst_k_face_residual_R", n_basis),
        DView1("sst_omega_face_residual_L", n_basis), DView1("sst_omega_face_residual_R", n_basis)};
    const auto& face_data_L = mesh->get_face_data(elem_L, face_L);
    const auto& face_data_R = mesh->get_face_data(elem_R, face_R);
    const Vec2 normal = to_vec2(face_data_L.normal);
    const double face_length = scalar_of(face_data_L.length);
    const double h_L = scalar_of(face_data_L.h_perp);
    const double h_R = scalar_of(face_data_R.h_perp);
    const auto& phi_face = dg_space->get_face_basis_values();
    const DView2& phi_L = phi_face[face_L];
    const DView2& phi_R_raw = phi_face[face_R];
    const DView1& weights = dg_space->get_face_quad()->weights;
    const int p = dg_space->get_order();
    const int n_quad = weights.extent(0);

    for (int q = 0; q < n_quad; ++q) {
        const int source_q = permutation.extent(0) > 0 ? permutation(q) : q;
        const Vec2 x_L = row2(face_data_L.quad_points, q);
        const Vec2 x_R = row2(face_data_R.quad_points, source_q);
        const auto fields_L = mean_field(x_L);
        const auto fields_R = mean_field(x_R);
        const auto& grad_L = face_data_L.dphi_dx_face;
        const auto& grad_R = face_data_R.dphi_dx_face;

        double k_L = 0.0;
        double omega_L = 0.0;
        double k_R = 0.0;
        double omega_R = 0.0;
        Vec2 grad_k_L{0.0, 0.0};
        Vec2 grad_omega_L{0.0, 0.0};
        Vec2 grad_k_R{0.0, 0.0};
        Vec2 grad_omega_R{0.0, 0.0};
        for (int j = 0; j < n_basis; ++j) {
            const double phi_L_j = phi_L(q, j);
            const double phi_R_j = phi_R_raw(source_q, j);
            k_L += turbulent_kinetic_energy_L[j] * phi_L_j;
            omega_L += specific_dissipation_rate_L[j] * phi_L_j;
            k_R += turbulent_kinetic_energy_R[j] * phi_R_j;
            omega_R += specific_dissipation_rate_R[j] * phi_R_j;
            grad_k_L += turbulent_kinetic_energy_L[j] * row2(grad_L, q * n_basis + j);
            grad_omega_L += specific_dissipation_rate_L[j] * row2(grad_L, q * n_basis + j);
            grad_k_R += turbulent_kinetic_energy_R[j] * row2(grad_R, source_q * n_basis + j);
            grad_omega_R += specific_dissipation_rate_R[j] * row2(grad_R, source_q * n_basis + j);
        }

        SSTFrozenMeanState state_L;
        state_L.density = fields_L.density;
        state_L.turbulent_kinetic_energy = k_L;
        state_L.specific_dissipation_rate = omega_L;
        state_L.molecular_viscosity = fields_L.molecular_viscosity;
        state_L.wall_distance = fields_L.wall_distance;
        state_L.strain_rate = fields_L.strain_rate;
        state_L.vorticity = fields_L.vorticity;
        state_L.velocity_divergence = fields_L.velocity_divergence;
        state_L.grad_turbulent_kinetic_energy = grad_k_L;
        state_L.grad_specific_dissipation_rate = grad_omega_L;
        SSTFrozenMeanState state_R = state_L;
        state_R.density = fields_R.density;
        state_R.turbulent_kinetic_energy = k_R;
        state_R.specific_dissipation_rate = omega_R;
        state_R.molecular_viscosity = fields_R.molecular_viscosity;
        state_R.wall_distance = fields_R.wall_distance;
        state_R.strain_rate = fields_R.strain_rate;
        state_R.vorticity = fields_R.vorticity;
        state_R.velocity_divergence = fields_R.velocity_divergence;
        state_R.grad_turbulent_kinetic_energy = grad_k_R;
        state_R.grad_specific_dissipation_rate = grad_omega_R;
        const auto evaluation_L = model_.evaluate(state_L);
        const auto evaluation_R = model_.evaluate(state_R);
        const double penalty_k =
            penalty_prefactor_ * (p + 1) * (p + 1) *
            std::max(evaluation_L.coefficients.diffusion_k / std::max(h_L, kMeshSizeFloor),
                     evaluation_R.coefficients.diffusion_k / std::max(h_R, kMeshSizeFloor));
        const double penalty_omega =
            penalty_prefactor_ * (p + 1) * (p + 1) *
            std::max(evaluation_L.coefficients.diffusion_omega / std::max(h_L, kMeshSizeFloor),
                     evaluation_R.coefficients.diffusion_omega / std::max(h_R, kMeshSizeFloor));
        const double beta_n = dot(0.5 * (fields_L.velocity + fields_R.velocity), normal);
        const double weight = weights[q] * face_length * 0.5;
        const double flux_k_L = evaluation_L.coefficients.diffusion_k * dot(grad_k_L, normal);
        const double flux_k_R = evaluation_R.coefficients.diffusion_k * dot(grad_k_R, normal);
        const double flux_omega_L =
            evaluation_L.coefficients.diffusion_omega * dot(grad_omega_L, normal);
        const double flux_omega_R =
            evaluation_R.coefficients.diffusion_omega * dot(grad_omega_R, normal);

        for (int i = 0; i < n_basis; ++i) {
            const double v_L = phi_L(q, i);
            const double v_R = phi_R_raw(source_q, i);
            const double test_flux_k_L =
                evaluation_L.coefficients.diffusion_k * dot(row2(grad_L, q * n_basis + i), normal);
            const double test_flux_k_R = evaluation_R.coefficients.diffusion_k *
                                         dot(row2(grad_R, source_q * n_basis + i), normal);
            const double test_flux_omega_L = evaluation_L.coefficients.diffusion_omega *
                                             dot(row2(grad_L, q * n_basis + i), normal);
            const double test_flux_omega_R = evaluation_R.coefficients.diffusion_omega *
                                             dot(row2(grad_R, source_q * n_basis + i), normal);

            residual.turbulent_kinetic_energy_L[i] +=
                weight * (-0.5 * v_L * (flux_k_L + flux_k_R) + 0.5 * test_flux_k_L * (k_R - k_L) +
                          penalty_k * v_L * (k_L - k_R));
            residual.turbulent_kinetic_energy_R[i] +=
                weight * (0.5 * v_R * (flux_k_L + flux_k_R) + 0.5 * test_flux_k_R * (k_R - k_L) -
                          penalty_k * v_R * (k_L - k_R));
            residual.specific_dissipation_rate_L[i] +=
                weight * (-0.5 * v_L * (flux_omega_L + flux_omega_R) +
                          0.5 * test_flux_omega_L * (omega_R - omega_L) +
                          penalty_omega * v_L * (omega_L - omega_R));
            residual.specific_dissipation_rate_R[i] +=
                weight * (0.5 * v_R * (flux_omega_L + flux_omega_R) +
                          0.5 * test_flux_omega_R * (omega_R - omega_L) -
                          penalty_omega * v_R * (omega_L - omega_R));

            if (beta_n >= 0.0) {
                residual.turbulent_kinetic_energy_L[i] += weight * beta_n * v_L * k_L;
                residual.turbulent_kinetic_energy_R[i] -= weight * beta_n * v_R * k_L;
                residual.specific_dissipation_rate_L[i] += weight * beta_n * v_L * omega_L;
                residual.specific_dissipation_rate_R[i] -= weight * beta_n * v_R * omega_L;
            } else {
                residual.turbulent_kinetic_energy_L[i] += weight * beta_n * v_L * k_R;
                residual.turbulent_kinetic_energy_R[i] -= weight * beta_n * v_R * k_R;
                residual.specific_dissipation_rate_L[i] += weight * beta_n * v_L * omega_R;
                residual.specific_dissipation_rate_R[i] -= weight * beta_n * v_R * omega_R;
            }
        }
    }
    return residual;
}

SSTFrozenMeanBoundaryResidual SSTFrozenMeanTransport::compute_boundary_face_residual(
    int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
    const DView1& turbulent_kinetic_energy_coefficients,
    const DView1& specific_dissipation_rate_coefficients, const MeanField& mean_field,
    const SSTFrozenMeanBoundaryData& boundary_data) const {
    if (!mesh || !mesh->get_dg_space() || !mean_field) {
        throw std::invalid_argument("SST boundary residual requires a mesh, space, and mean field");
    }
    auto dg_space = mesh->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    if (static_cast<int>(turbulent_kinetic_energy_coefficients.extent(0)) != n_basis ||
        static_cast<int>(specific_dissipation_rate_coefficients.extent(0)) != n_basis) {
        throw std::invalid_argument("SST boundary coefficient vectors do not match the DG basis");
    }
    if (!is_finite_strict(boundary_data.k_robin_alpha) ||
        !is_finite_strict(boundary_data.omega_robin_alpha) || boundary_data.k_robin_alpha < 0.0 ||
        boundary_data.omega_robin_alpha < 0.0) {
        throw std::invalid_argument("SST Robin coefficients must be finite and non-negative");
    }

    SSTFrozenMeanBoundaryResidual residual{DView1("sst_k_boundary_residual", n_basis),
                                           DView1("sst_omega_boundary_residual", n_basis)};
    const auto& face_data = mesh->get_face_data(elem_id, face_id);
    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = scalar_of(face_data.length);
    const double h_perp = std::max(scalar_of(face_data.h_perp), kMeshSizeFloor);
    const int p = dg_space->get_order();
    const auto& phi = dg_space->get_face_basis_values()[face_id];
    const DView2& grad_phi = face_data.dphi_dx_face;
    const DView1& weights = dg_space->get_face_quad()->weights;

    const auto value_or_zero = [](const std::function<double(const Vec2&)>& function,
                                  const Vec2& x) { return function ? function(x) : 0.0; };

    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 x = row2(face_data.quad_points, q);
        const auto fields = mean_field(x);
        const DView1 v = row_of(phi, q);
        double k = 0.0;
        double omega = 0.0;
        Vec2 grad_k{0.0, 0.0};
        Vec2 grad_omega{0.0, 0.0};
        for (int j = 0; j < n_basis; ++j) {
            const Vec2 grad_basis = row2(grad_phi, q * n_basis + j);
            k += turbulent_kinetic_energy_coefficients[j] * v[j];
            omega += specific_dissipation_rate_coefficients[j] * v[j];
            grad_k += turbulent_kinetic_energy_coefficients[j] * grad_basis;
            grad_omega += specific_dissipation_rate_coefficients[j] * grad_basis;
        }

        SSTFrozenMeanState state;
        state.density = fields.density;
        state.turbulent_kinetic_energy = k;
        state.specific_dissipation_rate = omega;
        state.molecular_viscosity = fields.molecular_viscosity;
        state.wall_distance = fields.wall_distance;
        state.strain_rate = fields.strain_rate;
        state.vorticity = fields.vorticity;
        state.velocity_divergence = fields.velocity_divergence;
        state.grad_turbulent_kinetic_energy = grad_k;
        state.grad_specific_dissipation_rate = grad_omega;
        const auto evaluation = model_.evaluate(state);
        const double penalty_k =
            penalty_prefactor_ * (p + 1) * (p + 1) * evaluation.coefficients.diffusion_k / h_perp;
        const double penalty_omega = penalty_prefactor_ * (p + 1) * (p + 1) *
                                     evaluation.coefficients.diffusion_omega / h_perp;
        const double beta_n = dot(fields.velocity, normal);
        const double weight = weights[q] * face_length * 0.5;
        const double k_flux = evaluation.coefficients.diffusion_k * dot(grad_k, normal);
        const double omega_flux = evaluation.coefficients.diffusion_omega * dot(grad_omega, normal);
        const double k_test_flux_scale = evaluation.coefficients.diffusion_k;
        const double omega_test_flux_scale = evaluation.coefficients.diffusion_omega;
        const double k_value = value_or_zero(boundary_data.k_value, x);
        const double omega_value = value_or_zero(boundary_data.omega_value, x);
        const double k_advective_value =
            boundary_data.k_advective_value ? boundary_data.k_advective_value(x) : k_value;
        const double omega_advective_value = boundary_data.omega_advective_value
                                                 ? boundary_data.omega_advective_value(x)
                                                 : omega_value;

        for (int i = 0; i < n_basis; ++i) {
            const Vec2 grad_test = row2(grad_phi, q * n_basis + i);
            const double test_flux_k = k_test_flux_scale * dot(grad_test, normal);
            const double test_flux_omega = omega_test_flux_scale * dot(grad_test, normal);

            if (boundary_data.k_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
                residual.turbulent_kinetic_energy[i] +=
                    weight * (-v[i] * k_flux - test_flux_k * k + penalty_k * v[i] * k -
                              penalty_k * v[i] * k_value + k_value * test_flux_k);
            } else if (boundary_data.k_diffusion_type == ScalarDiffusionBoundaryType::NEUMANN) {
                residual.turbulent_kinetic_energy[i] -= weight * k_value * v[i];
            } else {
                residual.turbulent_kinetic_energy[i] +=
                    weight * (boundary_data.k_robin_alpha * v[i] * k - k_value * v[i]);
            }

            if (boundary_data.omega_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
                residual.specific_dissipation_rate[i] +=
                    weight *
                    (-v[i] * omega_flux - test_flux_omega * omega + penalty_omega * v[i] * omega -
                     penalty_omega * v[i] * omega_value + omega_value * test_flux_omega);
            } else if (boundary_data.omega_diffusion_type == ScalarDiffusionBoundaryType::NEUMANN) {
                residual.specific_dissipation_rate[i] -= weight * omega_value * v[i];
            } else {
                residual.specific_dissipation_rate[i] +=
                    weight * (boundary_data.omega_robin_alpha * v[i] * omega - omega_value * v[i]);
            }

            // The boundary flux has the same conservative orientation as the interior face
            // residual: outflow uses the interior trace, while inflow uses prescribed data.
            if (beta_n >= 0.0) {
                residual.turbulent_kinetic_energy[i] += weight * beta_n * v[i] * k;
                residual.specific_dissipation_rate[i] += weight * beta_n * v[i] * omega;
            } else {
                residual.turbulent_kinetic_energy[i] += weight * beta_n * v[i] * k_advective_value;
                residual.specific_dissipation_rate[i] +=
                    weight * beta_n * v[i] * omega_advective_value;
            }
        }
    }
    return residual;
}

}  // namespace dgfem
