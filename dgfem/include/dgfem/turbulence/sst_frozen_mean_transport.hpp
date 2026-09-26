/**
 * @file sst_frozen_mean_transport.hpp
 * @brief State-dependent frozen-mean SST volume residuals.
 */

#pragma once

#include "dgfem/core/mesh_data.hpp"
#include "dgfem/turbulence/sst_frozen_mean_model.hpp"
#include "dgfem/weak_forms/scalar_advection_diffusion_weak_formulation.hpp"

#include <functional>
#include <memory>

namespace dgfem {

class DGMesh;
class DGSpace;

/** Frozen mean quantities supplied at a physical quadrature point. */
struct SSTFrozenMeanTransportFields {
    double density = 0.0;
    Vec2 velocity{0.0, 0.0};
    double molecular_viscosity = 0.0;
    double wall_distance = 0.0;
    double strain_rate = 0.0;
    double vorticity = 0.0;
    double velocity_divergence = 0.0;
};

struct SSTFrozenMeanVolumeResidual {
    DView1 turbulent_kinetic_energy;
    DView1 specific_dissipation_rate;
};

struct SSTFrozenMeanFaceResidual {
    DView1 turbulent_kinetic_energy_L;
    DView1 turbulent_kinetic_energy_R;
    DView1 specific_dissipation_rate_L;
    DView1 specific_dissipation_rate_R;
};

/** Residual contribution from one boundary face of the frozen-mean k/omega system. */
struct SSTFrozenMeanBoundaryResidual {
    DView1 turbulent_kinetic_energy;
    DView1 specific_dissipation_rate;
};

/**
 * @brief Boundary data for the two scalar SST transport equations.
 *
 * Neumann data are outward diffusive fluxes, i.e. Gamma grad(u).n. Robin data use
 * alpha*u + Gamma grad(u).n = g.  The optional advective values are used only on inflow;
 * when absent, the corresponding diffusion value is reused.
 */
struct SSTFrozenMeanBoundaryData {
    ScalarDiffusionBoundaryType k_diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    ScalarDiffusionBoundaryType omega_diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    double k_robin_alpha = 0.0;
    double omega_robin_alpha = 0.0;
    std::function<double(const Vec2&)> k_value;
    std::function<double(const Vec2&)> omega_value;
    std::function<double(const Vec2&)> k_advective_value;
    std::function<double(const Vec2&)> omega_advective_value;
};

/**
 * @brief Computes state-dependent volume and face operators for frozen-mean k/omega.
 *
 * The spatial operator follows
 *
 *   rho*k_t + div(rho*u*k) - div(Gamma_k grad(k)) - source_k = 0,
 *
 * and the analogous omega equation, with the source terms supplied by SSTFrozenMeanModel.
 */
class SSTFrozenMeanTransport {
public:
    using MeanField = std::function<SSTFrozenMeanTransportFields(const Vec2&)>;

    explicit SSTFrozenMeanTransport(double penalty_prefactor = 10.0,
                                    SSTFrozenMeanModel model = SSTFrozenMeanModel{});

    [[nodiscard]] const SSTFrozenMeanModel& model() const noexcept { return model_; }

    [[nodiscard]] SSTFrozenMeanVolumeResidual
    compute_volume_residual(const ElementData& elem_data, std::shared_ptr<DGSpace> dg_space,
                            const DView1& turbulent_kinetic_energy_coefficients,
                            const DView1& specific_dissipation_rate_coefficients,
                            const MeanField& mean_field) const;

    [[nodiscard]] DView2 compute_density_weighted_mass_integral(const ElementData& elem_data,
                                                                std::shared_ptr<DGSpace> dg_space,
                                                                const MeanField& mean_field) const;

    [[nodiscard]] SSTFrozenMeanFaceResidual compute_interior_face_residual(
        int elem_L, int face_L, int elem_R, int face_R, std::shared_ptr<DGMesh> mesh,
        const DView1& turbulent_kinetic_energy_L, const DView1& specific_dissipation_rate_L,
        const DView1& turbulent_kinetic_energy_R, const DView1& specific_dissipation_rate_R,
        const MeanField& mean_field, const IView1& permutation = IView1()) const;

    [[nodiscard]] SSTFrozenMeanBoundaryResidual
    compute_boundary_face_residual(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                   const DView1& turbulent_kinetic_energy_coefficients,
                                   const DView1& specific_dissipation_rate_coefficients,
                                   const MeanField& mean_field,
                                   const SSTFrozenMeanBoundaryData& boundary_data) const;

private:
    SSTFrozenMeanModel model_;
    double penalty_prefactor_;
};

}  // namespace dgfem
