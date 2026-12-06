/**
 * @file sst_coupled_residual.hpp
 * @brief Standalone six-state SST residual operator.
 */

#pragma once

#include "dgfem/solver/dg_residual_operator.hpp"
#include "dgfem/turbulence/sst_boundary.hpp"
#include "dgfem/turbulence/sst_frozen_mean_model.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include <array>
#include <atomic>
#include <functional>
#include <memory>

namespace dgfem {

/**
 * Gradient used in the log-omega source Gamma_omega |grad log_omega|^2 (spec L2, decision O1):
 * the broken element gradient, or the BR2 globally lifted gradient grad_h lw + sum_f r_f([lw])
 * with r_f from the SIPG trace average (Dirichlet data on boundary faces, none on flux faces).
 * The lifted form needs neighbour traces, so it is computed in prepare_residual().
 */
enum class SSTLogOmegaGradientSource { BROKEN, BR2_LIFTED };

/**
 * @brief U6 residual operator that keeps the existing four-state path independent.
 *
 * This coupled operator assembles the laminar mean-flow residual (NavierStokesWeakFormulation)
 * for variables 0--3 plus the turbulent stress and heat flux, and conservative rho*k/rho*omega
 * advection, variable-coefficient SIPG diffusion, and SST sources for variables 4--5. The
 * turbulent mean-flow fluxes use the same SIPG form as the laminar ones (consistency average,
 * Hartmann--Houston adjoint term via dgfem/weak_forms/sipg_adjoint.hpp, per-equation penalty),
 * with mu_t frozen at each trace, and the laminar boundary state
 * (NavierStokesWeakFormulation::viscous_boundary_state) on boundary faces.
 *
 * Column 5 is rho*omega or, with SSTOmegaVariable::RHO_LOG_OMEGA (W4, decision D4, spec
 * "Log-omega formulation"), rho*log_omega with log_omega = ln(omega/omega_ref): the same
 * conservative advection (continuity mass flux x upwinded scalar, R1) and SIPG diffusion
 * Gamma_omega grad(log_omega) on the primitive log_omega, plus the sources of
 * SSTFrozenMeanModel::evaluate_log_omega (including Gamma_omega |grad log_omega|^2 with the broken
 * gradient and the realizability limiter). Boundary omega data stay physical omega and are
 * converted with ln(omega/omega_ref); Neumann/Robin data are log_omega-flux data (spec L6).
 */
class SSTCoupledResidualOperator final : public DGResidualOperator {
public:
    using WallDistanceField = std::function<double(const Vec2&)>;

    /** Pointwise mean/turbulent quantities used by channel post-processing. */
    struct ChannelPointData {
        double density = 0.0;
        double velocity_x = 0.0;
        double turbulent_kinetic_energy = 0.0;
        double omega = 0.0;
        double turbulent_viscosity = 0.0;
        double du_dy = 0.0;
        double total_shear_xy = 0.0;
    };

    /** Face-averaged wall momentum flux pieces, in the same sign convention as the residual. */
    struct WallMomentumFluxDiagnostic {
        double laminar_consistency = 0.0;
        double laminar_penalty = 0.0;
        double turbulent_consistency = 0.0;
        double turbulent_penalty = 0.0;

        [[nodiscard]] double total() const noexcept {
            return laminar_consistency + laminar_penalty + turbulent_consistency +
                   turbulent_penalty;
        }
    };

    /**
     * Default wall-distance floor d_min. The spec (sst_model_specification.md, "Blending and
     * eddy viscosity") makes the floor an implementation parameter to be recorded in diagnostics
     * and tests. The residual evaluates the closure at wall-face quadrature points where the
     * geometric distance is exactly zero; there d = max(d(x), d_min) drives F1, F2 -> 1 (the
     * correct near-wall limits) while keeping 500 nu/(d^2 omega) finite.
     */
    static constexpr double kDefaultWallDistanceFloor = 1.0e-8;

    /**
     * @param wall_distance Required pointwise wall distance d(x) >= 0 (for example
     *        make_wall_distance_field(mesh) from dgfem/diagnostics/wall_distance.hpp). An empty
     *        field is rejected; there is no silent default. Values below wall_distance_floor
     *        (including d = 0 on wall faces) are raised to the floor and counted.
     * @param wall_distance_floor Positive floor d_min (see kDefaultWallDistanceFloor).
     */
    SSTCoupledResidualOperator(double gamma = 1.4, double molecular_viscosity = 1.0e-3,
                               double prandtl = 0.72, double turbulent_prandtl = 0.9,
                               double penalty_prefactor = 5.0, WallDistanceField wall_distance = {},
                               SSTBoundaryProvider boundary_provider = {},
                               double turbulent_flux_scale = 1.0,
                               double wall_distance_floor = kDefaultWallDistanceFloor,
                               SSTOmegaVariable omega_variable = kDefaultSSTOmegaVariable,
                               double omega_ref = 1.0, double body_force_x = 0.0);

    [[nodiscard]] int get_n_vars() const noexcept override { return 6; }

    /**
     * Log path with BR2_LIFTED: computes the per-element lifting of the log_omega trace jumps for
     * the Gamma_omega |grad log_omega|^2 source (DGResidualAssembler calls this before every
     * assembly). volume_residual then requires a prepared, matching state and throws otherwise.
     * No-op on the rho*omega path and for BROKEN.
     */
    void prepare_residual(const std::vector<DView2>& state, const DGMesh& mesh) const override;

    [[nodiscard]] SSTLogOmegaGradientSource log_omega_gradient_source() const noexcept {
        return gradient_source_;
    }
    void set_log_omega_gradient_source(SSTLogOmegaGradientSource source) {
        gradient_source_ = source;
        lift_.clear();
    }

    /**
     * DIAGNOSTIC ONLY (W7c even-p study; not used by any production path). Per element e and
     * volume quadrature point q, {grad u, grad v} used for the SST model state only (strain and
     * vorticity in the closure and sources of volume_residual). The turbulent stress, heat flux
     * and grad k keep the broken element gradient; faces, source_jacobian_diag and the stability
     * rate are unaffected. Empty (default) = off, bit-identical to the operator without it.
     */
    using DiagnosticVelocityGradientTable = std::vector<std::vector<std::array<Vec2, 2>>>;
    void set_diagnostic_model_velocity_gradient(DiagnosticVelocityGradientTable table) {
        diagnostic_model_grad_uv_ = std::move(table);
    }

    /** Closure used for mu_t and the sources (W3a: SST or SST-Vm production form, D1). */
    [[nodiscard]] const SSTFrozenMeanModel& model() const noexcept { return model_; }
    void set_model(const SSTFrozenMeanModel& model) { model_ = model; }

    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& state,
                                         const ElementData& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const override;

    [[nodiscard]] DView2
    boundary_face_residual(int elem_id, int face_id, const DView2& state, const FaceData& face_data,
                           std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                           std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] double gamma() const noexcept { return gamma_; }
    [[nodiscard]] double molecular_viscosity() const noexcept { return molecular_viscosity_; }
    [[nodiscard]] double prandtl() const noexcept { return prandtl_; }
    [[nodiscard]] double turbulent_prandtl() const noexcept { return turbulent_prandtl_; }
    [[nodiscard]] double penalty_prefactor() const noexcept { return penalty_prefactor_; }
    [[nodiscard]] double turbulent_flux_scale() const noexcept { return turbulent_flux_scale_; }
    [[nodiscard]] double wall_distance_floor() const noexcept { return wall_distance_floor_; }
    /** Meaning of column 5 and the log reference omega_ref (reported in every output). */
    [[nodiscard]] SSTOmegaVariable omega_variable() const noexcept { return omega_variable_; }
    [[nodiscard]] double omega_ref() const noexcept { return omega_ref_; }
    /** Constant streamwise body force per unit volume; its work term is f_x u in energy. */
    [[nodiscard]] double body_force_x() const noexcept { return body_force_x_; }
    /** Evaluate channel quantities from one reconstructed U6 state and physical gradient. */
    [[nodiscard]] ChannelPointData channel_point_data(const DynVec& state, const GradUDyn& gradient,
                                                      const Vec2& x) const;
    /** Diagnostic wall traction for a NO_SLIP_WALL face, including turbulent stress terms. */
    [[nodiscard]] WallMomentumFluxDiagnostic
    compute_wall_momentum_flux_diagnostic(int elem_id, const DView2& state,
                                          const FaceData& face_data,
                                          std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                                          std::shared_ptr<DGSpace> dg_space) const;
    /** Column-5 value of a physical omega: omega, or ln(omega/omega_ref). */
    [[nodiscard]] double transported_omega(double omega) const;
    /** Number of closure evaluations (volume and face points) at which the floor was applied. */
    [[nodiscard]] long wall_distance_floor_activations() const noexcept {
        return wall_distance_floor_activations_->load(std::memory_order_relaxed);
    }

    /**
     * @brief Conservative diagonal destruction-rate estimate for point-implicit SSPRK stages.
     *
     * Production and cross-diffusion remain explicit. The returned entries are non-positive
     * estimates for the pointwise k and omega destruction derivatives in variables 4 and 5;
     * mean-flow entries are zero. rho*omega path: -beta* omega and -2 beta omega. Log path (spec
     * L8, decisions O6/O7): the exact destruction derivatives at frozen rho and F1,
     * -beta* omega_r 1[k > 0] and -beta omega_r 1[realizability limiter inactive].
     */
    [[nodiscard]] DynVec source_jacobian_diag(int elem_id, const DView2& state,
                                              const ElementData& elem_data,
                                              std::shared_ptr<DGSpace> dg_space) const;

    /**
     * @brief Explicit stability rate (1/time) of one element; the local stable step is
     *        dt = cfl / rate (cfl = 1 is the nominal limit in this normalization).
     *
     * Same structure as NavierStokesWeakFormulation::compute_local_stability_rate, extended to
     * all six equations. Maximised over the element's volume quadrature points:
     *
     *   advective  (2p+1) (|u| + c) / h            (rho k, rho omega advect with |u| <= |u|+c)
     *   viscous    max(sigma0, 1) (p+1)^4 nu_max / h^2, with
     *              nu_max = max( 4/3 (mu + s mu_t)/rho,                      momentum
     *                            gamma (mu/Pr + s mu_t/Pr_t)/rho,            energy (thermal)
     *                            (mu + sigma_k mu_t)/rho, (mu + sigma_omega mu_t)/rho )  k, omega
     *              (s = turbulent_flux_scale; the k/omega diffusivities always use mu_t)
     *   source     max(beta* omega, 2 beta omega)   (destruction Jacobian magnitudes; on the
     *              log path max(beta* omega_r, beta omega_r), spec L8)
     *
     * rate = advective + viscous + source. h_elem is the element size used by the caller (the
     * shortest vertex-to-vertex distance, as in CompressibleDGSolverBase).
     */
    [[nodiscard]] double local_stability_rate(int elem_id, const DView2& state,
                                              const ElementData& elem_data,
                                              std::shared_ptr<DGSpace> dg_space,
                                              double h_elem) const;

private:
    struct PointData;
    struct TurbulentFlux;

    /** lifted_grad_phi5 (log path only): gradient used in Gamma_omega |grad lw|^2 instead of the
     *  broken one (BR2_LIFTED, volume points). */
    [[nodiscard]] PointData
    evaluate_point(const DynVec& state, const GradUDyn& gradient, const Vec2& x,
                   const Vec2* lifted_grad_phi5 = nullptr,
                   const std::array<Vec2, 2>* model_grad_uv = nullptr) const;
    [[nodiscard]] bool uses_lifted_gradient() const noexcept;
    [[nodiscard]] double floored_wall_distance(const Vec2& x) const;
    [[nodiscard]] TurbulentFlux turbulent_flux(const PointData& point) const;
    /** Turbulent stress/heat flux with mu_t frozen at `point` and the given mean-flow velocity
     *  and gradients (linear in the gradients; used for wall-state fluxes and G_t(U)(J x n)). */
    [[nodiscard]] TurbulentFlux turbulent_flux(const PointData& point, const Vec2& velocity,
                                               const Vec2& grad_u, const Vec2& grad_v,
                                               const Vec2& grad_temperature,
                                               bool include_heat_flux) const;
    [[nodiscard]] DView2 extract_mean(const DView2& state) const;
    [[nodiscard]] DynVec mean_ghost(const DynVec& state, const Vec2& normal, const Vec2& x,
                                    const std::shared_ptr<BoundaryConditionEuler>& bc) const;
    [[nodiscard]] SSTTurbulenceBoundaryData boundary_data(int elem_id, int face_id) const;

    static void validate_state_shape(const DView2& state);

    double gamma_;
    double molecular_viscosity_;
    double prandtl_;
    double turbulent_prandtl_;
    double penalty_prefactor_;
    double turbulent_flux_scale_;
    WallDistanceField wall_distance_;
    SSTBoundaryProvider boundary_provider_;
    double wall_distance_floor_;
    SSTOmegaVariable omega_variable_;
    double omega_ref_;
    double body_force_x_;
    std::shared_ptr<std::atomic<long>> wall_distance_floor_activations_ =
        std::make_shared<std::atomic<long>>(0);
    NavierStokesWeakFormulation laminar_form_;
    SSTFrozenMeanModel model_;
    SSTLogOmegaGradientSource gradient_source_ = SSTLogOmegaGradientSource::BR2_LIFTED;
    /// prepare_residual cache: per element the lifting coefficients (n_basis x 2) and the
    /// (rho, rho lw) coefficients they were computed from (n_basis x 2), and mass inverses.
    struct LiftCache {
        DView2 lift;
        DView2 snapshot;
    };
    mutable std::vector<LiftCache> lift_;
    mutable std::vector<DView2> mass_inverse_;
    /// DIAGNOSTIC ONLY: see set_diagnostic_model_velocity_gradient.
    DiagnosticVelocityGradientTable diagnostic_model_grad_uv_;
};

}  // namespace dgfem
