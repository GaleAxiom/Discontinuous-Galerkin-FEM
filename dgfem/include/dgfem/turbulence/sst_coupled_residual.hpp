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

#include <cstdint>

#include <array>
#include <atomic>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>

namespace dgfem {

/**
 * Gradient used in the log-omega source Gamma_omega |grad log_omega|^2 (spec L2, decision O1):
 * the broken element gradient, or the BR2 globally lifted gradient grad_h lw + sum_f r_f([lw])
 * with r_f from the SIPG trace average (Dirichlet data on boundary faces, none on flux faces).
 * The lifted form needs neighbour traces, so it is computed in prepare_residual().
 */
enum class SSTLogOmegaGradientSource { BROKEN, BR2_LIFTED };

/**
 * Velocity gradient in the SST model state (config key sst.model_velocity_gradient, W9): the
 * strain, vorticity, divergence, realizability lambda_max(S*), F2/mu_t limiter S and production
 * limiter of the closure and sources.
 *  - LIFTED (default): grad u = (G(rho u) - u G(rho)) / rho with G(w) = grad_h w + r(w), r the
 *    global lifting of the trace jumps of rho, rho u, rho v (trace average on interior and
 *    periodic faces, the viscous boundary state U_Gamma of
 *    NavierStokesWeakFormulation::viscous_boundary_state on boundary faces). The broken gradient
 *    of the projected velocity has an O(h^p) element-mean error that is not cancelled at even p
 *    (rate p instead of p+1 for k and omega, W7c); the lifted one does not.
 *  - BROKEN: the element gradient (behaviour before W9).
 * The SIPG turbulent stress and heat flux always use the broken gradient (standard SIPG), and
 * face-point closure evaluations (mu_t and the diffusivities at traces) keep it too: a lifted
 * gradient at a face would couple the face residual to the neighbours of both sides, beyond the
 * face-adjacency stencil of the coloured FD Jacobian.
 */
enum class SSTModelVelocityGradient { LIFTED, BROKEN };

/** "lifted" | "broken" (throws std::invalid_argument otherwise). */
[[nodiscard]] SSTModelVelocityGradient parse_sst_model_velocity_gradient(const std::string& text);
[[nodiscard]] std::string to_string(SSTModelVelocityGradient mode);

/**
 * Gradients of k and of the column-5 scalar (ln omega, or omega on the rho*omega path) in the
 * SST cross-diffusion CD_kw = 2 rho sigma_w2 grad k . grad ln(omega) (config key
 * sst.cross_diffusion_gradient, W47). CD_kw enters both F1 = tanh(arg1^4) (through arg1's branch
 * 4 rho sigma_w2 k / (CD_kw d^2)) and the (1 - F1) cross-diffusion source.
 *  - BROKEN (default): the element-local gradients (behaviour before W47, bit-identical).
 *  - LIFTED: the corrected gradients grad_h w + r(w) of Bassi, Crivellini, Rebay & Savini
 *    (2005), Computers & Fluids 34, "Discontinuous Galerkin solution of the Reynolds-averaged
 *    Navier-Stokes and k-omega turbulence model equations": source terms that depend on
 *    gradients are evaluated with the gradient corrected by the global lifting of the trace
 *    jumps, the same lifting operator as the log-omega BR2 source (trace average on interior and
 *    periodic faces; on boundary faces the Dirichlet datum of the corresponding diffusion flux,
 *    and no lifting on Neumann/Robin faces, where the diffusion flux takes no boundary value:
 *    the mirrored ghost of a zero-normal-gradient symmetry plane equals the interior trace).
 *    In sub-resolved cells the broken slopes are noise that F1 (through 1/d^2) amplifies to an
 *    O(1) switch; the lifted gradient is the consistent gradient of the discrete field.
 * Volume quadrature points only (residual sources and closure, source_jacobian_diag, stability
 * rate, channel_point_data element overload); face-point closures keep the broken gradient, as
 * for SSTModelVelocityGradient and the log-omega BR2 source.
 *  - LIFTED_CONSISTENT (W48): LIFTED plus two consistency corrections of the gradients that
 *    enter CD_kw (volume points only, as LIFTED):
 *    (i) D7 clip: the closure uses k_bar = max(k, 0) (Bassi et al. 2005; its C^1 form with
 *        sst.k_clip_smoothing) everywhere, so CD_kw is built from grad k_bar = (dk_bar/dk) grad k.
 *        In the laminar near-wall cells at the leading edge the p = 1 k undershoots (k < 0 at
 *        the wall-side points): grad k there is noise of the clipped region, whose sign made
 *        CD_kw > 0 and, through 1/d^2, F1 an O(1) switch (W47 flat-plate diagnosis). The
 *        continuous near-wall limit (k ~ y^2 >= 0, grad k . grad omega < 0) has F1 = 1.
 *    (ii) Zero-normal-gradient (Neumann, zero datum) faces for k / column 5: BR2 imposes only
 *        boundary VALUES, so the lifted gradient left the broken normal slope of a symmetry
 *        plane in CD_kw. Each such face F of element K gets the BR2 lifting of an effective
 *        boundary value w_hat = w_K + delta_F (delta_F constant on F), with delta_F chosen so
 *        that the corrected gradient satisfies int_F G . n ds = 0, i.e. the Neumann condition
 *        weakly (face mean): delta_F = -int_F (grad_h w + r) . n / int_F L_F . n, L_F =
 *        M_K^{-1} int_F phi n. On smooth data with dw/dn = 0 the numerator is O(h^p)|F|, so the
 *        correction is O(h^p) (consistent); it is exact (G . n mean = 0) on the discrete field.
 *        Faces with a non-zero Neumann datum or Robin data are left uncorrected.
 */
enum class SSTCrossDiffusionGradient { BROKEN, LIFTED, LIFTED_CONSISTENT };

/** "broken" | "lifted" | "lifted_consistent" (throws std::invalid_argument otherwise). */
[[nodiscard]] SSTCrossDiffusionGradient parse_sst_cross_diffusion_gradient(const std::string& text);
[[nodiscard]] std::string to_string(SSTCrossDiffusionGradient mode);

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
        /// Closure switch diagnostics (W14b, see SSTFrozenMeanEvaluation::switch_mask);
        /// bit 7 = log-omega realizability limiter active.
        std::uint8_t switch_mask = 0;
        double mu_t_limiter_ratio = 0.0;
        double production_limiter_ratio = 0.0;
        /// Blending F1 and the (floored) CD_kw of the closure at this point (W47 diagnostics).
        double F1 = 0.0;
        double cross_diffusion_kw = 0.0;
    };

    /** Face-averaged wall momentum flux pieces, in the same sign convention as the residual. */
    struct WallMomentumFluxDiagnostic {
        double laminar_consistency = 0.0;
        double laminar_penalty = 0.0;
        double turbulent_consistency = 0.0;
        double turbulent_penalty = 0.0;
        /// Convective (Rusanov) wall flux minus its pressure part: the mirrored no-slip ghost
        /// makes the dissipation add -lambda rho u_t (EulerWeakFormulation::
        /// compute_wall_convective_momentum_flux_diagnostic, same flux as the residual).
        double convective_shear = 0.0;
        /// Central pressure part -{p} n_x of the convective wall flux (cp, not cf).
        double convective_pressure = 0.0;

        /// Old viscous-only (consistency + SIPG penalty) wall shear, kept for comparison.
        [[nodiscard]] double shear_viscous_only() const noexcept {
            return laminar_consistency + laminar_penalty + turbulent_consistency +
                   turbulent_penalty;
        }
        /// Full applied wall shear flux (viscous + convective, pressure excluded): the
        /// adjoint-consistent traction (Hartmann 2007) used for cf / tau_w.
        [[nodiscard]] double total() const noexcept {
            return shear_viscous_only() + convective_shear;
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

    /// Bumped by every setter (see DGResidualOperator::settings_generation).
    [[nodiscard]] std::uint64_t settings_generation() const noexcept override {
        return settings_generation_;
    }

    /**
     * Computes the per-element liftings needed by the volume terms (DGResidualAssembler calls
     * this before every assembly):
     *  - model velocity gradient LIFTED (both omega paths): the liftings of rho, rho u, rho v;
     *  - log path with BR2_LIFTED: the lifting of the log_omega trace jumps for the
     *    Gamma_omega |grad log_omega|^2 source;
     *  - cross_diffusion_gradient LIFTED: the liftings of k and phi5 for CD_kw.
     * Cost per call: one pass over the faces (traces of 3-4 columns) and one n_basis^2 x 8
     * mass-inverse product per element (the mass inverses are cached), well below one residual.
     * volume_residual, source_jacobian_diag, local_stability_rate and the element overload of
     * channel_point_data then require a prepared state matching the element's coefficients and
     * throw std::logic_error otherwise. No-op (cache cleared) when neither lifting is used.
     */
    void prepare_residual(const std::vector<DView2>& state, const DGMesh& mesh) const override;
    /// Local prepare_residual (BR2 lifts of the listed elements only; see DGResidualOperator).
    [[nodiscard]] bool prepare_residual_local(const std::vector<DView2>& state, const DGMesh& mesh,
                                              const std::vector<int>& elements) const override;
    /// Variable-selective & face-centric local prepare_residual: var_mask bit v = 1 means
    /// conserved variable v (0..5) may differ from the base state; unchanged lift columns are
    /// restored from base_lift_ without recomputation (bitwise identical to full prepare_residual).
    [[nodiscard]] bool prepare_residual_local_selective(const std::vector<DView2>& state,
                                                        const DGMesh& mesh,
                                                        const std::vector<int>& elements,
                                                        std::uint8_t var_mask) const;

    // Building blocks for SSTCoupledSolver's single-TeamPolicy fused color-probe pipeline.
    [[nodiscard]] bool can_prepare_local(const std::vector<DView2>& state,
                                         const DGMesh& mesh) const noexcept;
    [[nodiscard]] bool any_lift_enabled() const noexcept {
        return uses_lifted_gradient() || uses_lifted_velocity_gradient() ||
               uses_lifted_cross_diffusion();
    }
    [[nodiscard]] std::uint8_t active_lift_bits_for_var(std::uint8_t var_mask,
                                                        bool coupled_vel_bface,
                                                        bool noslip_bface) const noexcept;
    [[nodiscard]] const std::vector<char>& elem_has_coupled_vel_bface(const DGMesh& mesh) const;
    [[nodiscard]] const std::vector<char>& elem_has_noslip_bface(const DGMesh& mesh) const;
    void prepare_selective_lift_buffers(const DGMesh& mesh) const;
    void compute_interior_face_lift_jump(const std::vector<DView2>& state, const DGMesh& mesh,
                                         int face_index, std::uint8_t lift_bits) const;
    void compute_interior_face_lift_jump_into(const std::vector<DView2>& state, const DGMesh& mesh,
                                              int face_index, std::uint8_t lift_bits,
                                              double* dst_face) const;
    void gather_and_solve_element_lift_selective(const std::vector<DView2>& state,
                                                 const DGMesh& mesh, int e, std::uint8_t var_mask,
                                                 const int* iface_changed_slot = nullptr,
                                                 const double* probe_face_jumps = nullptr,
                                                 bool use_base_jumps = false) const;

    [[nodiscard]] SSTLogOmegaGradientSource log_omega_gradient_source() const noexcept {
        return gradient_source_;
    }
    void set_log_omega_gradient_source(SSTLogOmegaGradientSource source) {
        ++settings_generation_;
        gradient_source_ = source;
        lift_.clear();
    }

    /** Velocity gradient of the SST model state (sst.model_velocity_gradient, default LIFTED). */
    [[nodiscard]] SSTModelVelocityGradient model_velocity_gradient() const noexcept {
        return model_velocity_gradient_;
    }
    /// D7 smooth k clip width (W14), forwarded to the model; 0 = hard clip.
    void set_k_clip_smoothing(double eps) {
        model_.set_k_clip_smoothing(eps);
        ++settings_generation_;
    }
    /// Closure max/min switch smoothing (W14c), forwarded to the model; 0 = exact TMR.
    void set_switch_smoothing(double delta) {
        model_.set_switch_smoothing(delta);
        ++settings_generation_;
    }
    /** Bassi limited-state smooth max width (ln omega units), see SSTFrozenMeanModel. */
    void set_limited_state_smoothing(double delta) {
        model_.set_limited_state_smoothing(delta);
        ++settings_generation_;
    }
    void set_model_velocity_gradient(SSTModelVelocityGradient mode) {
        ++settings_generation_;
        model_velocity_gradient_ = mode;
        lift_.clear();
    }
    /** Gradients in CD_kw (sst.cross_diffusion_gradient, default BROKEN). */
    [[nodiscard]] SSTCrossDiffusionGradient cross_diffusion_gradient() const noexcept {
        return cross_diffusion_gradient_;
    }
    void set_cross_diffusion_gradient(SSTCrossDiffusionGradient mode) {
        ++settings_generation_;
        cross_diffusion_gradient_ = mode;
        lift_.clear();
    }

    /**
     * DIAGNOSTIC ONLY (W7c even-p study; not used by any production path). Per element e and
     * volume quadrature point q, {grad u, grad v} used for the SST model state only (strain and
     * vorticity in the closure and sources of volume_residual); takes precedence over
     * model_velocity_gradient() there. The turbulent stress, heat flux and grad k keep the broken
     * element gradient; faces, source_jacobian_diag and the stability rate are unaffected (they
     * follow model_velocity_gradient()). Empty (default) = off.
     */
    using DiagnosticVelocityGradientTable = std::vector<std::vector<std::array<Vec2, 2>>>;
    void set_diagnostic_model_velocity_gradient(DiagnosticVelocityGradientTable table) {
        ++settings_generation_;
        diagnostic_model_grad_uv_ = std::move(table);
    }

    /** Closure used for mu_t and the sources (W3a: SST or SST-Vm production form, D1). */
    [[nodiscard]] const SSTFrozenMeanModel& model() const noexcept { return model_; }
    void set_model(const SSTFrozenMeanModel& model) {
        model_ = model;
        ++settings_generation_;
    }

    /**
     * Sub-assembly selector used by SSTCoupledSolver to sum laminar (inviscid + viscous) and
     * turbulent residuals separately so hydrostatic pressure (~p_inf) cancels across element faces
     * before O(mu_t) turbulent stresses are added. Default ALL keeps direct callers unchanged.
     */
    enum class AssemblyPass { ALL, LAMINAR_ONLY, TURBULENT_ONLY };
    void set_assembly_pass(AssemblyPass pass) const noexcept { assembly_pass_ = pass; }
    [[nodiscard]] AssemblyPass assembly_pass() const noexcept { return assembly_pass_; }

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

    // Allocation-free variants (see DGResidualOperator); the returning APIs above wrap these.
    void reserve_thread_scratch(int n_basis, int n_vol_quad) const override;
    void volume_residual_into(int elem_id, const DView2& state, const ElementData& elem_data,
                              const std::shared_ptr<DGSpace>& dg_space,
                              const DView2& out) const override;
    void interior_face_residual_into(int elem_L, int elem_R, const DView2& state_L,
                                     const DView2& state_R, const FaceData& face_data_L,
                                     const FaceData& face_data_R,
                                     const std::shared_ptr<DGSpace>& dg_space,
                                     const IView1& permutation, const DView2& out_L,
                                     const DView2& out_R) const override;
    void boundary_face_residual_into(int elem_id, int face_id, const DView2& state,
                                     const FaceData& face_data,
                                     const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
                                     const std::shared_ptr<DGSpace>& dg_space,
                                     const DView2& out) const override;
    // Pass-explicit allocation-free residual kernels (thread-safe inside a single TeamPolicy
    // without mutating shared assembly_pass_).
    void volume_residual_pass_into(int elem_id, const DView2& state, const ElementData& elem_data,
                                   const std::shared_ptr<DGSpace>& dg_space, const DView2& out,
                                   AssemblyPass pass, bool record_diagnostics = true) const;
    void interior_face_residual_pass_into(int elem_L, int elem_R, const DView2& state_L,
                                          const DView2& state_R, const FaceData& face_data_L,
                                          const FaceData& face_data_R,
                                          const std::shared_ptr<DGSpace>& dg_space,
                                          const IView1& permutation, const DView2& out_L,
                                          const DView2& out_R, AssemblyPass pass, int face_L = -1,
                                          int face_R = -1, bool record_diagnostics = true) const;
    void
    boundary_face_residual_pass_into(int elem_id, int face_id, const DView2& state,
                                     const FaceData& face_data,
                                     const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
                                     const std::shared_ptr<DGSpace>& dg_space, const DView2& out,
                                     AssemblyPass pass, bool record_diagnostics = true) const;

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
    /**
     * Evaluate channel quantities from one reconstructed U6 state and physical (broken) gradient.
     * The model (mu_t) uses model_grad_uv = {grad u, grad v} if given, else the broken gradient;
     * du_dy and the stress use the broken gradient, as the residual's SIPG volume term does.
     * cd_grads = {grad k, grad phi5} for CD_kw if given (lifted cross diffusion), else broken.
     */
    [[nodiscard]] ChannelPointData
    channel_point_data(const DynVec& state, const GradUDyn& gradient, const Vec2& x,
                       const std::array<Vec2, 2>* model_grad_uv = nullptr,
                       const std::array<Vec2, 2>* cd_grads = nullptr) const;
    /**
     * Channel quantities at volume quadrature point q of element elem_id, with the same model
     * velocity gradient as volume_residual (requires prepare_residual with this state when
     * model_velocity_gradient() is LIFTED).
     */
    [[nodiscard]] ChannelPointData channel_point_data(int elem_id, const DView2& state,
                                                      const ElementData& elem_data,
                                                      const std::shared_ptr<DGSpace>& dg_space,
                                                      int q) const;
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
     *  broken one (BR2_LIFTED, volume points). cd_grads = {grad k, grad phi5} used in CD_kw (F1
     *  and the cross-diffusion source) instead of the broken ones (LIFTED, volume points). */
    [[nodiscard]] PointData evaluate_point(const DynVec& state, const GradUDyn& gradient,
                                           const Vec2& x, const Vec2* lifted_grad_phi5 = nullptr,
                                           const std::array<Vec2, 2>* model_grad_uv = nullptr,
                                           const std::array<Vec2, 2>* cd_grads = nullptr,
                                           const double* precomputed_raw_wall_dist = nullptr,
                                           bool record_diagnostics = true) const;
    /** Face-only fast path: populates only fields consumed by face fluxes (skips volume sources,
     *  switch masks, and atomic diagnostic counters; bitwise identical transport coefficients). */
    [[nodiscard]] PointData evaluate_face_point(const DynVec& state, const GradUDyn& gradient,
                                                const Vec2& x,
                                                const double* precomputed_raw_wall_dist = nullptr,
                                                bool record_diagnostics = true) const;
    [[nodiscard]] bool uses_lifted_gradient() const noexcept;
    [[nodiscard]] bool uses_lifted_velocity_gradient() const noexcept {
        return model_velocity_gradient_ == SSTModelVelocityGradient::LIFTED;
    }
    [[nodiscard]] bool uses_lifted_cross_diffusion() const noexcept {
        return cross_diffusion_gradient_ == SSTCrossDiffusionGradient::LIFTED ||
               cross_diffusion_gradient_ == SSTCrossDiffusionGradient::LIFTED_CONSISTENT;
    }
    [[nodiscard]] bool uses_consistent_cross_diffusion() const noexcept {
        return cross_diffusion_gradient_ == SSTCrossDiffusionGradient::LIFTED_CONSISTENT;
    }
    struct LiftCache;
    /** The prepared liftings of elem_id if any lifting is in use (nullptr otherwise); throws
     *  std::logic_error if they are missing or were computed from other coefficients. */
    [[nodiscard]] const LiftCache* prepared_lift(int elem_id, const DView2& state,
                                                 const char* caller) const;
    /** Model {grad u, grad v} at volume point q (lifted if the cache holds a velocity lift). */
    [[nodiscard]] std::array<Vec2, 2>
    model_velocity_gradient_at(const LiftCache* cache, const DView2& state, const DView2& phi,
                               const DView2& dphi_dx, int q) const;
    /** W48 (i): {(dk_bar/dk) grad k, grad phi5} (LIFTED_CONSISTENT; non-inlined). */
    [[nodiscard]] std::array<Vec2, 2>
    clip_consistent_cd_gradients(const Vec2& grad_k, const Vec2& grad_phi5, double k) const;
    /** W48 (ii): weak zero-normal-gradient correction of the CD_kw liftings on Neumann
     *  (zero-datum) boundary faces (LIFTED_CONSISTENT; serial, end of prepare_residual). */
    /// only != nullptr: correct only the boundary faces of elements with only[e] != 0.
    void apply_cd_neumann_correction(const std::vector<DView2>& state, const DGMesh& mesh,
                                     const std::vector<char>* only) const;
    void add_interior_face_lift_rhs(const std::vector<DView2>& state, const DGMesh& mesh,
                                    int face_index, bool add_L, bool add_R) const;
    void add_boundary_face_lift_rhs(const std::vector<DView2>& state, const DGMesh& mesh,
                                    int boundary_index, std::uint8_t lift_bits = 0x3Fu) const;
    void apply_cd_neumann_correction_for_element(const std::vector<DView2>& state,
                                                 const DGMesh& mesh, int elem_id,
                                                 std::uint8_t lift_bits) const;
    void solve_element_lift(int e, const DView2& state_e) const;
    void build_element_face_lists(const DGMesh& mesh) const;
    void accumulate_lift_rhs(const std::vector<DView2>& state, const DGMesh& mesh,
                             const std::vector<int>& elements) const;
    /** Lifted {grad k, grad phi5} at volume point q from the cache's cd_lift (requires
     *  uses_lifted_cross_diffusion() and a prepared cache). Allocation-free. */
    [[nodiscard]] std::array<Vec2, 2>
    cross_diffusion_gradients_at(const LiftCache& cache, const DView2& state, const DView2& phi,
                                 const DView2& dphi_dx, int q) const;
    /** volume_residual's point evaluation with the lifted CD_kw (cross-diffusion LIFTED). */
    [[nodiscard]] PointData evaluate_volume_point_lifted_cd(
        const LiftCache& cache, const DView2& state, const DView2& phi, const DView2& dphi_dx,
        int q, const DynVec& state_q, const GradUDyn& gradient_q, const Vec2& x,
        const Vec2* lifted_grad_phi5, const std::array<Vec2, 2>& model_grad_uv) const;
    /// Wall distance (floored); quadrature points of the last prepared mesh come from flat arrays
    /// (hot path) or the coordinate hash cache (standalone diagnostic calls).
    [[nodiscard]] double floored_wall_distance(const Vec2& x, bool record_diagnostics = true) const;
    [[nodiscard]] double floored_wall_distance_from_raw(double raw,
                                                        bool record_diagnostics = true) const;
    [[nodiscard]] const double*
    find_cached_face_wall_dist(int elem_id, const FaceData& face_data) const noexcept;
    using PointKey = std::array<std::uint64_t, 2>;
    struct PointKeyHash {
        [[nodiscard]] std::size_t operator()(const PointKey& key) const noexcept;
    };
    [[nodiscard]] static PointKey point_key(const Vec2& x);
    void cache_wall_distances(const DGMesh& mesh) const;
    [[nodiscard]] TurbulentFlux turbulent_flux(const PointData& point) const;
    /** Turbulent stress/heat flux with mu_t frozen at `point` and the given mean-flow velocity
     *  and gradients (linear in the gradients; used for wall-state fluxes and G_t(U)(J x n)). */
    [[nodiscard]] TurbulentFlux turbulent_flux(const PointData& point, const Vec2& velocity,
                                               const Vec2& grad_u, const Vec2& grad_v,
                                               const Vec2& grad_temperature,
                                               bool include_heat_flux) const;
    /** Mean-flow (first four) columns of `state`, copied into a reusable scratch buffer: the
     *  returned view aliases `mean_scratch_[slot]` (valid until the next call with that slot). */
    [[nodiscard]] DView2 extract_mean(const DView2& state, int slot = 0) const;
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
    SSTModelVelocityGradient model_velocity_gradient_ = SSTModelVelocityGradient::LIFTED;
    SSTCrossDiffusionGradient cross_diffusion_gradient_ = SSTCrossDiffusionGradient::BROKEN;
    /// prepare_residual cache, per element: lifting coefficients of log_omega (n_basis x 2, log
    /// path BR2 only), of rho, rho u, rho v (n_basis x 6, columns 2c + d; LIFTED only), of k and
    /// phi5 for CD_kw (n_basis x 4, columns k_x, k_y, phi5_x, phi5_y; cross-diffusion LIFTED
    /// only), and the element coefficients they were computed from (n_basis x 6). Mass inverses
    /// separately.
    struct LiftCache {
        DView2 lift;
        DView2 velocity_lift;
        DView2 cd_lift;
        DView2 snapshot;
    };
    // THREADING: volume_residual / interior_face_residual / boundary_face_residual are called
    // concurrently from Kokkos::parallel_for (DGResidualAssembler::assemble). lift_ and
    // mass_inverse_ are written ONLY in prepare_residual (called serially, once per assembly,
    // before the loops) and are read-only inside the loops -> safely shared. mean_scratch_ is
    // written on every kernel call -> per-thread (PerThreadScratch). The floor-activation
    // counter is a std::atomic. model_ / laminar_form_ evaluation is const (laminar_form_ keeps
    // its own scratch in PerThreadScratch).
    mutable std::vector<LiftCache> lift_;
    mutable std::vector<LiftCache> base_lift_;
    mutable std::vector<DView2> mass_inverse_;
    /// prepare_residual's per-element lift right-hand sides, reused across calls (serial only).
    std::uint64_t settings_generation_ = 0;
    mutable AssemblyPass assembly_pass_ = AssemblyPass::ALL;
    mutable std::vector<DView2> lift_rhs_;
    /// Flat per-(interior_face, q, 6) trace jump scratch for face-centric BR2 lift.
    mutable std::vector<double> lift_face_jumps_;
    /// Snapshot of base interior-face trace jumps populated once per full prepare_residual.
    mutable std::vector<double> base_lift_face_jumps_;
    mutable int lift_face_n_fq_ = 0;
    mutable std::vector<char> elem_has_coupled_vel_bface_;
    mutable std::vector<char> elem_has_noslip_bface_;
    /// Raw wall distance per quadrature point (exact coordinate bits) of the mesh generation
    /// wall_distance_generation_; written only in prepare_residual (serial), read-only in the
    /// kernels.
    mutable std::unordered_map<PointKey, double, PointKeyHash> wall_distance_cache_;
    mutable std::vector<const ElementData*> vol_elem_ptrs_;
    mutable std::vector<double> vol_wall_dist_;
    mutable std::vector<const FaceData*> face_data_ptrs_;
    mutable std::vector<double> face_wall_dist_;
    mutable int n_elem_cached_ = 0;
    mutable int n_vol_quad_cached_ = 0;
    mutable int n_face_quad_cached_ = 0;
    mutable int max_faces_cached_ = 0;
    mutable std::uint64_t wall_distance_generation_ = 0;  ///< DGMesh::generation() cached
    /// Mesh generation and settings of the last full prepare_residual (prepare_residual_local
    /// requires both unchanged).
    mutable std::uint64_t lift_generation_ = 0;
    mutable std::uint64_t mass_inverse_generation_ = 0;
    mutable std::uint64_t lift_settings_generation_ = 0;
    /// prepare_residual_local's element -> face lists (ascending) and serial work buffers.
    mutable std::vector<std::vector<int>> element_interior_faces_;
    mutable std::vector<std::vector<int>> element_boundary_faces_;
    mutable std::vector<char> local_mark_;
    mutable std::vector<int> local_faces_;
    mutable std::uint64_t face_lists_generation_ = 0;
    mutable std::vector<int> all_elements_;
    PerThreadScratch<std::array<DView2, 2>> mean_scratch_;
    /// DIAGNOSTIC ONLY: see set_diagnostic_model_velocity_gradient.
    DiagnosticVelocityGradientTable diagnostic_model_grad_uv_;
};

}  // namespace dgfem
