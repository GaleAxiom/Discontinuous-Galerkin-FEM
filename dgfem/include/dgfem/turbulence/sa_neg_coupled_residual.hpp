/**
 * @file sa_neg_coupled_residual.hpp
 * @brief Five-state coupled SA-neg residual operator (rho, rho u, rho v, rho E, rho nu_tilde).
 */

#pragma once

#include "dgfem/solver/dg_residual_assembler.hpp"
#include "dgfem/solver/dg_residual_operator.hpp"
#include "dgfem/time_integration/colored_fd_jacobian.hpp"
#include "dgfem/turbulence/sa_neg_model.hpp"
#include "dgfem/turbulence/sa_neg_state_layout.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include <cstdint>

#include <array>
#include <atomic>
#include <functional>
#include <memory>
#include <unordered_map>
#include <vector>

namespace dgfem {

/**
 * @brief Sensor-based artificial viscosity (Persson & Peraire 2006, AIAA 2006-112), smooth in the
 *        state so it can be differentiated by the steady Newton Jacobian. scale = 0 disables it
 *        (bit-identical residual).
 */
struct SANegArtificialViscosity {
    double scale = 0.0;       ///< epsilon_0
    double s0_offset = 4.0;   ///< c0 in s0 = -(c0 + 4 log10 p)
    double kappa = 1.0;       ///< half-width of the sine ramp in log10 sensor units
    int sensor_variable = 0;  ///< 0 = rho, 1 = rho u
};

/**
 * @brief Coupled SA-neg residual, mirroring SSTCoupledResidualOperator (mean-flow parts are a
 *        copy-adaptation of it; SST files are untouched).
 *
 * Mean flow (variables 0-3): NavierStokesWeakFormulation laminar residual (Rusanov + SIPG with the
 * Hartmann--Houston penalty, h_perp), plus the turbulent stress and heat flux with mu_t from the
 * SA-neg model (mu_t = 0 for nu_tilde < 0), kappa_t = cp mu_t / Pr_t, in the same SIPG form
 * (consistency average, adjoint term, G_t-weighted penalty) and the laminar viscous boundary state
 * on boundary faces.
 *
 * Turbulence (variable 4): d(rho nu_tilde)/dt + div(rho u nu_tilde) - div(D grad nu_tilde) = S.
 *  - advection: continuity mass flux (laminar Rusanov, first component) times the upwinded
 *    nu_tilde (ghost value on inflow faces);
 *  - diffusion: SIPG on the primitive nu_tilde, D = SANegPointOutput::diffusion_coefficient,
 *    consistency average of D grad nu_tilde, symmetric term with each side's D, penalty
 *    sigma0 (p+1)^2 max(D_avg, 0) / min(h_perp,L, h_perp,R);
 *  - source: SANegPointOutput::source at volume points, with the vorticity |dv/dx - du/dy|, grad
 *    rho and grad nu_tilde from the BR2-lifted gradients G(w) = grad_h w + r(w) of rho, rho u,
 *    rho v, rho nu_tilde (quotient rule), when use_lifted_gradients() (default); the volume
 *    diffusion flux and all face-point model evaluations use the broken gradient (face-adjacency
 *    stencil of the coloured FD Jacobian).
 * nu_tilde = (rho nu_tilde)/rho is never clipped.
 *
 * Optional artificial viscosity (set_artificial_viscosity, off by default): per element
 * eps_e = scale (h_e/p) (|u|+c)_mean r(s_e), s_e = log10(int (u-u_{p-1})^2 / int u^2) of the
 * sensor variable, where u - u_{p-1} is the part of u in the modes of the highest degree: total
 * degree i+j = p for the Dubiner (triangle) basis, max(i,j) = p for the tensor Legendre (quad)
 * basis; h_e = sqrt(|K_e|); r is a C^1 sine ramp around s0 = -(c0 + 4 log10 p). eps_e is computed
 * in prepare_residual and adds -div(eps grad U) to all five equations: broken-gradient volume
 * term, SIPG on interior faces (face-average eps in the penalty, same theta and h_perp penalty as
 * the nu_tilde diffusion), and no AV flux on boundary faces (natural condition).
 */
class SANegCoupledResidualOperator final : public DGResidualOperator {
public:
    using WallDistanceField = std::function<double(const Vec2&)>;

    /** Pointwise quantities for post-processing (flat plate / channel profiles). */
    struct PointDiagnostics {
        double density = 0.0;
        double velocity_x = 0.0;
        double velocity_y = 0.0;
        double nu_tilde = 0.0;
        double turbulent_viscosity = 0.0;
        double chi = 0.0;
        double du_dy = 0.0;
        double total_shear_xy = 0.0;
        double production = 0.0;
        double destruction = 0.0;
    };

    /** Face-averaged wall momentum (x) flux pieces, residual sign convention (as SST). */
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

    static constexpr double kDefaultWallDistanceFloor = 1.0e-8;

    /**
     * @param wall_distance Required d(x) >= 0 (make_wall_distance_field(mesh)); values below
     *        wall_distance_floor (d = 0 on wall faces) are raised to the floor and counted.
     * @param boundary_provider Required nu_tilde boundary data per boundary face.
     */
    SANegCoupledResidualOperator(double gamma = 1.4, double molecular_viscosity = 1.0e-3,
                                 double prandtl = 0.72, double turbulent_prandtl = 0.9,
                                 double penalty_prefactor = 5.0,
                                 WallDistanceField wall_distance = {},
                                 SANegBoundaryProvider boundary_provider = {},
                                 double turbulent_flux_scale = 1.0,
                                 double wall_distance_floor = kDefaultWallDistanceFloor,
                                 SANegModel model = SANegModel{});

    [[nodiscard]] int get_n_vars() const noexcept override { return SANegStateLayout::N_VARIABLES; }

    /** Computes the BR2 liftings of rho, rho u, rho v, rho nu_tilde (no-op if not lifted). Must be
     *  called with the assembled state before volume_residual / source_jacobian_diag /
     *  local_stability_rate / point_diagnostics (DGResidualAssembler::assemble does). */
    void prepare_residual(const std::vector<DView2>& state, const DGMesh& mesh) const override;
    bool prepare_residual_local(const std::vector<DView2>& state, const DGMesh& mesh,
                                const std::vector<int>& elements) const override;
    [[nodiscard]] std::uint64_t settings_generation() const noexcept override {
        return settings_generation_;
    }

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

    enum class AssemblyPass { ALL, LAMINAR_ONLY, TURBULENT_ONLY };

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

    // Pass-explicit allocation-free residual variants (used by fused color-probe pipeline).
    // When init_zero is false on TURBULENT_ONLY, the caller has pre-seeded `out` with the cached
    // laminar residual so the result is bitwise identical to AssemblyPass::ALL.
    void volume_residual_pass_into(int elem_id, const DView2& state, const ElementData& elem_data,
                                   const std::shared_ptr<DGSpace>& dg_space, const DView2& out,
                                   AssemblyPass pass, bool init_zero = true) const;
    void interior_face_residual_pass_into(int elem_L, int elem_R, const DView2& state_L,
                                          const DView2& state_R, const FaceData& face_data_L,
                                          const FaceData& face_data_R,
                                          const std::shared_ptr<DGSpace>& dg_space,
                                          const IView1& permutation, const DView2& out_L,
                                          const DView2& out_R, AssemblyPass pass,
                                          bool init_zero = true) const;
    void
    boundary_face_residual_pass_into(int elem_id, int face_id, const DView2& state,
                                     const FaceData& face_data,
                                     const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
                                     const std::shared_ptr<DGSpace>& dg_space, const DView2& out,
                                     AssemblyPass pass, bool init_zero = true) const;

    // Variable-selective & face-centric BR2 lift helpers (mirroring SSTCoupledResidualOperator).
    [[nodiscard]] bool can_prepare_local(const std::vector<DView2>& state,
                                         const DGMesh& mesh) const noexcept;
    [[nodiscard]] std::uint8_t active_lift_bits_for_var(std::uint8_t var_mask,
                                                        bool coupled_vel_bface, bool noslip_bface,
                                                        bool dirichlet_bface) const noexcept;
    [[nodiscard]] const std::vector<char>& elem_has_coupled_vel_bface(const DGMesh& mesh) const;
    [[nodiscard]] const std::vector<char>& elem_has_noslip_bface(const DGMesh& mesh) const;
    [[nodiscard]] const std::vector<char>& elem_has_dirichlet_bface(const DGMesh& mesh) const;
    void prepare_selective_lift_buffers(const DGMesh& mesh) const;
    void compute_interior_face_lift_jump(const std::vector<DView2>& state, const DGMesh& mesh,
                                         int face_index, std::uint8_t lift_bits) const;
    void compute_interior_face_lift_jump_into(const std::vector<DView2>& state, const DGMesh& mesh,
                                              int face_index, std::uint8_t lift_bits,
                                              double* dst_face) const;
    void gather_and_solve_element_lift_selective(const std::vector<DView2>& state,
                                                 const DGMesh& mesh, int elem_id,
                                                 std::uint8_t var_mask,
                                                 const int* iface_changed_slot = nullptr,
                                                 const double* probe_face_jumps = nullptr,
                                                 bool use_base_jumps = false) const;
    [[nodiscard]] bool prepare_residual_local_selective(const std::vector<DView2>& state,
                                                        const DGMesh& mesh,
                                                        const std::vector<int>& elements,
                                                        std::uint8_t var_mask) const;

    /** Non-positive diagonal estimate of d(source)/d(rho nu_tilde) per element (mean-flow
     *  entries zero): min over volume points of -2 destruction/(rho nu_tilde). */
    [[nodiscard]] DynVec source_jacobian_diag(int elem_id, const DView2& state,
                                              const ElementData& elem_data,
                                              std::shared_ptr<DGSpace> dg_space) const;

    /** Explicit stability rate (1/time), same form as SSTCoupledResidualOperator's, with
     *  nu_max = max(4/3 (mu+s mu_t)/rho, gamma (mu/Pr + s mu_t/Pr_t)/rho, D/rho). */
    [[nodiscard]] double local_stability_rate(int elem_id, const DView2& state,
                                              const ElementData& elem_data,
                                              std::shared_ptr<DGSpace> dg_space,
                                              double h_elem) const;

    /** Diagnostics at volume quadrature point q (same model gradients as volume_residual). */
    [[nodiscard]] PointDiagnostics point_diagnostics(int elem_id, const DView2& state,
                                                     const ElementData& elem_data,
                                                     const std::shared_ptr<DGSpace>& dg_space,
                                                     int q) const;

    /** Wall traction pieces on a NO_SLIP_WALL face (zero struct otherwise). */
    [[nodiscard]] WallMomentumFluxDiagnostic
    compute_wall_momentum_flux_diagnostic(int elem_id, const DView2& state,
                                          const FaceData& face_data,
                                          std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                                          std::shared_ptr<DGSpace> dg_space) const;

    [[nodiscard]] bool use_lifted_gradients() const noexcept { return use_lifted_gradients_; }
    void set_use_lifted_gradients(bool lifted) {
        use_lifted_gradients_ = lifted;
        lift_.clear();
        ++settings_generation_;
    }
    [[nodiscard]] const SANegModel& model() const noexcept { return model_; }
    void set_artificial_viscosity(const SANegArtificialViscosity& options);
    [[nodiscard]] const SANegArtificialViscosity& artificial_viscosity() const noexcept {
        return av_;
    }
    /** Per-element epsilon from the last prepare_residual (empty if AV is off). */
    [[nodiscard]] const std::vector<double>& artificial_viscosity_field() const noexcept {
        return av_epsilon_;
    }
    void set_model(const SANegModel& model) {
        model_ = model;
        ++settings_generation_;
    }
    /** Constant streamwise body force per unit mass (periodic channel driver), mirroring
     *  SSTCoupledResidualOperator::body_force_x: adds f to the x-momentum and f u to the energy
     *  volume residual. Default 0 (no source; bit-identical residual). Must be finite. */
    void set_body_force_x(double body_force_x);
    [[nodiscard]] double body_force_x() const noexcept { return body_force_x_; }

    [[nodiscard]] double gamma() const noexcept { return gamma_; }
    [[nodiscard]] double molecular_viscosity() const noexcept { return molecular_viscosity_; }
    [[nodiscard]] double prandtl() const noexcept { return prandtl_; }
    [[nodiscard]] double turbulent_prandtl() const noexcept { return turbulent_prandtl_; }
    [[nodiscard]] double penalty_prefactor() const noexcept { return penalty_prefactor_; }
    [[nodiscard]] double turbulent_flux_scale() const noexcept { return turbulent_flux_scale_; }
    [[nodiscard]] double wall_distance_floor() const noexcept { return wall_distance_floor_; }
    [[nodiscard]] long wall_distance_floor_activations() const noexcept {
        return wall_distance_floor_activations_->load(std::memory_order_relaxed);
    }
    [[nodiscard]] const NavierStokesWeakFormulation& laminar_form() const noexcept {
        return laminar_form_;
    }

private:
    struct PointData;
    struct TurbulentFlux;
    struct LiftCache {
        DView2 lift;      ///< n_basis x 8: columns 2c+d for c in {rho, rho u, rho v, rho nu_t}
        DView2 snapshot;  ///< coefficients the lift was computed from
    };
    /** Lifted (or broken) model gradients at a volume point. */
    struct ModelGradients {
        Vec2 grad_u{0.0, 0.0};
        Vec2 grad_v{0.0, 0.0};
        Vec2 grad_rho{0.0, 0.0};
        Vec2 grad_nu_tilde{0.0, 0.0};
    };

    using PointKey = std::array<std::uint64_t, 2>;
    struct PointKeyHash {
        std::size_t operator()(const PointKey& key) const noexcept;
    };
    static PointKey point_key(const Vec2& x);
    void cache_wall_distances(const DGMesh& mesh) const;
    [[nodiscard]] const double*
    find_cached_face_wall_dist(int elem_id, const FaceData& face_data) const noexcept;
    [[nodiscard]] double floored_wall_distance_from_raw(double raw) const;

    [[nodiscard]] PointData evaluate_point(const DynVec& state, const GradUDyn& gradient,
                                           const Vec2& x,
                                           const ModelGradients* model_gradients = nullptr,
                                           const double* precomputed_raw_wall_dist = nullptr) const;
    [[nodiscard]] PointData evaluate_face_point(const DynVec& state,
                                                const GradUDyn& gradient) const;
    [[nodiscard]] TurbulentFlux turbulent_flux(const PointData& point) const;
    [[nodiscard]] TurbulentFlux turbulent_flux(const PointData& point, const Vec2& velocity,
                                               const Vec2& grad_u, const Vec2& grad_v,
                                               const Vec2& grad_temperature,
                                               bool include_heat_flux) const;
    [[nodiscard]] const LiftCache* prepared_lift(int elem_id, const DView2& state,
                                                 const char* caller) const;
    [[nodiscard]] ModelGradients model_gradients_at(const LiftCache* cache, const DView2& state,
                                                    const DView2& phi, const DView2& dphi_dx,
                                                    int q) const;
    void build_element_face_lists(const DGMesh& mesh) const;
    void add_interior_face_lift_rhs(const std::vector<DView2>& state, const DGMesh& mesh, int f,
                                    bool do_L, bool do_R) const;
    void add_boundary_face_lift_rhs(const std::vector<DView2>& state, const DGMesh& mesh, int b,
                                    std::uint8_t lift_bits = 0x0Fu) const;
    void accumulate_lift_rhs(const std::vector<DView2>& state, const DGMesh& mesh,
                             const std::vector<int>& elements) const;
    void solve_element_lift(int elem_id, const DView2& state) const;
    void compute_av_for_elements(const std::vector<DView2>& state, const DGMesh& mesh,
                                 const std::vector<int>& elements) const;
    [[nodiscard]] double floored_wall_distance(const Vec2& x) const;
    [[nodiscard]] DView2 extract_mean(const DView2& state, int slot = 0) const;
    [[nodiscard]] DynVec mean_ghost(const DynVec& state, const Vec2& normal, const Vec2& x,
                                    const std::shared_ptr<BoundaryConditionEuler>& bc) const;
    [[nodiscard]] SANegTurbulenceBoundaryData boundary_data(int elem_id, int face_id) const;
    static void validate_state_shape(const DView2& state);
    void prepare_artificial_viscosity(const std::vector<DView2>& state, const DGMesh& mesh) const;
    [[nodiscard]] double element_av(int elem_id) const;

    double gamma_;
    double molecular_viscosity_;
    double prandtl_;
    double turbulent_prandtl_;
    double penalty_prefactor_;
    double turbulent_flux_scale_;
    WallDistanceField wall_distance_;
    SANegBoundaryProvider boundary_provider_;
    double wall_distance_floor_;
    SANegModel model_;
    double body_force_x_ = 0.0;
    bool use_lifted_gradients_ = true;
    std::uint64_t settings_generation_ = 1;
    std::shared_ptr<std::atomic<long>> wall_distance_floor_activations_ =
        std::make_shared<std::atomic<long>>(0);
    NavierStokesWeakFormulation laminar_form_;
    SANegArtificialViscosity av_;
    // THREADING: volume_residual / interior_face_residual / boundary_face_residual are called
    // concurrently from Kokkos::parallel_for (DGResidualAssembler::assemble). av_epsilon_, lift_,
    // lift_rhs_, mass_inverse_ and wall-distance caches are written ONLY in prepare_residual /
    // prepare_residual_local (before the residual loops) and are read-only inside the loops ->
    // safely shared. mean_scratch_ is written on every kernel call -> per-thread
    // (PerThreadScratch). The floor-activation counter is a std::atomic. model_ / laminar_form_
    // evaluation is const (laminar_form_ keeps its own scratch in PerThreadScratch).
    mutable std::vector<double> av_epsilon_;
    mutable std::vector<char> av_top_mode_;
    mutable std::uint64_t av_generation_ = 0;
    mutable std::uint64_t av_settings_generation_ = 0;
    mutable std::vector<LiftCache> lift_;
    mutable std::vector<LiftCache> base_lift_;
    mutable std::vector<DView2> lift_rhs_;
    mutable std::vector<double> lift_face_jumps_;
    mutable std::vector<double> base_lift_face_jumps_;
    mutable int lift_face_n_fq_ = 0;
    mutable std::vector<DView2> mass_inverse_;
    mutable std::uint64_t mass_inverse_generation_ = 0;
    mutable std::uint64_t lift_generation_ = 0;
    mutable std::uint64_t lift_settings_generation_ = 0;
    mutable std::uint64_t face_lists_generation_ = 0;
    mutable std::vector<std::vector<int>> element_interior_faces_;
    mutable std::vector<std::vector<int>> element_boundary_faces_;
    mutable std::vector<char> elem_has_coupled_vel_bface_;
    mutable std::vector<char> elem_has_noslip_bface_;
    mutable std::vector<char> elem_has_dirichlet_bface_;
    mutable std::vector<int> all_elements_;
    mutable std::vector<char> local_mark_;
    mutable std::vector<int> local_faces_;
    mutable std::uint64_t wall_distance_generation_ = 0;
    mutable int n_elem_cached_ = 0;
    mutable int n_vol_quad_cached_ = 0;
    mutable int n_face_quad_cached_ = 0;
    mutable int max_faces_cached_ = 0;
    mutable std::vector<const ElementData*> vol_elem_ptrs_;
    mutable std::vector<double> vol_wall_dist_;
    mutable std::vector<const FaceData*> face_data_ptrs_;
    mutable std::vector<double> face_wall_dist_;
    mutable std::unordered_map<PointKey, double, PointKeyHash> wall_distance_cache_;
    PerThreadScratch<std::array<DView2, 2>> mean_scratch_;
};

/**
 * @brief Mass-inverted coupled SA-neg RHS solver with zero-allocation localized FD support
 *        (mirroring SSTCoupledSolver's compute_rhs / compute_rhs_localized /
 *        compute_rhs_localized_flat).
 */
class SANegCoupledSolver {
public:
    using State = std::vector<DView2>;

    SANegCoupledSolver(std::shared_ptr<DGMesh> mesh,
                       std::shared_ptr<SANegCoupledResidualOperator> op);

    [[nodiscard]] State compute_rhs(const State& state) const;
    [[nodiscard]] State compute_rhs_localized(const State& state) const;
    [[nodiscard]] std::vector<double> compute_rhs_localized_flat(const State& state) const;
    /// Precomputed-topology single-TeamPolicy fused FD Jacobian color probe
    /// (PseudoTransientProblem::color_probe_jacobian). Returns false to fall back to rhs_flat.
    [[nodiscard]] bool probe_color_jacobian(const ColorProbeTopology& topo, int basis_idx,
                                            int var_idx, const State& u_state, bool verify_base,
                                            const std::vector<double>& eps_of_elem,
                                            const std::vector<double>& F0,
                                            ElementBlockJacobian& jacobian) const;
    [[nodiscard]] std::vector<double> stability_rates(const State& state) const;

    void invalidate_base() const noexcept {
        base_valid_ = false;
        base_lam_valid_ = false;
        assembler_.invalidate_base();
    }

    [[nodiscard]] long long full_evaluations() const noexcept {
        return assembler_.full_evaluations();
    }
    [[nodiscard]] long long localized_evaluations() const noexcept {
        return assembler_.localized_evaluations();
    }
    [[nodiscard]] const std::vector<DView2>& mass_inverse_blocks() const noexcept {
        return mass_inverse_blocks_;
    }
    [[nodiscard]] const std::vector<std::vector<int>>& adjacency() const noexcept {
        return adjacency_;
    }

private:
    void update_base_from_residual_buf(const State& state, int n_basis, int n_vars) const;
    void ensure_base_laminar_cache(int n_basis, int n_vars) const;

    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<SANegCoupledResidualOperator> op_;
    DGResidualAssembler assembler_;
    std::vector<DView2> mass_inverse_blocks_;
    std::vector<std::vector<int>> adjacency_;
    std::vector<double> element_h_;

    mutable bool base_valid_ = false;
    mutable bool base_lam_valid_ = false;
    mutable std::uint64_t base_mesh_generation_ = 0;
    mutable std::uint64_t base_settings_generation_ = 0;
    mutable State base_state_;
    mutable State probe_state_;
    mutable State base_rhs_;
    mutable std::vector<double> base_rhs_flat_;
    mutable State localized_res_buf_;
    mutable std::vector<int> localized_affected_;
    mutable std::vector<char> localized_affected_mark_;

    // Precomputed per-color face topology and compact contiguous per-probe buffers.
    struct ColorFaceTopology {
        std::uint64_t group_hash = 0;
        std::size_t group_size = 0;
        std::vector<int> affected_group_slot;
        std::vector<int> changed_ifaces;
        std::vector<std::uint8_t> changed_iface_flags;
        std::vector<int> changed_bfaces;
        std::vector<int> iface_changed_slot;
        std::vector<int> bface_changed_slot;
    };
    mutable std::uint64_t color_face_cache_generation_ = 0;
    mutable std::vector<ColorFaceTopology> color_face_cache_;
    mutable std::vector<double> probe_lift_face_jumps_;
    mutable std::vector<double> probe_vol_flat_;
    mutable std::vector<double> probe_face_L_flat_;
    mutable std::vector<double> probe_face_R_flat_;
    mutable std::vector<double> probe_bface_flat_;
    mutable State probe_vol_views_;
    mutable State probe_face_L_views_;
    mutable State probe_face_R_views_;
    mutable State probe_bface_views_;
    // Lazy base laminar residual pieces (populated once per Jacobian refresh on first v == 4).
    mutable std::vector<double> base_lam_vol_flat_;
    mutable std::vector<double> base_lam_fL_flat_;
    mutable std::vector<double> base_lam_fR_flat_;
    mutable std::vector<double> base_lam_bf_flat_;
    mutable State base_lam_vol_views_;
    mutable State base_lam_fL_views_;
    mutable State base_lam_fR_views_;
    mutable State base_lam_bf_views_;
};

}  // namespace dgfem
