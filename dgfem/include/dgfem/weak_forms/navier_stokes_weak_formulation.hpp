/**
 * @file navier_stokes_weak_formulation.hpp
 * @brief Weak formulation for compressible Navier-Stokes equations (laminar)
 */

#pragma once

#include "dgfem/weak_forms/euler_weak_formulation.hpp"

#include <optional>

#include <algorithm>
#include <array>

namespace dgfem {

/// Gradient of the 4 conserved variables w.r.t. physical (x,y): GradU4[v] = (d U_v/dx, d U_v/dy).
/// Kept as a fixed-size type for the genuinely fixed-4 NS viscous-stress physics
/// (compute_primitive_gradients) -- unrelated to DynVec's job one layer up (see GradUDyn below).
using GradU4 = std::array<Vec2, 4>;

/// Stack-allocated small vector of physical-space gradients (mirroring DynVec's inline storage):
/// zero heap allocation for n_vars <= 8 (Euler/NS/SA/SST), spilling to std::vector only if > 8.
class GradUDyn {
public:
    static constexpr std::size_t kInlineCapacity = 8;

    GradUDyn() = default;
    explicit GradUDyn(std::size_t n, Vec2 val = Vec2{0.0, 0.0}) : n_(n) {
        if (n_ > kInlineCapacity) {
            heap_.assign(n_, val);
        } else {
            for (std::size_t i = 0; i < n_; ++i) {
                inline_[i] = val;
            }
        }
    }
    GradUDyn(std::initializer_list<Vec2> vals) : n_(vals.size()) {
        if (n_ > kInlineCapacity) {
            heap_.assign(vals.begin(), vals.end());
        } else {
            std::size_t i = 0;
            for (const Vec2& v : vals) {
                inline_[i++] = v;
            }
        }
    }
    GradUDyn(const std::vector<Vec2>& vals) : n_(vals.size()) {
        if (n_ > kInlineCapacity) {
            heap_ = vals;
        } else {
            for (std::size_t i = 0; i < n_; ++i) {
                inline_[i] = vals[i];
            }
        }
    }

    void assign(std::size_t n, Vec2 val) {
        n_ = n;
        if (n_ > kInlineCapacity) {
            heap_.assign(n_, val);
        } else {
            for (std::size_t i = 0; i < n_; ++i) {
                inline_[i] = val;
            }
        }
    }
    void resize(std::size_t n) {
        const std::size_t old_n = n_;
        if (n > kInlineCapacity) {
            if (old_n <= kInlineCapacity) {
                heap_.assign(n, Vec2{0.0, 0.0});
                for (std::size_t i = 0; i < old_n; ++i) {
                    heap_[i] = inline_[i];
                }
            } else {
                heap_.resize(n, Vec2{0.0, 0.0});
            }
        } else {
            if (old_n > kInlineCapacity) {
                for (std::size_t i = 0; i < n; ++i) {
                    inline_[i] = heap_[i];
                }
            } else {
                for (std::size_t i = old_n; i < n; ++i) {
                    inline_[i] = Vec2{0.0, 0.0};
                }
            }
        }
        n_ = n;
    }

    [[nodiscard]] std::size_t size() const noexcept { return n_; }
    [[nodiscard]] bool empty() const noexcept { return n_ == 0; }
    [[nodiscard]] Vec2* data() noexcept {
        return n_ > kInlineCapacity ? heap_.data() : inline_.data();
    }
    [[nodiscard]] const Vec2* data() const noexcept {
        return n_ > kInlineCapacity ? heap_.data() : inline_.data();
    }
    [[nodiscard]] Vec2& operator[](std::size_t i) noexcept { return data()[i]; }
    [[nodiscard]] const Vec2& operator[](std::size_t i) const noexcept { return data()[i]; }
    [[nodiscard]] Vec2* begin() noexcept { return data(); }
    [[nodiscard]] Vec2* end() noexcept { return data() + n_; }
    [[nodiscard]] const Vec2* begin() const noexcept { return data(); }
    [[nodiscard]] const Vec2* end() const noexcept { return data() + n_; }

private:
    std::size_t n_ = 0;
    std::array<Vec2, kInlineCapacity> inline_{};
    std::vector<Vec2> heap_;
};

/**
 * @brief Navier-Stokes weak formulation with laminar viscous fluxes, symmetric interior penalty
 * (SIPG) discretisation of Hartmann & Houston (J. Comput. Phys. 227, 2008): consistency flux
 * average, adjoint-consistency term -theta <{G^T grad v} : [U]> (dgfem/weak_forms/
 * sipg_adjoint.hpp) and the Hartmann--Houston interior penalty sigma0 (p+1)^2 / h_perp
 * {G(U)} [U] (x) n . n (the conserved jump weighted by the viscous flux Jacobian, so the
 * continuity equation and the entropy/density direction are not penalised).
 * compute_penalty_parameter() returns sigma0 mu (p+1)^2 / h; the G-weighted penalty uses it
 * divided by mu.
 */
class NavierStokesWeakFormulation : public EulerWeakFormulation {
public:
    NavierStokesWeakFormulation(double gamma = 1.4, double dynamic_viscosity = 1.0e-3,
                                double prandtl = 0.72, double penalty_prefactor = 5.0);
    ~NavierStokesWeakFormulation() override = default;

    [[nodiscard]] std::string get_type() const override { return "NavierStokes"; }
    [[nodiscard]] bool has_viscous_terms() const noexcept override { return true; }

    void reserve_thread_scratch(int n_basis, int n_vars, int n_vol_quad) const override;

    [[nodiscard]] DView2 viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                 const ElementData& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] std::tuple<DView2, DView2>
    viscous_interior_face_residual(int elem_L, int elem_R, const DView2& u_coeffs_L,
                                   const DView2& u_coeffs_R, const FaceData& face_data_L,
                                   const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
                                   const IView1& permutation = IView1()) const override;

    [[nodiscard]] DView2
    viscous_boundary_face_residual(int elem_id, const DView2& u_coeffs, const FaceData& face_data,
                                   std::shared_ptr<BoundaryConditionEuler> bc,
                                   std::shared_ptr<DGSpace> dg_space) const override;

    /**
     * Fused, stack-only laminar (Euler inviscid + Navier-Stokes viscous) residual accumulation
     * operating directly on columns 0..3 of any state/residual with extent(1) >= 4 (no extract_mean
     * copy, no duplicate trace interpolation or primitive conversions, zero DynVec/GradUDyn temps).
     * Adds into `residual` (caller zeroes if needed). Algebraically identical to calling Euler + NS
     * separately.
     */
    void add_laminar_volume_residual_into(int elem_id, const DView2& state,
                                          const ElementData& elem_data,
                                          const std::shared_ptr<DGSpace>& dg_space,
                                          const DView2& residual) const;

    void add_laminar_interior_face_residual_into(int elem_L, int elem_R, const DView2& state_L,
                                                 const DView2& state_R, const FaceData& face_data_L,
                                                 const FaceData& face_data_R,
                                                 const std::shared_ptr<DGSpace>& dg_space,
                                                 const IView1& permutation,
                                                 const DView2& residual_L,
                                                 const DView2& residual_R) const;

    void add_laminar_boundary_face_residual_into(int elem_id, const DView2& state,
                                                 const FaceData& face_data,
                                                 const std::shared_ptr<BoundaryConditionEuler>& bc,
                                                 const std::shared_ptr<DGSpace>& dg_space,
                                                 const DView2& residual) const;

    [[nodiscard]] double compute_penalty_parameter(int p, double h) const override;

    // Shape-robust SIPG penalty length scale for a face: the adjacent element's extent
    // PERPENDICULAR to the face, h_perp = |element|/|face| (precomputed in DGSpace::
    // compute_face_data), falling back to the face length if a caller supplies a face_data map
    // without it. Identical to the face length on isotropic quads (squares), but on anisotropic
    // (e.g. wall-graded) cells SIPG coercivity requires the penalty ~ mu*(p+1)^2/h to use the
    // perpendicular extent -- using the face's own length under-penalizes wall-normal diffusion
    // by the cell aspect ratio. For an interior face, pass both sides' face_data and the min of
    // the two h_perp values is used (standard conservative choice for nonconforming sizes).
    [[nodiscard]] static double penalty_length_scale(const FaceData& fd) {
        return (fd.h_perp.extent(0) > 0) ? fd.h_perp(0, 0) : fd.length(0, 0);
    }
    [[nodiscard]] static double penalty_length_scale(const FaceData& fd_L, const FaceData& fd_R) {
        return std::min(penalty_length_scale(fd_L), penalty_length_scale(fd_R));
    }

    // Adds the viscous/SIPG-penalty stability rate on top of the base (advective) rate --
    // (p+1)^4 * nu_eff / h^2, where nu_eff is the largest molecular momentum/thermal diffusivity.
    // The (p+1)^4 (not (p+1)^2) accounts for the SIPG penalty's own (p+1)^2/h scaling and the
    // volume diffusion operator's (p+1)^2 polynomial-resolution stiffness as two distinct,
    // multiplicatively-combining effects.
    [[nodiscard]] double compute_local_stability_rate(int elem_id, const DView2& u_coeffs_elem,
                                                      const ElementData& elem_data,
                                                      std::shared_ptr<DGSpace> dg_space,
                                                      double h_elem) const override;

    // Diagnostic-only wall-shear flux (consistency + penalty, see base class docs) -- real
    // implementation, matching viscous_boundary_face_residual's NO_SLIP_WALL formula exactly
    // (read-only re-derivation, doesn't touch or share state with the actual residual path).
    // Returns {0, 0} for any boundary condition type other than NO_SLIP_WALL.
    [[nodiscard]] std::pair<double, double>
    compute_wall_momentum_flux_diagnostic(int elem_id, const DView2& u_coeffs_elem,
                                          const FaceData& face_data,
                                          std::shared_ptr<BoundaryConditionEuler> bc,
                                          std::shared_ptr<DGSpace> dg_space) const override;

    /**
     * @brief Boundary state U_b used by the viscous boundary terms (consistency flux
     * F_v(U_b, grad U_h), adjoint term and penalty, on every boundary type), after Hartmann &
     * Houston's u_Gamma(u^+):
     *  - NO_SLIP_WALL: interior density, wall velocity; total energy from the interior pressure
     *    (adiabatic) or rho c_v T_wall + wall kinetic energy (isothermal). The density row is
     *    never penalised, and at an adiabatic wall the heat flux is excluded (heat_flux=false).
     *  - FAR_FIELD: the prescribed state.
     *  - SUBSONIC_INFLOW_TOTAL: the total-condition inflow state (subsonic_inflow_total_primitive
     *    with outward normal -direction, as no face normal is passed here).
     *  - FAR_FIELD_RIEMANN: the characteristic far-field state (far_field_riemann_primitive);
     *    requires `outward_normal` (throws otherwise).
     *  - SLIP_WALL, OUTFLOW: the interior trace (no viscous data imposed; zero jump).
     */
    struct ViscousBoundaryState {
        DynVec state = DynVec(4);
        bool heat_flux = true;
        bool no_slip_wall = false;
    };
    [[nodiscard]] ViscousBoundaryState
    viscous_boundary_state(const DynVec& U_interior, const Vec2& x,
                           const std::shared_ptr<BoundaryConditionEuler>& bc,
                           const std::optional<Vec2>& outward_normal = std::nullopt) const;

    /**
     * @brief Laminar viscous flux {F_x, F_y}(U, grad_U). Linear in grad_U at fixed U, so with
     * grad_U = jump_gradient(J, n) it returns G(U)(J (x) n) for the SIPG adjoint term. With
     * include_heat_flux=false the Fourier heat flux is dropped (adiabatic-wall flux).
     */
    [[nodiscard]] std::pair<DynVec, DynVec> viscous_flux(const DynVec& U, const GradUDyn& grad_U,
                                                         bool include_heat_flux = true) const;

    /// SIPG symmetry parameter theta (1 = SIPG, default; 0 = IIPG; -1 = NIPG).
    void set_symmetry_parameter(double theta) { theta_ = theta; }
    [[nodiscard]] double get_symmetry_parameter() const noexcept { return theta_; }

    [[nodiscard]] double get_dynamic_viscosity() const noexcept { return mu_; }
    [[nodiscard]] double get_prandtl() const noexcept { return prandtl_; }
    [[nodiscard]] double get_gas_constant() const noexcept { return gas_constant_; }

protected:
    struct PrimitiveGradientData {
        double rho{};
        double u{};
        double v{};
        double p{};
        double temperature{};
        Vec2 grad_rho{0.0, 0.0};
        Vec2 grad_u{0.0, 0.0};
        Vec2 grad_v{0.0, 0.0};
        Vec2 grad_T{0.0, 0.0};
        double divergence{};
        double tau_xx{};
        double tau_xy{};
        double tau_yy{};
        double q_x{};
        double q_y{};
    };

    // Fixed-4 Navier--Stokes viscous stress and heat-flux physics.
    [[nodiscard]] PrimitiveGradientData compute_primitive_gradients(const Vec4& U,
                                                                    const GradU4& grad_U) const;

private:
    // Four-component viscous flux used by the volume and face residuals.
    [[nodiscard]] std::pair<DynVec, DynVec>
    compute_viscous_fluxes(int elem_id, const DynVec& U, const GradUDyn& grad_U,
                           bool include_heat_flux = true) const;

    double mu_;
    double prandtl_;
    double sigma0_;
    double gas_constant_;
    double theta_ = 1.0;

    // Reused scratch buffers for the viscous residuals, mirroring EulerWeakFormulation's own
    // per-thread scratch (same caller contract: the returned DView2 is the calling thread's
    // buffer, valid until that thread's next viscous-residual call on this instance).
    PerThreadScratch<ResidualScratch> visc_scratch_;
};

}  // namespace dgfem
