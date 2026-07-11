/**
 * @file navier_stokes_weak_formulation.hpp
 * @brief Weak formulation for compressible Navier-Stokes equations (laminar)
 */

#pragma once

#include "dgfem/weak_forms/euler_weak_formulation.hpp"

#include <algorithm>
#include <array>

namespace dgfem {

/// Gradient of the 4 conserved variables w.r.t. physical (x,y): GradU4[v] = (d U_v/dx, d U_v/dy).
/// Kept as a fixed-size type for the genuinely fixed-4 NS viscous-stress physics
/// (compute_primitive_gradients) -- unrelated to DynVec's job one layer up (see GradUDyn below).
using GradU4 = std::array<Vec2, 4>;

/// Gradient of the full n_vars-wide state (the 4 coupled Euler/NS variables plus any passively-
/// advected extra transport scalars, e.g. k-omega's rho*k/rho*omega): GradUDyn[v] = (d U_v/dx,
/// d U_v/dy), sized n_vars. Plain std::vector rather than a DynVec-of-Vec2: this is only built
/// once per (quadrature point, element/face) -- not multiplied by RK-stage count the way
/// get_fluxes/rusanov_flux are called -- so it isn't hot enough to need small-buffer
/// optimization.
using GradUDyn = std::vector<Vec2>;

/**
 * @brief Navier-Stokes weak formulation with laminar viscous fluxes using SIPG-style penalties
 */
class NavierStokesWeakFormulation : public EulerWeakFormulation {
public:
    NavierStokesWeakFormulation(double gamma = 1.4, double dynamic_viscosity = 1.0e-3,
                                double prandtl = 0.72, double penalty_prefactor = 5.0);
    ~NavierStokesWeakFormulation() override = default;

    [[nodiscard]] std::string get_type() const override { return "NavierStokes"; }
    [[nodiscard]] bool has_viscous_terms() const noexcept override { return true; }

    [[nodiscard]] DView2 viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                 const std::map<std::string, DView2>& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] std::tuple<DView2, DView2> viscous_interior_face_residual(
        int elem_L, int elem_R, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
        const std::map<std::string, DView2>& face_data_L,
        const std::map<std::string, DView2>& face_data_R, std::shared_ptr<DGSpace> dg_space,
        const IView1& permutation = IView1()) const override;

    [[nodiscard]] DView2
    viscous_boundary_face_residual(int elem_id, const DView2& u_coeffs,
                                   const std::map<std::string, DView2>& face_data,
                                   std::shared_ptr<BoundaryConditionEuler> bc,
                                   std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] double compute_penalty_parameter(int p, double h) const override;

    // Shape-robust SIPG penalty length scale for a face: the adjacent element's extent
    // PERPENDICULAR to the face, h_perp = |element|/|face| (precomputed in DGSpace::
    // compute_face_data), falling back to the face length if a caller supplies a face_data map
    // without it. Identical to the face length on isotropic quads (squares), but on anisotropic
    // (e.g. wall-graded) cells SIPG coercivity requires the penalty ~ mu*(p+1)^2/h to use the
    // perpendicular extent -- using the face's own length under-penalizes wall-normal diffusion
    // by the cell aspect ratio. For an interior face, pass both sides' face_data and the min of
    // the two h_perp values is used (standard conservative choice for nonconforming sizes).
    [[nodiscard]] static double penalty_length_scale(const std::map<std::string, DView2>& fd) {
        auto it = fd.find("h_perp");
        return (it != fd.end()) ? it->second(0, 0) : fd.at("length")(0, 0);
    }
    [[nodiscard]] static double penalty_length_scale(const std::map<std::string, DView2>& fd_L,
                                                     const std::map<std::string, DView2>& fd_R) {
        return std::min(penalty_length_scale(fd_L), penalty_length_scale(fd_R));
    }

    // Adds the viscous/SIPG-penalty stability rate on top of the base (advective) rate --
    // (p+1)^4 * nu_eff / h^2, where nu_eff = max((4/3)*mu_eff, gamma*(mu/Pr_L + mu_t/Pr_T))/rho.
    // The (p+1)^4 (not (p+1)^2) accounts for the SIPG penalty's own (p+1)^2/h scaling and the
    // volume diffusion operator's (p+1)^2 polynomial-resolution stiffness as two distinct,
    // multiplicatively-combining effects (Hesthaven & Warburton), not the same factor twice.
    // mu_eff = mu_ + mu_t reuses compute_local_mu_t so this stays consistent with whatever
    // effective diffusivity the actual residual/penalty use, rather than re-deriving it.
    [[nodiscard]] double
    compute_local_stability_rate(int elem_id, const DView2& u_coeffs_elem,
                                 const std::map<std::string, DView2>& elem_data,
                                 std::shared_ptr<DGSpace> dg_space, double h_elem) const override;

    // Diagnostic-only wall-shear flux (consistency + penalty, see base class docs) -- real
    // implementation, matching viscous_boundary_face_residual's NO_SLIP_WALL formula exactly
    // (read-only re-derivation, doesn't touch or share state with the actual residual path).
    // Returns {0, 0} for any boundary condition type other than NO_SLIP_WALL.
    [[nodiscard]] std::pair<double, double>
    compute_wall_momentum_flux_diagnostic(int elem_id, const DView2& u_coeffs_elem,
                                          const std::map<std::string, DView2>& face_data,
                                          std::shared_ptr<BoundaryConditionEuler> bc,
                                          std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] double get_dynamic_viscosity() const noexcept { return mu_; }
    [[nodiscard]] double get_prandtl() const noexcept { return prandtl_; }
    [[nodiscard]] double get_turbulent_prandtl() const noexcept { return turbulent_prandtl_; }
    [[nodiscard]] double get_gas_constant() const noexcept { return gas_constant_; }

    // Diagnostic-only public accessor for the (possibly-overridden) eddy-viscosity hook, needed
    // by external validation code that must reproduce mu_t at a point without reaching into
    // private residual-assembly machinery. Ordinary virtual dispatch: returns 0 for plain
    // NavierStokesWeakFormulation, the real Menter mu_t for KOmegaSSTWeakFormulation and its
    // subclasses. Same "diagnostic-only re-derivation" idiom as
    // compute_wall_momentum_flux_diagnostic above.
    [[nodiscard]] double compute_turbulent_viscosity_diagnostic(int elem_id, double rho, double k,
                                                                double omega,
                                                                double strain_rate) const {
        return get_turbulent_viscosity(elem_id, rho, k, omega, strain_rate);
    }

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

    // Genuinely fixed-4 physics (the NS viscous stress tensor/heat flux formula) -- unchanged
    // signature; only ever called internally with the coupled 4-variable subset of a wider state.
    // Protected (not private) so a subclass adding extra transport variables (e.g. k-omega SST)
    // can reuse the momentum-gradient -> velocity-gradient conversion (grad_u, grad_v,
    // divergence) for its own production-term strain-rate computation without duplicating it.
    [[nodiscard]] PrimitiveGradientData compute_primitive_gradients(const Vec4& U,
                                                                    const GradU4& grad_U) const;

    // Turbulent (eddy) viscosity contribution at a given element/quadrature-point state, added
    // to the molecular mu_ before computing the viscous stress tensor/heat flux (see
    // compute_viscous_fluxes): mu_eff = mu_ + get_turbulent_viscosity(...). Defaults to 0 (pure
    // laminar NS, provably unchanged from today's behavior for every existing caller) -- a
    // k-omega SST subclass overrides this with the real Menter eddy-viscosity formula (which
    // needs k, omega, and wall distance -- via elem_id -- in addition to rho/strain_rate, both
    // already computed by compute_viscous_fluxes at the call site).
    [[nodiscard]] virtual double get_turbulent_viscosity(int /*elem_id*/, double /*rho*/,
                                                         double /*k*/, double /*omega*/,
                                                         double /*strain_rate*/) const {
        return 0.0;
    }

private:
    // n_vars-wide viscous flux: builds a Vec4 from U/grad_U's first 4 entries, runs it through
    // the fixed-4 compute_primitive_gradients/stress formulas (using mu_eff = mu_ +
    // get_turbulent_viscosity(...) in place of a bare mu_), and leaves any passive index >= 4 at
    // 0.0 for now -- a passive transport scalar's own diffusive flux (e.g.
    // (mu+sigma_k*mu_t)*grad(k)) is k-omega's own weak formulation's job (a later phase), not
    // this generalization.
    [[nodiscard]] std::pair<DynVec, DynVec> compute_viscous_fluxes(int elem_id, const DynVec& U,
                                                                   const GradUDyn& grad_U) const;

    // Eddy viscosity alone (mu_t, not mu_eff), factored out of compute_viscous_fluxes so the
    // face-residual SIPG penalty can size itself to the actual local diffusion coefficient
    // (mu_ + mu_t) rather than a fixed molecular-only value. Without this, the penalty
    // under-estimates the required coercivity as turbulence develops (mu_t grows), which is a
    // genuine, dt-independent SIPG stability violation -- confirmed as the root cause of the
    // turbulent Couette flow example's t~0.59 divergence (halving dt barely delayed onset,
    // ruling out a stiffness/CFL explanation).
    //
    // virtual (no override anywhere yet -- zero behavior change for every existing caller/
    // subclass): a log-space k-omega SST variant needs to reinterpret index 5 as rho*ln(omega)
    // rather than rho*omega before computing mu_t, since this base implementation reads U[5]
    // directly as rho*omega. Making the seam virtual here is far less invasive than duplicating
    // the entire mean-flow viscous-stress path in that variant.
    [[nodiscard]] virtual double compute_local_mu_t(int elem_id, const DynVec& U,
                                                    const GradUDyn& grad_U) const;

    double mu_;
    double prandtl_;
    double turbulent_prandtl_;
    double sigma0_;
    double gas_constant_;

    // Reused scratch buffers for viscous_volume_residual/viscous_interior_face_residual/
    // viscous_boundary_face_residual, mirroring EulerWeakFormulation's own scratch members (see
    // that class's private section doc comment for the full rationale/caveats/caller contract --
    // same Kokkos::Serial-only constraint applies here). Safe for every derived override
    // (KOmegaSST* variants, SpalartAllmaras) since each calls the corresponding Base:: function
    // exactly once, modifies the result in place, and returns -- never calls another
    // scratch-touching method on `this` in between.
    mutable DView2 scratch_r_visc_vol_;
    mutable DView2 scratch_u_quad_visc_;
    mutable DView2 scratch_r_visc_face_l_;
    mutable DView2 scratch_r_visc_face_r_;
    mutable DView2 scratch_r_visc_face_bc_;
};

}  // namespace dgfem
