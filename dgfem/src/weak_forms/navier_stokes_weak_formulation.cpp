/**
 * @file navier_stokes_weak_formulation.cpp
 * @brief Implementation of laminar Navier-Stokes weak formulation with SIPG-style viscous fluxes
 */

#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include "dgfem/core/space.hpp"
#include "dgfem/weak_forms/quadrature_loop.hpp"

#include <cmath>

#include <algorithm>
#include <iostream>
#include <stdexcept>

namespace dgfem {

NavierStokesWeakFormulation::NavierStokesWeakFormulation(double gamma, double dynamic_viscosity,
                                                         double prandtl, double penalty_prefactor)
    : EulerWeakFormulation(gamma), mu_(dynamic_viscosity), prandtl_(prandtl),
      turbulent_prandtl_(0.9), sigma0_(penalty_prefactor), gas_constant_(1.0) {
    if (mu_ <= 0.0) {
        throw std::invalid_argument(
            "Dynamic viscosity must be positive for Navier-Stokes weak formulation");
    }
    if (prandtl_ <= 0.0) {
        throw std::invalid_argument(
            "Prandtl number must be positive for Navier-Stokes weak formulation");
    }
    if (sigma0_ <= 0.0) {
        throw std::invalid_argument(
            "Penalty prefactor must be positive for Navier-Stokes weak formulation");
    }
}

NavierStokesWeakFormulation::PrimitiveGradientData
NavierStokesWeakFormulation::compute_primitive_gradients(const Vec4& U,
                                                         const GradU4& grad_U) const {
    PrimitiveGradientData data;
    double rho_safe = std::max(U[0], 1e-12);

    // Clamp density before converting to primitives, not after: conserved_to_primitive divides
    // momentum/energy by whatever density it's given, so u/v/p (and everything derived from
    // them below) must use the same rho_safe as the gradient formulas a few lines down --
    // otherwise data.u/data.v come from one density and their gradients from another.
    Vec4 U_safe{rho_safe, U[1], U[2], U[3]};
    Vec4 W = conserved_to_primitive(U_safe, get_gamma());
    data.rho = W[0];
    data.u = W[1];
    data.v = W[2];
    data.p = W[3];

    data.grad_rho = grad_U[0];
    Vec2 grad_rhou = grad_U[1];
    Vec2 grad_rhov = grad_U[2];
    Vec2 grad_E = grad_U[3];

    double rho_inv = 1.0 / rho_safe;
    data.grad_u = (grad_rhou - data.u * data.grad_rho) * rho_inv;
    data.grad_v = (grad_rhov - data.v * data.grad_rho) * rho_inv;

    double kinetic_sq = data.u * data.u + data.v * data.v;
    Vec2 grad_velocity_norm = 2.0 * data.u * data.grad_u + 2.0 * data.v * data.grad_v;
    Vec2 momentum_term = data.rho * (data.u * data.grad_u + data.v * data.grad_v);
    Vec2 grad_p = (get_gamma() - 1.0) * (grad_E - 0.5 * kinetic_sq * data.grad_rho - momentum_term);

    double rho_sq = data.rho * data.rho;
    data.temperature = data.p / (data.rho * gas_constant_);
    data.grad_T = (data.rho * grad_p - data.p * data.grad_rho) * (1.0 / (rho_sq * gas_constant_));

    data.divergence = data.grad_u[0] + data.grad_v[1];

    // tau_xx/tau_xy/tau_yy/q_x/q_y are deliberately NOT set here (left at their default-
    // constructed 0.0): they depend on the effective viscosity, which requires elem_id/
    // get_turbulent_viscosity() -- only known to compute_viscous_fluxes, which sets them right
    // after calling this function. This split exists specifically so a k-omega SST subclass's
    // eddy viscosity can feed into these formulas without duplicating the gradient math above.

    return data;
}

double NavierStokesWeakFormulation::compute_local_mu_t(int elem_id, const DynVec& U,
                                                       const GradUDyn& grad_U) const {
    const int n_vars = U.size();
    Vec4 U4{U[0], U[1], U[2], U[3]};
    GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
    PrimitiveGradientData data = compute_primitive_gradients(U4, grad_U4);

    const double s_xx = data.grad_u[0];
    const double s_yy = data.grad_v[1];
    const double s_xy = 0.5 * (data.grad_u[1] + data.grad_v[0]);
    const double strain_rate = std::sqrt(2.0 * (s_xx * s_xx + s_yy * s_yy + 2.0 * s_xy * s_xy));

    const double rho_safe = std::max(data.rho, 1e-12);
    const double k = (n_vars > 4) ? U[4] / rho_safe : 0.0;
    const double omega = (n_vars > 5) ? U[5] / rho_safe : 0.0;

    return get_turbulent_viscosity(elem_id, data.rho, k, omega, strain_rate);
}

std::pair<DynVec, DynVec>
NavierStokesWeakFormulation::compute_viscous_fluxes(int elem_id, const DynVec& U,
                                                    const GradUDyn& grad_U) const {
    const int n_vars = U.size();
    Vec4 U4{U[0], U[1], U[2], U[3]};
    GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
    PrimitiveGradientData data = compute_primitive_gradients(U4, grad_U4);

    const double mu_t = compute_local_mu_t(elem_id, U, grad_U);
    const double mu_eff = mu_ + mu_t;
    const double lambda = -2.0 * mu_eff / 3.0;

    data.tau_xx = 2.0 * mu_eff * data.grad_u[0] + lambda * data.divergence;
    data.tau_yy = 2.0 * mu_eff * data.grad_v[1] + lambda * data.divergence;
    data.tau_xy = mu_eff * (data.grad_u[1] + data.grad_v[0]);

    // Molecular + turbulent thermal conductivity (turbulent term uses the turbulent Prandtl
    // number, standard practice -- distinct from the molecular Prandtl number since turbulent
    // heat/momentum transport ratios differ from molecular ones). mu_t=0 (the default) makes
    // this exactly the original kappa formula.
    const double kappa_eff = mu_ * get_gamma() / (prandtl_ * (get_gamma() - 1.0)) +
                             mu_t * get_gamma() / (turbulent_prandtl_ * (get_gamma() - 1.0));
    data.q_x = -kappa_eff * data.grad_T[0];
    data.q_y = -kappa_eff * data.grad_T[1];

    DynVec Fv(n_vars);
    DynVec Gv(n_vars);

    Fv[1] = data.tau_xx;
    Fv[2] = data.tau_xy;
    // The physical viscous energy flux is tau.u - q (Fourier's law's minus sign is already baked
    // into q_x/q_y above; the flux vector itself needs a SECOND minus sign here). Using +q here
    // was a backwards (anti-diffusive) heat equation: confirmed as the root cause of a growing,
    // dt-independent instability in long-duration viscous flows -- the growth rate scales with
    // the highest resolved wavenumber squared (~1/h^2), which is why it got catastrophically
    // worse under mesh refinement and was completely insensitive to the SIPG penalty prefactor
    // (a wrong-sign diffusion coefficient can't be stabilized by any amount of face penalty).
    Fv[3] = data.u * data.tau_xx + data.v * data.tau_xy - data.q_x;

    Gv[1] = data.tau_xy;
    Gv[2] = data.tau_yy;
    Gv[3] = data.u * data.tau_xy + data.v * data.tau_yy - data.q_y;

    // Passive transport scalars (v>=4, e.g. k-omega's rho*k/rho*omega): no laminar viscous flux
    // of their own here -- Fv[v]/Gv[v] stay at DynVec's zero-initialized default. Their own
    // diffusive flux is k-omega's own weak formulation's job.

    return {Fv, Gv};
}

DView2
NavierStokesWeakFormulation::viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                     const ElementData& elem_data,
                                                     std::shared_ptr<DGSpace> dg_space) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const DView2& detJ = elem_data.J_det_vol;

    // Unlike Euler's inviscid flux (a pure function of U_q), the viscous flux also
    // needs grad(U) at each quad point, so the functor closes over dphi_dx/u_coeffs_elem
    // and rebuilds it from `q` before calling compute_viscous_fluxes.
    accumulate_volume_residual(
        u_coeffs_elem, phi, dphi_dx, weights, detJ, /*sign=*/-1.0,
        [this, elem_id, &dphi_dx, &u_coeffs_elem, n_basis, n_vars](int q, const DynVec& U_q) {
            GradUDyn grad_U(n_vars, Vec2{0.0, 0.0});
            for (int i = 0; i < n_basis; ++i) {
                Vec2 grad_phi_i{dphi_dx(q * n_basis + i, 0), dphi_dx(q * n_basis + i, 1)};
                for (int v = 0; v < n_vars; ++v) {
                    grad_U[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                    grad_U[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
                }
            }
            return compute_viscous_fluxes(elem_id, U_q, grad_U);
        },
        scratch_r_visc_vol_, scratch_u_quad_visc_);
    return scratch_r_visc_vol_;
}

std::tuple<DView2, DView2> NavierStokesWeakFormulation::viscous_interior_face_residual(
    int elem_L, int elem_R, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const FaceData& face_data_L, const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = get_n_vars();
    ensure_zeroed_scratch(scratch_r_visc_face_l_, n_basis, n_vars);
    ensure_zeroed_scratch(scratch_r_visc_face_r_, n_basis, n_vars);
    DView2& R_face_L = scratch_r_visc_face_l_;
    DView2& R_face_R = scratch_r_visc_face_r_;

    const DView2& weights = face_data_L.weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const DView2& grad_phi_L = face_data_L.dphi_dx_face;
    const DView2& grad_phi_R = face_data_R.dphi_dx_face;
    Vec2 normal = to_vec2(face_data_L.normal);
    double face_length = face_data_L.length(0, 0);

    int n_quad = static_cast<int>(weights.extent(0));
    int order = dg_space->get_order();

    for (int q = 0; q < n_quad; ++q) {
        int qR = permutation.size() > 0 ? permutation[q] : q;

        DynVec U_L_q(n_vars);
        DynVec U_R_q(n_vars);

        for (int i = 0; i < n_basis; ++i) {
            double p_L = phi_L(q, i);
            double p_R = phi_R(qR, i);
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += p_L * u_coeffs_L(i, v);
                U_R_q[v] += p_R * u_coeffs_R(i, v);
            }
        }

        GradUDyn grad_UL(n_vars, Vec2{0.0, 0.0});
        GradUDyn grad_UR(n_vars, Vec2{0.0, 0.0});

        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i_L = row2(grad_phi_L, q * n_basis + i);
            Vec2 grad_phi_i_R = row2(grad_phi_R, qR * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                grad_UL[v][0] += u_coeffs_L(i, v) * grad_phi_i_L[0];
                grad_UL[v][1] += u_coeffs_L(i, v) * grad_phi_i_L[1];
                grad_UR[v][0] += u_coeffs_R(i, v) * grad_phi_i_R[0];
                grad_UR[v][1] += u_coeffs_R(i, v) * grad_phi_i_R[1];
            }
        }

        auto [Fv_L, Gv_L] = compute_viscous_fluxes(elem_L, U_L_q, grad_UL);
        auto [Fv_R, Gv_R] = compute_viscous_fluxes(elem_R, U_R_q, grad_UR);

        // SIPG coercivity requires the penalty to scale with the *actual* local diffusion
        // coefficient (mu_eff = mu_ + mu_t), not just the molecular viscosity: as turbulence
        // develops mu_t grows, and a fixed molecular-only penalty silently under-penalizes the
        // scheme (a real, dt-independent instability -- confirmed via the turbulent Couette flow
        // example, where halving dt barely delayed the t~0.59 divergence, ruling out a
        // stiffness/CFL explanation).
        const double mu_tL = compute_local_mu_t(elem_L, U_L_q, grad_UL);
        const double mu_tR = compute_local_mu_t(elem_R, U_R_q, grad_UR);
        // Penalty length scale: h_perp (element extent perpendicular to the face), not the
        // face's own length -- see penalty_length_scale's doc comment. Identical on isotropic
        // quads; required for coercivity on anisotropic (wall-graded) cells. Confirmed via a
        // diagnostic ablation NOT to be the driver of the flat-plate wall-shear regression
        // (reverting this to face_length produced a bit-identical result), so this shape-robust
        // formula is kept on its own SIPG-theory merits.
        const double sigma =
            compute_penalty_parameter(order, penalty_length_scale(face_data_L, face_data_R)) *
            (1.0 + std::max(mu_tL, mu_tR) / mu_);

        // True average of the two elements' physical viscous fluxes dotted with L's outward
        // normal (both sides evaluated against the SAME normal direction for consistency). The
        // previous version used Fv_R*(-normal), which computes 0.5*(Fv_L - Fv_R).n -- the JUMP,
        // not the average -- so on smooth data (Fv_L ~= Fv_R) it silently vanished, transmitting
        // essentially no physical viscous flux between elements at all. Confirmed bug, found
        // alongside the heat-flux sign error in compute_viscous_fluxes.
        DynVec flux_avg = 0.5 * ((Fv_L + Fv_R) * normal[0] + (Gv_L + Gv_R) * normal[1]);

        // Penalty only applies to the coupled mean-flow indices (0-3): Fv/Gv are identically 0
        // for any passive index >= 4 here (a k-omega subclass's rho*k/rho*omega have no laminar
        // viscous flux of their own in this base class), so penalizing their jump with this
        // (mean-flow) sigma would be an inconsistent SIPG term -- the subclass applies its own
        // correctly-scaled penalty for those indices instead.
        DynVec penalty(n_vars);
        for (int v = 0; v < 4; ++v) {
            penalty[v] = sigma * (U_R_q[v] - U_L_q[v]);
        }
        // The overall equation has dU/dt = +div(F_visc) (opposite sign from the inviscid
        // dU/dt = -div(F_inv)), so unlike the Euler interior_face_residual's "R_L -= H, R_R +=
        // H" convention, the viscous face term needs the OPPOSITE overall sign: R_L += H_visc,
        // R_R -= H_visc. The penalty term is added (not subtracted) into the common numerical
        // flux so that, after this sign flip, L still gets a damping "+sigma*(U_R-U_L)" (pulls
        // U_L toward U_R when U_R>U_L) and R gets "-sigma*(U_R-U_L)" (pulls U_R the other way) --
        // confirmed by direct physical-damping reasoning, independent of the SIPG bilinear-form
        // derivation. The previous "R_L -= (flux_avg - penalty)" used the wrong overall sign for
        // the consistency term (verified against the Euler convention it was modeled on).
        DynVec Fn = flux_avg + penalty;

        double w_q = weights(q, 0) * face_length * 0.5;

        for (int i = 0; i < n_basis; ++i) {
            double scale_L = w_q * phi_L(q, i);
            double scale_R = w_q * phi_R(qR, i);
            for (int v = 0; v < n_vars; ++v) {
                R_face_L(i, v) += scale_L * Fn[v];
                R_face_R(i, v) -= scale_R * Fn[v];
            }
        }
    }

    return {R_face_L, R_face_R};
}

DView2 NavierStokesWeakFormulation::viscous_boundary_face_residual(
    int elem_id, const DView2& u_coeffs, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> bc, std::shared_ptr<DGSpace> dg_space) const {
    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = get_n_vars();
    ensure_zeroed_scratch(scratch_r_visc_face_bc_, n_basis, n_vars);
    DView2& R_face = scratch_r_visc_face_bc_;

    const DView2& weights = face_data.weights;
    const DView2& phi = face_data.phi;
    const DView2& grad_phi = face_data.dphi_dx_face;
    const DView2& quad_points = face_data.quad_points;
    Vec2 normal = to_vec2(face_data.normal);
    double face_length = face_data.length(0, 0);

    int order = dg_space->get_order();
    int n_quad = static_cast<int>(weights.extent(0));

    for (int q = 0; q < n_quad; ++q) {
        DynVec U_L_q(n_vars);
        for (int i = 0; i < n_basis; ++i) {
            double p = phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += p * u_coeffs(i, v);
            }
        }

        GradUDyn grad_UL(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                grad_UL[v][0] += u_coeffs(i, v) * grad_phi_i[0];
                grad_UL[v][1] += u_coeffs(i, v) * grad_phi_i[1];
            }
        }

        auto [Fv_L, Gv_L] = compute_viscous_fluxes(elem_id, U_L_q, grad_UL);
        // Same turbulence-aware penalty scaling as the interior-face version above, and the same
        // shape-robust h_perp length scale (see penalty_length_scale's doc comment).
        const double mu_tL = compute_local_mu_t(elem_id, U_L_q, grad_UL);
        const double sigma =
            compute_penalty_parameter(order, penalty_length_scale(face_data)) * (1.0 + mu_tL / mu_);
        // Default: interior value for every index (including any passives). BC ghost data below
        // overrides indices 0-3 for NO_SLIP_WALL/FAR_FIELD; any passive index >= 4 gets a generic
        // Dirichlet copy-through of whatever evaluate() supplied at FAR_FIELD/NO_SLIP_WALL (no
        // primitive<->conserved conversion applied to it -- a real k-omega wall-function decision,
        // deferred to Phase 3), or stays at the interior copy-through default for SLIP_WALL.
        DynVec U_bc = U_L_q;
        if (bc) {
            Vec2 x_q = row2(quad_points, q);

            DynVec bc_data = bc->evaluate(x_q);
            Vec4 bc_data4{bc_data[0], bc_data[1], bc_data[2], bc_data[3]};
            switch (bc->get_type()) {
            case BCTypeEuler::NO_SLIP_WALL: {
                // Only velocity is a physically prescribed Dirichlet quantity at a no-slip
                // wall; density/pressure are extrapolated from the interior (matching the
                // Euler ghost-state fix in euler_weak_formulation.cpp), not pinned to the BC's
                // stored value -- see that file for the full rationale (confirmed root cause,
                // alongside the adiabatic penalty fix below, of a penalty- and dt-independent
                // growing instability in long-duration viscous wall-bounded flows).
                Vec4 U_L4{U_L_q[0], U_L_q[1], U_L_q[2], U_L_q[3]};
                Vec4 W_L4 = conserved_to_primitive(U_L4, get_gamma());
                Vec4 W_bc4{W_L4[0], bc_data4[1], bc_data4[2], W_L4[3]};
                Vec4 U_bc4 = primitive_to_conserved(W_bc4, get_gamma());
                for (int v = 0; v < 4; ++v) {
                    U_bc[v] = U_bc4[v];
                }
                for (int v = 4; v < n_vars; ++v) {
                    U_bc[v] = bc_data[v];
                }
                break;
            }
            case BCTypeEuler::FAR_FIELD:
                for (int v = 0; v < 4; ++v) {
                    U_bc[v] = bc_data4[v];
                }
                for (int v = 4; v < n_vars; ++v) {
                    U_bc[v] = bc_data[v];
                }
                break;
            case BCTypeEuler::SLIP_WALL:
                // A true free-slip/symmetry viscous wall has zero tangential shear and zero
                // normal flux, not a Dirichlet pin toward an arbitrary stored value -- leave
                // U_bc at its interior-copy default (above) so the penalty below is naturally
                // zero. (No example/test currently exercises a viscous SLIP_WALL; this branch
                // was previously a latent landmine that would have silently pinned the wall to
                // whatever placeholder value a caller happened to store for it.)
                break;
            case BCTypeEuler::OUTFLOW:
                // Fixed back-pressure only affects the INVISCID flux (see
                // euler_weak_formulation.cpp's boundary_face_residual); the viscous flux
                // naturally vanishes by leaving U_bc at its interior-copy default (above),
                // matching SLIP_WALL's rationale -- imposing a Dirichlet viscous penalty
                // against a ghost state that mostly just copies the interior anyway would be
                // redundant, and there is no physical wall/shear to enforce at an outflow.
                break;
            case BCTypeEuler::PERIODIC:
                throw std::runtime_error(
                    "PERIODIC BC encountered in viscous_boundary_face_residual - periodic "
                    "boundaries should be treated as interior faces");
            default:
                throw std::runtime_error("Unsupported BC type for viscous Navier-Stokes boundary");
            }
        }

        // Penalty only applies to the coupled mean-flow indices (0-3), matching the interior-face
        // version's rationale: Fv_L/Gv_L are identically 0 for any passive index >= 4 here, so a
        // subclass (e.g. k-omega SST) applies its own correctly-scaled wall-BC penalty for those
        // indices instead of this base class double-counting it.
        DynVec penalty(n_vars);
        for (int v = 0; v < 4; ++v) {
            penalty[v] = sigma * (U_bc[v] - U_L_q[v]);
        }
        if (bc && bc->get_type() == BCTypeEuler::NO_SLIP_WALL) {
            // Density has no diffusive/viscous term at all in the compressible NS equations.
            penalty[0] = 0.0;
            if (auto T_wall = bc->get_isothermal_wall_temperature()) {
                // Opt-in isothermal wall: target energy built from the wall's own (extrapolated)
                // density and prescribed velocity -- already encoded in U_bc[0..2] above -- plus
                // the prescribed wall temperature, giving a genuine heat sink instead of the
                // adiabatic default below.
                const double rho_bc = std::max(U_bc[0], 1e-12);
                const double e_internal = rho_bc * gas_constant_ * (*T_wall) / (get_gamma() - 1.0);
                const double e_kinetic = 0.5 * (U_bc[1] * U_bc[1] + U_bc[2] * U_bc[2]) / rho_bc;
                penalty[3] = sigma * (e_internal + e_kinetic - U_L_q[3]);
            } else {
                // Implicitly adiabatic (no heat source/sink modeled) -- the physically correct
                // condition there is zero heat flux (Neumann), not a Dirichlet-fixed energy/
                // temperature value. Confirmed (alongside the ghost-state fix above) as the
                // dominant root cause of a penalty- and dt-independent growing instability in
                // long-duration viscous wall-bounded flows.
                penalty[3] = 0.0;
            }
        }
        // Same overall sign convention fix as the interior-face version above: dU/dt =
        // +div(F_visc) needs "R += Fn" (not "-="), with the penalty added (not subtracted) into
        // the common flux so the net effect is still a damping "+sigma*(U_bc-U_L)" pulling U_L
        // toward the boundary value.
        DynVec Fn = (Fv_L * normal[0] + Gv_L * normal[1]) + penalty;
        double w_q = weights(q, 0) * face_length * 0.5;

        for (int i = 0; i < n_basis; ++i) {
            double scale = w_q * phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                R_face(i, v) += scale * Fn[v];
            }
        }
    }

    return R_face;
}

std::pair<double, double> NavierStokesWeakFormulation::compute_wall_momentum_flux_diagnostic(
    int elem_id, const DView2& u_coeffs_elem, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> bc, std::shared_ptr<DGSpace> dg_space) const {
    if (!bc || bc->get_type() != BCTypeEuler::NO_SLIP_WALL) {
        return {0.0, 0.0};
    }

    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = get_n_vars();

    const DView2& weights = face_data.weights;
    const DView2& phi = face_data.phi;
    const DView2& grad_phi = face_data.dphi_dx_face;
    const DView2& quad_points = face_data.quad_points;
    Vec2 normal = to_vec2(face_data.normal);
    double face_length = face_data.length(0, 0);
    int order = dg_space->get_order();
    int n_quad = static_cast<int>(weights.extent(0));

    double sum_consistency = 0.0, sum_penalty = 0.0, sum_weight = 0.0;

    for (int q = 0; q < n_quad; ++q) {
        DynVec U_L_q(n_vars);
        for (int i = 0; i < n_basis; ++i) {
            double p = phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += p * u_coeffs_elem(i, v);
            }
        }
        GradUDyn grad_UL(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                grad_UL[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                grad_UL[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
            }
        }

        auto [Fv_L, Gv_L] = compute_viscous_fluxes(elem_id, U_L_q, grad_UL);
        const double mu_tL = compute_local_mu_t(elem_id, U_L_q, grad_UL);
        // Mirrors viscous_boundary_face_residual's sigma exactly (h_perp length scale).
        const double sigma =
            compute_penalty_parameter(order, penalty_length_scale(face_data)) * (1.0 + mu_tL / mu_);

        Vec2 x_q = row2(quad_points, q);
        DynVec bc_data = bc->evaluate(x_q);
        Vec4 bc_data4{bc_data[0], bc_data[1], bc_data[2], bc_data[3]};
        Vec4 U_L4{U_L_q[0], U_L_q[1], U_L_q[2], U_L_q[3]};
        Vec4 W_L4 = conserved_to_primitive(U_L4, get_gamma());
        Vec4 W_bc4{W_L4[0], bc_data4[1], bc_data4[2], W_L4[3]};
        Vec4 U_bc4 = primitive_to_conserved(W_bc4, get_gamma());

        double consistency = Fv_L[1] * normal[0] + Gv_L[1] * normal[1];
        double penalty = sigma * (U_bc4[1] - U_L_q[1]);

        double w_q = weights(q, 0) * face_length * 0.5;
        sum_consistency += w_q * consistency;
        sum_penalty += w_q * penalty;
        sum_weight += w_q;
    }

    if (sum_weight <= 0.0) {
        return {0.0, 0.0};
    }
    return {sum_consistency / sum_weight, sum_penalty / sum_weight};
}

double NavierStokesWeakFormulation::compute_penalty_parameter(int p, double h) const {
    double h_safe = std::max(h, 1e-12);
    return sigma0_ * mu_ * (p + 1) * (p + 1) / h_safe;
}

double NavierStokesWeakFormulation::compute_local_stability_rate(int elem_id,
                                                                 const DView2& u_coeffs_elem,
                                                                 const ElementData& elem_data,
                                                                 std::shared_ptr<DGSpace> dg_space,
                                                                 double h_elem) const {
    const double advective_rate = EulerWeakFormulation::compute_local_stability_rate(
        elem_id, u_coeffs_elem, elem_data, dg_space, h_elem);

    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const int n_quad = static_cast<int>(phi.extent(0));
    const int p = dg_space->get_order();

    double max_nu_eff = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        DynVec U_q(n_vars);
        GradUDyn grad_U(n_vars, Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            const Vec2 grad_phi_i{dphi_dx(q * n_basis + i, 0), dphi_dx(q * n_basis + i, 1)};
            for (int v = 0; v < n_vars; ++v) {
                U_q[v] += phi_val * u_coeffs_elem(i, v);
                grad_U[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                grad_U[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
            }
        }
        const double mu_t = compute_local_mu_t(elem_id, U_q, grad_U);
        const double mu_eff = mu_ + mu_t;
        const double rho_safe = std::max(U_q[0], 1e-12);
        const double nu_momentum = (4.0 / 3.0) * mu_eff / rho_safe;
        const double nu_energy =
            get_gamma() * (mu_ / prandtl_ + mu_t / turbulent_prandtl_) / rho_safe;
        max_nu_eff = std::max(max_nu_eff, std::max(nu_momentum, nu_energy));
    }

    // (p+1)^4 (not (p+1)^2): the SIPG penalty's own (p+1)^2/h scaling and the volume diffusion
    // operator's (p+1)^2 polynomial-resolution stiffness are two distinct contributions of the
    // same order that combine multiplicatively (Hesthaven & Warburton), not the same factor
    // counted once. C_sigma folds in the penalty prefactor (sigma0_), floored at 1.
    const double c_sigma = std::max(sigma0_, 1.0);
    const double p1 = p + 1.0;
    const double h_safe = std::max(h_elem, 1e-12);
    const double viscous_rate = c_sigma * (p1 * p1 * p1 * p1) * max_nu_eff / (h_safe * h_safe);

    return advective_rate + viscous_rate;
}

}  // namespace dgfem
