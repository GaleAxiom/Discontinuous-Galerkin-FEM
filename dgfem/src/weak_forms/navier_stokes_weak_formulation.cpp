/**
 * @file navier_stokes_weak_formulation.cpp
 * @brief Implementation of laminar Navier-Stokes weak formulation with SIPG-style viscous fluxes
 */

#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"

#include "dgfem/core/space.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"
#include "dgfem/weak_forms/quadrature_loop.hpp"
#include "dgfem/weak_forms/sipg_adjoint.hpp"

#include <cmath>

#include <algorithm>
#include <iostream>
#include <stdexcept>

namespace dgfem {

NavierStokesWeakFormulation::NavierStokesWeakFormulation(double gamma, double dynamic_viscosity,
                                                         double prandtl, double penalty_prefactor)
    : EulerWeakFormulation(gamma), mu_(dynamic_viscosity), prandtl_(prandtl),
      sigma0_(penalty_prefactor), gas_constant_(1.0) {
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
    double rho_safe = std::max(U[0], kDensityFloor);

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
    Vec2 momentum_term = data.rho * (data.u * data.grad_u + data.v * data.grad_v);
    Vec2 grad_p = (get_gamma() - 1.0) * (grad_E - 0.5 * kinetic_sq * data.grad_rho - momentum_term);

    double rho_sq = data.rho * data.rho;
    data.temperature = data.p / (data.rho * gas_constant_);
    data.grad_T = (data.rho * grad_p - data.p * data.grad_rho) * (1.0 / (rho_sq * gas_constant_));

    data.divergence = data.grad_u[0] + data.grad_v[1];

    // tau_xx/tau_yy/tau_xy/q_x/q_y are set by compute_viscous_fluxes after this conversion.

    return data;
}

std::pair<DynVec, DynVec> NavierStokesWeakFormulation::compute_viscous_fluxes(
    int elem_id, const DynVec& U, const GradUDyn& grad_U, bool include_heat_flux) const {
    const int n_vars = U.size();
    if (n_vars != 4 || grad_U.size() != 4) {
        throw std::invalid_argument("Navier-Stokes viscous fluxes require four variables");
    }
    (void)elem_id;
    Vec4 U4{U[0], U[1], U[2], U[3]};
    GradU4 grad_U4{grad_U[0], grad_U[1], grad_U[2], grad_U[3]};
    PrimitiveGradientData data = compute_primitive_gradients(U4, grad_U4);

    const double mu_eff = mu_;
    const double lambda = -2.0 * mu_eff / 3.0;

    data.tau_xx = 2.0 * mu_eff * data.grad_u[0] + lambda * data.divergence;
    data.tau_yy = 2.0 * mu_eff * data.grad_v[1] + lambda * data.divergence;
    data.tau_xy = mu_eff * (data.grad_u[1] + data.grad_v[0]);

    const double kappa_eff =
        include_heat_flux ? mu_ * get_gamma() / (prandtl_ * (get_gamma() - 1.0)) : 0.0;
    data.q_x = -kappa_eff * data.grad_T[0];
    data.q_y = -kappa_eff * data.grad_T[1];

    DynVec Fv(4);
    DynVec Gv(4);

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

    return {Fv, Gv};
}

std::pair<DynVec, DynVec> NavierStokesWeakFormulation::viscous_flux(const DynVec& U,
                                                                    const GradUDyn& grad_U,
                                                                    bool include_heat_flux) const {
    return compute_viscous_fluxes(-1, U, grad_U, include_heat_flux);
}

NavierStokesWeakFormulation::ViscousBoundaryState
NavierStokesWeakFormulation::viscous_boundary_state(
    const DynVec& U_interior, const Vec2& x, const std::shared_ptr<BoundaryConditionEuler>& bc,
    const std::optional<Vec2>& outward_normal) const {
    ViscousBoundaryState result;
    for (int v = 0; v < 4; ++v) {
        result.state[v] = U_interior[v];
    }
    if (!bc) {
        return result;
    }
    const DynVec bc_data = bc->evaluate(x);
    const Vec4 bc_data4{bc_data[0], bc_data[1], bc_data[2], bc_data[3]};
    switch (bc->get_type()) {
    case BCTypeEuler::NO_SLIP_WALL: {
        // Only velocity is a physically prescribed Dirichlet quantity at a no-slip wall;
        // density/pressure are extrapolated from the interior (matching the Euler ghost-state fix
        // in euler_weak_formulation.cpp), not pinned to the BC's stored value.
        result.no_slip_wall = true;
        const Vec4 U_L4{U_interior[0], U_interior[1], U_interior[2], U_interior[3]};
        const Vec4 W_L4 = conserved_to_primitive(U_L4, get_gamma());
        const Vec4 U_bc4 =
            primitive_to_conserved(Vec4{W_L4[0], bc_data4[1], bc_data4[2], W_L4[3]}, get_gamma());
        for (int v = 0; v < 4; ++v) {
            result.state[v] = U_bc4[v];
        }
        if (auto T_wall = bc->get_isothermal_wall_temperature()) {
            // Isothermal wall: total energy from the wall's (extrapolated) density, prescribed
            // velocity and prescribed temperature.
            const double rho_bc = std::max(result.state[0], kDensityFloor);
            const double e_internal = rho_bc * gas_constant_ * (*T_wall) / (get_gamma() - 1.0);
            const double e_kinetic =
                0.5 * (result.state[1] * result.state[1] + result.state[2] * result.state[2]) /
                rho_bc;
            result.state[3] = e_internal + e_kinetic;
        } else {
            // Adiabatic wall: zero heat flux (Neumann) -- no energy datum, and the heat flux is
            // excluded from the wall's viscous flux Jacobian G.
            result.heat_flux = false;
        }
        break;
    }
    case BCTypeEuler::FAR_FIELD: {
        // PRIMITIVE {rho, u, v, p} (see conditions.hpp).
        const Vec4 U_ff = primitive_to_conserved(bc_data4, get_gamma());
        for (int v = 0; v < 4; ++v) {
            result.state[v] = U_ff[v];
        }
        break;
    }
    case BCTypeEuler::SLIP_WALL:
        // Symmetry / free-slip viscous wall: zero tangential shear, zero normal heat flux, and
        // zero normal velocity (so zero viscous energy flux). Keep the interior trace for U_bc so
        // the Dirichlet penalty/adjoint jumps are zero, and project the consistency traction in
        // viscous_boundary_face_residual().
        result.heat_flux = false;
        break;
    case BCTypeEuler::SUBSONIC_INFLOW_TOTAL: {
        // Treated like FAR_FIELD: a prescribed (Dirichlet) state, here the total-condition inflow
        // state of conditions.hpp. Uses the face's outward normal when provided (matching the
        // convective ghost state of euler_weak_formulation.cpp on oblique inlets too), falling
        // back to -direction only if called without a face normal.
        const SubsonicInflowTotalData& inflow = bc->get_subsonic_inflow_total();
        const Vec4 U_L4{U_interior[0], U_interior[1], U_interior[2], U_interior[3]};
        const Vec4 W_L4 = conserved_to_primitive(U_L4, get_gamma());
        const Vec2 normal =
            outward_normal ? *outward_normal : Vec2{-inflow.direction[0], -inflow.direction[1]};
        const Vec4 U_in = primitive_to_conserved(
            subsonic_inflow_total_primitive(W_L4, normal, inflow, get_gamma()), get_gamma());
        for (int v = 0; v < 4; ++v) {
            result.state[v] = U_in[v];
        }
        break;
    }
    case BCTypeEuler::FAR_FIELD_RIEMANN: {
        // Treated like FAR_FIELD: a prescribed (Dirichlet) state, here the characteristic
        // far-field state of conditions.hpp -- identical to the convective ghost state of
        // euler_weak_formulation.cpp (needs the face's outward normal).
        if (!outward_normal) {
            throw std::invalid_argument(
                "viscous_boundary_state: FAR_FIELD_RIEMANN requires the face's outward normal");
        }
        const Vec4 U_L4{U_interior[0], U_interior[1], U_interior[2], U_interior[3]};
        const Vec4 W_L4 = conserved_to_primitive(U_L4, get_gamma());
        const Vec4 U_ff = primitive_to_conserved(
            far_field_riemann_primitive(W_L4, *outward_normal, bc_data4, get_gamma()), get_gamma());
        for (int v = 0; v < 4; ++v) {
            result.state[v] = U_ff[v];
        }
        break;
    }
    case BCTypeEuler::OUTFLOW:
        // Fixed back-pressure only affects the INVISCID flux (euler_weak_formulation.cpp's
        // boundary_face_residual); no viscous datum is imposed at an outflow.
        break;
    case BCTypeEuler::PERIODIC:
        throw std::runtime_error(
            "PERIODIC BC encountered in viscous_boundary_face_residual - periodic "
            "boundaries should be treated as interior faces");
    default:
        throw std::runtime_error("Unsupported BC type for viscous Navier-Stokes boundary");
    }
    return result;
}

void NavierStokesWeakFormulation::reserve_thread_scratch(int n_basis, int n_vars,
                                                         int n_vol_quad) const {
    EulerWeakFormulation::reserve_thread_scratch(n_basis, n_vars, n_vol_quad);
    reserve_residual_scratch(visc_scratch_, n_basis, n_vars, n_vol_quad);
}

DView2
NavierStokesWeakFormulation::viscous_volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                     const ElementData& elem_data,
                                                     std::shared_ptr<DGSpace> dg_space) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_elem.extent(1));
    if (n_vars != 4) {
        throw std::invalid_argument("Navier-Stokes residuals require exactly four variables");
    }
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
            GradUDyn grad_U(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
            for (int i = 0; i < n_basis; ++i) {
                Vec2 grad_phi_i{dphi_dx(q * n_basis + i, 0), dphi_dx(q * n_basis + i, 1)};
                for (int v = 0; v < n_vars; ++v) {
                    grad_U[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                    grad_U[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
                }
            }
            return compute_viscous_fluxes(elem_id, U_q, grad_U);
        },
        visc_scratch_.local().r_vol, visc_scratch_.local().u_quad);
    return visc_scratch_.local().r_vol;
}

std::tuple<DView2, DView2> NavierStokesWeakFormulation::viscous_interior_face_residual(
    int elem_L, int elem_R, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const FaceData& face_data_L, const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = get_n_vars();
    if (static_cast<int>(u_coeffs_L.extent(1)) != 4 ||
        static_cast<int>(u_coeffs_R.extent(1)) != 4) {
        throw std::invalid_argument("Navier-Stokes residuals require exactly four variables");
    }
    ensure_zeroed_scratch(visc_scratch_.local().r_face_l, n_basis, n_vars);
    ensure_zeroed_scratch(visc_scratch_.local().r_face_r, n_basis, n_vars);
    DView2& R_face_L = visc_scratch_.local().r_face_l;
    DView2& R_face_R = visc_scratch_.local().r_face_r;

    const DView2& weights = face_data_L.weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const DView2& grad_phi_L = face_data_L.dphi_dx_face;
    const DView2& grad_phi_R = face_data_R.dphi_dx_face;
    Vec2 normal = to_vec2(face_data_L.normal);
    double face_length = face_data_L.length(0, 0);

    int n_quad = static_cast<int>(weights.extent(0));
    int order = dg_space->get_order();

    const double sigma =
        compute_penalty_parameter(order, penalty_length_scale(face_data_L, face_data_R));

    for (int q = 0; q < n_quad; ++q) {
        int qR = permutation.size() > 0 ? permutation[q] : q;

        DynVec U_L_q(n_vars);
        DynVec U_R_q(n_vars);
        GradUDyn grad_UL(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
        GradUDyn grad_UR(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});

        for (int i = 0; i < n_basis; ++i) {
            const double p_L = phi_L(q, i);
            const double p_R = phi_R(qR, i);
            const Vec2 grad_phi_i_L = row2(grad_phi_L, q * n_basis + i);
            const Vec2 grad_phi_i_R = row2(grad_phi_R, qR * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                const double uL = u_coeffs_L(i, v);
                const double uR = u_coeffs_R(i, v);
                U_L_q[v] += p_L * uL;
                U_R_q[v] += p_R * uR;
                grad_UL[v][0] += uL * grad_phi_i_L[0];
                grad_UL[v][1] += uL * grad_phi_i_L[1];
                grad_UR[v][0] += uR * grad_phi_i_R[0];
                grad_UR[v][1] += uR * grad_phi_i_R[1];
            }
        }

        auto [Fv_L, Gv_L] = compute_viscous_fluxes(elem_L, U_L_q, grad_UL);
        auto [Fv_R, Gv_R] = compute_viscous_fluxes(elem_R, U_R_q, grad_UR);

        // True average of the two elements' physical viscous fluxes dotted with L's outward
        // normal (both sides evaluated against the SAME normal direction for consistency). The
        // previous version used Fv_R*(-normal), which computes 0.5*(Fv_L - Fv_R).n -- the JUMP,
        // not the average -- so on smooth data (Fv_L ~= Fv_R) it silently vanished, transmitting
        // essentially no physical viscous flux between elements at all. Confirmed bug, found
        // alongside the heat-flux sign error in compute_viscous_fluxes.
        DynVec flux_avg = 0.5 * ((Fv_L + Fv_R) * normal[0] + (Gv_L + Gv_R) * normal[1]);

        // Hartmann--Houston interior penalty C_IP (p+1)^2/h {G(U)} [U] (x) n . n: the jump is
        // weighted by the viscous flux Jacobian itself (G(U)(J (x) n) = F(U, J (x) n)), not a
        // scalar on every conserved component. Each equation is then penalised with its own
        // diffusivity (mu/rho for momentum, gamma mu/(Pr rho) for energy), and nothing acts on
        // the continuity equation or on a jump along G's null space (the entropy/density
        // direction U -> (1+eps) U), which has no viscous flux and is left to the upwind
        // inviscid flux. The former scalar sigma [U] acted on the density jump with strength
        // sigma0 mu (p+1)^2/h: for mu = O(1) that forced a continuous-Galerkin-like density
        // (checkerboard error, suboptimal rates in the box MMS). sigma / mu is C_IP (p+1)^2/h.
        GradUDyn jump_n;
        jump_gradient_into(U_L_q - U_R_q, normal, jump_n);
        const auto [GJ_L_x, GJ_L_y] = compute_viscous_fluxes(elem_L, U_L_q, jump_n);
        const auto [GJ_R_x, GJ_R_y] = compute_viscous_fluxes(elem_R, U_R_q, jump_n);
        const DynVec penalty =
            (-0.5 * sigma / mu_) * ((GJ_L_x + GJ_R_x) * normal[0] + (GJ_L_y + GJ_R_y) * normal[1]);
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

        // SIPG adjoint-consistency term -theta <{G^T(U) grad v} : [U]>, [U] = (U_L - U_R) (x) n
        // (see sipg_adjoint.hpp). G is evaluated at each side's own trace; the 1/2 is the
        // average. Its transposed partner is the consistency term above: together they make the
        // face bilinear form symmetric for a constant-coefficient operator (the property that
        // gives adjoint consistency and optimal L2 rates for every p).
        if (theta_ != 0.0) {
            add_adjoint_consistency_term(R_face_L, grad_phi_L, q, n_basis, 0.5 * theta_ * w_q,
                                         GJ_L_x, GJ_L_y, 0, n_vars);
            add_adjoint_consistency_term(R_face_R, grad_phi_R, qR, n_basis, 0.5 * theta_ * w_q,
                                         GJ_R_x, GJ_R_y, 0, n_vars);
        }
    }

    return {R_face_L, R_face_R};
}

DView2 NavierStokesWeakFormulation::viscous_boundary_face_residual(
    int elem_id, const DView2& u_coeffs, const FaceData& face_data,
    std::shared_ptr<BoundaryConditionEuler> bc, std::shared_ptr<DGSpace> dg_space) const {
    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = get_n_vars();
    if (static_cast<int>(u_coeffs.extent(1)) != 4) {
        throw std::invalid_argument("Navier-Stokes residuals require exactly four variables");
    }
    ensure_zeroed_scratch(visc_scratch_.local().r_face_bc, n_basis, n_vars);
    DView2& R_face = visc_scratch_.local().r_face_bc;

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
        GradUDyn grad_UL(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
        for (int i = 0; i < n_basis; ++i) {
            const double p = phi(q, i);
            const Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                const double u = u_coeffs(i, v);
                U_L_q[v] += p * u;
                grad_UL[v][0] += u * grad_phi_i[0];
                grad_UL[v][1] += u * grad_phi_i[1];
            }
        }

        // Use the same shape-robust h_perp length scale as the interior-face version.
        const double sigma = compute_penalty_parameter(order, penalty_length_scale(face_data));
        const ViscousBoundaryState boundary =
            viscous_boundary_state(U_L_q, row2(quad_points, q), bc, normal);
        const DynVec& U_bc = boundary.state;

        // Same Hartmann--Houston penalty as the interior faces, with G at the boundary state
        // (and without the heat flux at an adiabatic wall): C_IP (p+1)^2/h G(U_b)(U_b - U_L)
        // (x) n . n. The continuity row is identically zero (density has no viscous flux). At an
        // adiabatic wall the full vector is kept (W3b): without the heat flux its energy row is
        // the work u_wall . (momentum penalty), zero on a stationary wall; zeroing it broke the
        // symmetry with the adjoint term's energy row on a moving wall.
        GradUDyn jump_n;
        jump_gradient_into(U_L_q - U_bc, normal, jump_n);
        const auto [GJ_x, GJ_y] = compute_viscous_fluxes(elem_id, U_bc, jump_n, boundary.heat_flux);
        const DynVec penalty = (-sigma / mu_) * (GJ_x * normal[0] + GJ_y * normal[1]);
        // Consistency flux at the boundary state on every boundary (Hartmann & Houston's
        // F_v(u_Gamma(u+), grad u+)), the transpose partner of the adjoint term below:
        //  * no-slip wall (S3): the energy flux uses the wall velocity, not the interior trace
        //    velocity, and an adiabatic wall carries no heat flux at all (with the interior trace
        //    an adiabatic wall leaked energy whenever the discrete wall velocity or normal
        //    temperature gradient was nonzero);
        //  * far field (W3b): the prescribed state (it used the interior trace);
        //  * slip wall, outflow: U_b is the interior trace, so nothing changes.
        const auto [Fv_L, Gv_L] =
            compute_viscous_fluxes(elem_id, U_bc, grad_UL, boundary.heat_flux);
        // Same overall sign convention fix as the interior-face version above: dU/dt =
        // +div(F_visc) needs "R += Fn" (not "-="), with the penalty added (not subtracted) into
        // the common flux so the net effect is still a damping "+sigma*(U_bc-U_L)" pulling U_L
        // toward the boundary value.
        DynVec Fn = (Fv_L * normal[0] + Gv_L * normal[1]) + penalty;
        if (bc && bc->get_type() == BCTypeEuler::SLIP_WALL) {
            // Symmetry / free-slip viscous boundary: zero tangential shear (keep only normal
            // viscous traction (tau . n) . n * n) and zero viscous energy flux (u . n = 0,
            // tau_nt = 0, q . n = 0).
            const double normal_traction = Fn[1] * normal[0] + Fn[2] * normal[1];
            Fn[1] = normal_traction * normal[0];
            Fn[2] = normal_traction * normal[1];
            Fn[3] = 0.0;
        }
        double w_q = weights(q, 0) * face_length * 0.5;

        for (int i = 0; i < n_basis; ++i) {
            double scale = w_q * phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                R_face(i, v) += scale * Fn[v];
            }
        }

        // SIPG adjoint-consistency term -theta <G^T(U_bc) grad v : (U_L - U_bc) (x) n>, with the
        // same G as the boundary flux (no heat flux at an adiabatic wall). Density never enters
        // the jump at a no-slip wall (U_bc keeps the interior density).
        if (theta_ != 0.0) {
            add_adjoint_consistency_term(R_face, grad_phi, q, n_basis, theta_ * w_q, GJ_x, GJ_y, 0,
                                         n_vars);
        }
    }

    return R_face;
}

namespace {

inline void compute_viscous_flux_stack(double rho_safe, double rho_inv, double u, double v,
                                       double p, double kinetic_sq, const double gx[4],
                                       const double gy[4], double mu, double lambda, double gm1,
                                       double gas_R, double kappa, bool include_heat_flux,
                                       double Fv[4], double Gv[4]) noexcept {
    const double gux = (gx[1] - u * gx[0]) * rho_inv;
    const double guy = (gy[1] - u * gy[0]) * rho_inv;
    const double gvx = (gx[2] - v * gx[0]) * rho_inv;
    const double gvy = (gy[2] - v * gy[0]) * rho_inv;
    const double div = gux + gvy;
    const double tau_xx = 2.0 * mu * gux + lambda * div;
    const double tau_yy = 2.0 * mu * gvy + lambda * div;
    const double tau_xy = mu * (guy + gvx);
    double qx = 0.0;
    double qy = 0.0;
    if (include_heat_flux) {
        const double gpx =
            gm1 * (gx[3] - 0.5 * kinetic_sq * gx[0] - rho_safe * (u * gux + v * gvx));
        const double gpy =
            gm1 * (gy[3] - 0.5 * kinetic_sq * gy[0] - rho_safe * (u * guy + v * gvy));
        const double inv_rho_sq_R = 1.0 / (rho_safe * rho_safe * gas_R);
        const double gTx = (rho_safe * gpx - p * gx[0]) * inv_rho_sq_R;
        const double gTy = (rho_safe * gpy - p * gy[0]) * inv_rho_sq_R;
        qx = -kappa * gTx;
        qy = -kappa * gTy;
    }
    Fv[0] = 0.0;
    Fv[1] = tau_xx;
    Fv[2] = tau_xy;
    Fv[3] = u * tau_xx + v * tau_xy - qx;
    Gv[0] = 0.0;
    Gv[1] = tau_xy;
    Gv[2] = tau_yy;
    Gv[3] = u * tau_xy + v * tau_yy - qy;
}

inline void compute_viscous_jump_flux_stack(double rho_safe, double rho_inv, double u, double v,
                                            double p, double kinetic_sq, const double J[4],
                                            double nx, double ny, double mu, double lambda,
                                            double gm1, double gas_R, double kappa,
                                            bool include_heat_flux, double GJx[4],
                                            double GJy[4]) noexcept {
    const double ju = (J[1] - u * J[0]) * rho_inv;
    const double jv = (J[2] - v * J[0]) * rho_inv;
    const double jdiv = ju * nx + jv * ny;
    const double tau_xx = 2.0 * mu * (ju * nx) + lambda * jdiv;
    const double tau_yy = 2.0 * mu * (jv * ny) + lambda * jdiv;
    const double tau_xy = mu * (ju * ny + jv * nx);
    double qx = 0.0;
    double qy = 0.0;
    if (include_heat_flux) {
        const double jp = gm1 * (J[3] - 0.5 * kinetic_sq * J[0] - rho_safe * (u * ju + v * jv));
        const double jT = (rho_safe * jp - p * J[0]) * (1.0 / (rho_safe * rho_safe * gas_R));
        qx = -kappa * (jT * nx);
        qy = -kappa * (jT * ny);
    }
    GJx[0] = 0.0;
    GJx[1] = tau_xx;
    GJx[2] = tau_xy;
    GJx[3] = u * tau_xx + v * tau_xy - qx;
    GJy[0] = 0.0;
    GJy[1] = tau_xy;
    GJy[2] = tau_yy;
    GJy[3] = u * tau_xy + v * tau_yy - qy;
}

inline void compute_rusanov_flux_stack(const double U_L[4], double rho_L, double u_L, double v_L,
                                       double p_L, const double U_R[4], double rho_R, double u_R,
                                       double v_R, double p_R, double nx, double ny, double gamma,
                                       double H[4]) {
    if (!(rho_L > 0.0) || !(p_L > 0.0) || !is_finite_strict(rho_L) || !is_finite_strict(p_L)) {
        throw NonPhysicalStateError(
            "EulerWeakFormulation::rusanov_flux: left trace is non-physical (density = " +
            std::to_string(rho_L) + ", pressure = " + std::to_string(p_L) +
            "); cannot compute a wave speed");
    }
    if (!(rho_R > 0.0) || !(p_R > 0.0) || !is_finite_strict(rho_R) || !is_finite_strict(p_R)) {
        throw NonPhysicalStateError(
            "EulerWeakFormulation::rusanov_flux: right trace is non-physical (density = " +
            std::to_string(rho_R) + ", pressure = " + std::to_string(p_R) +
            "); cannot compute a wave speed");
    }
    const double un_L = u_L * nx + v_L * ny;
    const double un_R = u_R * nx + v_R * ny;
    const double c_L = std::sqrt(gamma * p_L / rho_L);
    const double c_R = std::sqrt(gamma * p_R / rho_R);
    const double s_max = std::max(std::abs(un_L) + c_L, std::abs(un_R) + c_R);

    const double Fn_L0 = U_L[1] * nx + U_L[2] * ny;
    const double Fn_L1 = (rho_L * u_L * u_L + p_L) * nx + (rho_L * u_L * v_L) * ny;
    const double Fn_L2 = (rho_L * u_L * v_L) * nx + (rho_L * v_L * v_L + p_L) * ny;
    const double Fn_L3 = (u_L * (U_L[3] + p_L)) * nx + (v_L * (U_L[3] + p_L)) * ny;

    const double Fn_R0 = U_R[1] * nx + U_R[2] * ny;
    const double Fn_R1 = (rho_R * u_R * u_R + p_R) * nx + (rho_R * u_R * v_R) * ny;
    const double Fn_R2 = (rho_R * u_R * v_R) * nx + (rho_R * v_R * v_R + p_R) * ny;
    const double Fn_R3 = (u_R * (U_R[3] + p_R)) * nx + (v_R * (U_R[3] + p_R)) * ny;

    H[0] = 0.5 * (Fn_L0 + Fn_R0) - 0.5 * s_max * (U_R[0] - U_L[0]);
    H[1] = 0.5 * (Fn_L1 + Fn_R1) - 0.5 * s_max * (U_R[1] - U_L[1]);
    H[2] = 0.5 * (Fn_L2 + Fn_R2) - 0.5 * s_max * (U_R[2] - U_L[2]);
    H[3] = 0.5 * (Fn_L3 + Fn_R3) - 0.5 * s_max * (U_R[3] - U_L[3]);
}

}  // namespace

void NavierStokesWeakFormulation::add_laminar_volume_residual_into(
    int /*elem_id*/, const DView2& state, const ElementData& elem_data,
    const std::shared_ptr<DGSpace>& dg_space, const DView2& residual) const {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int stride_s = static_cast<int>(state.extent(1));
    const int stride_r = static_cast<int>(residual.extent(1));
    if (stride_s < 4 || stride_r < 4) {
        throw std::invalid_argument(
            "add_laminar_volume_residual_into requires at least four variables");
    }
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const DView2& detJ = elem_data.J_det_vol;
    const int n_quad = static_cast<int>(weights.extent(0));

    const double gamma = get_gamma();
    const double gm1 = gamma - 1.0;
    const double lambda = -2.0 * mu_ / 3.0;
    const double kappa = mu_ * gamma / (prandtl_ * gm1);

    const bool fast = state.span_is_contiguous() && residual.span_is_contiguous() &&
                      phi.span_is_contiguous() && dphi_dx.span_is_contiguous();
    const double* __restrict__ s_ptr = state.data();
    double* __restrict__ r_ptr = residual.data();
    const double* __restrict__ phi_ptr = phi.data();
    const double* __restrict__ dp_ptr = dphi_dx.data();

    for (int q = 0; q < n_quad; ++q) {
        double U[4] = {0.0, 0.0, 0.0, 0.0};
        double gx[4] = {0.0, 0.0, 0.0, 0.0};
        double gy[4] = {0.0, 0.0, 0.0, 0.0};
        if (fast) {
            const double* __restrict__ phi_q = phi_ptr + static_cast<size_t>(q) * n_basis;
            const double* __restrict__ dp_q = dp_ptr + static_cast<size_t>(q) * n_basis * 2;
            for (int i = 0; i < n_basis; ++i) {
                const double p_i = phi_q[i];
                const double dpx = dp_q[2 * i];
                const double dpy = dp_q[2 * i + 1];
                const double* __restrict__ si = s_ptr + static_cast<size_t>(i) * stride_s;
                const double c0 = si[0];
                const double c1 = si[1];
                const double c2 = si[2];
                const double c3 = si[3];
                U[0] += p_i * c0;
                U[1] += p_i * c1;
                U[2] += p_i * c2;
                U[3] += p_i * c3;
                gx[0] += c0 * dpx;
                gy[0] += c0 * dpy;
                gx[1] += c1 * dpx;
                gy[1] += c1 * dpy;
                gx[2] += c2 * dpx;
                gy[2] += c2 * dpy;
                gx[3] += c3 * dpx;
                gy[3] += c3 * dpy;
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double p_i = phi(q, i);
                const double dpx = dphi_dx(q * n_basis + i, 0);
                const double dpy = dphi_dx(q * n_basis + i, 1);
                for (int v = 0; v < 4; ++v) {
                    const double c = state(i, v);
                    U[v] += p_i * c;
                    gx[v] += c * dpx;
                    gy[v] += c * dpy;
                }
            }
        }

        const double rho = U[0];
        const double rho_inv = 1.0 / rho;
        const double u = U[1] * rho_inv;
        const double v = U[2] * rho_inv;
        const double k2 = u * u + v * v;
        const double p = gm1 * (U[3] - 0.5 * rho * k2);

        double Fv[4], Gv[4];
        if (rho >= kDensityFloor) {
            compute_viscous_flux_stack(rho, rho_inv, u, v, p, k2, gx, gy, mu_, lambda, gm1,
                                       gas_constant_, kappa, true, Fv, Gv);
        } else {
            const double rho_s = kDensityFloor;
            const double rho_s_inv = 1.0 / rho_s;
            const double us = U[1] * rho_s_inv;
            const double vs = U[2] * rho_s_inv;
            const double k2s = us * us + vs * vs;
            const double ps = gm1 * (U[3] - 0.5 * rho_s * k2s);
            compute_viscous_flux_stack(rho_s, rho_s_inv, us, vs, ps, k2s, gx, gy, mu_, lambda, gm1,
                                       gas_constant_, kappa, true, Fv, Gv);
        }

        const double F0 = U[1];
        const double F1 = (rho * u * u + p) - Fv[1];
        const double F2 = (rho * u * v) - Fv[2];
        const double F3 = (u * (U[3] + p)) - Fv[3];
        const double G0 = U[2];
        const double G1 = (rho * u * v) - Gv[1];
        const double G2 = (rho * v * v + p) - Gv[2];
        const double G3 = (v * (U[3] + p)) - Gv[3];

        const double w_detJ = weights[q] * std::abs(detJ(q, 0));
        if (fast) {
            const double* __restrict__ dp_q = dp_ptr + static_cast<size_t>(q) * n_basis * 2;
            for (int i = 0; i < n_basis; ++i) {
                const double dpx = dp_q[2 * i];
                const double dpy = dp_q[2 * i + 1];
                double* __restrict__ ri = r_ptr + static_cast<size_t>(i) * stride_r;
                ri[0] += w_detJ * (dpx * F0 + dpy * G0);
                ri[1] += w_detJ * (dpx * F1 + dpy * G1);
                ri[2] += w_detJ * (dpx * F2 + dpy * G2);
                ri[3] += w_detJ * (dpx * F3 + dpy * G3);
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double dpx = dphi_dx(q * n_basis + i, 0);
                const double dpy = dphi_dx(q * n_basis + i, 1);
                residual(i, 0) += w_detJ * (dpx * F0 + dpy * G0);
                residual(i, 1) += w_detJ * (dpx * F1 + dpy * G1);
                residual(i, 2) += w_detJ * (dpx * F2 + dpy * G2);
                residual(i, 3) += w_detJ * (dpx * F3 + dpy * G3);
            }
        }
    }
}

void NavierStokesWeakFormulation::add_laminar_interior_face_residual_into(
    int /*elem_L*/, int /*elem_R*/, const DView2& state_L, const DView2& state_R,
    const FaceData& face_data_L, const FaceData& face_data_R,
    const std::shared_ptr<DGSpace>& dg_space, const IView1& permutation, const DView2& residual_L,
    const DView2& residual_R) const {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int stride_sL = static_cast<int>(state_L.extent(1));
    const int stride_sR = static_cast<int>(state_R.extent(1));
    const int stride_rL = static_cast<int>(residual_L.extent(1));
    const int stride_rR = static_cast<int>(residual_R.extent(1));
    if (stride_sL < 4 || stride_sR < 4 || stride_rL < 4 || stride_rR < 4) {
        throw std::invalid_argument(
            "add_laminar_interior_face_residual_into requires at least four variables");
    }

    const DView2& weights = face_data_L.weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const DView2& grad_phi_L = face_data_L.dphi_dx_face;
    const DView2& grad_phi_R = face_data_R.dphi_dx_face;
    const double nx = face_data_L.normal(0, 0);
    const double ny = face_data_L.normal(0, 1);
    const double face_length = face_data_L.length(0, 0);
    const int n_quad = static_cast<int>(weights.extent(0));
    const int order = dg_space->get_order();
    const double sigma_over_mu =
        compute_penalty_parameter(order, penalty_length_scale(face_data_L, face_data_R)) / mu_;

    const double gamma = get_gamma();
    const double gm1 = gamma - 1.0;
    const double lambda = -2.0 * mu_ / 3.0;
    const double kappa = mu_ * gamma / (prandtl_ * gm1);
    const bool has_perm = permutation.size() > 0;
    const bool has_theta = (theta_ != 0.0);

    const bool fast = state_L.span_is_contiguous() && state_R.span_is_contiguous() &&
                      residual_L.span_is_contiguous() && residual_R.span_is_contiguous() &&
                      phi_L.span_is_contiguous() && phi_R.span_is_contiguous() &&
                      grad_phi_L.span_is_contiguous() && grad_phi_R.span_is_contiguous();
    const double* __restrict__ sL_ptr = state_L.data();
    const double* __restrict__ sR_ptr = state_R.data();
    double* __restrict__ rL_ptr = residual_L.data();
    double* __restrict__ rR_ptr = residual_R.data();
    const double* __restrict__ phiL_ptr = phi_L.data();
    const double* __restrict__ phiR_ptr = phi_R.data();
    const double* __restrict__ dpL_ptr = grad_phi_L.data();
    const double* __restrict__ dpR_ptr = grad_phi_R.data();

    for (int q = 0; q < n_quad; ++q) {
        const int qR = has_perm ? permutation[q] : q;
        double UL[4] = {0.0, 0.0, 0.0, 0.0};
        double UR[4] = {0.0, 0.0, 0.0, 0.0};
        double gxL[4] = {0.0, 0.0, 0.0, 0.0};
        double gyL[4] = {0.0, 0.0, 0.0, 0.0};
        double gxR[4] = {0.0, 0.0, 0.0, 0.0};
        double gyR[4] = {0.0, 0.0, 0.0, 0.0};
        if (fast) {
            const double* __restrict__ pL_q = phiL_ptr + static_cast<size_t>(q) * n_basis;
            const double* __restrict__ pR_q = phiR_ptr + static_cast<size_t>(qR) * n_basis;
            const double* __restrict__ gL_q = dpL_ptr + static_cast<size_t>(q) * n_basis * 2;
            const double* __restrict__ gR_q = dpR_ptr + static_cast<size_t>(qR) * n_basis * 2;
            for (int i = 0; i < n_basis; ++i) {
                const double pL = pL_q[i];
                const double pR = pR_q[i];
                const double gLx = gL_q[2 * i];
                const double gLy = gL_q[2 * i + 1];
                const double gRx = gR_q[2 * i];
                const double gRy = gR_q[2 * i + 1];
                const double* __restrict__ cL = sL_ptr + static_cast<size_t>(i) * stride_sL;
                const double* __restrict__ cR = sR_ptr + static_cast<size_t>(i) * stride_sR;
                for (int v = 0; v < 4; ++v) {
                    const double uL = cL[v];
                    const double uR = cR[v];
                    UL[v] += pL * uL;
                    UR[v] += pR * uR;
                    gxL[v] += uL * gLx;
                    gyL[v] += uL * gLy;
                    gxR[v] += uR * gRx;
                    gyR[v] += uR * gRy;
                }
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double pL = phi_L(q, i);
                const double pR = phi_R(qR, i);
                const double gLx = grad_phi_L(q * n_basis + i, 0);
                const double gLy = grad_phi_L(q * n_basis + i, 1);
                const double gRx = grad_phi_R(qR * n_basis + i, 0);
                const double gRy = grad_phi_R(qR * n_basis + i, 1);
                for (int v = 0; v < 4; ++v) {
                    const double uL = state_L(i, v);
                    const double uR = state_R(i, v);
                    UL[v] += pL * uL;
                    UR[v] += pR * uR;
                    gxL[v] += uL * gLx;
                    gyL[v] += uL * gLy;
                    gxR[v] += uR * gRx;
                    gyR[v] += uR * gRy;
                }
            }
        }

        const double rho_L = UL[0];
        const double inv_L = 1.0 / rho_L;
        const double u_L = UL[1] * inv_L;
        const double v_L = UL[2] * inv_L;
        const double k2_L = u_L * u_L + v_L * v_L;
        const double p_L = gm1 * (UL[3] - 0.5 * rho_L * k2_L);

        const double rho_R = UR[0];
        const double inv_R = 1.0 / rho_R;
        const double u_R = UR[1] * inv_R;
        const double v_R = UR[2] * inv_R;
        const double k2_R = u_R * u_R + v_R * v_R;
        const double p_R = gm1 * (UR[3] - 0.5 * rho_R * k2_R);

        double H_inv[4];
        compute_rusanov_flux_stack(UL, rho_L, u_L, v_L, p_L, UR, rho_R, u_R, v_R, p_R, nx, ny,
                                   gamma, H_inv);

        // Note: Rusanov already threw NonPhysicalStateError if rho_L <= 0 or rho_R <= 0.
        const double J[4] = {UL[0] - UR[0], UL[1] - UR[1], UL[2] - UR[2], UL[3] - UR[3]};
        double FvL[4], GvL[4], FvR[4], GvR[4], GJLx[4], GJLy[4], GJRx[4], GJRy[4];
        if (rho_L >= kDensityFloor) {
            compute_viscous_flux_stack(rho_L, inv_L, u_L, v_L, p_L, k2_L, gxL, gyL, mu_, lambda,
                                       gm1, gas_constant_, kappa, true, FvL, GvL);
            compute_viscous_jump_flux_stack(rho_L, inv_L, u_L, v_L, p_L, k2_L, J, nx, ny, mu_,
                                            lambda, gm1, gas_constant_, kappa, true, GJLx, GJLy);
        } else {
            const double rs = kDensityFloor;
            const double ri = 1.0 / rs;
            const double us = UL[1] * ri;
            const double vs = UL[2] * ri;
            const double k2s = us * us + vs * vs;
            const double ps = gm1 * (UL[3] - 0.5 * rs * k2s);
            compute_viscous_flux_stack(rs, ri, us, vs, ps, k2s, gxL, gyL, mu_, lambda, gm1,
                                       gas_constant_, kappa, true, FvL, GvL);
            compute_viscous_jump_flux_stack(rs, ri, us, vs, ps, k2s, J, nx, ny, mu_, lambda, gm1,
                                            gas_constant_, kappa, true, GJLx, GJLy);
        }
        if (rho_R >= kDensityFloor) {
            compute_viscous_flux_stack(rho_R, inv_R, u_R, v_R, p_R, k2_R, gxR, gyR, mu_, lambda,
                                       gm1, gas_constant_, kappa, true, FvR, GvR);
            compute_viscous_jump_flux_stack(rho_R, inv_R, u_R, v_R, p_R, k2_R, J, nx, ny, mu_,
                                            lambda, gm1, gas_constant_, kappa, true, GJRx, GJRy);
        } else {
            const double rs = kDensityFloor;
            const double ri = 1.0 / rs;
            const double us = UR[1] * ri;
            const double vs = UR[2] * ri;
            const double k2s = us * us + vs * vs;
            const double ps = gm1 * (UR[3] - 0.5 * rs * k2s);
            compute_viscous_flux_stack(rs, ri, us, vs, ps, k2s, gxR, gyR, mu_, lambda, gm1,
                                       gas_constant_, kappa, true, FvR, GvR);
            compute_viscous_jump_flux_stack(rs, ri, us, vs, ps, k2s, J, nx, ny, mu_, lambda, gm1,
                                            gas_constant_, kappa, true, GJRx, GJRy);
        }

        const double pen_scale = -0.5 * sigma_over_mu;
        const double Fnet0 = -H_inv[0];
        const double Fnet1 = 0.5 * ((FvL[1] + FvR[1]) * nx + (GvL[1] + GvR[1]) * ny) +
                             pen_scale * ((GJLx[1] + GJRx[1]) * nx + (GJLy[1] + GJRy[1]) * ny) -
                             H_inv[1];
        const double Fnet2 = 0.5 * ((FvL[2] + FvR[2]) * nx + (GvL[2] + GvR[2]) * ny) +
                             pen_scale * ((GJLx[2] + GJRx[2]) * nx + (GJLy[2] + GJRy[2]) * ny) -
                             H_inv[2];
        const double Fnet3 = 0.5 * ((FvL[3] + FvR[3]) * nx + (GvL[3] + GvR[3]) * ny) +
                             pen_scale * ((GJLx[3] + GJRx[3]) * nx + (GJLy[3] + GJRy[3]) * ny) -
                             H_inv[3];

        const double w_q = weights(q, 0) * face_length * 0.5;
        const double adj = 0.5 * theta_ * w_q;
        if (fast) {
            const double* __restrict__ pL_q = phiL_ptr + static_cast<size_t>(q) * n_basis;
            const double* __restrict__ pR_q = phiR_ptr + static_cast<size_t>(qR) * n_basis;
            const double* __restrict__ gL_q = dpL_ptr + static_cast<size_t>(q) * n_basis * 2;
            const double* __restrict__ gR_q = dpR_ptr + static_cast<size_t>(qR) * n_basis * 2;
            for (int i = 0; i < n_basis; ++i) {
                const double sL = w_q * pL_q[i];
                const double sR = w_q * pR_q[i];
                double* __restrict__ rL = rL_ptr + static_cast<size_t>(i) * stride_rL;
                double* __restrict__ rR = rR_ptr + static_cast<size_t>(i) * stride_rR;
                rL[0] += sL * Fnet0;
                rR[0] -= sR * Fnet0;
                if (has_theta) {
                    const double gLx = gL_q[2 * i];
                    const double gLy = gL_q[2 * i + 1];
                    const double gRx = gR_q[2 * i];
                    const double gRy = gR_q[2 * i + 1];
                    rL[1] += sL * Fnet1 + adj * (gLx * GJLx[1] + gLy * GJLy[1]);
                    rL[2] += sL * Fnet2 + adj * (gLx * GJLx[2] + gLy * GJLy[2]);
                    rL[3] += sL * Fnet3 + adj * (gLx * GJLx[3] + gLy * GJLy[3]);
                    rR[1] += -sR * Fnet1 + adj * (gRx * GJRx[1] + gRy * GJRy[1]);
                    rR[2] += -sR * Fnet2 + adj * (gRx * GJRx[2] + gRy * GJRy[2]);
                    rR[3] += -sR * Fnet3 + adj * (gRx * GJRx[3] + gRy * GJRy[3]);
                } else {
                    rL[1] += sL * Fnet1;
                    rL[2] += sL * Fnet2;
                    rL[3] += sL * Fnet3;
                    rR[1] -= sR * Fnet1;
                    rR[2] -= sR * Fnet2;
                    rR[3] -= sR * Fnet3;
                }
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double sL = w_q * phi_L(q, i);
                const double sR = w_q * phi_R(qR, i);
                residual_L(i, 0) += sL * Fnet0;
                residual_R(i, 0) -= sR * Fnet0;
                residual_L(i, 1) += sL * Fnet1;
                residual_L(i, 2) += sL * Fnet2;
                residual_L(i, 3) += sL * Fnet3;
                residual_R(i, 1) -= sR * Fnet1;
                residual_R(i, 2) -= sR * Fnet2;
                residual_R(i, 3) -= sR * Fnet3;
                if (has_theta) {
                    const double gLx = grad_phi_L(q * n_basis + i, 0);
                    const double gLy = grad_phi_L(q * n_basis + i, 1);
                    const double gRx = grad_phi_R(qR * n_basis + i, 0);
                    const double gRy = grad_phi_R(qR * n_basis + i, 1);
                    residual_L(i, 1) += adj * (gLx * GJLx[1] + gLy * GJLy[1]);
                    residual_L(i, 2) += adj * (gLx * GJLx[2] + gLy * GJLy[2]);
                    residual_L(i, 3) += adj * (gLx * GJLx[3] + gLy * GJLy[3]);
                    residual_R(i, 1) += adj * (gRx * GJRx[1] + gRy * GJRy[1]);
                    residual_R(i, 2) += adj * (gRx * GJRx[2] + gRy * GJRy[2]);
                    residual_R(i, 3) += adj * (gRx * GJRx[3] + gRy * GJRy[3]);
                }
            }
        }
    }
}

void NavierStokesWeakFormulation::add_laminar_boundary_face_residual_into(
    int /*elem_id*/, const DView2& state, const FaceData& face_data,
    const std::shared_ptr<BoundaryConditionEuler>& bc, const std::shared_ptr<DGSpace>& dg_space,
    const DView2& residual) const {
    static_assert(std::is_same_v<DView2::array_layout, Kokkos::LayoutRight>);
    if (!bc) {
        throw std::invalid_argument(
            "add_laminar_boundary_face_residual_into requires a boundary condition");
    }
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int stride_s = static_cast<int>(state.extent(1));
    const int stride_r = static_cast<int>(residual.extent(1));
    if (stride_s < 4 || stride_r < 4) {
        throw std::invalid_argument(
            "add_laminar_boundary_face_residual_into requires at least four variables");
    }

    const DView2& weights = face_data.weights;
    const DView2& phi = face_data.phi;
    const DView2& grad_phi = face_data.dphi_dx_face;
    const DView2& quad_points = face_data.quad_points;
    const Vec2 normal = to_vec2(face_data.normal);
    const double nx = normal[0];
    const double ny = normal[1];
    const double face_length = face_data.length(0, 0);
    const int order = dg_space->get_order();
    const int n_quad = static_cast<int>(weights.extent(0));
    const double sigma_over_mu =
        compute_penalty_parameter(order, penalty_length_scale(face_data)) / mu_;

    const double gamma = get_gamma();
    const double gm1 = gamma - 1.0;
    const double lambda = -2.0 * mu_ / 3.0;
    const double kappa = mu_ * gamma / (prandtl_ * gm1);
    const BCTypeEuler bc_type = bc->get_type();
    const bool has_theta = (theta_ != 0.0);

    const bool fast = state.span_is_contiguous() && residual.span_is_contiguous() &&
                      phi.span_is_contiguous() && grad_phi.span_is_contiguous();
    const double* __restrict__ s_ptr = state.data();
    double* __restrict__ r_ptr = residual.data();
    const double* __restrict__ phi_ptr = phi.data();
    const double* __restrict__ dp_ptr = grad_phi.data();

    for (int q = 0; q < n_quad; ++q) {
        double UL[4] = {0.0, 0.0, 0.0, 0.0};
        double gxL[4] = {0.0, 0.0, 0.0, 0.0};
        double gyL[4] = {0.0, 0.0, 0.0, 0.0};
        if (fast) {
            const double* __restrict__ phi_q = phi_ptr + static_cast<size_t>(q) * n_basis;
            const double* __restrict__ dp_q = dp_ptr + static_cast<size_t>(q) * n_basis * 2;
            for (int i = 0; i < n_basis; ++i) {
                const double p_i = phi_q[i];
                const double dpx = dp_q[2 * i];
                const double dpy = dp_q[2 * i + 1];
                const double* __restrict__ si = s_ptr + static_cast<size_t>(i) * stride_s;
                for (int v = 0; v < 4; ++v) {
                    const double c = si[v];
                    UL[v] += p_i * c;
                    gxL[v] += c * dpx;
                    gyL[v] += c * dpy;
                }
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double p_i = phi(q, i);
                const double dpx = grad_phi(q * n_basis + i, 0);
                const double dpy = grad_phi(q * n_basis + i, 1);
                for (int v = 0; v < 4; ++v) {
                    const double c = state(i, v);
                    UL[v] += p_i * c;
                    gxL[v] += c * dpx;
                    gyL[v] += c * dpy;
                }
            }
        }

        const double rho_L = UL[0];
        const double inv_L = 1.0 / rho_L;
        const double u_L = UL[1] * inv_L;
        const double v_L = UL[2] * inv_L;
        const double k2_L = u_L * u_L + v_L * v_L;
        const double p_L = gm1 * (UL[3] - 0.5 * rho_L * k2_L);
        const Vec4 W_L{rho_L, u_L, v_L, p_L};
        const Vec2 x = row2(quad_points, q);

        // Compute inviscid ghost state W_R / U_R AND viscous boundary state U_bc in one pass.
        Vec4 W_R = W_L;
        double U_R[4];
        double U_bc[4] = {UL[0], UL[1], UL[2], UL[3]};
        bool heat_flux = true;
        bool has_viscous_jump = true;

        switch (bc_type) {
        case BCTypeEuler::NO_SLIP_WALL: {
            const DynVec bc_val = bc->evaluate(x);
            const double uw = bc_val[1];
            const double vw = bc_val[2];
            W_R = Vec4{rho_L, 2.0 * uw - u_L, 2.0 * vw - v_L, p_L};
            const Vec4 U_bc4 = primitive_to_conserved(Vec4{rho_L, uw, vw, p_L}, gamma);
            U_bc[0] = U_bc4[0];
            U_bc[1] = U_bc4[1];
            U_bc[2] = U_bc4[2];
            U_bc[3] = U_bc4[3];
            if (auto T_wall = bc->get_isothermal_wall_temperature()) {
                const double rho_bc = std::max(U_bc[0], kDensityFloor);
                const double e_int = rho_bc * gas_constant_ * (*T_wall) / gm1;
                const double e_kin = 0.5 * (U_bc[1] * U_bc[1] + U_bc[2] * U_bc[2]) / rho_bc;
                U_bc[3] = e_int + e_kin;
            } else {
                heat_flux = false;
            }
            break;
        }
        case BCTypeEuler::SLIP_WALL: {
            const double un_L = u_L * nx + v_L * ny;
            W_R = Vec4{rho_L, u_L - 2.0 * un_L * nx, v_L - 2.0 * un_L * ny, p_L};
            heat_flux = false;
            has_viscous_jump = false;
            break;
        }
        case BCTypeEuler::OUTFLOW: {
            const DynVec bc_val = bc->evaluate(x);
            W_R = Vec4{rho_L, u_L, v_L, bc_val[3]};
            has_viscous_jump = false;
            break;
        }
        case BCTypeEuler::FAR_FIELD: {
            const DynVec bc_val = bc->evaluate(x);
            W_R = Vec4{bc_val[0], bc_val[1], bc_val[2], bc_val[3]};
            break;
        }
        case BCTypeEuler::SUBSONIC_INFLOW_TOTAL: {
            W_R = subsonic_inflow_total_primitive(W_L, normal, bc->get_subsonic_inflow_total(),
                                                  gamma);
            break;
        }
        case BCTypeEuler::FAR_FIELD_RIEMANN: {
            const DynVec bc_val = bc->evaluate(x);
            W_R = far_field_riemann_primitive(
                W_L, normal, Vec4{bc_val[0], bc_val[1], bc_val[2], bc_val[3]}, gamma);
            break;
        }
        case BCTypeEuler::PERIODIC:
            throw std::runtime_error("PERIODIC BC encountered in boundary_face_residual - periodic "
                                     "boundaries should be treated as interior faces");
        default:
            throw std::runtime_error("Unsupported BC type for Euler/Navier-Stokes equations");
        }

        const Vec4 U_R4 = primitive_to_conserved(W_R, gamma);
        U_R[0] = U_R4[0];
        U_R[1] = U_R4[1];
        U_R[2] = U_R4[2];
        U_R[3] = U_R4[3];
        if (bc_type == BCTypeEuler::FAR_FIELD || bc_type == BCTypeEuler::SUBSONIC_INFLOW_TOTAL ||
            bc_type == BCTypeEuler::FAR_FIELD_RIEMANN) {
            U_bc[0] = U_R[0];
            U_bc[1] = U_R[1];
            U_bc[2] = U_R[2];
            U_bc[3] = U_R[3];
        }

        double H_inv[4];
        compute_rusanov_flux_stack(UL, rho_L, u_L, v_L, p_L, U_R, W_R[0], W_R[1], W_R[2], W_R[3],
                                   nx, ny, gamma, H_inv);

        const double rho_bc = std::max(U_bc[0], kDensityFloor);
        const double inv_bc = 1.0 / rho_bc;
        const double u_bc = U_bc[1] * inv_bc;
        const double v_bc = U_bc[2] * inv_bc;
        const double k2_bc = u_bc * u_bc + v_bc * v_bc;
        const double p_bc = gm1 * (U_bc[3] - 0.5 * rho_bc * k2_bc);

        double Fv[4], Gv[4];
        compute_viscous_flux_stack(rho_bc, inv_bc, u_bc, v_bc, p_bc, k2_bc, gxL, gyL, mu_, lambda,
                                   gm1, gas_constant_, kappa, heat_flux, Fv, Gv);

        double GJx[4] = {0.0, 0.0, 0.0, 0.0};
        double GJy[4] = {0.0, 0.0, 0.0, 0.0};
        double Fn_visc[4] = {0.0, Fv[1] * nx + Gv[1] * ny, Fv[2] * nx + Gv[2] * ny,
                             Fv[3] * nx + Gv[3] * ny};
        if (has_viscous_jump) {
            const double J[4] = {UL[0] - U_bc[0], UL[1] - U_bc[1], UL[2] - U_bc[2],
                                 UL[3] - U_bc[3]};
            compute_viscous_jump_flux_stack(rho_bc, inv_bc, u_bc, v_bc, p_bc, k2_bc, J, nx, ny, mu_,
                                            lambda, gm1, gas_constant_, kappa, heat_flux, GJx, GJy);
            Fn_visc[1] += (-sigma_over_mu) * (GJx[1] * nx + GJy[1] * ny);
            Fn_visc[2] += (-sigma_over_mu) * (GJx[2] * nx + GJy[2] * ny);
            Fn_visc[3] += (-sigma_over_mu) * (GJx[3] * nx + GJy[3] * ny);
        }
        if (bc_type == BCTypeEuler::SLIP_WALL) {
            const double normal_traction = Fn_visc[1] * nx + Fn_visc[2] * ny;
            Fn_visc[1] = normal_traction * nx;
            Fn_visc[2] = normal_traction * ny;
            Fn_visc[3] = 0.0;
        }

        const double Fnet0 = -H_inv[0];
        const double Fnet1 = Fn_visc[1] - H_inv[1];
        const double Fnet2 = Fn_visc[2] - H_inv[2];
        const double Fnet3 = Fn_visc[3] - H_inv[3];

        const double w_q = weights(q, 0) * face_length * 0.5;
        const bool do_adj = has_theta && has_viscous_jump;
        const double adj = theta_ * w_q;
        if (fast) {
            const double* __restrict__ phi_q = phi_ptr + static_cast<size_t>(q) * n_basis;
            const double* __restrict__ dp_q = dp_ptr + static_cast<size_t>(q) * n_basis * 2;
            for (int i = 0; i < n_basis; ++i) {
                const double scale = w_q * phi_q[i];
                double* __restrict__ ri = r_ptr + static_cast<size_t>(i) * stride_r;
                ri[0] += scale * Fnet0;
                if (do_adj) {
                    const double dpx = dp_q[2 * i];
                    const double dpy = dp_q[2 * i + 1];
                    ri[1] += scale * Fnet1 + adj * (dpx * GJx[1] + dpy * GJy[1]);
                    ri[2] += scale * Fnet2 + adj * (dpx * GJx[2] + dpy * GJy[2]);
                    ri[3] += scale * Fnet3 + adj * (dpx * GJx[3] + dpy * GJy[3]);
                } else {
                    ri[1] += scale * Fnet1;
                    ri[2] += scale * Fnet2;
                    ri[3] += scale * Fnet3;
                }
            }
        } else {
            for (int i = 0; i < n_basis; ++i) {
                const double scale = w_q * phi(q, i);
                residual(i, 0) += scale * Fnet0;
                residual(i, 1) += scale * Fnet1;
                residual(i, 2) += scale * Fnet2;
                residual(i, 3) += scale * Fnet3;
                if (do_adj) {
                    const double dpx = grad_phi(q * n_basis + i, 0);
                    const double dpy = grad_phi(q * n_basis + i, 1);
                    residual(i, 1) += adj * (dpx * GJx[1] + dpy * GJy[1]);
                    residual(i, 2) += adj * (dpx * GJx[2] + dpy * GJy[2]);
                    residual(i, 3) += adj * (dpx * GJx[3] + dpy * GJy[3]);
                }
            }
        }
    }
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
        // Reused per-thread buffer (no heap allocation per quadrature point; same values).
        static thread_local GradUDyn grad_UL_buffer;
        grad_UL_buffer.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
        GradUDyn& grad_UL = grad_UL_buffer;
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                grad_UL[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                grad_UL[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
            }
        }

        // Mirrors viscous_boundary_face_residual exactly: h_perp penalty length scale and the
        // wall flux evaluated at the wall state.
        const double sigma = compute_penalty_parameter(order, penalty_length_scale(face_data));
        const ViscousBoundaryState boundary =
            viscous_boundary_state(U_L_q, row2(quad_points, q), bc, normal);
        auto [Fv_wall, Gv_wall] =
            compute_viscous_fluxes(elem_id, boundary.state, grad_UL, boundary.heat_flux);

        double consistency = Fv_wall[1] * normal[0] + Gv_wall[1] * normal[1];
        GradUDyn jump_n;
        jump_gradient_into(U_L_q - boundary.state, normal, jump_n);
        const auto [GJ_x, GJ_y] =
            compute_viscous_fluxes(elem_id, boundary.state, jump_n, boundary.heat_flux);
        double penalty = (-sigma / mu_) * (GJ_x[1] * normal[0] + GJ_y[1] * normal[1]);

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
    double h_safe = std::max(h, kMeshSizeFloor);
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
        // Reused per-thread buffer (no heap allocation per quadrature point; same values).
        static thread_local GradUDyn grad_U_buffer;
        grad_U_buffer.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
        GradUDyn& grad_U = grad_U_buffer;
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            const Vec2 grad_phi_i{dphi_dx(q * n_basis + i, 0), dphi_dx(q * n_basis + i, 1)};
            for (int v = 0; v < n_vars; ++v) {
                U_q[v] += phi_val * u_coeffs_elem(i, v);
                grad_U[v][0] += u_coeffs_elem(i, v) * grad_phi_i[0];
                grad_U[v][1] += u_coeffs_elem(i, v) * grad_phi_i[1];
            }
        }
        const double mu_eff = mu_;
        const double rho_safe = std::max(U_q[0], kDensityFloor);
        const double nu_momentum = (4.0 / 3.0) * mu_eff / rho_safe;
        const double nu_energy = get_gamma() * (mu_ / prandtl_) / rho_safe;
        max_nu_eff = std::max(max_nu_eff, std::max(nu_momentum, nu_energy));
    }

    // (p+1)^4 (not (p+1)^2): the SIPG penalty's own (p+1)^2/h scaling and the volume diffusion
    // operator's (p+1)^2 polynomial-resolution stiffness are two distinct contributions of the
    // same order that combine multiplicatively (Hesthaven & Warburton), not the same factor
    // counted once. C_sigma folds in the penalty prefactor (sigma0_), floored at 1.
    const double c_sigma = std::max(sigma0_, 1.0);
    const double p1 = p + 1.0;
    const double h_safe = std::max(h_elem, kMeshSizeFloor);
    const double viscous_rate = c_sigma * (p1 * p1 * p1 * p1) * max_nu_eff / (h_safe * h_safe);

    return advective_rate + viscous_rate;
}

}  // namespace dgfem
