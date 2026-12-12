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
            // Reused per-thread buffer (no heap allocation per quadrature point; same values).
            static thread_local GradUDyn grad_U_buffer;
            grad_U_buffer.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
            GradUDyn& grad_U = grad_U_buffer;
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

        // Reused per-thread buffer (no heap allocation per quadrature point; same values).
        static thread_local GradUDyn grad_UL_buffer;
        grad_UL_buffer.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
        GradUDyn& grad_UL = grad_UL_buffer;
        // Reused per-thread buffer (no heap allocation per quadrature point; same values).
        static thread_local GradUDyn grad_UR_buffer;
        grad_UR_buffer.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
        GradUDyn& grad_UR = grad_UR_buffer;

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

        // Penalty length scale: h_perp (element extent perpendicular to the face), not the
        // face's own length -- see penalty_length_scale's doc comment. Identical on isotropic
        // quads; required for coercivity on anisotropic (wall-graded) cells. Confirmed via a
        // diagnostic ablation NOT to be the driver of the flat-plate wall-shear regression
        // (reverting this to face_length produced a bit-identical result), so this shape-robust
        // formula is kept on its own SIPG-theory merits.
        const double sigma =
            compute_penalty_parameter(order, penalty_length_scale(face_data_L, face_data_R));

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
        static thread_local GradUDyn jump_n_buffer;
        jump_gradient_into(U_L_q - U_R_q, normal, jump_n_buffer);
        const GradUDyn& jump_n = jump_n_buffer;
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
        for (int i = 0; i < n_basis; ++i) {
            double p = phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += p * u_coeffs(i, v);
            }
        }

        // Reused per-thread buffer (no heap allocation per quadrature point; same values).
        static thread_local GradUDyn grad_UL_buffer;
        grad_UL_buffer.assign(static_cast<size_t>(n_vars), Vec2{0.0, 0.0});
        GradUDyn& grad_UL = grad_UL_buffer;
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
            for (int v = 0; v < n_vars; ++v) {
                grad_UL[v][0] += u_coeffs(i, v) * grad_phi_i[0];
                grad_UL[v][1] += u_coeffs(i, v) * grad_phi_i[1];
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
        static thread_local GradUDyn jump_n_buffer;
        jump_gradient_into(U_L_q - U_bc, normal, jump_n_buffer);
        const GradUDyn& jump_n = jump_n_buffer;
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
        const auto [GJ_x, GJ_y] = compute_viscous_fluxes(
            elem_id, boundary.state, jump_gradient(U_L_q - boundary.state, normal),
            boundary.heat_flux);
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
