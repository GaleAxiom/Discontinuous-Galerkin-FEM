/**
 * @file euler_weak_formulation.cpp
 * @brief Implementation of Euler weak formulation
 */

#include "dgfem/weak_forms/euler_weak_formulation.hpp"

#include "dgfem/core/space.hpp"
#include "dgfem/solver/assembler.hpp"
#include "dgfem/weak_forms/quadrature_loop.hpp"

#include <cmath>

#include <iostream>
#include <stdexcept>

namespace dgfem {

EulerWeakFormulation::EulerWeakFormulation(double gamma)
    : gamma_(gamma), gamma_minus_one_(gamma - 1.0) {}

double EulerWeakFormulation::compute_local_stability_rate(
    int /*elem_id*/, const DView2& u_coeffs_elem,
    const std::map<std::string, DView2>& /*elem_data*/, std::shared_ptr<DGSpace> dg_space,
    double h_elem) const {
    const DView2& phi = dg_space->get_volume_basis_values();
    const int n_quad = static_cast<int>(phi.extent(0));
    const int n_basis = static_cast<int>(phi.extent(1));
    const int p = dg_space->get_order();

    double max_wave_speed = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        double rho = 0.0, rho_u = 0.0, rho_v = 0.0, E = 0.0;
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            rho += phi_val * u_coeffs_elem(i, 0);
            rho_u += phi_val * u_coeffs_elem(i, 1);
            rho_v += phi_val * u_coeffs_elem(i, 2);
            E += phi_val * u_coeffs_elem(i, 3);
        }
        const double rho_safe = std::max(rho, 1e-12);
        const double u = rho_u / rho_safe;
        const double v = rho_v / rho_safe;
        const double kinetic = 0.5 * (u * u + v * v);
        const double pressure = std::max((gamma_ - 1.0) * (E - rho * kinetic), 0.0);
        const double c = std::sqrt(gamma_ * pressure / rho_safe);
        max_wave_speed = std::max(max_wave_speed, std::sqrt(u * u + v * v) + c);
    }

    // (2p+1) is the correct RKDG advective stability constant (Cockburn & Shu), not 1 -- a
    // factor of 3 at p=1 alone. Confirmed via direct empirical testing this session: the
    // previous dt*(|u|+c)/h formula (missing both this factor and any viscous contribution,
    // see NavierStokesWeakFormulation's override) under-reported the true CFL by ~70-100x.
    const double h_safe = std::max(h_elem, 1e-12);
    return (2.0 * p + 1.0) * max_wave_speed / h_safe;
}

// Helper struct to avoid redundant conversions. F/G are n_vars-wide (DynVec); W is the coupled
// 4-variable primitive state only (rho, u, v, p) -- nothing beyond it is read by any caller
// (wave speed / normal velocity below only ever touch indices 0-3), so it stays the genuinely
// fixed-4 Vec4 type rather than being widened for no reason.
struct FluxAndPrimitive {
    DynVec F, G;
    Vec4 W;
};

// Optimized: compute primitive variables AND fluxes in one pass. U is n_vars-wide; the coupled
// Euler flux formulas are unchanged fixed-4 physics (built from U's first 4 entries via an
// internal Vec4), and any index >= 4 (a passively-advected transport scalar, e.g. k-omega's
// rho*k/rho*omega) gets a generic advective flux with no special-casing -- correct for any
// passively-advected conserved quantity regardless of what it physically represents.
static FluxAndPrimitive get_fluxes_and_primitive(const DynVec& U, double gamma) {
    const int n_vars = U.size();
    Vec4 U4{U[0], U[1], U[2], U[3]};
    Vec4 W = conserved_to_primitive(U4, gamma);
    double rho = W[0];
    double u = W[1];
    double v = W[2];
    double p = W[3];

    double rho_u = U[1];
    double rho_v = U[2];
    double E = U[3];

    DynVec F(n_vars), G(n_vars);
    F[0] = rho_u;
    F[1] = rho * u * u + p;
    F[2] = rho * u * v;
    F[3] = u * (E + p);
    G[0] = rho_v;
    G[1] = rho * u * v;
    G[2] = rho * v * v + p;
    G[3] = v * (E + p);
    for (int k = 4; k < n_vars; ++k) {
        F[k] = u * U[k];
        G[k] = v * U[k];
    }

    return {F, G, W};
}

std::tuple<DynVec, DynVec> EulerWeakFormulation::get_fluxes(const DynVec& U) const {
    auto result = get_fluxes_and_primitive(U, gamma_);
    return {result.F, result.G};
}

DynVec EulerWeakFormulation::rusanov_flux(const DynVec& U_L, const DynVec& U_R,
                                          const Vec2& normal) const {
    // OPTIMIZATION: Single conversion per state (was 2x before)
    auto [F_L, G_L, W_L] = get_fluxes_and_primitive(U_L, gamma_);
    auto [F_R, G_R, W_R] = get_fluxes_and_primitive(U_R, gamma_);

    DynVec Fn_L = F_L * normal[0] + G_L * normal[1];
    DynVec Fn_R = F_R * normal[0] + G_R * normal[1];

    double c_L = std::sqrt(gamma_ * W_L[3] / W_L[0]);  // speed of sound
    double c_R = std::sqrt(gamma_ * W_R[3] / W_R[0]);

    double un_L = W_L[1] * normal[0] + W_L[2] * normal[1];  // normal velocity
    double un_R = W_R[1] * normal[0] + W_R[2] * normal[1];

    double s_max = std::max(std::abs(un_L) + c_L, std::abs(un_R) + c_R);

    return 0.5 * (Fn_L + Fn_R) - 0.5 * s_max * (U_R - U_L);
}

DView2 EulerWeakFormulation::volume_residual(int /*elem_id*/, const DView2& u_coeffs_elem,
                                             const std::map<std::string, DView2>& elem_data,
                                             std::shared_ptr<DGSpace> dg_space) const {
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& J_det = elem_data.at("J_det_vol");
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.at("dphi_dx_vol");

    accumulate_volume_residual(
        u_coeffs_elem, phi, dphi_dx, weights, J_det, /*sign=*/1.0,
        [this](int /*q*/, const DynVec& U_q) { return get_fluxes(U_q); }, scratch_r_vol_,
        scratch_u_quad_);
    return scratch_r_vol_;
}

std::tuple<DView2, DView2> EulerWeakFormulation::interior_face_residual(
    int /*elem_L*/, int /*elem_R*/, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const std::map<std::string, DView2>& face_data_L,
    const std::map<std::string, DView2>& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    // --- Setup is the same ---
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_L.extent(1));  // This will be 4
    ensure_zeroed_scratch(scratch_r_face_l_, n_basis, n_vars);
    ensure_zeroed_scratch(scratch_r_face_r_, n_basis, n_vars);
    DView2& R_face_L = scratch_r_face_l_;
    DView2& R_face_R = scratch_r_face_r_;

    const DView2& weights = face_data_L.at("weights");
    const DView2& phi_L = face_data_L.at("phi");
    const DView2& phi_R = face_data_R.at("phi");
    const Vec2 normal = to_vec2(face_data_L.at("normal"));
    const double hF = face_data_L.at("length")(0, 0);
    const int n_quad = static_cast<int>(weights.extent(0));

    for (int q = 0; q < n_quad; ++q) {
        DynVec U_L_q(n_vars);
        DynVec U_R_q(n_vars);
        const int idx_R_q = (permutation.size() > 0) ? permutation[q] : q;

        // --- OPTIMIZATION 1: Manual loop for U Computation ---
        // Access coefficients directly to avoid .row() and .transpose() overhead.
        for (int i = 0; i < n_basis; ++i) {
            const double p_L = phi_L(q, i);
            const double p_R = phi_R(idx_R_q, i);
            // This inner loop over 'v' will be unrolled and vectorized by the compiler.
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += p_L * u_coeffs_L(i, v);
                U_R_q[v] += p_R * u_coeffs_R(i, v);
            }
        }

        // --- Flux calculation is unchanged ---
        const DynVec H_q = rusanov_flux(U_L_q, U_R_q, normal);
        const double w_q_phys = weights(q, 0) * hF * 0.5;

        // --- OPTIMIZATION 2: Manual loop for Residual Update ---
        // Again, direct coefficient access is key.
        for (int i = 0; i < n_basis; ++i) {
            const double p_L = phi_L(q, i);
            const double p_R = phi_R(idx_R_q, i);
            const double scale_L = w_q_phys * p_L;
            const double scale_R = w_q_phys * p_R;
            // The compiler will vectorize this loop over 'v' perfectly.
            for (int v = 0; v < n_vars; ++v) {
                R_face_L(i, v) -= scale_L * H_q[v];
                R_face_R(i, v) += scale_R * H_q[v];
            }
        }
    }

    return std::make_tuple(R_face_L, R_face_R);
}

DView2 EulerWeakFormulation::boundary_face_residual(int /*elem_id*/, const DView2& u_coeffs,
                                                    const std::map<std::string, DView2>& face_data,
                                                    std::shared_ptr<BoundaryConditionEuler> bc,
                                                    std::shared_ptr<DGSpace> dg_space) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs.extent(1));
    ensure_zeroed_scratch(scratch_r_face_bc_, n_basis, n_vars);
    DView2& R_face_bc = scratch_r_face_bc_;

    const DView2& weights = face_data.at("weights");
    const DView2& phi = face_data.at("phi");
    const Vec2 normal = to_vec2(face_data.at("normal"));
    const double hF = face_data.at("length")(0, 0);
    const DView2& quad_points = face_data.at("quad_points");

    const int n_quad = static_cast<int>(weights.extent(0));

    for (int q = 0; q < n_quad; ++q) {
        // OPTIMIZATION: Use manual loop to avoid .row().transpose() overhead
        DynVec U_L_q(n_vars);
        for (int i = 0; i < n_basis; ++i) {
            const double phi_val = phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                U_L_q[v] += phi_val * u_coeffs(i, v);
            }
        }

        Vec4 U_L_q4{U_L_q[0], U_L_q[1], U_L_q[2], U_L_q[3]};
        Vec4 W_L_q = conserved_to_primitive(U_L_q4, gamma_);

        // Determine ghost state based on BC type. Any passive index >= 4 (e.g. k-omega's
        // rho*k/rho*omega) is a generic Dirichlet copy-through of whatever BoundaryCondition-
        // Euler::evaluate() supplied for FAR_FIELD/NO_SLIP_WALL (no primitive<->conserved
        // conversion applied to it -- that per-scalar convention is a real k-omega wall-function
        // physics decision, deferred to Phase 3), or a Neumann copy-through of the interior state
        // at SLIP_WALL (which doesn't call evaluate() at all, matching the existing coupled-
        // variable reflection logic). This is generic plumbing, not yet the real k-omega wall BC.
        DynVec U_R_q = U_L_q;
        Vec2 x_q = row2(quad_points, q);
        Vec4 U_R_q4{0.0, 0.0, 0.0, 0.0};

        if (bc->get_type() == BCTypeEuler::FAR_FIELD) {
            DynVec bc_full = bc->evaluate(x_q);
            for (int v = 0; v < 4; ++v) {
                U_R_q4[v] = bc_full[v];
            }
            for (int v = 4; v < n_vars; ++v) {
                U_R_q[v] = bc_full[v];
            }
        } else if (bc->get_type() == BCTypeEuler::SLIP_WALL) {
            // Reflect normal velocity
            double un_L = W_L_q[1] * normal[0] + W_L_q[2] * normal[1];
            Vec2 u_norm_L = un_L * normal;
            Vec2 u_L{W_L_q[1], W_L_q[2]};
            Vec2 u_tan_L = u_L - u_norm_L;
            Vec2 u_R = u_tan_L - u_norm_L;

            Vec4 W_R_q{W_L_q[0], u_R[0], u_R[1], W_L_q[3]};
            U_R_q4 = primitive_to_conserved(W_R_q, gamma_);
        } else if (bc->get_type() == BCTypeEuler::NO_SLIP_WALL) {
            // Only velocity is a physically prescribed Dirichlet quantity at a no-slip wall;
            // density and pressure are extrapolated from the interior (matching SLIP_WALL's
            // treatment above), not pinned to the BC's stored value. Pinning them created a
            // spurious mass/energy flux through the Rusanov dissipation term whenever the
            // interior state drifted from that fixed reference -- confirmed as a real, if
            // secondary, root cause of a growing instability in long-duration viscous
            // wall-bounded flows.
            //
            // The ghost VELOCITY must be MIRRORED about the prescribed wall velocity
            // (u_ghost = 2*u_wall - u_L), not pinned to a fixed value: the interior polynomial's
            // own velocity at the wall face is only weakly (not pointwise-exactly) enforced to
            // equal the wall's, so a fixed ghost velocity leaves the averaged normal mass flux
            // 0.5*(rho_L*v_L + rho_ghost*v_wall) generically nonzero whenever the interior's own
            // v_L happens to be slightly off the wall value -- a genuine, confirmed mass leak
            // through a nominally solid wall (empirically: ~3%/time-unit domain-mean-density
            // drift, present even in plain 4-variable laminar NS, unrelated to k-omega). The
            // mirrored construction makes the averaged flux equal rho*v_wall exactly (0 for
            // these BCs, which only prescribe tangential wall motion) regardless of v_L's actual
            // value, exactly mirroring SLIP_WALL's already-correct reflection principle above,
            // extended to both velocity components since no-slip constrains both, not just the
            // normal one.
            DynVec bc_full = bc->evaluate(x_q);
            double u_ghost = 2.0 * bc_full[1] - W_L_q[1];
            double v_ghost = 2.0 * bc_full[2] - W_L_q[2];
            Vec4 W_bc{W_L_q[0], u_ghost, v_ghost, W_L_q[3]};
            U_R_q4 = primitive_to_conserved(W_bc, gamma_);
            for (int v = 4; v < n_vars; ++v) {
                U_R_q[v] = bc_full[v];
            }
        } else if (bc->get_type() == BCTypeEuler::OUTFLOW) {
            // Subsonic outflow: fix static pressure only (the one piece of information that
            // must come from outside for a well-posed subsonic exit), extrapolate density and
            // velocity from the interior. Passive scalars (k-omega's rho*k/rho*omega, if any)
            // stay at their U_R_q default (already = U_L_q, set above) -- also extrapolated.
            DynVec bc_full = bc->evaluate(x_q);
            double p_back = bc_full[3];
            Vec4 W_bc{W_L_q[0], W_L_q[1], W_L_q[2], p_back};
            U_R_q4 = primitive_to_conserved(W_bc, gamma_);
        } else if (bc->get_type() == BCTypeEuler::PERIODIC) {
            throw std::runtime_error("PERIODIC BC encountered in boundary_face_residual - periodic "
                                     "boundaries should be treated as interior faces");
        } else {
            throw std::runtime_error("Unsupported BC type for Euler equations");
        }
        for (int v = 0; v < 4; ++v) {
            U_R_q[v] = U_R_q4[v];
        }

        // Compute numerical flux
        const DynVec H_q = rusanov_flux(U_L_q, U_R_q, normal);

        const double w_q_phys = weights(q, 0) * hF * 0.5;

        // OPTIMIZATION: Manual loop to avoid .row() overhead
        for (int i = 0; i < n_basis; ++i) {
            const double scale = w_q_phys * phi(q, i);
            for (int v = 0; v < n_vars; ++v) {
                R_face_bc(i, v) -= scale * H_q[v];
            }
        }
    }

    return R_face_bc;
}

void EulerWeakFormulation::assemble(DGAssembler& assembler,
                                    std::function<double(const Vec2&)> source_func,
                                    std::function<double(const Vec2&)> bc_func) const {
    // Euler equations use residual-based assembly, not matrix assembly
    // This method should not be called directly
    throw std::runtime_error("Euler equations use assemble_euler_residual() instead of assemble()");
}

// Utility functions for Euler equations
Vec4 primitive_to_conserved(const Vec4& primitive, double gamma) {
    const double rho = primitive[0];
    const double u = primitive[1];
    const double v = primitive[2];
    const double p = primitive[3];

    const double gamma_m1 = gamma - 1.0;
    const double E = p / gamma_m1 + 0.5 * rho * (u * u + v * v);

    Vec4 conserved;
    conserved[0] = rho;
    conserved[1] = rho * u;
    conserved[2] = rho * v;
    conserved[3] = E;

    return conserved;
}

Vec4 conserved_to_primitive(const Vec4& conserved, double gamma) {
    const double rho = conserved[0];
    const double rho_inv = 1.0 / rho;  // Single division

    const double u = conserved[1] * rho_inv;  // Multiply instead of divide
    const double v = conserved[2] * rho_inv;  // Multiply instead of divide

    const double gamma_m1 = gamma - 1.0;
    const double p = gamma_m1 * (conserved[3] - 0.5 * rho * (u * u + v * v));

    Vec4 primitive;
    primitive[0] = rho;
    primitive[1] = u;
    primitive[2] = v;
    primitive[3] = p;

    return primitive;
}

DView2
EulerWeakFormulation::viscous_volume_residual(int /*elem_id*/, const DView2& u_coeffs_elem,
                                              const std::map<std::string, DView2>& /*elem_data*/,
                                              std::shared_ptr<DGSpace> dg_space) const {
    return DView2("R", dg_space->get_basis()->get_n_basis(), get_n_vars());
}

std::tuple<DView2, DView2> EulerWeakFormulation::viscous_interior_face_residual(
    int /*elem_L*/, int /*elem_R*/, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const std::map<std::string, DView2>& /*face_data_L*/,
    const std::map<std::string, DView2>& /*face_data_R*/, std::shared_ptr<DGSpace> dg_space,
    const IView1& /*permutation*/) const {
    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = static_cast<int>(u_coeffs_L.extent(1));
    return {DView2("R_L", n_basis, n_vars), DView2("R_R", n_basis, n_vars)};
}

DView2 EulerWeakFormulation::viscous_boundary_face_residual(
    int /*elem_id*/, const DView2& /*u_coeffs*/, const std::map<std::string, DView2>& /*face_data*/,
    std::shared_ptr<BoundaryConditionEuler> /*bc*/, std::shared_ptr<DGSpace> dg_space) const {
    return DView2("R", dg_space->get_basis()->get_n_basis(), get_n_vars());
}

}  // namespace dgfem
