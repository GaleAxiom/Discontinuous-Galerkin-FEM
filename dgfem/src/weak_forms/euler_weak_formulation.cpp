/**
 * @file euler_weak_formulation.cpp
 * @brief Implementation of Euler weak formulation
 */

#include "dgfem/weak_forms/euler_weak_formulation.hpp"

#include "dgfem/core/space.hpp"
#include "dgfem/solver/assembler.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"
#include "dgfem/weak_forms/quadrature_loop.hpp"

#include <cmath>

#include <iostream>
#include <stdexcept>

namespace dgfem {

EulerWeakFormulation::EulerWeakFormulation(double gamma)
    : gamma_(gamma), gamma_minus_one_(gamma - 1.0) {}

double EulerWeakFormulation::compute_local_stability_rate(int /*elem_id*/,
                                                          const DView2& u_coeffs_elem,
                                                          const ElementData& /*elem_data*/,
                                                          std::shared_ptr<DGSpace> dg_space,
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
        const double rho_safe = std::max(rho, kDensityFloor);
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
    const double h_safe = std::max(h_elem, kMeshSizeFloor);
    return (2.0 * p + 1.0) * max_wave_speed / h_safe;
}

// Helper struct to avoid redundant primitive-state conversions.
struct FluxAndPrimitive {
    DynVec F, G;
    Vec4 W;
};

// Optimized: compute primitive variables and the four Euler flux components in one pass.
static FluxAndPrimitive get_fluxes_and_primitive(const DynVec& U, double gamma) {
    if (U.size() != 4) {
        throw std::invalid_argument("Euler fluxes require exactly four conserved variables");
    }
    Vec4 U4{U[0], U[1], U[2], U[3]};
    Vec4 W = conserved_to_primitive(U4, gamma);
    double rho = W[0];
    double u = W[1];
    double v = W[2];
    double p = W[3];

    double rho_u = U[1];
    double rho_v = U[2];
    double E = U[3];

    DynVec F(4), G(4);
    F[0] = rho_u;
    F[1] = rho * u * u + p;
    F[2] = rho * u * v;
    F[3] = u * (E + p);
    G[0] = rho_v;
    G[1] = rho * u * v;
    G[2] = rho * v * v + p;
    G[3] = v * (E + p);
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

    // sqrt(gamma*p/rho) of a non-physical trace is NaN (or, under fast-math, silent garbage):
    // reject it with a clear error instead. No pressure floor is applied on purpose -- flooring
    // would hide a diverging solution behind a plausible-looking flux.
    auto check_trace = [](const Vec4& W, const char* side) {
        if (!(W[0] > 0.0) || !(W[3] > 0.0) || !is_finite_strict(W[0]) || !is_finite_strict(W[3])) {
            throw NonPhysicalStateError(
                std::string("EulerWeakFormulation::rusanov_flux: ") + side +
                " trace is non-physical (density = " + std::to_string(W[0]) +
                ", pressure = " + std::to_string(W[3]) + "); cannot compute a wave speed");
        }
    };
    check_trace(W_L, "left");
    check_trace(W_R, "right");

    double c_L = std::sqrt(gamma_ * W_L[3] / W_L[0]);  // speed of sound
    double c_R = std::sqrt(gamma_ * W_R[3] / W_R[0]);

    double un_L = W_L[1] * normal[0] + W_L[2] * normal[1];  // normal velocity
    double un_R = W_R[1] * normal[0] + W_R[2] * normal[1];

    double s_max = std::max(std::abs(un_L) + c_L, std::abs(un_R) + c_R);

    return 0.5 * (Fn_L + Fn_R) - 0.5 * s_max * (U_R - U_L);
}

DView2 EulerWeakFormulation::volume_residual(int /*elem_id*/, const DView2& u_coeffs_elem,
                                             const ElementData& elem_data,
                                             std::shared_ptr<DGSpace> dg_space) const {
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& J_det = elem_data.J_det_vol;
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& dphi_dx = elem_data.dphi_dx_vol;

    accumulate_volume_residual(
        u_coeffs_elem, phi, dphi_dx, weights, J_det, /*sign=*/1.0,
        [this](int /*q*/, const DynVec& U_q) { return get_fluxes(U_q); }, scratch_.local().r_vol,
        scratch_.local().u_quad);
    return scratch_.local().r_vol;
}

std::tuple<DView2, DView2> EulerWeakFormulation::interior_face_residual(
    int /*elem_L*/, int /*elem_R*/, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const FaceData& face_data_L, const FaceData& face_data_R, std::shared_ptr<DGSpace> dg_space,
    const IView1& permutation) const {
    // --- Setup is the same ---
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs_L.extent(1));
    if (n_vars != 4 || static_cast<int>(u_coeffs_R.extent(1)) != 4) {
        throw std::invalid_argument("Euler residuals require exactly four conserved variables");
    }
    ensure_zeroed_scratch(scratch_.local().r_face_l, n_basis, n_vars);
    ensure_zeroed_scratch(scratch_.local().r_face_r, n_basis, n_vars);
    DView2& R_face_L = scratch_.local().r_face_l;
    DView2& R_face_R = scratch_.local().r_face_r;

    const DView2& weights = face_data_L.weights;
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const Vec2 normal = to_vec2(face_data_L.normal);
    const double hF = face_data_L.length(0, 0);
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

Vec4 EulerWeakFormulation::boundary_ghost_state(const DynVec& U_L, const Vec2& x,
                                                const Vec2& normal,
                                                const BoundaryConditionEuler& bc) const {
    const Vec4 W_L_q = conserved_to_primitive(Vec4{U_L[0], U_L[1], U_L[2], U_L[3]}, gamma_);
    Vec4 U_R_q4{0.0, 0.0, 0.0, 0.0};
    switch (bc.get_type()) {
    case BCTypeEuler::FAR_FIELD: {
        // PRIMITIVE {rho, u, v, p}, like every other BC type (see conditions.hpp).
        DynVec bc_full = bc.evaluate(x);
        U_R_q4 =
            primitive_to_conserved(Vec4{bc_full[0], bc_full[1], bc_full[2], bc_full[3]}, gamma_);
        break;
    }
    case BCTypeEuler::SLIP_WALL: {
        // Reflect normal velocity
        double un_L = W_L_q[1] * normal[0] + W_L_q[2] * normal[1];
        Vec2 u_norm_L = un_L * normal;
        Vec2 u_L{W_L_q[1], W_L_q[2]};
        Vec2 u_tan_L = u_L - u_norm_L;
        Vec2 u_R = u_tan_L - u_norm_L;

        Vec4 W_R_q{W_L_q[0], u_R[0], u_R[1], W_L_q[3]};
        U_R_q4 = primitive_to_conserved(W_R_q, gamma_);
        break;
    }
    case BCTypeEuler::NO_SLIP_WALL: {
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
        // drift, present even in plain 4-variable laminar NS). The
        // mirrored construction makes the averaged flux equal rho*v_wall exactly (0 for
        // these BCs, which only prescribe tangential wall motion) regardless of v_L's actual
        // value, exactly mirroring SLIP_WALL's already-correct reflection principle above,
        // extended to both velocity components since no-slip constrains both, not just the
        // normal one.
        DynVec bc_full = bc.evaluate(x);
        double u_ghost = 2.0 * bc_full[1] - W_L_q[1];
        double v_ghost = 2.0 * bc_full[2] - W_L_q[2];
        Vec4 W_bc{W_L_q[0], u_ghost, v_ghost, W_L_q[3]};
        U_R_q4 = primitive_to_conserved(W_bc, gamma_);
        break;
    }
    case BCTypeEuler::OUTFLOW: {
        // Subsonic outflow: fix static pressure only (the one piece of information that
        // must come from outside for a well-posed subsonic exit), extrapolate density and
        // velocity from the interior.
        DynVec bc_full = bc.evaluate(x);
        double p_back = bc_full[3];
        Vec4 W_bc{W_L_q[0], W_L_q[1], W_L_q[2], p_back};
        U_R_q4 = primitive_to_conserved(W_bc, gamma_);
        break;
    }
    case BCTypeEuler::SUBSONIC_INFLOW_TOTAL: {
        // Prescribed p0, T0, flow direction; outgoing Riemann invariant from the interior
        // (conditions.hpp, Blazek Sec. 8.7). `normal` is the outward unit normal.
        U_R_q4 = primitive_to_conserved(
            subsonic_inflow_total_primitive(W_L_q, normal, bc.get_subsonic_inflow_total(), gamma_),
            gamma_);
        break;
    }
    case BCTypeEuler::FAR_FIELD_RIEMANN: {
        // Characteristic far field: normal Riemann invariants (conditions.hpp, Blazek Sec. 8.7);
        // data = free-stream PRIMITIVE {rho, u, v, p}; `normal` is the outward unit normal.
        const DynVec bc_full = bc.evaluate(x);
        U_R_q4 = primitive_to_conserved(
            far_field_riemann_primitive(
                W_L_q, normal, Vec4{bc_full[0], bc_full[1], bc_full[2], bc_full[3]}, gamma_),
            gamma_);
        break;
    }
    case BCTypeEuler::PERIODIC:
        throw std::runtime_error("PERIODIC BC encountered in boundary_face_residual - periodic "
                                 "boundaries should be treated as interior faces");
    default:
        throw std::runtime_error("Unsupported BC type for Euler equations");
    }
    return U_R_q4;
}

EulerWeakFormulation::WallConvectiveMomentumFlux
EulerWeakFormulation::compute_wall_convective_momentum_flux_diagnostic(
    const DView2& u_coeffs, const FaceData& face_data,
    const std::shared_ptr<BoundaryConditionEuler>& bc,
    const std::shared_ptr<DGSpace>& dg_space) const {
    if (!bc || bc->get_type() != BCTypeEuler::NO_SLIP_WALL) {
        return {};
    }
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView2& weights = face_data.weights;
    const DView2& phi = face_data.phi;
    const Vec2 normal = to_vec2(face_data.normal);
    const double hF = face_data.length(0, 0);
    const int n_quad = static_cast<int>(weights.extent(0));
    double shear = 0.0;
    double pressure = 0.0;
    double sum_weight = 0.0;
    for (int q = 0; q < n_quad; ++q) {
        DynVec U_L_q(4);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                U_L_q[v] += phi(q, i) * u_coeffs(i, v);
            }
        }
        const Vec4 U_R_q4 =
            boundary_ghost_state(U_L_q, row2(face_data.quad_points, q), normal, *bc);
        const DynVec U_R_q{U_R_q4[0], U_R_q4[1], U_R_q4[2], U_R_q4[3]};
        // Same numerical flux the residual applies (boundary_face_residual: R -= H phi).
        const DynVec H_q = rusanov_flux(U_L_q, U_R_q, normal);
        const double p_L =
            conserved_to_primitive(Vec4{U_L_q[0], U_L_q[1], U_L_q[2], U_L_q[3]}, gamma_)[3];
        const double p_R = conserved_to_primitive(U_R_q4, gamma_)[3];
        const double pressure_x = 0.5 * (p_L + p_R) * normal[0];
        const double w_q = weights(q, 0) * hF * 0.5;
        shear -= w_q * (H_q[1] - pressure_x);
        pressure -= w_q * pressure_x;
        sum_weight += w_q;
    }
    if (sum_weight <= 0.0) {
        return {};
    }
    return {shear / sum_weight, pressure / sum_weight};
}

DView2 EulerWeakFormulation::boundary_face_residual(int /*elem_id*/, const DView2& u_coeffs,
                                                    const FaceData& face_data,
                                                    std::shared_ptr<BoundaryConditionEuler> bc,
                                                    std::shared_ptr<DGSpace> dg_space) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(u_coeffs.extent(1));
    if (n_vars != 4) {
        throw std::invalid_argument("Euler residuals require exactly four conserved variables");
    }
    ensure_zeroed_scratch(scratch_.local().r_face_bc, n_basis, n_vars);
    DView2& R_face_bc = scratch_.local().r_face_bc;

    const DView2& weights = face_data.weights;
    const DView2& phi = face_data.phi;
    const Vec2 normal = to_vec2(face_data.normal);
    const double hF = face_data.length(0, 0);
    const DView2& quad_points = face_data.quad_points;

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

        // Determine the four-component ghost state from the boundary condition.
        DynVec U_R_q(4);
        const Vec4 U_R_q4 = boundary_ghost_state(U_L_q, row2(quad_points, q), normal, *bc);
        for (int v = 0; v < n_vars; ++v) {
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

void reserve_residual_scratch(const PerThreadScratch<ResidualScratch>& scratch, int n_basis,
                              int n_vars, int n_vol_quad) {
    scratch.for_each_slot([&](ResidualScratch& s) {
        reserve_view(s.r_vol, n_basis, n_vars);
        reserve_view(s.u_quad, n_vol_quad, n_vars);
        reserve_view(s.r_face_l, n_basis, n_vars);
        reserve_view(s.r_face_r, n_basis, n_vars);
        reserve_view(s.r_face_bc, n_basis, n_vars);
    });
}

void EulerWeakFormulation::reserve_thread_scratch(int n_basis, int n_vars, int n_vol_quad) const {
    reserve_residual_scratch(scratch_, n_basis, n_vars, n_vol_quad);
}

DView2 EulerWeakFormulation::viscous_volume_residual(int /*elem_id*/, const DView2& u_coeffs_elem,
                                                     const ElementData& /*elem_data*/,
                                                     std::shared_ptr<DGSpace> dg_space) const {
    return DView2("R", dg_space->get_basis()->get_n_basis(), get_n_vars());
}

std::tuple<DView2, DView2> EulerWeakFormulation::viscous_interior_face_residual(
    int /*elem_L*/, int /*elem_R*/, const DView2& u_coeffs_L, const DView2& u_coeffs_R,
    const FaceData& /*face_data_L*/, const FaceData& /*face_data_R*/,
    std::shared_ptr<DGSpace> dg_space, const IView1& /*permutation*/) const {
    int n_basis = dg_space->get_basis()->get_n_basis();
    int n_vars = static_cast<int>(u_coeffs_L.extent(1));
    return {DView2("R_L", n_basis, n_vars), DView2("R_R", n_basis, n_vars)};
}

DView2 EulerWeakFormulation::viscous_boundary_face_residual(
    int /*elem_id*/, const DView2& /*u_coeffs*/, const FaceData& /*face_data*/,
    std::shared_ptr<BoundaryConditionEuler> /*bc*/, std::shared_ptr<DGSpace> dg_space) const {
    return DView2("R", dg_space->get_basis()->get_n_basis(), get_n_vars());
}

}  // namespace dgfem
