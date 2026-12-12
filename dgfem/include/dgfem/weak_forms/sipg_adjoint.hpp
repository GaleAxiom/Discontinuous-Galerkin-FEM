/**
 * @file sipg_adjoint.hpp
 * @brief Shared G / G^T helpers for the symmetric interior penalty (SIPG) adjoint-consistency
 * term of a viscous system flux (Hartmann & Houston, J. Comput. Phys. 227 (2008) 9670-9685).
 *
 * A viscous flux that is linear in the gradient at a frozen state U is written
 * F_k(U, grad W) = sum_l G_kl(U) dW/dx_l, k = x, y. The SIPG face terms are
 *
 *   consistency   - < {F(U, grad U_h)} . n , [v] >
 *   adjoint       - theta < {G^T(U) grad v} : [U_h] >        (theta = 1 SIPG, 0 IIPG, -1 NIPG)
 *   penalty       + < sigma [U_h], [v] >
 *
 * with [W] = (W_L - W_R) (x) n_L. Because F is linear in its gradient argument, the adjoint
 * integrand for a test function phi_i e_v is
 *
 *   (G^T(U) grad phi_i : (J (x) n))_v = dphi_i/dx F_x(U, J (x) n)_v + dphi_i/dy F_y(U, J (x) n)_v,
 *
 * i.e. the ordinary viscous flux evaluated at the trace state with the "jump gradient" J (x) n.
 * No explicit G matrices are formed: every flux routine that already evaluates F(U, grad W) also
 * provides G(U) (J (x) n) through jump_gradient(), and add_adjoint_consistency_term() applies
 * G^T to the test gradient. Both the laminar Navier--Stokes form and the SST turbulent mean-flow
 * fluxes use these two functions.
 *
 * Residual sign convention of this code (M dU/dt = R, R_L += flux-average and penalty terms):
 * for an interior face, both sides receive
 *
 *   R_s(i, v) += theta * w * 1/2 * (G^T(U_s) grad phi_{s,i} : ((U_L - U_R) (x) n_L))_v,
 *
 * and on a boundary face with boundary state U_b,
 *
 *   R(i, v) += theta * w * (G^T(U_b) grad phi_i : ((U_L - U_b) (x) n))_v.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <vector>

namespace dgfem {

/** SIPG symmetry parameter theta: 1 = SIPG (adjoint consistent), 0 = IIPG, -1 = NIPG. */
inline constexpr double kSIPGSymmetry = 1.0;

/** Gradient-shaped jump J (x) n: entry v is J_v * n (so G(U) applied to it is F(U, J (x) n)). */
[[nodiscard]] inline std::vector<Vec2> jump_gradient(const DynVec& jump, const Vec2& normal) {
    std::vector<Vec2> result(static_cast<size_t>(jump.size()), Vec2{0.0, 0.0});
    for (int v = 0; v < static_cast<int>(jump.size()); ++v) {
        result[v] = jump[v] * normal;
    }
    return result;
}

/** jump_gradient written into a caller-owned (reused) buffer: same values, no allocation once
 *  the buffer has grown to jump.size(). */
template <typename GradVec>
inline void jump_gradient_into(const DynVec& jump, const Vec2& normal, GradVec& out) {
    out.assign(static_cast<size_t>(jump.size()), Vec2{0.0, 0.0});
    for (int v = 0; v < static_cast<int>(jump.size()); ++v) {
        out[v] = jump[v] * normal;
    }
}

/**
 * Adds scale * (dphi_i/dx flux_x[v] + dphi_i/dy flux_y[v]) to R(i, v) for every basis function i
 * and v in [var_begin, var_end). {flux_x, flux_y} must be G(U)(J (x) n), i.e. the viscous flux of
 * jump_gradient(J, n) at the trace state U; grad_phi is FaceData::dphi_dx_face at quadrature row q.
 */
inline void add_adjoint_consistency_term(const DView2& R, const DView2& grad_phi, int q,
                                         int n_basis, double scale, const DynVec& flux_x,
                                         const DynVec& flux_y, int var_begin, int var_end) {
    for (int i = 0; i < n_basis; ++i) {
        const Vec2 grad = row2(grad_phi, q * n_basis + i);
        for (int v = var_begin; v < var_end; ++v) {
            R(i, v) += scale * (grad[0] * flux_x[v] + grad[1] * flux_y[v]);
        }
    }
}

}  // namespace dgfem
