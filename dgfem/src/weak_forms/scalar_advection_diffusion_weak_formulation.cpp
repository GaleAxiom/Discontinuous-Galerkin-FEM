/**
 * @file scalar_advection_diffusion_weak_formulation.cpp
 * @brief Implementation of variable-coefficient scalar advection-diffusion SIPG.
 */

#include "dgfem/weak_forms/scalar_advection_diffusion_weak_formulation.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace dgfem {

ScalarAdvectionDiffusionWeakFormulation::ScalarAdvectionDiffusionWeakFormulation(
    VelocityField advection_velocity, DiffusionCoefficient diffusion_coefficient,
    double penalty_prefactor, ScalarDiffusionBoundaryType diffusion_boundary)
    : advection_velocity_(advection_velocity),
      diffusion_coefficient_(std::move(diffusion_coefficient)),
      penalty_prefactor_(penalty_prefactor), diffusion_boundary_(diffusion_boundary) {
    if (!diffusion_coefficient_) {
        throw std::invalid_argument("A scalar diffusion coefficient function is required");
    }
    if (penalty_prefactor_ <= 0.0) {
        throw std::invalid_argument("Scalar SIPG penalty prefactor must be positive");
    }
}

ScalarAdvectionDiffusionWeakFormulation::ScalarAdvectionDiffusionWeakFormulation(
    const Vec2& advection_velocity, DiffusionCoefficient diffusion_coefficient,
    double penalty_prefactor, ScalarDiffusionBoundaryType diffusion_boundary)
    : ScalarAdvectionDiffusionWeakFormulation(
          [advection_velocity](const Vec2&) { return advection_velocity; },
          std::move(diffusion_coefficient), penalty_prefactor, diffusion_boundary) {}

ScalarAdvectionDiffusionWeakFormulation::ScalarAdvectionDiffusionWeakFormulation(
    const Vec2& advection_velocity, double diffusion, double penalty_prefactor,
    ScalarDiffusionBoundaryType diffusion_boundary)
    : ScalarAdvectionDiffusionWeakFormulation(
          advection_velocity, [diffusion](const Vec2&) { return diffusion; }, penalty_prefactor,
          diffusion_boundary) {
    if (diffusion <= 0.0) {
        throw std::invalid_argument("Scalar diffusion coefficient must be positive");
    }
}

double ScalarAdvectionDiffusionWeakFormulation::evaluate_diffusion(const Vec2& x) const {
    double diffusion = diffusion_coefficient_(x);
    if (!is_finite_strict(diffusion) || diffusion <= 0.0) {
        throw std::invalid_argument("Scalar diffusion coefficient must be finite and positive");
    }
    return diffusion;
}

Vec2 ScalarAdvectionDiffusionWeakFormulation::evaluate_velocity(const Vec2& x) const {
    Vec2 velocity = advection_velocity_(x);
    if (!is_finite_strict(velocity[0]) || !is_finite_strict(velocity[1])) {
        throw std::invalid_argument("Scalar advection velocity must be finite");
    }
    return velocity;
}

double ScalarAdvectionDiffusionWeakFormulation::compute_penalty(double diffusion, double h_perp,
                                                                int p) const {
    if (!is_finite_strict(h_perp) || h_perp < kMeshSizeFloor) {
        h_perp = kMeshSizeFloor;
    }
    return penalty_prefactor_ * diffusion * (p + 1) * (p + 1) / h_perp;
}

DView2 ScalarAdvectionDiffusionWeakFormulation::compute_volume_integral(
    const ElementData& elem_data, std::shared_ptr<DGSpace> dg_space) const {
    const int n_basis = dg_space->get_basis()->get_n_basis();
    DView2 L_vol("scalar_advection_diffusion_volume", n_basis, n_basis);

    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const DView2& J_det = elem_data.J_det_vol;
    const DView2& dphi_dx = elem_data.dphi_dx_vol;
    const DView2& quad_points = elem_data.quad_points_vol;

    const int n_quad = weights.extent(0);
    for (int q = 0; q < n_quad; ++q) {
        const double weight = weights[q] * std::abs(J_det(q, 0));
        const Vec2 x = row2(quad_points, q);
        const double diffusion = evaluate_diffusion(x);
        const Vec2 velocity = evaluate_velocity(x);
        DView1 phi_q = row_of(phi, q);

        for (int i = 0; i < n_basis; ++i) {
            const Vec2 grad_phi_i = row2(dphi_dx, q * n_basis + i);
            for (int j = 0; j < n_basis; ++j) {
                const Vec2 grad_phi_j = row2(dphi_dx, q * n_basis + j);
                L_vol(i, j) += weight * (-phi_q[j] * dot(velocity, grad_phi_i) +
                                         diffusion * dot(grad_phi_i, grad_phi_j));
            }
        }
    }

    return L_vol;
}

DView1 ScalarAdvectionDiffusionWeakFormulation::compute_source_integral(
    int elem_id, std::function<double(const Vec2&)> source_func,
    std::shared_ptr<DGMesh> mesh) const {
    auto dg_space = mesh->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    DView1 source("scalar_source", n_basis);
    if (!source_func) {
        return source;
    }

    const auto& elem_data = mesh->get_element_data(elem_id);
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    const auto mapping = dg_space->get_mapping();
    const DView2 vertices = mesh->get_element_vertices(elem_id);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec2 xi = row2(dg_space->get_volume_quad()->points, q);
        const Vec2 x = mapping->map_to_physical(vertices, xi);
        const double weight = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        const double value = source_func(x);
        for (int i = 0; i < n_basis; ++i) {
            source[i] += weight * value * phi(q, i);
        }
    }
    return source;
}

std::tuple<DView2, DView2, DView2, DView2>
ScalarAdvectionDiffusionWeakFormulation::compute_interior_face_integral(
    int elem_L, int face_L, int elem_R, int face_R, std::shared_ptr<DGMesh> mesh,
    const IView1& permutation) const {
    auto dg_space = mesh->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();

    DView2 L_LL("scalar_L_LL", n_basis, n_basis);
    DView2 L_LR("scalar_L_LR", n_basis, n_basis);
    DView2 L_RL("scalar_L_RL", n_basis, n_basis);
    DView2 L_RR("scalar_L_RR", n_basis, n_basis);

    const auto& face_L_data = mesh->get_face_data(elem_L, face_L);
    const auto& face_R_data = mesh->get_face_data(elem_R, face_R);
    const Vec2 normal = to_vec2(face_L_data.normal);
    const double face_length = scalar_of(face_L_data.length);
    const double h_L = scalar_of(face_L_data.h_perp);
    const double h_R = scalar_of(face_R_data.h_perp);
    const int p = dg_space->get_order();

    const auto& phi_face = dg_space->get_face_basis_values();
    const DView1& weights = dg_space->get_face_quad()->weights;
    const DView2& phi_L = phi_face[face_L];
    const DView2& phi_R_raw = phi_face[face_R];
    const int n_face_quad = weights.extent(0);

    DView2 grad_L = face_L_data.dphi_dx_face;
    DView2 grad_R_raw = face_R_data.dphi_dx_face;
    DView2 phi_R("scalar_phi_R", n_face_quad, n_basis);
    DView2 grad_R("scalar_grad_R", n_face_quad * n_basis, 2);

    for (int q = 0; q < n_face_quad; ++q) {
        const int source_q = permutation.extent(0) > 0 ? permutation(q) : q;
        for (int b = 0; b < n_basis; ++b) {
            phi_R(q, b) = phi_R_raw(source_q, b);
            set_row2(grad_R, q * n_basis + b, row2(grad_R_raw, source_q * n_basis + b));
        }
    }

    for (int q = 0; q < n_face_quad; ++q) {
        const double weight = weights[q] * face_length * 0.5;
        const Vec2 x_L = row2(face_L_data.quad_points, q);
        const Vec2 x_R =
            row2(face_R_data.quad_points, permutation.extent(0) > 0 ? permutation(q) : q);
        const double beta_n = dot(0.5 * (evaluate_velocity(x_L) + evaluate_velocity(x_R)), normal);
        const double k_L = evaluate_diffusion(x_L);
        const double k_R = evaluate_diffusion(x_R);
        const double penalty = std::max(compute_penalty(k_L, h_L, p), compute_penalty(k_R, h_R, p));

        DView1 v_L = row_of(phi_L, q);
        DView1 v_R = row_of(phi_R, q);
        DView1 diffusive_L("scalar_diffusive_L", n_basis);
        DView1 diffusive_R("scalar_diffusive_R", n_basis);
        for (int i = 0; i < n_basis; ++i) {
            diffusive_L(i) = k_L * dot(row2(grad_L, q * n_basis + i), normal);
            diffusive_R(i) = k_R * dot(row2(grad_R, q * n_basis + i), normal);
        }

        // Symmetric interior penalty diffusion, with the same outward normal convention as the
        // existing Laplace weak form.  The maximum coefficient-to-height ratio is a conservative
        // coercivity bound when diffusion or element aspect ratio changes sharply.
        outer_add(L_LL, -0.5 * weight, v_L, diffusive_L);
        outer_add(L_LL, -0.5 * weight, diffusive_L, v_L);
        outer_add(L_LL, penalty * weight, v_L, v_L);

        outer_add(L_LR, -0.5 * weight, v_L, diffusive_R);
        outer_add(L_LR, 0.5 * weight, diffusive_L, v_R);
        outer_add(L_LR, -penalty * weight, v_L, v_R);

        outer_add(L_RL, 0.5 * weight, v_R, diffusive_L);
        outer_add(L_RL, -0.5 * weight, diffusive_R, v_L);
        outer_add(L_RL, -penalty * weight, v_R, v_L);

        outer_add(L_RR, 0.5 * weight, v_R, diffusive_R);
        outer_add(L_RR, 0.5 * weight, diffusive_R, v_R);
        outer_add(L_RR, penalty * weight, v_R, v_R);

        // Conservative upwind advection: the volume term is -grad(v).beta*u and this face term
        // supplies the numerical flux beta.n*u_star.
        if (beta_n >= 0.0) {
            outer_add(L_LL, weight * beta_n, v_L, v_L);
            outer_add(L_RL, -weight * beta_n, v_R, v_L);
        } else {
            outer_add(L_LR, weight * beta_n, v_L, v_R);
            outer_add(L_RR, -weight * beta_n, v_R, v_R);
        }
    }

    return {L_LL, L_LR, L_RL, L_RR};
}

std::tuple<DView2, DView1> ScalarAdvectionDiffusionWeakFormulation::compute_boundary_face_integral(
    int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
    std::function<double(const Vec2&)> bc_func) const {
    return compute_boundary_face_integral_impl(elem_id, face_id, std::move(mesh),
                                               diffusion_boundary_, 0.0, bc_func, bc_func);
}

std::tuple<DView2, DView1>
ScalarAdvectionDiffusionWeakFormulation::compute_boundary_face_integral_with_bc(
    int elem_id, int face_id, std::shared_ptr<DGMesh> mesh, std::shared_ptr<BoundaryCondition> bc,
    std::function<double(const Vec2&)> bc_func) const {
    ScalarDiffusionBoundaryType boundary = diffusion_boundary_;
    double robin_alpha = 0.0;
    std::function<double(const Vec2&)> diffusion_bc = bc_func;
    if (bc) {
        diffusion_bc = [bc](const Vec2& x) { return bc->evaluate(x); };
        if (bc->get_type() == BCType::DIRICHLET) {
            boundary = ScalarDiffusionBoundaryType::DIRICHLET;
        } else if (bc->get_type() == BCType::NEUMANN) {
            boundary = ScalarDiffusionBoundaryType::NEUMANN;
        } else if (bc->get_type() == BCType::ROBIN) {
            boundary = ScalarDiffusionBoundaryType::ROBIN;
            robin_alpha = bc->get_robin_alpha();
        }
    }

    // A scalar mesh BC supplies the diffusive datum.  An explicit callback remains available for
    // a separate advective inflow value; non-Dirichlet mesh BCs default to homogeneous inflow.
    std::function<double(const Vec2&)> advection_bc = bc_func;
    if (!advection_bc && bc && boundary != ScalarDiffusionBoundaryType::DIRICHLET) {
        advection_bc = [](const Vec2&) { return 0.0; };
    }
    if (!advection_bc) {
        advection_bc = diffusion_bc;
    }
    return compute_boundary_face_integral_impl(elem_id, face_id, std::move(mesh), boundary,
                                               robin_alpha, std::move(diffusion_bc),
                                               std::move(advection_bc));
}

std::tuple<DView2, DView1>
ScalarAdvectionDiffusionWeakFormulation::compute_boundary_face_integral_impl(
    int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
    ScalarDiffusionBoundaryType diffusion_boundary, double robin_alpha,
    std::function<double(const Vec2&)> diffusion_bc,
    std::function<double(const Vec2&)> advection_bc) const {
    auto dg_space = mesh->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    DView2 L_bc("scalar_boundary_matrix", n_basis, n_basis);
    DView1 F_bc("scalar_boundary_rhs", n_basis);

    const auto& face_data = mesh->get_face_data(elem_id, face_id);
    const Vec2 normal = to_vec2(face_data.normal);
    const double face_length = scalar_of(face_data.length);
    const double h_perp = scalar_of(face_data.h_perp);
    const int p = dg_space->get_order();
    const auto& phi = dg_space->get_face_basis_values()[face_id];
    const DView1& weights = dg_space->get_face_quad()->weights;
    const int n_face_quad = weights.extent(0);

    const DView2& grad_phi = face_data.dphi_dx_face;

    for (int q = 0; q < n_face_quad; ++q) {
        const double weight = weights[q] * face_length * 0.5;
        const Vec2 x = row2(face_data.quad_points, q);
        const double diffusion = evaluate_diffusion(x);
        const double penalty = compute_penalty(diffusion, h_perp, p);
        const double beta_n = dot(evaluate_velocity(x), normal);
        const double diffusion_value = diffusion_bc ? diffusion_bc(x) : 0.0;
        const double advection_value = advection_bc ? advection_bc(x) : 0.0;
        DView1 v = row_of(phi, q);
        DView1 diffusive("scalar_boundary_diffusive", n_basis);
        for (int i = 0; i < n_basis; ++i) {
            diffusive(i) = diffusion * dot(row2(grad_phi, q * n_basis + i), normal);
        }

        if (diffusion_boundary == ScalarDiffusionBoundaryType::DIRICHLET) {
            outer_add(L_bc, -weight, v, diffusive);
            outer_add(L_bc, -weight, diffusive, v);
            outer_add(L_bc, penalty * weight, v, v);
            for (int i = 0; i < n_basis; ++i) {
                F_bc[i] +=
                    weight * (penalty * diffusion_value * v[i] - diffusion_value * diffusive(i));
            }
        } else if (diffusion_boundary == ScalarDiffusionBoundaryType::NEUMANN) {
            for (int i = 0; i < n_basis; ++i) {
                F_bc[i] += weight * diffusion_value * v[i];
            }
        } else {
            outer_add(L_bc, robin_alpha * weight, v, v);
            for (int i = 0; i < n_basis; ++i) {
                F_bc[i] += weight * diffusion_value * v[i];
            }
        }

        // The volume term is -(u beta, grad v), so the boundary flux enters the LHS as
        // +<beta.n u_hat, v>. Outflow: u_hat = u stays on the LHS. Inflow: u_hat = g is data and
        // moves to the RHS with the opposite sign, -<beta.n g, v> (a positive contribution,
        // since beta.n < 0 there).
        if (beta_n >= 0.0) {
            outer_add(L_bc, weight * beta_n, v, v);
        } else {
            for (int i = 0; i < n_basis; ++i) {
                F_bc[i] -= weight * beta_n * advection_value * v[i];
            }
        }
    }

    return {L_bc, F_bc};
}

}  // namespace dgfem
