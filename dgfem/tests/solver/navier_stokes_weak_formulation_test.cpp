#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/weak_forms/weak_form.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <iostream>
#include <limits>
#include <stdexcept>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;
using namespace testing;

namespace {

Vec4 make_uniform_conserved(double rho, double u, double v, double p, double gamma) {
    Vec4 primitive{rho, u, v, p};
    return primitive_to_conserved(primitive, gamma);
}

// phi0_value is the order-1 triangle basis's mode-0 (constant) value: 1.0 for
// MonomialBasisTriangle (phi_0 == 1, the default here so existing call sites are unaffected),
// 2.0 for DubinerBasis (phi_0 == 2, see dgfem/src/basis/dubiner.cpp -- confirmed by direct
// evaluation, also noted in HANDOFF.md). Dividing by it is what makes coeffs(0, v) alone
// reproduce a spatially-constant field regardless of which basis is active.
DView2 make_constant_coeffs(int n_basis, const Vec4& conserved_state, double phi0_value = 1.0) {
    DView2 coeffs("coeffs", n_basis, 4);
    for (int v = 0; v < 4; ++v) {
        coeffs(0, v) = conserved_state[v] / phi0_value;
    }
    return coeffs;
}

std::shared_ptr<BoundaryConditionEuler> make_far_field_bc(const Vec4& primitive_state) {
    return std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive_state);
}

std::shared_ptr<BoundaryConditionEuler> make_no_slip_bc(double rho, double p) {
    Vec4 primitive{rho, 0.0, 0.0, p};
    return std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, primitive);
}

void set_all_boundaries(std::shared_ptr<DGMesh> mesh,
                        const std::shared_ptr<BoundaryConditionEuler>& bc) {
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, bc);
    }
}

struct ShearFlowSetup {
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<DGSpace> space;
    std::vector<DView2> u_coeffs;
};

struct AnalyticViscousFlux {
    double gamma;
    double mu;
    double prandtl;

    std::pair<Vec4, Vec4> operator()(const Vec4& U, const GradU4& grad_U) const {
        constexpr double gas_constant = 1.0;
        double rho = U[0];
        double rho_safe = std::max(rho, 1e-12);

        Vec4 W = conserved_to_primitive(U, gamma);
        double rho_p = W[0];
        double u = W[1];
        double v = W[2];
        double p = W[3];

        Vec2 grad_rho = grad_U[0];
        Vec2 grad_rhou = grad_U[1];
        Vec2 grad_rhov = grad_U[2];
        Vec2 grad_E = grad_U[3];

        double rho_inv = 1.0 / rho_safe;
        Vec2 grad_u = (grad_rhou - u * grad_rho) * rho_inv;
        Vec2 grad_v = (grad_rhov - v * grad_rho) * rho_inv;

        double kinetic_sq = u * u + v * v;
        Vec2 grad_velocity_norm = 2.0 * u * grad_u + 2.0 * v * grad_v;
        (void)grad_velocity_norm;  // Not used explicitly
        Vec2 momentum_term = rho_p * (u * grad_u + v * grad_v);
        Vec2 grad_p = (gamma - 1.0) * (grad_E - 0.5 * kinetic_sq * grad_rho - momentum_term);

        double rho_sq = std::max(rho_p * rho_p, 1e-24);
        double temperature = p / (rho_p * gas_constant);
        (void)temperature;  // Only kept for completeness
        Vec2 grad_T = (rho_p * grad_p - p * grad_rho) * (1.0 / (rho_sq * gas_constant));

        double divergence = grad_u[0] + grad_v[1];
        double lambda = -2.0 * mu / 3.0;

        double tau_xx = 2.0 * mu * grad_u[0] + lambda * divergence;
        double tau_yy = 2.0 * mu * grad_v[1] + lambda * divergence;
        double tau_xy = mu * (grad_u[1] + grad_v[0]);

        double kappa = mu * gamma / (prandtl * (gamma - 1.0));
        double q_x = -kappa * grad_T[0];
        double q_y = -kappa * grad_T[1];

        Vec4 Fv{0.0, 0.0, 0.0, 0.0};
        Vec4 Gv{0.0, 0.0, 0.0, 0.0};

        Fv[1] = tau_xx;
        Fv[2] = tau_xy;
        // The physical viscous energy flux is tau.u - q (Fourier's law's minus sign is already
        // in q_x/q_y above; the flux vector needs a second minus sign) -- matching the fix in
        // NavierStokesWeakFormulation::compute_viscous_fluxes (a "+q_x" here silently mirrored
        // that implementation's own backwards-heat-conduction bug rather than independently
        // verifying it, since this struct is otherwise a from-scratch reimplementation).
        Fv[3] = u * tau_xx + v * tau_xy - q_x;

        Gv[1] = tau_xy;
        Gv[2] = tau_yy;
        Gv[3] = u * tau_xy + v * tau_yy - q_y;

        return {Fv, Gv};
    }
};

// basis_kind: "monomial" (default) or "dubiner" -- selects both which basis the space uses
// and the matching hardcoded nodal-values-to-modal-coefficients formula in solve_coeffs below.
ShearFlowSetup make_shear_flow_setup(double gamma, std::string_view basis_kind = "monomial") {
    ShearFlowSetup setup;
    setup.mesh = create_test_mesh();
    setup.space = std::make_shared<DGSpace>(setup.mesh->get_element_type(), 1, basis_kind);
    setup.mesh->initialize_dg_space(setup.space, 4);

    int n_basis = setup.space->get_basis()->get_n_basis();
    if (n_basis != 3) {
        throw std::runtime_error("Shear flow helper assumes P1 triangle basis");
    }

    setup.u_coeffs.reserve(setup.mesh->get_n_elements());
    for (int e = 0; e < setup.mesh->get_n_elements(); ++e) {
        setup.u_coeffs.push_back(DView2("u_coeffs", n_basis, 4));
    }

    bool use_dubiner = (basis_kind == "dubiner");
    auto solve_coeffs = [&](std::function<double(const Vec2&)> func, int elem_id) {
        std::array<double, 3> values{};
        for (int v = 0; v < 3; ++v) {
            int global_vertex = setup.mesh->get_elements()(elem_id, v);
            Vec2 x = row2(setup.mesh->get_vertices(), global_vertex);
            values[v] = func(x);
        }
        DView1 coeffs("coeffs", n_basis);
        if (use_dubiner) {
            // Order-1 DubinerBasis closed form (see dgfem/src/basis/dubiner.cpp, and the
            // derivation in AdvectionWeakFormulationTest.MassIntegralDubinerBasis in
            // weak_form_test.cpp): phi_0=2, phi_1=sqrt(6)*(4*xi+2*eta-2),
            // phi_2=2*sqrt(2)*(3*eta-1). Evaluating at the reference triangle's three vertices
            // (0,0),(1,0),(0,1) -- which correspond to values[0],values[1],values[2]
            // respectively, per get_elements()'s local vertex ordering -- and inverting the
            // resulting 3x3 linear system by hand gives this closed-form map from nodal values
            // to modal coefficients (verified by direct numerical evaluation against
            // DubinerBasis before use).
            double s6 = std::sqrt(6.0);
            double s2 = std::sqrt(2.0);
            coeffs[0] = (values[0] + values[1] + values[2]) / 6.0;
            coeffs[1] = (values[1] - values[0]) / (4.0 * s6);
            coeffs[2] = (2.0 * values[2] - values[0] - values[1]) / (12.0 * s2);
        } else {
            // Order-1 MonomialBasisTriangle: phi = {1, eta, xi}, so coefficients are just the
            // nodal values directly (Lagrange-like combination for this specific basis).
            coeffs[0] = values[0];
            coeffs[1] = values[2] - values[0];
            coeffs[2] = values[1] - values[0];
        }
        return coeffs;
    };

    auto rho_func = [](const Vec2&) { return 1.0; };
    auto rho_u_func = [](const Vec2& x) { return x[1]; };
    auto rho_v_func = [](const Vec2&) { return 0.0; };
    auto energy_func = [gamma](const Vec2& x) {
        double u = x[1];
        double v = 0.0;
        double rho = 1.0;
        double p = 1.0;
        double internal = p / (gamma - 1.0);
        double kinetic = 0.5 * rho * (u * u + v * v);
        return internal + kinetic;
    };

    for (int elem = 0; elem < setup.mesh->get_n_elements(); ++elem) {
        DView1 coeff_rho = solve_coeffs(rho_func, elem);
        DView1 coeff_rho_u = solve_coeffs(rho_u_func, elem);
        DView1 coeff_rho_v = solve_coeffs(rho_v_func, elem);
        DView1 coeff_E = solve_coeffs(energy_func, elem);
        for (int i = 0; i < n_basis; ++i) {
            setup.u_coeffs[elem](i, 0) = coeff_rho[i];
            setup.u_coeffs[elem](i, 1) = coeff_rho_u[i];
            setup.u_coeffs[elem](i, 2) = coeff_rho_v[i];
            setup.u_coeffs[elem](i, 3) = coeff_E[i];
        }
    }

    return setup;
}

}  // namespace

TEST(NavierStokesWeakFormulationTest, Construction) {
    EXPECT_NO_THROW(NavierStokesWeakFormulation weak_form(1.4, 1.0e-3, 0.72, 5.0));
}

TEST(NavierStokesWeakFormulationTest, RejectsNonPositiveViscosity) {
    EXPECT_THROW(NavierStokesWeakFormulation(1.4, 0.0, 0.72, 5.0), std::invalid_argument);
    EXPECT_THROW(NavierStokesWeakFormulation(1.4, -1.0e-3, 0.72, 5.0), std::invalid_argument);
}

TEST(NavierStokesWeakFormulationTest, RejectsNonPositivePrandtl) {
    EXPECT_THROW(NavierStokesWeakFormulation(1.4, 1.0e-3, 0.0, 5.0), std::invalid_argument);
    EXPECT_THROW(NavierStokesWeakFormulation(1.4, 1.0e-3, -0.72, 5.0), std::invalid_argument);
}

TEST(NavierStokesWeakFormulationTest, RejectsNonPositivePenaltyPrefactor) {
    EXPECT_THROW(NavierStokesWeakFormulation(1.4, 1.0e-3, 0.72, 0.0), std::invalid_argument);
    EXPECT_THROW(NavierStokesWeakFormulation(1.4, 1.0e-3, 0.72, -5.0), std::invalid_argument);
}

TEST(NavierStokesWeakFormulationTest, PenaltyParameterScaling) {
    const double gamma = 1.4;
    const double mu = 1.0e-2;
    const double sigma0 = 7.5;
    NavierStokesWeakFormulation weak_form(gamma, mu, 0.72, sigma0);

    int p = 2;
    double h = 0.125;
    double expected = sigma0 * mu * (p + 1) * (p + 1) / h;
    EXPECT_DOUBLE_EQ(weak_form.compute_penalty_parameter(p, h), expected);

    // Degenerate h should clamp and scale like (p+1)^2
    double tiny_h = 1e-14;
    double expected_tiny = sigma0 * mu * (p + 1) * (p + 1) / 1e-12;
    EXPECT_DOUBLE_EQ(weak_form.compute_penalty_parameter(p, tiny_h), expected_tiny);
}

TEST(NavierStokesWeakFormulationTest, UniformFlowHasZeroResidual) {
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    // Explicit "monomial" override: make_constant_coeffs's default phi0_value=1.0 matches
    // MonomialBasisTriangle specifically (phi_0 == 1), independent of whichever basis
    // DGSpace::create_basis picks by default for triangles.
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_primitive{1.0, 0.5, 0.0, 1.0};
    Vec4 uniform_conserved = primitive_to_conserved(uniform_primitive, gamma);

    auto far_field_bc = make_far_field_bc(uniform_primitive);
    set_all_boundaries(mesh, far_field_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0);
    int n_elements = mesh->get_n_elements();
    int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> u_coeffs(n_elements);
    for (int elem = 0; elem < n_elements; ++elem) {
        u_coeffs[elem] = make_constant_coeffs(n_basis, uniform_conserved);
    }

    for (int elem = 0; elem < n_elements; ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        DView2 R_vol = weak_form->viscous_volume_residual(elem, u_coeffs[elem], elem_data, space);
        for (int i = 0; i < static_cast<int>(R_vol.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(R_vol.extent(1)); ++j) {
                EXPECT_NEAR(R_vol(i, j), 0.0, 1e-12);
            }
        }
    }

    // Interior faces
    for (const auto& face : mesh->get_interior_faces()) {
        const auto& face_data_L = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& face_data_R = mesh->get_element_face_data(face.elem_R, face.face_R);
        auto [R_L, R_R] = weak_form->viscous_interior_face_residual(
            face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R], face_data_L,
            face_data_R, space, face.permutation);
        for (int i = 0; i < static_cast<int>(R_L.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(R_L.extent(1)); ++j) {
                EXPECT_NEAR(R_L(i, j), 0.0, 1e-12);
                EXPECT_NEAR(R_R(i, j), 0.0, 1e-12);
            }
        }
    }

    // Boundary faces
    for (const auto& face : mesh->get_boundary_face_data()) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        auto R_bc = weak_form->viscous_boundary_face_residual(face.elem_L, u_coeffs[face.elem_L],
                                                              face_data, face.bc_euler, space);
        for (int i = 0; i < static_cast<int>(R_bc.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(R_bc.extent(1)); ++j) {
                EXPECT_NEAR(R_bc(i, j), 0.0, 1e-12);
            }
        }
    }
}

TEST(NavierStokesWeakFormulationTest, UniformFlowHasZeroResidualDubinerBasis) {
    // Same as UniformFlowHasZeroResidual above, but forcing the orthogonal DubinerBasis
    // instead of MonomialBasisTriangle, so both bases get real coverage of this physical
    // invariant (uniform flow produces zero viscous residual everywhere, regardless of basis).
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "dubiner");
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_primitive{1.0, 0.5, 0.0, 1.0};
    Vec4 uniform_conserved = primitive_to_conserved(uniform_primitive, gamma);

    auto far_field_bc = make_far_field_bc(uniform_primitive);
    set_all_boundaries(mesh, far_field_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0);
    int n_elements = mesh->get_n_elements();
    int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> u_coeffs(n_elements);
    for (int elem = 0; elem < n_elements; ++elem) {
        // phi0_value=2.0: DubinerBasis's mode-0 constant value (see make_constant_coeffs above).
        u_coeffs[elem] = make_constant_coeffs(n_basis, uniform_conserved, 2.0);
    }

    for (int elem = 0; elem < n_elements; ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        DView2 R_vol = weak_form->viscous_volume_residual(elem, u_coeffs[elem], elem_data, space);
        for (int i = 0; i < static_cast<int>(R_vol.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(R_vol.extent(1)); ++j) {
                EXPECT_NEAR(R_vol(i, j), 0.0, 1e-10);
            }
        }
    }

    for (const auto& face : mesh->get_interior_faces()) {
        const auto& face_data_L = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& face_data_R = mesh->get_element_face_data(face.elem_R, face.face_R);
        auto [R_L, R_R] = weak_form->viscous_interior_face_residual(
            face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R], face_data_L,
            face_data_R, space, face.permutation);
        for (int i = 0; i < static_cast<int>(R_L.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(R_L.extent(1)); ++j) {
                EXPECT_NEAR(R_L(i, j), 0.0, 1e-10);
                EXPECT_NEAR(R_R(i, j), 0.0, 1e-10);
            }
        }
    }

    for (const auto& face : mesh->get_boundary_face_data()) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        auto R_bc = weak_form->viscous_boundary_face_residual(face.elem_L, u_coeffs[face.elem_L],
                                                              face_data, face.bc_euler, space);
        for (int i = 0; i < static_cast<int>(R_bc.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(R_bc.extent(1)); ++j) {
                EXPECT_NEAR(R_bc(i, j), 0.0, 1e-10);
            }
        }
    }
}

TEST(NavierStokesWeakFormulationTest, ShearFlowVolumeResidualMatchesAnalytic) {
    const double gamma = 1.4;
    const double mu = 5.0e-2;
    const double prandtl = 0.72;
    auto setup = make_shear_flow_setup(gamma);
    auto mesh = setup.mesh;
    auto space = setup.space;
    const auto& u_coeffs = setup.u_coeffs;

    auto mapping = space->get_mapping();
    const auto& vol_quad = space->get_volume_quad();
    int n_quad = vol_quad->size();
    int n_basis = space->get_basis()->get_n_basis();

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, 5.0);
    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        DView2 computed =
            weak_form->viscous_volume_residual(elem, u_coeffs[elem], elem_data, space);

        DView2 expected("expected", n_basis, 4);
        const DView2& J_det = elem_data.J_det_vol;
        const DView2& dphi_dx = elem_data.dphi_dx_vol;
        Vec2 grad_rhou{0.0, 0.0};
        Vec2 grad_E{0.0, 0.0};
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_const = row2(dphi_dx, i);
            grad_rhou = grad_rhou + u_coeffs[elem](i, 1) * grad_phi_const;
            grad_E = grad_E + u_coeffs[elem](i, 3) * grad_phi_const;
        }
        DView2 vertices = mesh->get_element_vertices(elem);
        double grad_u_y = grad_rhou[1];
        double grad_E_y = grad_E[1];
        double kappa = mu * gamma / (prandtl * (gamma - 1.0));

        for (int q = 0; q < n_quad; ++q) {
            double w_q = vol_quad->weights[q] * std::abs(J_det(q, 0));
            Vec2 xi = row2(vol_quad->points, q);
            Vec2 x = mapping->map_to_physical(vertices, xi);
            double y = x[1];
            for (int i = 0; i < n_basis; ++i) {
                Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
                expected(i, 1) -= w_q * mu * grad_phi[1];
                expected(i, 2) -= w_q * mu * grad_phi[0];
                double grad_p_y = (gamma - 1.0) * (grad_E_y - y * grad_u_y);
                double q_y = -kappa * grad_p_y;
                double Gv_energy = mu * y - q_y;  // tau.u - q, see AnalyticViscousFlux's fix
                expected(i, 3) -= w_q * Gv_energy * grad_phi[1];
            }
        }

        for (int i = 0; i < n_basis; ++i) {
            EXPECT_NEAR(computed(i, 1), expected(i, 1), 1e-10);
            EXPECT_NEAR(computed(i, 2), expected(i, 2), 1e-10);
            EXPECT_NEAR(computed(i, 0), 0.0, 1e-12);
            EXPECT_NEAR(computed(i, 3), expected(i, 3), 1e-10);
        }
    }
}

TEST(NavierStokesWeakFormulationTest, ShearFlowVolumeResidualMatchesAnalyticDubinerBasis) {
    // Same as ShearFlowVolumeResidualMatchesAnalytic above, but with make_shear_flow_setup
    // building its modal coefficients via the DubinerBasis-specific hardcoded formula (see
    // solve_coeffs in make_shear_flow_setup) instead of MonomialBasisTriangle's. The
    // residual-matching logic itself is already basis-agnostic (it reads gradients/values out
    // of elem_data, which reflect whichever basis actually produced them) -- the only thing
    // that needed a basis-specific fix was correctly reconstructing the intended shear-flow
    // field from nodal values into modal coefficients in the first place.
    const double gamma = 1.4;
    const double mu = 5.0e-2;
    const double prandtl = 0.72;
    auto setup = make_shear_flow_setup(gamma, "dubiner");
    auto mesh = setup.mesh;
    auto space = setup.space;
    const auto& u_coeffs = setup.u_coeffs;

    auto mapping = space->get_mapping();
    const auto& vol_quad = space->get_volume_quad();
    int n_quad = vol_quad->size();
    int n_basis = space->get_basis()->get_n_basis();

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, 5.0);
    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        DView2 computed =
            weak_form->viscous_volume_residual(elem, u_coeffs[elem], elem_data, space);

        DView2 expected("expected", n_basis, 4);
        const DView2& J_det = elem_data.J_det_vol;
        const DView2& dphi_dx = elem_data.dphi_dx_vol;
        Vec2 grad_rhou{0.0, 0.0};
        Vec2 grad_E{0.0, 0.0};
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_const = row2(dphi_dx, i);
            grad_rhou = grad_rhou + u_coeffs[elem](i, 1) * grad_phi_const;
            grad_E = grad_E + u_coeffs[elem](i, 3) * grad_phi_const;
        }
        DView2 vertices = mesh->get_element_vertices(elem);
        double grad_u_y = grad_rhou[1];
        double grad_E_y = grad_E[1];
        double kappa = mu * gamma / (prandtl * (gamma - 1.0));

        for (int q = 0; q < n_quad; ++q) {
            double w_q = vol_quad->weights[q] * std::abs(J_det(q, 0));
            Vec2 xi = row2(vol_quad->points, q);
            Vec2 x = mapping->map_to_physical(vertices, xi);
            double y = x[1];
            for (int i = 0; i < n_basis; ++i) {
                Vec2 grad_phi = row2(dphi_dx, q * n_basis + i);
                expected(i, 1) -= w_q * mu * grad_phi[1];
                expected(i, 2) -= w_q * mu * grad_phi[0];
                double grad_p_y = (gamma - 1.0) * (grad_E_y - y * grad_u_y);
                double q_y = -kappa * grad_p_y;
                double Gv_energy = mu * y - q_y;  // tau.u - q, see AnalyticViscousFlux's fix
                expected(i, 3) -= w_q * Gv_energy * grad_phi[1];
            }
        }

        for (int i = 0; i < n_basis; ++i) {
            EXPECT_NEAR(computed(i, 1), expected(i, 1), 1e-10);
            EXPECT_NEAR(computed(i, 2), expected(i, 2), 1e-10);
            EXPECT_NEAR(computed(i, 0), 0.0, 1e-12);
            EXPECT_NEAR(computed(i, 3), expected(i, 3), 1e-10);
        }
    }
}

TEST(NavierStokesWeakFormulationTest, ShearFlowInteriorFaceResidualMatchesAnalytic) {
    const double gamma = 1.4;
    const double mu = 5.0e-2;
    const double prandtl = 0.72;
    auto setup = make_shear_flow_setup(gamma);
    auto mesh = setup.mesh;
    auto space = setup.space;
    const auto& u_coeffs = setup.u_coeffs;
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, 5.0);
    const auto& interior_faces = mesh->get_interior_faces();
    ASSERT_FALSE(interior_faces.empty());

    const auto& face = interior_faces.front();
    const auto& face_data_L = mesh->get_element_face_data(face.elem_L, face.face_L);
    const auto& face_data_R = mesh->get_element_face_data(face.elem_R, face.face_R);

    auto [computed_L, computed_R] = weak_form->viscous_interior_face_residual(
        face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R], face_data_L,
        face_data_R, space, face.permutation);

    DView2 expected_L("expected_L", computed_L.extent(0), computed_L.extent(1));
    DView2 expected_R("expected_R", computed_R.extent(0), computed_R.extent(1));
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const DView2& grad_phi_L = face_data_L.dphi_dx_face;
    const DView2& grad_phi_R = face_data_R.dphi_dx_face;
    const DView2& weights = face_data_L.weights;
    Vec2 normal = to_vec2(face_data_L.normal);
    double face_length = face_data_L.length(0, 0);
    int n_quad = static_cast<int>(weights.extent(0));
    int n_basis_face = static_cast<int>(phi_L.extent(1));
    int n_basis = space->get_basis()->get_n_basis();
    ASSERT_EQ(n_basis_face, n_basis);

    AnalyticViscousFlux flux{gamma, mu, prandtl};

    for (int q = 0; q < n_quad; ++q) {
        double w_q = weights(q, 0) * face_length * 0.5;
        int qR = face.permutation.size() > 0 ? face.permutation[q] : q;

        Vec4 U_L_q{0.0, 0.0, 0.0, 0.0};
        Vec4 U_R_q{0.0, 0.0, 0.0, 0.0};
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                U_L_q[v] += phi_L(q, i) * u_coeffs[face.elem_L](i, v);
                U_R_q[v] += phi_R(qR, i) * u_coeffs[face.elem_R](i, v);
            }
        }

        GradU4 grad_UL{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}};
        GradU4 grad_UR{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}};
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i_L = row2(grad_phi_L, q * n_basis + i);
            Vec2 grad_phi_i_R = row2(grad_phi_R, qR * n_basis + i);
            for (int v = 0; v < 4; ++v) {
                grad_UL[v][0] += u_coeffs[face.elem_L](i, v) * grad_phi_i_L[0];
                grad_UL[v][1] += u_coeffs[face.elem_L](i, v) * grad_phi_i_L[1];
                grad_UR[v][0] += u_coeffs[face.elem_R](i, v) * grad_phi_i_R[0];
                grad_UR[v][1] += u_coeffs[face.elem_R](i, v) * grad_phi_i_R[1];
            }
        }

        auto [Fv_L, Gv_L] = flux(U_L_q, grad_UL);
        auto [Fv_R, Gv_R] = flux(U_R_q, grad_UR);

        // True average (both sides dotted with L's normal), matching the corrected
        // NavierStokesWeakFormulation::viscous_interior_face_residual convention -- the previous
        // Fv_R*(-normal) computed the jump, not the average, and vanished on this smooth field.
        Vec4 flux_avg = 0.5 * ((Fv_L + Fv_R) * normal[0] + (Gv_L + Gv_R) * normal[1]);
        Vec4 Fn = flux_avg;

        for (int i = 0; i < n_basis_face; ++i) {
            for (int v = 0; v < 4; ++v) {
                expected_L(i, v) += w_q * phi_L(q, i) * Fn[v];
                expected_R(i, v) -= w_q * phi_R(qR, i) * Fn[v];
            }
        }
    }

    for (int i = 0; i < static_cast<int>(computed_L.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(computed_L.extent(1)); ++j) {
            EXPECT_NEAR(computed_L(i, j), expected_L(i, j), 1e-10);
            EXPECT_NEAR(computed_R(i, j), expected_R(i, j), 1e-10);
        }
    }
}

TEST(NavierStokesWeakFormulationTest, ShearFlowInteriorFaceResidualMatchesAnalyticDubinerBasis) {
    // Same as ShearFlowInteriorFaceResidualMatchesAnalytic above, but with make_shear_flow_setup
    // using the DubinerBasis-specific hardcoded coefficient formula -- see the comment on
    // ShearFlowVolumeResidualMatchesAnalyticDubinerBasis above for why this is sufficient.
    const double gamma = 1.4;
    const double mu = 5.0e-2;
    const double prandtl = 0.72;
    auto setup = make_shear_flow_setup(gamma, "dubiner");
    auto mesh = setup.mesh;
    auto space = setup.space;
    const auto& u_coeffs = setup.u_coeffs;
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, 5.0);
    const auto& interior_faces = mesh->get_interior_faces();
    ASSERT_FALSE(interior_faces.empty());

    const auto& face = interior_faces.front();
    const auto& face_data_L = mesh->get_element_face_data(face.elem_L, face.face_L);
    const auto& face_data_R = mesh->get_element_face_data(face.elem_R, face.face_R);

    auto [computed_L, computed_R] = weak_form->viscous_interior_face_residual(
        face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R], face_data_L,
        face_data_R, space, face.permutation);

    DView2 expected_L("expected_L", computed_L.extent(0), computed_L.extent(1));
    DView2 expected_R("expected_R", computed_R.extent(0), computed_R.extent(1));
    const DView2& phi_L = face_data_L.phi;
    const DView2& phi_R = face_data_R.phi;
    const DView2& grad_phi_L = face_data_L.dphi_dx_face;
    const DView2& grad_phi_R = face_data_R.dphi_dx_face;
    const DView2& weights = face_data_L.weights;
    Vec2 normal = to_vec2(face_data_L.normal);
    double face_length = face_data_L.length(0, 0);
    int n_quad = static_cast<int>(weights.extent(0));
    int n_basis_face = static_cast<int>(phi_L.extent(1));
    int n_basis = space->get_basis()->get_n_basis();
    ASSERT_EQ(n_basis_face, n_basis);

    AnalyticViscousFlux flux{gamma, mu, prandtl};

    for (int q = 0; q < n_quad; ++q) {
        double w_q = weights(q, 0) * face_length * 0.5;
        int qR = face.permutation.size() > 0 ? face.permutation[q] : q;

        Vec4 U_L_q{0.0, 0.0, 0.0, 0.0};
        Vec4 U_R_q{0.0, 0.0, 0.0, 0.0};
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                U_L_q[v] += phi_L(q, i) * u_coeffs[face.elem_L](i, v);
                U_R_q[v] += phi_R(qR, i) * u_coeffs[face.elem_R](i, v);
            }
        }

        GradU4 grad_UL{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}};
        GradU4 grad_UR{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}};
        for (int i = 0; i < n_basis; ++i) {
            Vec2 grad_phi_i_L = row2(grad_phi_L, q * n_basis + i);
            Vec2 grad_phi_i_R = row2(grad_phi_R, qR * n_basis + i);
            for (int v = 0; v < 4; ++v) {
                grad_UL[v][0] += u_coeffs[face.elem_L](i, v) * grad_phi_i_L[0];
                grad_UL[v][1] += u_coeffs[face.elem_L](i, v) * grad_phi_i_L[1];
                grad_UR[v][0] += u_coeffs[face.elem_R](i, v) * grad_phi_i_R[0];
                grad_UR[v][1] += u_coeffs[face.elem_R](i, v) * grad_phi_i_R[1];
            }
        }

        auto [Fv_L, Gv_L] = flux(U_L_q, grad_UL);
        auto [Fv_R, Gv_R] = flux(U_R_q, grad_UR);

        // True average (both sides dotted with L's normal), matching the corrected
        // NavierStokesWeakFormulation::viscous_interior_face_residual convention -- the previous
        // Fv_R*(-normal) computed the jump, not the average, and vanished on this smooth field.
        Vec4 flux_avg = 0.5 * ((Fv_L + Fv_R) * normal[0] + (Gv_L + Gv_R) * normal[1]);
        Vec4 Fn = flux_avg;

        for (int i = 0; i < n_basis_face; ++i) {
            for (int v = 0; v < 4; ++v) {
                expected_L(i, v) += w_q * phi_L(q, i) * Fn[v];
                expected_R(i, v) -= w_q * phi_R(qR, i) * Fn[v];
            }
        }
    }

    for (int i = 0; i < static_cast<int>(computed_L.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(computed_L.extent(1)); ++j) {
            EXPECT_NEAR(computed_L(i, j), expected_L(i, j), 1e-10);
            EXPECT_NEAR(computed_R(i, j), expected_R(i, j), 1e-10);
        }
    }
}

TEST(NavierStokesWeakFormulationTest, ShearFlowBoundaryFaceResidualMatchesAnalytic) {
    const double gamma = 1.4;
    const double mu = 5.0e-2;
    const double prandtl = 0.72;
    auto setup = make_shear_flow_setup(gamma);
    auto mesh = setup.mesh;
    auto space = setup.space;
    const auto& u_coeffs = setup.u_coeffs;
    auto shear_bc = std::make_shared<BoundaryConditionEuler>(
        BCTypeEuler::FAR_FIELD, [](const Vec2& x) { return Vec4{1.0, x[1], 0.0, 1.0}; });
    set_all_boundaries(mesh, shear_bc);
    mesh->build_precomputed_faces();
    set_all_boundaries(mesh, shear_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, 5.0);
    const auto& boundary_faces = mesh->get_boundary_face_data();
    ASSERT_FALSE(boundary_faces.empty());

    for (const auto& face : boundary_faces) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        auto computed = weak_form->viscous_boundary_face_residual(
            face.elem_L, u_coeffs[face.elem_L], face_data, face.bc_euler, space);

        DView2 expected("expected", computed.extent(0), computed.extent(1));
        const DView2& weights = face_data.weights;
        const DView2& phi = face_data.phi;
        const DView2& grad_phi = face_data.dphi_dx_face;
        Vec2 normal = to_vec2(face_data.normal);
        double face_length = face_data.length(0, 0);
        const DView2& quad_points = face_data.quad_points;
        int n_quad = static_cast<int>(weights.extent(0));

        int n_face_basis = static_cast<int>(phi.extent(1));
        int n_basis = space->get_basis()->get_n_basis();
        ASSERT_EQ(n_face_basis, n_basis);
        AnalyticViscousFlux flux{gamma, mu, prandtl};
        double sigma = weak_form->compute_penalty_parameter(space->get_order(), face_length);
        auto bc_ptr = face.bc_euler;

        for (int q = 0; q < n_quad; ++q) {
            double w_q = weights(q, 0) * face_length * 0.5;

            Vec4 U_L_q{0.0, 0.0, 0.0, 0.0};
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 4; ++v) {
                    U_L_q[v] += phi(q, i) * u_coeffs[face.elem_L](i, v);
                }
            }

            GradU4 grad_UL{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}};
            for (int i = 0; i < n_basis; ++i) {
                Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
                for (int v = 0; v < 4; ++v) {
                    grad_UL[v][0] += u_coeffs[face.elem_L](i, v) * grad_phi_i[0];
                    grad_UL[v][1] += u_coeffs[face.elem_L](i, v) * grad_phi_i[1];
                }
            }

            auto [Fv_L, Gv_L] = flux(U_L_q, grad_UL);
            Vec2 x_q = row2(quad_points, q);
            Vec4 U_bc = U_L_q;
            if (bc_ptr) {
                DynVec bc_data_dyn = bc_ptr->evaluate(x_q);
                Vec4 bc_data{bc_data_dyn[0], bc_data_dyn[1], bc_data_dyn[2], bc_data_dyn[3]};
                switch (bc_ptr->get_type()) {
                case BCTypeEuler::NO_SLIP_WALL:
                case BCTypeEuler::FAR_FIELD:
                    U_bc = primitive_to_conserved(bc_data, gamma);
                    break;
                case BCTypeEuler::SLIP_WALL:
                case BCTypeEuler::PERIODIC:
                default:
                    U_bc = bc_data;
                    break;
                }
            }
            // SIPG adjoint term: + G^T(U_bc) grad(phi_i) : ((U_L - U_bc) (x) n), i.e. the
            // viscous flux of the gradient-shaped jump (U_L - U_bc) (x) n at the boundary state,
            // dotted with the test gradient. (P1 cannot represent the quadratic energy exactly,
            // so the far-field energy jump is nonzero here.)
            const Vec4 jump = U_L_q - U_bc;
            GradU4 jump_n{jump[0] * normal, jump[1] * normal, jump[2] * normal, jump[3] * normal};
            auto [FJ, GJ] = flux(U_bc, jump_n);
            // Hartmann--Houston penalty (sigma / mu) G(U_bc)((U_bc - U_L) (x) n) . n.
            Vec4 penalty = (-sigma / mu) * (FJ * normal[0] + GJ * normal[1]);
            // Same overall sign fix as the interior-face version above.
            Vec4 Fn = (Fv_L * normal[0] + Gv_L * normal[1]) + penalty;

            for (int i = 0; i < n_face_basis; ++i) {
                const Vec2 grad_phi_i = row2(grad_phi, q * n_basis + i);
                for (int v = 0; v < 4; ++v) {
                    expected(i, v) += w_q * phi(q, i) * Fn[v];
                    expected(i, v) += w_q * (grad_phi_i[0] * FJ[v] + grad_phi_i[1] * GJ[v]);
                }
            }
        }

        for (int i = 0; i < static_cast<int>(computed.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(computed.extent(1)); ++j) {
                EXPECT_NEAR(computed(i, j), expected(i, j), 1e-10);
            }
        }
    }
}

TEST(NavierStokesWeakFormulationTest, NoSlipBoundaryGeneratesResidual) {
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1);
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_primitive{1.0, 0.5, 0.0, 1.0};
    Vec4 uniform_conserved = primitive_to_conserved(uniform_primitive, gamma);

    // Apply no-slip boundary on all faces
    auto no_slip_bc = make_no_slip_bc(uniform_primitive[0], uniform_primitive[3]);
    set_all_boundaries(mesh, no_slip_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0);
    auto assembler = std::make_shared<DGAssembler>(mesh, weak_form);

    int n_elements = mesh->get_n_elements();
    int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> u_coeffs(n_elements);
    for (int elem = 0; elem < n_elements; ++elem) {
        u_coeffs[elem] = make_constant_coeffs(n_basis, uniform_conserved);
    }

    std::vector<DView2> residuals;
    assembler->assemble_euler_residual(u_coeffs, residuals);
    double total_norm = 0.0;
    for (const auto& R_elem : residuals) {
        total_norm += frobenius_norm(R_elem);
    }
    EXPECT_GT(total_norm, 1e-6);
}

TEST(NavierStokesWeakFormulationTest, NoSlipWallDefaultAdiabaticGivesZeroEnergyPenalty) {
    // Default (opt-out) isothermal-wall temperature: the energy row's penalty must stay exactly
    // zero, matching the pre-existing adiabatic (zero heat flux) wall treatment -- confirms the
    // new opt-in mechanism changes nothing unless a caller explicitly requests it.
    const double gamma = 1.4;
    const double mu = 1.0e-3, prandtl = 0.72, sigma0 = 5.0;
    const double rho0 = 1.0, u0 = 0.5, p0 = 1.0;

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_conserved = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto no_slip_bc = make_no_slip_bc(rho0, p0);
    set_all_boundaries(mesh, no_slip_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, sigma0);
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs = make_constant_coeffs(n_basis, uniform_conserved);

    const auto& boundary_faces = mesh->get_boundary_face_data();
    ASSERT_FALSE(boundary_faces.empty());

    for (const auto& face : boundary_faces) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        auto residual = weak_form->viscous_boundary_face_residual(face.elem_L, u_coeffs, face_data,
                                                                  face.bc_euler, space);
        for (int i = 0; i < static_cast<int>(residual.extent(0)); ++i) {
            EXPECT_NEAR(residual(i, 3), 0.0, 1e-10);
        }
    }
}

TEST(NavierStokesWeakFormulationTest,
     NoSlipWallIsothermalTemperatureDrivesEnergyPenaltyToHandDerivedTarget) {
    // Opt-in isothermal wall: the energy row should target rho_bc*R*T_wall (wall velocity is
    // pinned to 0 by the no-slip BC, so the kinetic term vanishes) instead of a zeroed penalty --
    // confirms the mechanism actually engages and matches the hand-derived formula exactly
    // (penalty plus the SIPG adjoint heat-conduction term).
    const double gamma = 1.4;
    const double mu = 1.0e-3, prandtl = 0.72, sigma0 = 5.0;
    const double rho0 = 1.0, u0 = 0.5, p0 = 1.0;
    const double T_wall = 2.0;  // deliberately far from the interior's own temperature

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_conserved = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto no_slip_bc = make_no_slip_bc(rho0, p0);
    no_slip_bc->set_isothermal_wall_temperature(T_wall);
    set_all_boundaries(mesh, no_slip_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, sigma0);
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs = make_constant_coeffs(n_basis, uniform_conserved);

    const auto& boundary_faces = mesh->get_boundary_face_data();
    ASSERT_FALSE(boundary_faces.empty());

    const double gas_constant = weak_form->get_gas_constant();
    const double rho_bc = rho0;  // density extrapolated from the (uniform) interior
    const double E_target = rho_bc * gas_constant * T_wall / (gamma - 1.0);  // zero kinetic term
    const double U3_interior = uniform_conserved[3];

    for (const auto& face : boundary_faces) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        auto residual = weak_form->viscous_boundary_face_residual(face.elem_L, u_coeffs, face_data,
                                                                  face.bc_euler, space);
        double face_length = face_data.length(0, 0);
        double sigma = weak_form->compute_penalty_parameter(space->get_order(), face_length);
        const DView2& weights = face_data.weights;
        const DView2& phi = face_data.phi;
        const Vec2 normal = to_vec2(face_data.normal);
        // SIPG adjoint term, energy row: at the wall state (u = 0) the energy flux of the jump
        // (U_L - U_bc) (x) n is pure heat conduction, kappa grad T(jump) . n with
        // grad T = (gamma - 1) (U3_L - E_target) n / rho (density does not jump at the wall).
        const double kappa = mu * gamma / (prandtl * (gamma - 1.0));
        const double adjoint_coefficient =
            kappa * (gamma - 1.0) * (U3_interior - E_target) / (rho_bc * gas_constant);
        // Hartmann--Houston penalty (sigma / mu) G(U_bc)((U_bc - U_L) (x) n) . n: the same
        // heat-conduction flux of the jump, with the opposite sign, i.e.
        // (sigma / mu) kappa (gamma - 1) (E_target - U3_L) / (rho R).
        const double expected_penalty3 = -(sigma / mu) * adjoint_coefficient;
        ASSERT_NE(expected_penalty3, 0.0) << "test must exercise a genuinely nonzero target";
        int n_quad = static_cast<int>(weights.extent(0));
        for (int i = 0; i < n_basis; ++i) {
            double expected = 0.0;
            for (int q = 0; q < n_quad; ++q) {
                double w_q = weights(q, 0) * face_length * 0.5;
                expected += w_q * phi(q, i) * expected_penalty3;
                const Vec2 grad_phi_i = row2(face_data.dphi_dx_face, q * n_basis + i);
                expected += w_q * adjoint_coefficient * dot(grad_phi_i, normal);
            }
            EXPECT_NEAR(residual(i, 3), expected, 1e-10);
        }
    }
}

TEST(NavierStokesWeakFormulationTest,
     WallMomentumFluxDiagnosticMatchesHandDerivedConsistencyAndPenalty) {
    // Diagnostic-only compute_wall_momentum_flux_diagnostic, added to validate a computed wall-
    // bounded flow's wall shear against the ACTUAL discrete SIPG flux (consistency + penalty)
    // rather than a naive pointwise mu*du/dy estimate. Uniform interior velocity (u0, zero
    // gradient everywhere) hitting a stationary NO_SLIP_WALL isolates the two terms cleanly:
    // consistency (Fv.n, proportional to du/dy) must be EXACTLY zero (no shear anywhere in a
    // spatially uniform field), while the penalty term is a simple, fully hand-computable
    // G-weighted penalty of the wall-state velocity jump -u0 (see below).
    const double gamma = 1.4;
    const double mu = 1.0e-3, prandtl = 0.72, sigma0 = 5.0;
    const double rho0 = 1.0, u0 = 0.5, p0 = 1.0;

    auto mesh = create_test_mesh();
    // Explicit "monomial" override (phi_0 == 1): make_constant_coeffs's default phi0_value=1.0
    // then reproduces a truly spatially-uniform field, needed for consistency=0 to hold exactly.
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_conserved = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto no_slip_bc = make_no_slip_bc(rho0, p0);
    set_all_boundaries(mesh, no_slip_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, sigma0);
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs = make_constant_coeffs(n_basis, uniform_conserved);

    const auto& boundary_faces = mesh->get_boundary_face_data();
    ASSERT_FALSE(boundary_faces.empty());

    for (const auto& face : boundary_faces) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        auto [consistency_flux, penalty_flux] = weak_form->compute_wall_momentum_flux_diagnostic(
            face.elem_L, u_coeffs, face_data, face.bc_euler, space);

        EXPECT_NEAR(consistency_flux, 0.0, 1e-10)
            << "zero shear expected everywhere in a spatially uniform field";

        double face_length = face_data.length(0, 0);
        double sigma = weak_form->compute_penalty_parameter(space->get_order(), face_length);
        // Hartmann--Houston penalty (sigma / mu) G(U_wall)((U_wall - U_L) (x) n) . n, x-momentum
        // row: the wall-state velocity jump is -u0 (density does not jump), so
        // tau(jump) . n = -mu u0 (1 + n_x^2 / 3) (the 4/3 on the normal-normal component).
        const Vec2 normal = to_vec2(face_data.normal);
        double expected_penalty = -sigma * u0 * (1.0 + normal[0] * normal[0] / 3.0);
        EXPECT_NEAR(penalty_flux, expected_penalty, 1e-10);
        // Sign check per independent review: a moving interior fluid dragged to rest at the
        // wall must show a NEGATIVE (outward-draining) momentum flux here, not merely a nonzero
        // one -- confirms the sign convention, not just the magnitude.
        EXPECT_LT(penalty_flux, 0.0);
    }
}

TEST(NavierStokesWeakFormulationTest, WallMomentumFluxDiagnosticIsZeroForNonWallBoundaryCondition) {
    // Only NO_SLIP_WALL is meaningful for this diagnostic (see its docs) -- FAR_FIELD (or any
    // other BC type) must return {0, 0} rather than silently computing something misleading.
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_conserved = primitive_to_conserved(Vec4{1.0, 0.5, 0.0, 1.0}, gamma);
    auto far_field_bc = make_far_field_bc(Vec4{1.0, 0.5, 0.0, 1.0});
    set_all_boundaries(mesh, far_field_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0);
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs = make_constant_coeffs(n_basis, uniform_conserved);

    const auto& boundary_faces = mesh->get_boundary_face_data();
    ASSERT_FALSE(boundary_faces.empty());
    for (const auto& face : boundary_faces) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        auto [consistency_flux, penalty_flux] = weak_form->compute_wall_momentum_flux_diagnostic(
            face.elem_L, u_coeffs, face_data, face.bc_euler, space);
        EXPECT_EQ(consistency_flux, 0.0);
        EXPECT_EQ(penalty_flux, 0.0);
    }
}

TEST(NavierStokesWeakFormulationTest, FarFieldBoundaryGeneratesResidual) {
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1);
    mesh->initialize_dg_space(space, 4);

    Vec4 interior_primitive{1.0, 0.5, 0.0, 1.0};
    Vec4 interior_conserved = primitive_to_conserved(interior_primitive, gamma);

    // Far-field state deliberately differs from the interior state -- a matching far-field
    // state would just be the zero-residual case already covered by UniformFlowHasZeroResidual.
    Vec4 far_field_primitive{1.2, 0.8, 0.1, 1.1};
    auto far_field_bc = make_far_field_bc(far_field_primitive);
    set_all_boundaries(mesh, far_field_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0);
    auto assembler = std::make_shared<DGAssembler>(mesh, weak_form);

    int n_elements = mesh->get_n_elements();
    int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> u_coeffs(n_elements);
    for (int elem = 0; elem < n_elements; ++elem) {
        u_coeffs[elem] = make_constant_coeffs(n_basis, interior_conserved);
    }

    std::vector<DView2> residuals;
    assembler->assemble_euler_residual(u_coeffs, residuals);
    double total_norm = 0.0;
    for (const auto& R_elem : residuals) {
        total_norm += frobenius_norm(R_elem);
    }
    EXPECT_GT(total_norm, 1e-6);
}

TEST(NavierStokesWeakFormulationTest, SlipWallBoundaryGeneratesResidual) {
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1);
    mesh->initialize_dg_space(space, 4);

    Vec4 uniform_primitive{1.0, 0.5, 0.0, 1.0};
    Vec4 uniform_conserved = primitive_to_conserved(uniform_primitive, gamma);

    // Wall ghost state has zero velocity (same intent as the no-slip case above); tagged
    // SLIP_WALL here since the DG boundary residual dispatch treats FAR_FIELD/SLIP_WALL/
    // PERIODIC identically (uses whatever ghost state the BoundaryConditionEuler supplies
    // directly, see navier_stokes_weak_formulation_test.cpp's own analytic reference code
    // a few tests above) -- there's no separate velocity-mirroring formula to test here yet.
    Vec4 wall_primitive{uniform_primitive[0], 0.0, 0.0, uniform_primitive[3]};
    auto slip_wall_bc = std::make_shared<BoundaryConditionEuler>(
        BCTypeEuler::SLIP_WALL, primitive_to_conserved(wall_primitive, gamma));
    set_all_boundaries(mesh, slip_wall_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0);
    auto assembler = std::make_shared<DGAssembler>(mesh, weak_form);

    int n_elements = mesh->get_n_elements();
    int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> u_coeffs(n_elements);
    for (int elem = 0; elem < n_elements; ++elem) {
        u_coeffs[elem] = make_constant_coeffs(n_basis, uniform_conserved);
    }

    std::vector<DView2> residuals;
    assembler->assemble_euler_residual(u_coeffs, residuals);
    double total_norm = 0.0;
    for (const auto& R_elem : residuals) {
        total_norm += frobenius_norm(R_elem);
    }
    EXPECT_GT(total_norm, 1e-6);
}

TEST(NavierStokesWeakFormulationTest, NavierStokesSolverConstructs) {
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1);
    mesh->initialize_dg_space(space, 4);

    NavierStokesDGSolver solver(mesh, 1.4, 1.0e-3, 0.72, 5.0);
    auto system_matrix = solver.get_system_matrix();
    EXPECT_EQ(system_matrix->getGlobalNumRows(), system_matrix->getGlobalNumCols());
}

TEST(NavierStokesWeakFormulationTest, DetectsDivergenceFromNonFiniteState) {
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1);
    mesh->initialize_dg_space(space, 4);

    NavierStokesDGSolver solver(mesh, 1.4, 1.0e-3, 0.72, 5.0);

    // Zero density with nonzero momentum drives conserved_to_primitive's rho_inv = 1/0 = Inf
    // (or, after L2 projection, a near-zero density that blows up within a step or two) --
    // that should propagate through the residual and get caught by the divergence detector
    // (all_finite(), see compressible_solver_base.cpp) rather than corrupt the solution
    // silently or throw partway through the run.
    auto bad_ic = [](const Vec2&) -> Vec4 { return Vec4{0.0, 1.0, 0.0, 2.5}; };

    std::vector<DView2> frames;
    EXPECT_NO_THROW(frames = solver.solve(bad_ic, 0.1, 0.01));
    EXPECT_TRUE(solver.has_diverged());
}

TEST(NavierStokesWeakFormulationTest, SolveRejectsNonPositiveDtOrTFinal) {
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1);
    mesh->initialize_dg_space(space, 4);

    NavierStokesDGSolver solver(mesh, 1.4, 1.0e-3, 0.72, 5.0);
    auto ic = [](const Vec2&) -> Vec4 { return Vec4{1.0, 0.1, 0.0, 2.5}; };

    EXPECT_THROW(solver.solve(ic, 1.0, 0.0), std::invalid_argument);
    EXPECT_THROW(solver.solve(ic, 1.0, -0.01), std::invalid_argument);
    EXPECT_THROW(solver.solve(ic, 0.0, 0.01), std::invalid_argument);
    EXPECT_THROW(solver.solve(ic, -1.0, 0.01), std::invalid_argument);
}

TEST(NavierStokesWeakFormulationTest, EulerVolumeResidualPerformance) {
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    // Use a moderately high polynomial order and quadrature count to stress the kernel
    constexpr int poly_order = 4;
    constexpr int quad_level = 6;
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), poly_order);
    mesh->initialize_dg_space(space, quad_level);

    auto weak_form = std::make_shared<EulerWeakFormulation>(gamma);
    const int n_elements = mesh->get_n_elements();
    const int n_basis = space->get_basis()->get_n_basis();
    const int n_vars = weak_form->get_n_vars();

    std::vector<DView2> u_coeffs(n_elements);
    for (int elem = 0; elem < n_elements; ++elem) {
        Vec4 state{1.0 + 0.1 * elem, 0.5, 0.25, 1.0 + 0.05 * elem};
        u_coeffs[elem] = make_constant_coeffs(n_basis, state);
    }

    // Warm up caches, and check the kernel actually produces a sane (finite, non-trivial)
    // result -- a correctness regression that made every call return zero or NaN would
    // otherwise still pass this test on timing alone.
    for (int elem = 0; elem < n_elements; ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        DView2 sample = weak_form->volume_residual(elem, u_coeffs[elem], elem_data, space);
        double sample_norm = frobenius_norm(sample);
        ASSERT_TRUE(std::isfinite(sample_norm));
        ASSERT_GT(sample_norm, 0.0);
    }

    const int iterations = 10000;
    double best_time = std::numeric_limits<double>::max();

    for (int iter = 0; iter < iterations; ++iter) {
        const auto start = std::chrono::high_resolution_clock::now();
        for (int elem = 0; elem < n_elements; ++elem) {
            const auto& elem_data = mesh->get_element_data(elem);
            (void)weak_form->volume_residual(elem, u_coeffs[elem], elem_data, space);
        }
        const auto end = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double, std::micro>(end - start).count();
        best_time = std::min(best_time, elapsed);
    }

    const double avg_time_per_elem = best_time / static_cast<double>(n_elements);
    // Guard against non-sensical (negative) timings while keeping the assertion loose enough
    EXPECT_GT(avg_time_per_elem, 0.0);
    // For CI visibility, log the measured time in microseconds per element
    std::cout << "[PERF] Euler volume residual: order=" << poly_order
              << ", best_time_per_elem_us=" << avg_time_per_elem << std::endl;
}

TEST(NavierStokesWeakFormulationTest, EulerInteriorFaceResidualPerformance) {
    const double gamma = 1.4;
    auto mesh = create_test_mesh();
    constexpr int poly_order = 4;
    constexpr int quad_level = 6;
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), poly_order);
    mesh->initialize_dg_space(space, quad_level);

    auto weak_form = std::make_shared<EulerWeakFormulation>(gamma);
    const auto& interior_faces = mesh->get_interior_faces();
    ASSERT_FALSE(interior_faces.empty());

    const int n_elements = mesh->get_n_elements();
    const int n_basis = space->get_basis()->get_n_basis();

    std::vector<DView2> u_coeffs(n_elements);
    for (int elem = 0; elem < n_elements; ++elem) {
        Vec4 state{1.0 + 0.05 * elem, 0.25 + 0.1 * elem, -0.15 * elem, 1.0 + 0.02 * elem};
        u_coeffs[elem] = make_constant_coeffs(n_basis, state);
    }

    // Warm up caches, and check the kernel actually produces a sane (finite, non-trivial)
    // result -- a correctness regression that made every call return zero or NaN would
    // otherwise still pass this test on timing alone.
    for (const auto& face : interior_faces) {
        const auto& face_data_L = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& face_data_R = mesh->get_element_face_data(face.elem_R, face.face_R);
        auto [R_L, R_R] = weak_form->interior_face_residual(
            face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R], face_data_L,
            face_data_R, space, face.permutation);
        double norm_L = frobenius_norm(R_L);
        double norm_R = frobenius_norm(R_R);
        ASSERT_TRUE(std::isfinite(norm_L) && std::isfinite(norm_R));
        ASSERT_GT(norm_L + norm_R, 0.0);
    }

    constexpr int iterations = 20;
    double best_time = std::numeric_limits<double>::max();
    volatile double sink = 0.0;

    for (int iter = 0; iter < iterations; ++iter) {
        const auto start = std::chrono::high_resolution_clock::now();
        for (const auto& face : interior_faces) {
            const auto& face_data_L = mesh->get_element_face_data(face.elem_L, face.face_L);
            const auto& face_data_R = mesh->get_element_face_data(face.elem_R, face.face_R);
            auto [R_face_L, R_face_R] = weak_form->interior_face_residual(
                face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R], face_data_L,
                face_data_R, space, face.permutation);
            sink += R_face_L(0, 0) + R_face_R(0, 0);
        }
        const auto end = std::chrono::high_resolution_clock::now();
        double elapsed = std::chrono::duration<double, std::micro>(end - start).count();
        best_time = std::min(best_time, elapsed);
    }

    const double avg_time_per_face = best_time / static_cast<double>(interior_faces.size());
    EXPECT_GT(avg_time_per_face, 0.0);
    std::cout << "[PERF] Euler interior face residual: order=" << poly_order
              << ", best_time_per_face_us=" << avg_time_per_face << ", sink=" << sink << std::endl;
}

namespace {

// Single unit quad element on [0,1]^2 with named boundary edges -- quad elements get the
// Legendre (tensor-product, orthogonal) basis, whose face quadrature points sit EXACTLY on the
// reference-square edges xi/eta = +-1, the evaluation points where the Legendre endpoint-
// derivative bug lived (see legendre.cpp). Triangle-based create_test_mesh() cannot exercise
// that path.
std::shared_ptr<DGMesh> create_single_quad_mesh() {
    DView2 vertices("vertices", 4, 2);
    set_row2(vertices, 0, Vec2{0.0, 0.0});
    set_row2(vertices, 1, Vec2{1.0, 0.0});
    set_row2(vertices, 2, Vec2{1.0, 1.0});
    set_row2(vertices, 3, Vec2{0.0, 1.0});

    IView2 elements("elements", 1, 4);
    elements(0, 0) = 0;
    elements(0, 1) = 1;
    elements(0, 2) = 2;
    elements(0, 3) = 3;

    IView1 element_tags("element_tags", 1);
    std::map<std::string, int> boundary_tags = {
        {"bottom", 1}, {"right", 2}, {"top", 3}, {"left", 4}};
    std::map<int, std::vector<std::pair<int, int>>> boundary_edges = {
        {1, {{0, 1}}}, {2, {{1, 2}}}, {3, {{2, 3}}}, {4, {{0, 3}}}};
    return std::make_shared<DGMesh>(vertices, elements, element_tags, boundary_tags,
                                    boundary_edges);
}

}  // namespace

TEST(NavierStokesWeakFormulationTest,
     WallMomentumFluxDiagnosticMatchesLinearShearAtBothBottomAndTopWalls) {
    // Genuinely SHEARED regression test for compute_wall_momentum_flux_diagnostic (the original
    // unit test only covered a uniform, zero-shear state, whose consistency term is identically
    // zero). Two hand-derived cases on a quad/Legendre element:
    //   1. u = a*y with a NO_SLIP_WALL at the bottom (y=0, reference eta=-1): u=0 at the wall,
    //      so penalty = 0 and consistency = tau_xy * n_y = (mu*a)*(-1) = -mu*a.
    //   2. u = a*(1-y) with a NO_SLIP_WALL at the top (y=1, reference eta=+1): u=0 at the wall,
    //      so penalty = 0 and consistency = (-mu*a)*(+1) = -mu*a.
    // Both walls must report the SAME outward-draining (negative) flux -mu*a. Case 2 is the
    // direct regression for the LegendreBasis endpoint-derivative sign bug: with P'_n(+1)
    // wrong-signed for odd n, the eta=+1 face gradient flipped and the top wall reported +mu*a
    // (momentum INJECTION) -- exactly the anti-drag observed at the channel example's
    // top wall before the fix.
    const double gamma = 1.4;
    const double mu = 1.0e-3, prandtl = 0.72, sigma0 = 5.0;
    const double rho0 = 1.0, p0 = 1.0, a = 0.3;

    auto mesh = create_single_quad_mesh();
    auto space = std::make_shared<DGSpace>("quad", 1);  // default quad basis: Legendre
    mesh->initialize_dg_space(space, 4);
    auto no_slip_bc = make_no_slip_bc(rho0, p0);
    set_all_boundaries(mesh, no_slip_bc);

    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, sigma0);
    auto basis = space->get_basis();
    int n_basis = basis->get_n_basis();

    // Build modal coefficients for rho*u = c_lo + c_hi*y (rho = rho0 uniform, E = p0/(gamma-1)
    // mode-0 only; E's missing kinetic-energy contribution does not enter the x-momentum
    // viscous flux, which depends only on the velocity gradient). Normalization-agnostic: solve
    // the 2x2 system c0*phi0(eta) + c2*phi2(eta) = f(eta) at eta = -1, +1 using the basis's own
    // evaluate() (Legendre mode ordering: idx 0 = const, idx 2 = eta mode).
    auto make_linear_state = [&](double u_at_y0, double u_at_y1) {
        DView2 coeffs("coeffs", n_basis, 4);
        DView1 phi_bot = basis->evaluate(Vec2{0.0, -1.0});
        DView1 phi_top = basis->evaluate(Vec2{0.0, 1.0});
        // [phi0(bot) phi2(bot); phi0(top) phi2(top)] [c0; c2] = [rho0*u(y=0); rho0*u(y=1)]
        double a11 = phi_bot[0], a12 = phi_bot[2], b1 = rho0 * u_at_y0;
        double a21 = phi_top[0], a22 = phi_top[2], b2 = rho0 * u_at_y1;
        double det = a11 * a22 - a12 * a21;
        double c0 = (b1 * a22 - b2 * a12) / det;
        double c2 = (a11 * b2 - a21 * b1) / det;
        // rho constant: rho0 = c_rho * phi0 (phi0 = a11 is the same constant everywhere).
        coeffs(0, 0) = rho0 / a11;
        coeffs(0, 1) = c0;
        coeffs(2, 1) = c2;
        coeffs(0, 3) = (p0 / (gamma - 1.0)) / a11;
        return coeffs;
    };

    DView2 state_bottom_wall = make_linear_state(0.0, a);  // u = a*y
    DView2 state_top_wall = make_linear_state(a, 0.0);     // u = a*(1-y)

    int n_checked = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& nrm = face_data.normal;
        bool is_bottom = nrm(1, 0) < -0.5;
        bool is_top = nrm(1, 0) > 0.5;
        if (!is_bottom && !is_top) {
            continue;
        }
        const DView2& state = is_bottom ? state_bottom_wall : state_top_wall;
        auto [consistency, penalty] = weak_form->compute_wall_momentum_flux_diagnostic(
            face.elem_L, state, face_data, face.bc_euler, space);
        EXPECT_NEAR(consistency, -mu * a, 1e-12)
            << (is_bottom ? "bottom" : "top") << " wall consistency term";
        EXPECT_NEAR(penalty, 0.0, 1e-12)
            << (is_bottom ? "bottom" : "top") << " wall penalty term (u=0 at this wall)";
        ++n_checked;
    }
    EXPECT_EQ(n_checked, 2);
}

TEST(NavierStokesWeakFormulationTest,
     WallConvectiveMomentumFluxIsTheRusanovTractionAndMatchesTheAppliedResidual) {
    // Full applied wall traction = convective (Rusanov, mirrored no-slip ghost) + viscous
    // consistency + SIPG penalty. Two hand-derived cases on a Legendre quad, bottom wall y=0:
    //   1. Couette u = a*y (u=0 at the wall): convective shear = 0 exactly, so the full flux is
    //      the analytic -mu*a.
    //   2. Slipping trace u = u0 + a*y: mirrored ghost (rho, -u0, 0, p) gives
    //      H_x = 0.5*(Fn_L+Fn_R)_x - 0.5*c*(rho*(-u0) - rho*u0) = c*rho*u0 (n_x = 0, v = 0), i.e.
    //      convective shear = -c*rho*u0 in residual sign, pressure part = 0.
    // Then, testing the residual with v = 1 (mode-0 row divided by phi_0 and face length), the
    // boundary residual rows must reproduce the diagnostic pieces exactly: this is the
    // "same numerical flux as the scheme" (adjoint-consistent force) property.
    const double gamma = 1.4;
    const double mu = 1.0e-3, prandtl = 0.72, sigma0 = 5.0;
    const double rho0 = 1.0, p0 = 1.0, a = 0.3, u0 = 0.2;

    auto mesh = create_single_quad_mesh();
    auto space = std::make_shared<DGSpace>("quad", 1);
    mesh->initialize_dg_space(space, 4);
    set_all_boundaries(mesh, make_no_slip_bc(rho0, p0));
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, sigma0);
    auto basis = space->get_basis();
    const int n_basis = basis->get_n_basis();

    auto make_state = [&](double u_at_y0, double u_at_y1) {
        DView2 coeffs("coeffs", n_basis, 4);
        DView1 phi_bot = basis->evaluate(Vec2{0.0, -1.0});
        DView1 phi_top = basis->evaluate(Vec2{0.0, 1.0});
        const double a11 = phi_bot[0], a12 = phi_bot[2], b1 = rho0 * u_at_y0;
        const double a21 = phi_top[0], a22 = phi_top[2], b2 = rho0 * u_at_y1;
        const double det = a11 * a22 - a12 * a21;
        coeffs(0, 0) = rho0 / a11;
        coeffs(0, 1) = (b1 * a22 - b2 * a12) / det;
        coeffs(2, 1) = (a11 * b2 - a21 * b1) / det;
        coeffs(0, 3) = (p0 / (gamma - 1.0)) / a11;
        return coeffs;
    };

    int n_checked = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        if (!(face_data.normal(1, 0) < -0.5)) {
            continue;  // bottom wall only
        }
        // Case 1: Couette.
        const DView2 couette = make_state(0.0, a);
        const auto conv0 = weak_form->compute_wall_convective_momentum_flux_diagnostic(
            couette, face_data, face.bc_euler, space);
        auto [cons0, pen0] = weak_form->compute_wall_momentum_flux_diagnostic(
            face.elem_L, couette, face_data, face.bc_euler, space);
        EXPECT_NEAR(conv0.shear, 0.0, 1e-13);
        EXPECT_NEAR(conv0.pressure, 0.0, 1e-13);
        EXPECT_NEAR(cons0 + pen0 + conv0.shear, -mu * a, 1e-12) << "full Couette wall flux";

        // Case 2: slipping trace u0 at the wall.
        const DView2 slip = make_state(u0, u0 + a);
        const auto conv = weak_form->compute_wall_convective_momentum_flux_diagnostic(
            slip, face_data, face.bc_euler, space);
        // E carries no kinetic energy in make_state, so p = (gamma-1)*(E - 0.5*rho*u0^2).
        const double p_wall = p0 - (gamma - 1.0) * 0.5 * rho0 * u0 * u0;
        const double c = std::sqrt(gamma * p_wall / rho0);
        EXPECT_NEAR(conv.shear, -c * rho0 * u0, 1e-12) << "Rusanov wall traction -lambda rho u_t";
        EXPECT_NEAR(conv.pressure, 0.0, 1e-13);

        // Same flux as the residual: mode-0 rows tested with v = 1 (v = phi_0 / phi_0).
        const double phi0 = basis->evaluate(Vec2{0.0, 0.0})[0];
        const double length = face_data.length(0, 0);
        const DView2 r_inv =
            weak_form->boundary_face_residual(face.elem_L, slip, face_data, face.bc_euler, space);
        const double inviscid_row = r_inv(0, 1) / (phi0 * length);
        EXPECT_NEAR(conv.shear + conv.pressure, inviscid_row, 1e-12);
        auto [cons, pen] = weak_form->compute_wall_momentum_flux_diagnostic(
            face.elem_L, slip, face_data, face.bc_euler, space);
        const DView2 r_visc = weak_form->viscous_boundary_face_residual(
            face.elem_L, slip, face_data, face.bc_euler, space);
        EXPECT_NEAR(cons + pen, r_visc(0, 1) / (phi0 * length), 1e-12)
            << "viscous consistency + penalty vs residual (adjoint term vanishes for v = 1)";
        ++n_checked;
    }
    EXPECT_EQ(n_checked, 1);
}

TEST(NavierStokesWeakFormulationTest, SlipWallProjectsViscousTractionToNormalAndZeroesEnergyFlux) {
    // On a symmetry / slip wall (y = 0, outward normal n = (0, -1)), a flow with nonzero
    // shear du/dy, normal strain dv/dy, and normal temperature gradient dT/dy must produce
    // zero tangential viscous traction (Fn[1] = 0), nonzero normal viscous traction
    // (Fn[2] = tau_yy * n_y), and zero viscous energy flux (Fn[3] = 0).
    const double gamma = 1.4;
    const double mu = 1.0e-2;
    auto mesh = create_single_quad_mesh();
    auto space = std::make_shared<DGSpace>("quad", 1);
    mesh->initialize_dg_space(space, 4);
    auto slip_bc =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, Vec4{1.0, 0.2, 0.0, 1.0});
    set_all_boundaries(mesh, slip_bc);
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, mu, 0.72, 5.0);

    const int n_basis = space->get_basis()->get_n_basis();
    const auto basis = space->get_basis();
    const double phi0 = basis->evaluate(Vec2{0.0, 0.0})[0];
    // Linear field with nonzero du/dy, dv/dy, and dT/dy (so tau_xy != 0, tau_yy != 0, q_y != 0).
    DView2 coeffs("slip_state", n_basis, 4);
    const auto& elem = mesh->get_element_data(0);
    const auto& vol_w = space->get_volume_quad()->weights;
    const DView2& vol_phi = space->get_volume_basis_values();
    std::vector<double> mass(static_cast<size_t>(n_basis * n_basis), 0.0);
    std::vector<double> rhs(static_cast<size_t>(n_basis * 4), 0.0);
    for (int q = 0; q < static_cast<int>(vol_w.extent(0)); ++q) {
        const double w = vol_w(q) * std::abs(elem.J_det_vol(q, 0));
        const double y = elem.quad_points_vol(q, 1);
        const Vec4 prim{1.0, 0.2 + 0.5 * y, 0.3 * y, 1.0 + 0.4 * y};
        const Vec4 cons = primitive_to_conserved(prim, gamma);
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * vol_phi(q, i) * vol_phi(q, j);
            }
            for (int v = 0; v < 4; ++v) {
                rhs[i * 4 + v] += w * vol_phi(q, i) * cons[v];
            }
        }
    }
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < 4; ++v) {
            coeffs(i, v) = rhs[i * 4 + v] / mass[i * n_basis + i];
        }
    }

    int checked = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
        if (fd.normal(1, 0) > -0.5) {
            continue;  // bottom symmetry face (n = (0, -1))
        }
        const DView2 r_visc = weak_form->viscous_boundary_face_residual(face.elem_L, coeffs, fd,
                                                                        face.bc_euler, space);
        // Zero tangential x-momentum shear and zero viscous energy flux for every test function.
        for (int i = 0; i < n_basis; ++i) {
            EXPECT_NEAR(r_visc(i, 0), 0.0, 1e-15);
            EXPECT_NEAR(r_visc(i, 1), 0.0, 1e-14);
            EXPECT_NEAR(r_visc(i, 3), 0.0, 1e-14);
        }
        // Normal viscous stress tau_yy = (4/3) mu (dv/dy) = (4/3) * mu * 0.3, times n_y = -1.
        const double expected_fn_y = -(4.0 / 3.0) * mu * 0.3;
        const double measured_fn_y = r_visc(0, 2) / (phi0 * fd.length(0, 0));
        EXPECT_NEAR(measured_fn_y, expected_fn_y, 1e-12);
        ++checked;
    }
    EXPECT_EQ(checked, 1);
}

TEST(NavierStokesWeakFormulationTest, ObliqueSubsonicInflowTotalUsesOutwardFaceNormal) {
    const double gamma = 1.4;
    NavierStokesWeakFormulation weak_form(gamma, 1.0e-3, 0.72, 5.0);
    // Oblique prescribed inflow direction (+30 deg) on a vertical face (outward normal (-1, 0)).
    const double angle = 0.52;
    const Vec2 direction{std::cos(angle), std::sin(angle)};
    const Vec2 outward_normal{-1.0, 0.0};
    const SubsonicInflowTotalData data =
        freestream_total_inflow_data(1.0, 1.0 / gamma, 0.25, gamma, 1.0, direction);
    const auto bc = make_subsonic_inflow_total_bc(data);

    // Perturbed interior state so normal-aligned vs oblique outward normal produce distinct states.
    const Vec4 prim_i{1.03, 0.18, 0.04, 0.96 / gamma};
    const Vec4 cons_i = primitive_to_conserved(prim_i, gamma);
    const DynVec u_i{cons_i[0], cons_i[1], cons_i[2], cons_i[3]};

    const auto viscous = weak_form.viscous_boundary_state(u_i, Vec2{0.0, 0.0}, bc, outward_normal);
    const Vec4 expected_cons = primitive_to_conserved(
        subsonic_inflow_total_primitive(prim_i, outward_normal, data, gamma), gamma);
    const Vec4 wrong_aligned_cons = primitive_to_conserved(
        subsonic_inflow_total_primitive(prim_i, Vec2{-direction[0], -direction[1]}, data, gamma),
        gamma);

    // Verify the test actually separates the two normals and viscous matches the true face normal.
    EXPECT_GT(std::abs(expected_cons[1] - wrong_aligned_cons[1]), 1e-4);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(viscous.state[v], expected_cons[v], 1e-14) << "component " << v;
    }
}

TEST(NavierStokesWeakFormulationTest, FusedLaminarResidualsMatchEulerPlusNavierStokesAcrossAllBCs) {
    const double gamma = 1.4;
    const double mu = 2.5e-3;
    const double prandtl = 0.72;
    const double sigma0 = 5.0;
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 2);
    mesh->initialize_dg_space(space, 4);
    const int n_basis = space->get_basis()->get_n_basis();
    const auto weak_form =
        std::make_shared<NavierStokesWeakFormulation>(gamma, mu, prandtl, sigma0);

    // Build two distinct non-uniform P2 states in both 4-var and 6-var layouts (cols 4..5 garbage
    // to verify fused kernels strictly touch columns 0..3).
    DView2 u4_L("u4_L", n_basis, 4);
    DView2 u4_R("u4_R", n_basis, 4);
    DView2 u6_L("u6_L", n_basis, 6);
    DView2 u6_R("u6_R", n_basis, 6);
    const Vec4 base_L = primitive_to_conserved(Vec4{1.05, 0.28, -0.07, 0.92 / gamma}, gamma);
    const Vec4 base_R = primitive_to_conserved(Vec4{0.97, 0.21, 0.05, 1.04 / gamma}, gamma);
    for (int i = 0; i < n_basis; ++i) {
        const double s = (i == 0) ? 1.0 : 0.015 * static_cast<double>(i);
        for (int v = 0; v < 4; ++v) {
            const double val_L = (i == 0) ? base_L[v] : s * (0.1 + 0.07 * v);
            const double val_R = (i == 0) ? base_R[v] : -s * (0.08 + 0.05 * v);
            u4_L(i, v) = val_L;
            u4_R(i, v) = val_R;
            u6_L(i, v) = val_L;
            u6_R(i, v) = val_R;
        }
        u6_L(i, 4) = 1.23e-4 * (i + 1);
        u6_L(i, 5) = 7.89 * (i + 1);
        u6_R(i, 4) = -4.56e-4 * (i + 1);
        u6_R(i, 5) = -3.21 * (i + 1);
    }

    // 1. Volume residual (4-var & 6-var)
    const ElementData& ed = mesh->get_element_data(0);
    const DView2 ref_v_inv = weak_form->volume_residual(0, u4_L, ed, space);
    const DView2 ref_v_vis = weak_form->viscous_volume_residual(0, u4_L, ed, space);
    DView2 fused_v("fused_v", n_basis, 6);
    Kokkos::deep_copy(fused_v, 0.0);
    weak_form->add_laminar_volume_residual_into(0, u6_L, ed, space, fused_v);
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < 4; ++v) {
            const double ref = ref_v_inv(i, v) + ref_v_vis(i, v);
            EXPECT_NEAR(fused_v(i, v), ref, 1e-13 * (1.0 + std::abs(ref)))
                << "vol i=" << i << " v=" << v;
        }
        EXPECT_DOUBLE_EQ(fused_v(i, 4), 0.0);
        EXPECT_DOUBLE_EQ(fused_v(i, 5), 0.0);
    }

    // 2. Interior face residual
    ASSERT_FALSE(mesh->get_interior_faces().empty());
    const auto& iface = mesh->get_interior_faces()[0];
    const FaceData& fd_L = mesh->get_element_face_data(iface.elem_L, iface.face_L);
    const FaceData& fd_R = mesh->get_element_face_data(iface.elem_R, iface.face_R);
    auto [ref_iL, ref_iR] = weak_form->interior_face_residual(
        iface.elem_L, iface.elem_R, u4_L, u4_R, fd_L, fd_R, space, iface.permutation);
    auto [ref_vL, ref_vR] = weak_form->viscous_interior_face_residual(
        iface.elem_L, iface.elem_R, u4_L, u4_R, fd_L, fd_R, space, iface.permutation);
    DView2 fused_L("fused_L", n_basis, 6);
    DView2 fused_R("fused_R", n_basis, 6);
    Kokkos::deep_copy(fused_L, 0.0);
    Kokkos::deep_copy(fused_R, 0.0);
    weak_form->add_laminar_interior_face_residual_into(iface.elem_L, iface.elem_R, u6_L, u6_R, fd_L,
                                                       fd_R, space, iface.permutation, fused_L,
                                                       fused_R);
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < 4; ++v) {
            const double rL = ref_iL(i, v) + ref_vL(i, v);
            const double rR = ref_iR(i, v) + ref_vR(i, v);
            EXPECT_NEAR(fused_L(i, v), rL, 1e-13 * (1.0 + std::abs(rL)))
                << "iface L i=" << i << " v=" << v;
            EXPECT_NEAR(fused_R(i, v), rR, 1e-13 * (1.0 + std::abs(rR)))
                << "iface R i=" << i << " v=" << v;
        }
        EXPECT_DOUBLE_EQ(fused_L(i, 4), 0.0);
        EXPECT_DOUBLE_EQ(fused_R(i, 5), 0.0);
    }

    // 3. Boundary face residual across all 7 Euler/NS BC variants
    ASSERT_FALSE(mesh->get_boundary_faces().empty());
    const auto [b_elem, b_face] = mesh->get_boundary_faces()[0];
    const FaceData& bfd = mesh->get_element_face_data(b_elem, b_face);

    auto bc_noslip_iso = make_no_slip_bc(1.0, 1.0 / gamma);
    bc_noslip_iso->set_isothermal_wall_temperature(1.35 / gamma);
    const SubsonicInflowTotalData inflow_data =
        freestream_total_inflow_data(1.0, 1.0 / gamma, 0.2, gamma, 1.0, Vec2{1.0, 0.0});
    const std::vector<std::shared_ptr<BoundaryConditionEuler>> bcs = {
        make_no_slip_bc(1.0, 1.0 / gamma),
        bc_noslip_iso,
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL,
                                                 Vec4{1.0, 0.0, 0.0, 1.0 / gamma}),
        make_far_field_bc(Vec4{1.0, 0.25, 0.02, 1.0 / gamma}),
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW,
                                                 Vec4{1.0, 0.25, 0.0, 1.0 / gamma}),
        make_subsonic_inflow_total_bc(inflow_data),
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD_RIEMANN,
                                                 Vec4{1.0, 0.25, 0.02, 1.0 / gamma}),
    };
    for (size_t idx = 0; idx < bcs.size(); ++idx) {
        const DView2 ref_bi = weak_form->boundary_face_residual(b_elem, u4_L, bfd, bcs[idx], space);
        const DView2 ref_bv =
            weak_form->viscous_boundary_face_residual(b_elem, u4_L, bfd, bcs[idx], space);
        DView2 fused_b("fused_b", n_basis, 6);
        Kokkos::deep_copy(fused_b, 0.0);
        weak_form->add_laminar_boundary_face_residual_into(b_elem, u6_L, bfd, bcs[idx], space,
                                                           fused_b);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                const double rb = ref_bi(i, v) + ref_bv(i, v);
                EXPECT_NEAR(fused_b(i, v), rb, 1e-13 * (1.0 + std::abs(rb)))
                    << "bc idx=" << idx << " i=" << i << " v=" << v;
            }
            EXPECT_DOUBLE_EQ(fused_b(i, 4), 0.0);
            EXPECT_DOUBLE_EQ(fused_b(i, 5), 0.0);
        }
    }
}
