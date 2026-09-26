/**
 * @file body_forced_navier_stokes_weak_formulation_test.cpp
 * @brief Tests for BodyForcedNavierStokesWeakFormulation: verifies the added volumetric source
 * term (constant force in momentum, force*u work in energy) matches an independently-computed
 * quadrature integral, that it vanishes exactly when force_x=0 (reducing to the plain
 * NavierStokesWeakFormulation), and that the class -- which only overrides volume_residual (see
 * body_forced_navier_stokes_weak_formulation.cpp) -- leaves the inviscid interior/boundary face
 * residuals untouched. The tests cover the plain four-variable Navier--Stokes state.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/body_forced_navier_stokes_weak_formulation.hpp>

#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

class BodyForcedNavierStokesWeakFormulationTest : public Test {
protected:
    void SetUp() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {}
        gmsh::initialize();
    }
    void TearDown() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {}
    }
};

std::shared_ptr<BoundaryConditionEuler> make_far_field_bc(const Vec4& primitive_state) {
    return std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive_state);
}

void set_all_boundaries(std::shared_ptr<DGMesh> mesh,
                        const std::shared_ptr<BoundaryConditionEuler>& bc) {
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, bc);
    }
}

}  // namespace

TEST_F(BodyForcedNavierStokesWeakFormulationTest, ZeroForceMatchesBaseClassExactly) {
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr int kNVars = 4;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 0.2, 0.0, 0.2);

    NavierStokesWeakFormulation base_wf(gamma, 1.0e-3, 0.72, 5.0);
    BodyForcedNavierStokesWeakFormulation zero_force_wf(gamma, 1.0e-3, 0.72, 5.0, /*force_x=*/0.0);
    EXPECT_DOUBLE_EQ(zero_force_wf.get_force_x(), 0.0);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto space = mesh->get_dg_space();
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs("u_coeffs", n_basis, kNVars);
    for (int v = 0; v < kNVars; ++v) {
        u_coeffs(0, v) = mean_flow[v];
    }

    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        DView2 R_base = base_wf.volume_residual(elem, u_coeffs, elem_data, space);
        DView2 R_zero_force = zero_force_wf.volume_residual(elem, u_coeffs, elem_data, space);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < kNVars; ++v) {
                EXPECT_DOUBLE_EQ(R_zero_force(i, v), R_base(i, v))
                    << "elem " << elem << " basis " << i << " var " << v;
            }
        }
    }
}

TEST_F(BodyForcedNavierStokesWeakFormulationTest,
       AddsExpectedMomentumForceAndEnergyWorkTermFromIndependentQuadrature) {
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr double force_x = 2.5;
    constexpr int kNVars = 4;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 0.2, 0.0, 0.2);

    NavierStokesWeakFormulation base_wf(gamma, 1.0e-3, 0.72, 5.0);
    BodyForcedNavierStokesWeakFormulation forced_wf(gamma, 1.0e-3, 0.72, 5.0, force_x);
    EXPECT_DOUBLE_EQ(forced_wf.get_force_x(), force_x);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto space = mesh->get_dg_space();
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs("u_coeffs", n_basis, kNVars);
    for (int v = 0; v < kNVars; ++v) {
        u_coeffs(0, v) = mean_flow[v];
    }

    const auto& vol_quad = space->get_volume_quad();
    int n_quad = vol_quad->size();
    const DView2& phi = space->get_volume_basis_values();

    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        const DView2& J_det = elem_data.J_det_vol;
        DView2 R_base = base_wf.volume_residual(elem, u_coeffs, elem_data, space);
        DView2 R_forced = forced_wf.volume_residual(elem, u_coeffs, elem_data, space);

        for (int i = 0; i < n_basis; ++i) {
            double expected_momentum_term = 0.0;
            double expected_energy_term = 0.0;
            for (int q = 0; q < n_quad; ++q) {
                double w_q = vol_quad->weights[q] * std::abs(J_det(q, 0));
                expected_momentum_term += w_q * phi(q, i) * force_x;
                expected_energy_term += w_q * phi(q, i) * force_x * u0;
            }
            EXPECT_NEAR(R_forced(i, 1) - R_base(i, 1), expected_momentum_term, 1e-10)
                << "elem " << elem << " basis " << i;
            EXPECT_NEAR(R_forced(i, 3) - R_base(i, 3), expected_energy_term, 1e-10)
                << "elem " << elem << " basis " << i;
            // The force is only added to momentum (1) and energy (3): density (0) and the
            // y-momentum (2) rows must be untouched.
            EXPECT_DOUBLE_EQ(R_forced(i, 0), R_base(i, 0)) << "elem " << elem << " basis " << i;
            EXPECT_DOUBLE_EQ(R_forced(i, 2), R_base(i, 2)) << "elem " << elem << " basis " << i;
        }
    }
}

TEST_F(BodyForcedNavierStokesWeakFormulationTest,
       InteriorAndBoundaryFaceResidualsUnaffectedByBodyForce) {
    // BodyForcedNavierStokesWeakFormulation::volume_residual is the ONLY method it overrides
    // (see body_forced_navier_stokes_weak_formulation.cpp): viscous_volume_residual,
    // interior_face_residual, boundary_face_residual, viscous_interior_face_residual and
    // viscous_boundary_face_residual are all inherited unchanged from
    // NavierStokesWeakFormulation/EulerWeakFormulation, so the body force is volume-only.
    // This test confirms that inherited behavior actually holds for a nonzero force_x, rather
    // than merely asserting it by reading the source.
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr double force_x = 2.5;
    constexpr int kNVars = 4;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 0.2, 0.0, 0.2);
    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto far_field_bc = make_far_field_bc(Vec4{rho0, u0, 0.0, p0});  // primitive
    set_all_boundaries(mesh, far_field_bc);

    NavierStokesWeakFormulation base_wf(gamma, 1.0e-3, 0.72, 5.0);
    BodyForcedNavierStokesWeakFormulation forced_wf(gamma, 1.0e-3, 0.72, 5.0, force_x);

    auto space = mesh->get_dg_space();
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs("u_coeffs", n_basis, kNVars);
    for (int v = 0; v < kNVars; ++v) {
        u_coeffs(0, v) = mean_flow[v];
    }

    const auto& interior_faces = mesh->get_interior_faces();
    ASSERT_FALSE(interior_faces.empty());
    for (const auto& face : interior_faces) {
        const auto& face_data_L = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& face_data_R = mesh->get_element_face_data(face.elem_R, face.face_R);

        auto [R_base_L, R_base_R] =
            base_wf.interior_face_residual(face.elem_L, face.elem_R, u_coeffs, u_coeffs,
                                           face_data_L, face_data_R, space, face.permutation);
        auto [R_forced_L, R_forced_R] =
            forced_wf.interior_face_residual(face.elem_L, face.elem_R, u_coeffs, u_coeffs,
                                             face_data_L, face_data_R, space, face.permutation);

        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < kNVars; ++v) {
                EXPECT_DOUBLE_EQ(R_forced_L(i, v), R_base_L(i, v)) << "basis " << i << " var " << v;
                EXPECT_DOUBLE_EQ(R_forced_R(i, v), R_base_R(i, v)) << "basis " << i << " var " << v;
            }
        }
    }

    const auto& boundary_faces = mesh->get_boundary_face_data();
    ASSERT_FALSE(boundary_faces.empty());
    for (const auto& face : boundary_faces) {
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        DView2 R_base =
            base_wf.boundary_face_residual(face.elem_L, u_coeffs, face_data, face.bc_euler, space);
        DView2 R_forced = forced_wf.boundary_face_residual(face.elem_L, u_coeffs, face_data,
                                                           face.bc_euler, space);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < kNVars; ++v) {
                EXPECT_DOUBLE_EQ(R_forced(i, v), R_base(i, v)) << "basis " << i << " var " << v;
            }
        }
    }
}
