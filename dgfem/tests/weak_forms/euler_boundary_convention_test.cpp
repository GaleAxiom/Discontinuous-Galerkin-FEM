/**
 * @file euler_boundary_convention_test.cpp
 * @brief BoundaryConditionEuler value convention: every BC type reads PRIMITIVE (rho, u, v, p).
 * Freestream preservation for each BC type: when the interior state equals the state the BC
 * describes, the assembled element residual (volume + interior faces + boundary faces) is zero.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;

namespace {

constexpr double kGamma = 1.4;

// Max |total element residual| for a spatially uniform conserved state with `bc` on every face.
double max_uniform_state_residual(const Vec4& primitive,
                                  const std::shared_ptr<BoundaryConditionEuler>& bc) {
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, bc);
    }

    const Vec4 U = primitive_to_conserved(primitive, kGamma);
    EulerWeakFormulation weak_form(kGamma);
    const int n_elem = mesh->get_n_elements();
    const int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> u(n_elem), total(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        u[e] = DView2("u", n_basis, 4);  // monomial phi_0 == 1: mode 0 alone is constant
        for (int v = 0; v < 4; ++v) {
            u[e](0, v) = U[v];
        }
        total[e] = DView2("total", n_basis, 4);
        DView2 R = weak_form.volume_residual(e, u[e], mesh->get_element_data(e), space);
        Kokkos::deep_copy(total[e], R);
    }
    for (const auto& face : mesh->get_interior_faces()) {
        auto [R_L, R_R] = weak_form.interior_face_residual(
            face.elem_L, face.elem_R, u[face.elem_L], u[face.elem_R],
            mesh->get_element_face_data(face.elem_L, face.face_L),
            mesh->get_element_face_data(face.elem_R, face.face_R), space, face.permutation);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                total[face.elem_L](i, v) += R_L(i, v);
                total[face.elem_R](i, v) += R_R(i, v);
            }
        }
    }
    for (const auto& face : mesh->get_boundary_face_data()) {
        DView2 R_bc = weak_form.boundary_face_residual(
            face.elem_L, u[face.elem_L], mesh->get_element_face_data(face.elem_L, face.face_L),
            face.bc_euler, space);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                total[face.elem_L](i, v) += R_bc(i, v);
            }
        }
    }
    double max_abs = 0.0;
    for (const auto& t : total) {
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                max_abs = std::max(max_abs, std::abs(t(i, v)));
            }
        }
    }
    return max_abs;
}

}  // namespace

TEST(EulerBoundaryConventionTest, FarFieldReadsPrimitiveStateAndPreservesFreestream) {
    const Vec4 W{1.3, 0.5, -0.25, 0.9};
    auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, W);
    EXPECT_LT(max_uniform_state_residual(W, bc), 1e-11);
}

TEST(EulerBoundaryConventionTest, FarFieldFunctionFormReadsPrimitiveState) {
    const Vec4 W{1.3, 0.5, -0.25, 0.9};
    auto bc = std::make_shared<BoundaryConditionEuler>(
        BCTypeEuler::FAR_FIELD, [W](const Vec2&) { return DynVec{W[0], W[1], W[2], W[3]}; });
    EXPECT_LT(max_uniform_state_residual(W, bc), 1e-11);
}

TEST(EulerBoundaryConventionTest, NoSlipWallReadsPrimitiveWallVelocity) {
    // Interior velocity equal to the prescribed wall velocity: the mirrored ghost equals the
    // interior state, so the uniform state is preserved. rho/p entries are ignored.
    const Vec4 W{1.3, 0.5, -0.25, 0.9};
    auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                       Vec4{123.0, W[1], W[2], 456.0});
    EXPECT_LT(max_uniform_state_residual(W, bc), 1e-11);
}

TEST(EulerBoundaryConventionTest, OutflowReadsPrimitiveBackPressure) {
    const Vec4 W{1.3, 0.5, -0.25, 0.9};
    auto bc =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, Vec4{123.0, 7.0, 8.0, W[3]});
    EXPECT_LT(max_uniform_state_residual(W, bc), 1e-11);
}

TEST(EulerBoundaryConventionTest, SlipWallPreservesFluidAtRest) {
    // The stored value is ignored; a uniform state at rest satisfies the wall condition exactly.
    const Vec4 W{1.3, 0.0, 0.0, 0.9};
    auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL,
                                                       Vec4{123.0, 7.0, 8.0, 456.0});
    EXPECT_LT(max_uniform_state_residual(W, bc), 1e-11);
}

// T6: the Rusanov wave-speed estimate took sqrt(gamma*p/rho) of a negative pressure and
// silently returned NaN. A non-physical trace must be rejected with a clear error instead.
TEST(EulerRusanovFluxTest, NegativePressureTraceThrowsClearError) {
    EulerWeakFormulation weak_form(kGamma);
    const DynVec U_ok{1.0, 0.0, 0.0, 2.5};   // rho=1, p=1
    const DynVec U_bad{1.0, 2.0, 0.0, 1.0};  // p = 0.4*(1 - 0.5*4) = -0.4
    const Vec2 n{1.0, 0.0};
    for (const bool bad_on_left : {true, false}) {
        try {
            const DynVec F = bad_on_left ? weak_form.rusanov_flux(U_bad, U_ok, n)
                                         : weak_form.rusanov_flux(U_ok, U_bad, n);
            ADD_FAILURE() << "expected an exception, got flux[0]=" << F[0]
                          << " (bad_on_left=" << bad_on_left << ")";
        } catch (const std::runtime_error& e) {
            const std::string msg = e.what();
            EXPECT_NE(msg.find("pressure"), std::string::npos) << msg;
        }
    }
}

TEST(EulerRusanovFluxTest, NonPositiveDensityTraceThrowsClearError) {
    EulerWeakFormulation weak_form(kGamma);
    const DynVec U_ok{1.0, 0.0, 0.0, 2.5};
    const DynVec U_bad{0.0, 0.0, 0.0, 2.5};
    EXPECT_THROW((void)weak_form.rusanov_flux(U_ok, U_bad, Vec2{1.0, 0.0}), std::runtime_error);
}
