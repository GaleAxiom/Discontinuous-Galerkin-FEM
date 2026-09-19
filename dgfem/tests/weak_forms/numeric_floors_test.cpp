/**
 * @file numeric_floors_test.cpp
 * @brief Regression tests for the numeric safeguards used by the four supported weak forms.
 */

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/weak_forms/laplace_weak_formulation.hpp"
#include "dgfem/weak_forms/navier_stokes_weak_formulation.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"

#include <cmath>
#include <limits>
#include <memory>

#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;

TEST(NumericFloorsTest, ValuesAndRelationshipsAreLockedToDocumentedSafetyTuning) {
    EXPECT_DOUBLE_EQ(kDensityFloor, 1e-12);
    EXPECT_DOUBLE_EQ(kMeshSizeFloor, 1e-12);
    EXPECT_DOUBLE_EQ(kDensityFloor, kMeshSizeFloor);
    EXPECT_GT(kDensityFloor, 0.0);
    EXPECT_GT(kMeshSizeFloor, 0.0);
}

TEST(NumericFloorsTest, DensityFloorKeepsViscousResidualFiniteAtExactVacuumDensity) {
    ASSERT_TRUE(std::isnan(std::numeric_limits<double>::infinity() * 0.0));

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);
    const int n_basis = space->get_basis()->get_n_basis();

    NavierStokesWeakFormulation weak_form(1.4, 1.0e-3, 0.72, 5.0);
    DView2 u_coeffs("u_coeffs", n_basis, 4);
    u_coeffs(0, 0) = 0.0;
    u_coeffs(0, 1) = 0.05;
    u_coeffs(0, 2) = 0.0;
    u_coeffs(0, 3) = 1.0;

    DView2 residual = weak_form.viscous_volume_residual(
        0, u_coeffs, mesh->get_element_data(0), space);
    for (int i = 0; i < static_cast<int>(residual.extent(0)); ++i) {
        for (int v = 0; v < static_cast<int>(residual.extent(1)); ++v) {
            EXPECT_TRUE(std::isfinite(residual(i, v)));
            EXPECT_NEAR(residual(i, v), 0.0, 1e-6);
        }
    }
}

TEST(NumericFloorsTest, MeshSizeFloorClampsLaplacePenaltyParameterAtDegenerateElementSize) {
    LaplaceWeakFormulation weak_form(3.0);
    constexpr int order = 2;
    const double expected_degenerate = 3.0 * (order + 1) * (order + 1);

    EXPECT_DOUBLE_EQ(weak_form.compute_penalty_parameter(order, 0.0), expected_degenerate);
    EXPECT_DOUBLE_EQ(weak_form.compute_penalty_parameter(order, 1e-20), expected_degenerate);
    EXPECT_DOUBLE_EQ(weak_form.compute_penalty_parameter(order, 0.1),
                     expected_degenerate / 0.1);
}
