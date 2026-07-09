/**
 * @file body_forced_k_omega_sst_weak_formulation_test.cpp
 * @brief Tests for BodyForcedKOmegaSSTWeakFormulation: verifies the added volumetric source term
 * (constant force in momentum, force*u work in energy) matches an independently-computed
 * quadrature integral, and that it vanishes exactly when force_x=0 (falls back to the base
 * class's own volume_residual unchanged).
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/solver/wall_distance.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/body_forced_k_omega_sst_weak_formulation.hpp>

#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

class BodyForcedKOmegaSSTWeakFormulationTest : public Test {
protected:
    void SetUp() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {
        }
        gmsh::initialize();
    }
    void TearDown() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {
        }
    }
};

}  // namespace

TEST_F(BodyForcedKOmegaSSTWeakFormulationTest, ZeroForceMatchesBaseClassExactly) {
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr double k0 = 0.01, omega0 = 10.0;
    constexpr int kNVars = 6;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 0.2, 0.0, 0.2);
    std::vector<double> wall_distance(mesh->get_n_elements(), 1.0);

    KOmegaSSTWeakFormulation base_wf(gamma, 1.0e-3, 0.72, 5.0, wall_distance);
    BodyForcedKOmegaSSTWeakFormulation zero_force_wf(gamma, 1.0e-3, 0.72, 5.0, wall_distance,
                                                     /*force_x=*/0.0);
    EXPECT_DOUBLE_EQ(zero_force_wf.get_force_x(), 0.0);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto space = mesh->get_dg_space();
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs("u_coeffs", n_basis, kNVars);
    for (int v = 0; v < 4; ++v) {
        u_coeffs(0, v) = mean_flow[v];
    }
    u_coeffs(0, 4) = rho0 * k0;
    u_coeffs(0, 5) = rho0 * omega0;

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

TEST_F(BodyForcedKOmegaSSTWeakFormulationTest,
      AddsExpectedMomentumForceAndEnergyWorkTermFromIndependentQuadrature) {
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr double k0 = 0.01, omega0 = 10.0;
    constexpr double force_x = 2.5;
    constexpr int kNVars = 6;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 0.2, 0.0, 0.2);
    std::vector<double> wall_distance(mesh->get_n_elements(), 1.0);

    KOmegaSSTWeakFormulation base_wf(gamma, 1.0e-3, 0.72, 5.0, wall_distance);
    BodyForcedKOmegaSSTWeakFormulation forced_wf(gamma, 1.0e-3, 0.72, 5.0, wall_distance, force_x);
    EXPECT_DOUBLE_EQ(forced_wf.get_force_x(), force_x);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    auto space = mesh->get_dg_space();
    int n_basis = space->get_basis()->get_n_basis();
    DView2 u_coeffs("u_coeffs", n_basis, kNVars);
    for (int v = 0; v < 4; ++v) {
        u_coeffs(0, v) = mean_flow[v];
    }
    u_coeffs(0, 4) = rho0 * k0;
    u_coeffs(0, 5) = rho0 * omega0;

    const auto& vol_quad = space->get_volume_quad();
    int n_quad = vol_quad->size();
    const DView2& phi = space->get_volume_basis_values();

    for (int elem = 0; elem < mesh->get_n_elements(); ++elem) {
        const auto& elem_data = mesh->get_element_data(elem);
        const DView2& J_det = elem_data.at("J_det_vol");
        DView2 R_base = base_wf.volume_residual(elem, u_coeffs, elem_data, space);
        DView2 R_forced = forced_wf.volume_residual(elem, u_coeffs, elem_data, space);

        for (int i = 0; i < n_basis; ++i) {
            double expected_momentum_term = 0.0;
            double expected_energy_term = 0.0;
            for (int q = 0; q < n_quad; ++q) {
                double w_q = vol_quad->weights[q] * std::abs(J_det(q, 0));
                expected_momentum_term += w_q * phi(q, i) * force_x;
                // Constant-coefficient IC -> u is exactly u0 at every quadrature point.
                expected_energy_term += w_q * phi(q, i) * force_x * u0;
            }
            EXPECT_NEAR(R_forced(i, 1) - R_base(i, 1), expected_momentum_term, 1e-10)
                << "elem " << elem << " basis " << i;
            EXPECT_NEAR(R_forced(i, 3) - R_base(i, 3), expected_energy_term, 1e-10)
                << "elem " << elem << " basis " << i;
            // The force is only added to momentum (1) and energy (3): every other row must be
            // untouched.
            EXPECT_DOUBLE_EQ(R_forced(i, 0), R_base(i, 0)) << "elem " << elem << " basis " << i;
            EXPECT_DOUBLE_EQ(R_forced(i, 2), R_base(i, 2)) << "elem " << elem << " basis " << i;
            EXPECT_DOUBLE_EQ(R_forced(i, 4), R_base(i, 4)) << "elem " << elem << " basis " << i;
            EXPECT_DOUBLE_EQ(R_forced(i, 5), R_base(i, 5)) << "elem " << elem << " basis " << i;
        }
    }
}
