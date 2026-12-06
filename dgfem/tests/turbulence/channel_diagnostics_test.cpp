/**
 * @file channel_diagnostics_test.cpp
 * @brief Channel driver diagnostics: skin friction, wall omega, total-shear identity.
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/channel_diagnostics.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

TEST(ChannelDiagnosticsTest, SkinFrictionUsesBulkDensityNotWallDensity) {
    const double tau_w = 0.8;
    const double rho_b = 0.5;
    const double rho_w = 2.0;
    const double u_b = 3.0;
    // Reference: cf = tau_w / (0.5 rho_b U_b^2).
    EXPECT_NEAR(channel::skin_friction(tau_w, rho_b, u_b), tau_w / (0.5 * rho_b * u_b * u_b),
                1e-15);
    EXPECT_NEAR(channel::skin_friction(tau_w, rho_b, u_b) /
                    channel::skin_friction(tau_w, rho_w, u_b),
                rho_w / rho_b, 1e-14);
    EXPECT_THROW(static_cast<void>(channel::skin_friction(tau_w, 0.0, u_b)), std::invalid_argument);
}

TEST(ChannelDiagnosticsTest, WallOmegaUsesKinematicViscosityAtWallDensity) {
    const double mu = 1.0 / 180.0;
    const double tau_w = 1.0;
    const double dplus = 0.1;
    // rho_w = 1: nu = mu, u_tau = 1, so Delta_d1 = 0.1 mu.
    const double d1 = dplus * mu;
    EXPECT_NEAR(channel::wall_omega(mu, 1.0, tau_w, dplus), sst_wall_omega(mu, d1), 1e-9);
    // rho_w = 2: nu = mu/2, u_tau = sqrt(tau_w/2), Delta_d1 = dplus nu/u_tau.
    const double rho_w = 2.0;
    const double nu = mu / rho_w;
    const double d1_w = dplus * nu / std::sqrt(tau_w / rho_w);
    const double expected = 60.0 * nu / (0.075 * d1_w * d1_w);
    EXPECT_NEAR(channel::wall_omega(mu, rho_w, tau_w, dplus) / expected, 1.0, 1e-12);
    // Passing mu instead of nu at the same Delta_d1 would be wrong by exactly rho_w.
    EXPECT_NEAR(sst_wall_omega(mu, d1_w) / sst_wall_omega(nu, d1_w), rho_w, 1e-12);
    EXPECT_GT(std::abs(channel::wall_omega(mu, rho_w, tau_w, dplus) - sst_wall_omega(mu, d1_w)),
              1e-3 * expected);
}

TEST(ChannelDiagnosticsTest, UnitAssumptionGuard) {
    const double re = 180.0, mu = 1.0 / re, p = 16321.1118409;
    EXPECT_NO_THROW(channel::check_unit_assumptions(p, p, 1.0, 1.0, mu, re));
    EXPECT_NO_THROW(channel::check_unit_assumptions(p, p, 0.5, 2.0, mu, re));
    EXPECT_THROW(channel::check_unit_assumptions(2.0 * p, p, 1.0, 1.0, mu, re),
                 std::invalid_argument);
    EXPECT_THROW(channel::check_unit_assumptions(p, p, 1.0001, 1.0, mu, re), std::invalid_argument);
    EXPECT_THROW(channel::check_unit_assumptions(p, p, 1.0, 1.0, 1.01 * mu, re),
                 std::invalid_argument);
    EXPECT_THROW(channel::check_unit_assumptions(p, p, 1.0, 1.0, mu, 550.0), std::invalid_argument);
}

TEST(ChannelDiagnosticsTest, TotalShearCheckFlagsDeviationFromTheLinearProfile) {
    const double delta = 1.0;
    std::vector<double> d{0.0, 0.25, 0.5, 0.75, 1.0};
    std::vector<double> s;
    for (double v : d) {
        s.push_back(1.0 - v / delta);
    }
    EXPECT_NEAR(channel::total_shear_max_relative_deviation(d, s, delta), 0.0, 1e-15);
    EXPECT_TRUE(channel::check_total_shear_identity(d, s, delta, 1e-12));
    s[2] += 0.05;
    EXPECT_NEAR(channel::total_shear_max_relative_deviation(d, s, delta), 0.05, 1e-14);
    EXPECT_FALSE(channel::check_total_shear_identity(d, s, delta, 1e-2));
}

namespace {

// Exact laminar Poiseuille state (rho = 1, k = 0 so mu_t = 0), L2-projected onto the p = 2 basis.
DView2 poiseuille_element(const std::shared_ptr<DGMesh>& mesh, int elem_id, double force, double mu,
                          double delta, double pressure, double gamma) {
    const auto space = mesh->get_dg_space();
    const int nb = space->get_basis()->get_n_basis();
    const int nv = SSTStateLayout::N_VARIABLES;
    const auto& element = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(nb * nb, 0.0), rhs(nb * nv, 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
        const double y = element.quad_points_vol(q, 1);
        const double u = force / (2.0 * mu) * y * (2.0 * delta - y);
        const double values[6] = {1.0, u, 0.0, pressure / (gamma - 1.0) + 0.5 * u * u, 0.0, 0.0};
        for (int i = 0; i < nb; ++i) {
            for (int j = 0; j < nb; ++j) {
                mass[i * nb + j] += w * phi(q, i) * phi(q, j);
            }
            for (int v = 0; v < nv; ++v) {
                rhs[i * nv + v] += w * phi(q, i) * values[v];
            }
        }
    }
    for (int c = 0; c < nb; ++c) {
        for (int r = c + 1; r < nb; ++r) {
            const double f = mass[r * nb + c] / mass[c * nb + c];
            for (int j = c; j < nb; ++j) {
                mass[r * nb + j] -= f * mass[c * nb + j];
            }
            for (int v = 0; v < nv; ++v) {
                rhs[r * nv + v] -= f * rhs[c * nv + v];
            }
        }
    }
    DView2 coeff("poiseuille", nb, nv);
    for (int r = nb - 1; r >= 0; --r) {
        for (int v = 0; v < nv; ++v) {
            double val = rhs[r * nv + v];
            for (int j = r + 1; j < nb; ++j) {
                val -= mass[r * nb + j] * coeff(j, v);
            }
            coeff(r, v) = val / mass[r * nb + r];
        }
    }
    return coeff;
}

}  // namespace

TEST(ChannelDiagnosticsTest, TotalShearIdentityHoldsForExactPoiseuilleOnASmallMesh) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    const double delta = 1.0, height = 2.0, mu = 0.05, force = 1.0, gamma = 1.4, pressure = 1.0;
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 0.0, 0.5, 0.0, height);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), SSTStateLayout::N_VARIABLES);
    SSTBoundaryProvider unused;
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        gamma, mu, 0.72, 0.9, 5.0, [](const Vec2& x) { return std::min(x[1], 2.0 - x[1]) + 1e-3; },
        unused, 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_LOG_OMEGA, 1.0, force);

    const auto space = mesh->get_dg_space();
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const double tau_w = force * delta;
    std::vector<double> wall_distance, shear;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const DView2 coeff = poiseuille_element(mesh, e, force, mu, delta, pressure, gamma);
        const auto& element = mesh->get_element_data(e);
        const int nb = static_cast<int>(coeff.extent(0));
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            DynVec state_q(SSTStateLayout::N_VARIABLES);
            GradUDyn grad(SSTStateLayout::N_VARIABLES, Vec2{0.0, 0.0});
            for (int i = 0; i < nb; ++i) {
                const Vec2 gphi = row2(element.dphi_dx_vol, q * nb + i);
                for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                    state_q[v] += phi(q, i) * coeff(i, v);
                    grad[v][0] += coeff(i, v) * gphi[0];
                    grad[v][1] += coeff(i, v) * gphi[1];
                }
            }
            const Vec2 x = row2(element.quad_points_vol, q);
            const auto point = op->channel_point_data(state_q, grad, x);
            EXPECT_EQ(point.turbulent_viscosity, 0.0);
            const double d = std::min(x[1], height - x[1]);
            wall_distance.push_back(d);
            shear.push_back((x[1] <= delta ? 1.0 : -1.0) * point.total_shear_xy / tau_w);
        }
    }
    EXPECT_LT(channel::total_shear_max_relative_deviation(wall_distance, shear, delta), 1e-9);
    EXPECT_TRUE(channel::check_total_shear_identity(wall_distance, shear, delta, 1e-9));
}

TEST(ChannelDiagnosticsTest, WallMomentumFluxEqualsBodyForceBalanceForExactPoiseuille) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    const double delta = 1.0, height = 2.0, mu = 0.05, force = 1.0, gamma = 1.4, pressure = 1.0;
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 0.0, 0.5, 0.0, height);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), SSTStateLayout::N_VARIABLES);
    // rho = 1, p = 1, R = 1 -> isothermal wall temperature T_w = p/rho = 1.
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         Vec4{1.0, 0.0, 0.0, pressure});
    wall->set_isothermal_wall_temperature(pressure);
    mesh->set_boundary_condition_euler("Bottom", wall);
    mesh->set_boundary_condition_euler("Top", wall);
    SSTBoundaryProvider unused;
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        gamma, mu, 0.72, 0.9, 5.0, [](const Vec2& x) { return std::min(x[1], 2.0 - x[1]) + 1e-3; },
        unused, 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_LOG_OMEGA, 1.0, force);

    const double tau_w = force * delta;
    int bottom = 0, top = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Bottom" && face.bc_tag != "Top") {
            continue;
        }
        const DView2 coeff =
            poiseuille_element(mesh, face.elem_L, force, mu, delta, pressure, gamma);
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto d = op->compute_wall_momentum_flux_diagnostic(
            face.elem_L, coeff, face_data,
            mesh->get_boundary_condition_euler(face.elem_L, face.face_L), mesh->get_dg_space());
        // Outward-normal flux; the wall shear on the fluid is its negative on both walls.
        EXPECT_NEAR(-d.total() / tau_w, 1.0, 1e-9) << face.bc_tag;
        EXPECT_NEAR(-(d.laminar_consistency + d.laminar_penalty) / tau_w, 1.0, 1e-9);
        EXPECT_LT(std::abs(d.laminar_penalty), 1e-9 * tau_w) << "penalty contribution";
        EXPECT_EQ(d.turbulent_consistency, 0.0);
        EXPECT_EQ(d.turbulent_penalty, 0.0);
        (face.bc_tag == "Bottom" ? bottom : top)++;
    }
    EXPECT_GT(bottom, 0);
    EXPECT_GT(top, 0);
}
