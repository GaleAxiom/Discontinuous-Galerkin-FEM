/**
 * @file k_omega_sst_v_weak_formulation_test.cpp
 * @brief End-to-end integration test for KOmegaSSTVWeakFormulation (the vorticity-source-term
 * SST-V variant), mirroring k_omega_sst_weak_formulation_test.cpp's methodology.
 */

#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/k_omega_sst_v_weak_formulation.hpp>

#include <limits>
#include <memory>
#include <stdexcept>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

class KOmegaSSTVWeakFormulationTest : public Test {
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

}  // namespace

TEST_F(KOmegaSSTVWeakFormulationTest, ConstructorRejectsEmptyWallDistance) {
    EXPECT_THROW(KOmegaSSTVWeakFormulation(1.4, 1e-3, 0.72, 5.0, std::vector<double>{}),
                 std::invalid_argument);
}

TEST_F(KOmegaSSTVWeakFormulationTest, GetNVarsAndType) {
    KOmegaSSTVWeakFormulation wf(1.4, 1e-3, 0.72, 5.0, std::vector<double>(1, 1.0));
    EXPECT_EQ(wf.get_n_vars(), 6);
    EXPECT_EQ(wf.get_type(), "KOmegaSSTV");
}

TEST_F(KOmegaSSTVWeakFormulationTest, UniformFreestreamWithNoWallsDecaysKAndOmegaMonotonically) {
    // A uniform field has zero velocity gradients everywhere (both strain rate AND vorticity are
    // exactly 0), so sst_production_v is exactly 0 and both k and omega can only decay
    // (destruction-only dynamics) -- same physical setup/check as the base class's own test of
    // the same name.
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 1.0, p0 = 1.0;
    constexpr double k0 = 0.01, omega0 = 10.0;
    constexpr double dt = 1e-4;
    constexpr double T_final = 2e-3;
    constexpr int kNVars = 6;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 1.0, 0.0, 0.2);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DynVec background{mean_flow[0], mean_flow[1], mean_flow[2],
                      mean_flow[3], rho0 * k0,    rho0 * omega0};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    for (const auto& [name, tag] : mesh->get_boundary_tags()) {
        (void)tag;
        mesh->set_boundary_condition_euler(name, far_field);
    }

    std::vector<double> wall_distance(mesh->get_n_elements(),
                                      std::numeric_limits<double>::infinity());

    auto weak_form =
        std::make_shared<KOmegaSSTVWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0, wall_distance);
    NavierStokesDGSolver solver(mesh, weak_form);

    auto ic = [background](const Vec2&) -> DynVec { return background; };
    auto frames = solver.solve(ic, T_final, dt, /*save_every=*/1);
    ASSERT_FALSE(frames.empty());

    for (const auto& frame : frames) {
        EXPECT_TRUE(all_finite(frame));
    }

    for (size_t f = 0; f < frames.size(); ++f) {
        const auto& frame = frames[f];
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const double rho = frame(e, 0);
            const double k = frame(e, 4) / rho;
            const double omega = frame(e, 5) / rho;
            EXPECT_LE(k, k0 * 1.0001) << "frame " << f << " elem " << e
                                      << ": k must not grow when production is exactly zero";
            EXPECT_LE(omega, omega0 * 1.0001)
                << "frame " << f << " elem " << e
                << ": omega must not grow when production is exactly zero";
        }
    }
}

TEST_F(KOmegaSSTVWeakFormulationTest, NoSlipWallDrivesNearWallOmegaTowardTheWilcoxAsymptoticValue) {
    // Mirrors the base class's own test of the same name: this class reuses the wall BC
    // (omega_wall = 10*(6*nu)/(beta1*y^2)) UNCHANGED from KOmegaSSTWeakFormulation, so the same
    // qualitative check applies -- near-wall omega should measurably increase toward the (much
    // larger) wall value, far-field omega should barely move.
    constexpr double gamma = 1.4;
    constexpr double mu = 1.0e-3;
    constexpr double rho0 = 1.0, u0 = 1.0, p0 = 1.0;
    constexpr double k0 = 0.01, omega0 = 10.0;
    constexpr double dt = 1e-4;
    constexpr double T_final = 5e-3;
    constexpr int kNVars = 6;
    constexpr double dx = 0.1;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, dx, kNVars, 0.0, 1.0, 0.0, 0.5);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DynVec background{mean_flow[0], mean_flow[1], mean_flow[2],
                      mean_flow[3], rho0 * k0,    rho0 * omega0};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    DynVec no_slip_state{rho0, 0.0, 0.0, p0, 0.0, omega0};
    auto no_slip_wall =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, no_slip_state);
    mesh->set_boundary_condition_euler("Bottom", no_slip_wall);
    mesh->set_boundary_condition_euler("Top", far_field);
    mesh->set_boundary_condition_euler("Left", far_field);
    mesh->set_boundary_condition_euler("Right", far_field);

    std::vector<double> wall_distance = build_wall_distance(mesh);

    auto weak_form =
        std::make_shared<KOmegaSSTVWeakFormulation>(gamma, mu, 0.72, 5.0, wall_distance);
    NavierStokesDGSolver solver(mesh, weak_form);

    auto ic = [background](const Vec2&) -> DynVec { return background; };
    auto frames = solver.solve(ic, T_final, dt, /*save_every=*/1000);
    ASSERT_FALSE(frames.empty());
    const DView2& final_sol = frames.back();
    EXPECT_TRUE(all_finite(final_sol));

    int near_wall_elem = -1, far_field_elem = -1;
    double min_y = std::numeric_limits<double>::max();
    double max_y = std::numeric_limits<double>::lowest();
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double y_c = 0.0;
        for (int i = 0; i < n_verts; ++i) {
            y_c += vertices(i, 1);
        }
        y_c /= n_verts;
        if (y_c < min_y) {
            min_y = y_c;
            near_wall_elem = e;
        }
        if (y_c > max_y) {
            max_y = y_c;
            far_field_elem = e;
        }
    }
    ASSERT_GE(near_wall_elem, 0);
    ASSERT_GE(far_field_elem, 0);

    double omega_near = final_sol(near_wall_elem, 5) / final_sol(near_wall_elem, 0);
    double omega_far = final_sol(far_field_elem, 5) / final_sol(far_field_elem, 0);

    EXPECT_GT(omega_near, omega0 * 1.01);
    EXPECT_LT(omega_far, omega0 * 1.05);
}
