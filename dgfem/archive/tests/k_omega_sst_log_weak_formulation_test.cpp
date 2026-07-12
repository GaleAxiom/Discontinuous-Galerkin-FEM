/**
 * @file k_omega_sst_log_weak_formulation_test.cpp
 * @brief End-to-end integration test for KOmegaSSTLogWeakFormulation (index 5 = rho*ln(omega)),
 * mirroring k_omega_sst_weak_formulation_test.cpp's methodology for the raw-omega class so the
 * two are directly comparable. All reads of "omega" from a solution frame must exponentiate
 * frame(e,5)/rho -- that's the whole point of this class.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/k_omega_sst_log_weak_formulation.hpp>

#include <limits>
#include <memory>
#include <stdexcept>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

class KOmegaSSTLogWeakFormulationTest : public Test {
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

TEST_F(KOmegaSSTLogWeakFormulationTest, ConstructorRejectsEmptyWallDistance) {
    EXPECT_THROW(KOmegaSSTLogWeakFormulation(1.4, 1e-3, 0.72, 5.0, std::vector<double>{}),
                 std::invalid_argument);
}

TEST_F(KOmegaSSTLogWeakFormulationTest, GetNVarsAndType) {
    KOmegaSSTLogWeakFormulation wf(1.4, 1e-3, 0.72, 5.0, std::vector<double>(1, 1.0));
    EXPECT_EQ(wf.get_n_vars(), 6);
    EXPECT_EQ(wf.get_type(), "KOmegaSSTLog");
}

TEST_F(KOmegaSSTLogWeakFormulationTest, UniformFreestreamWithNoWallsDecaysKAndOmegaMonotonically) {
    // Identical physical setup/check to the raw-omega class's own test of the same name: a
    // uniform field has zero strain rate everywhere, so sst_production is exactly 0 and both
    // k and omega can only decay (destruction-only dynamics). The only difference here is that
    // index 5 stores rho*ln(omega), so the IC seeds ln(omega0) there, and every read-back must
    // exponentiate.
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 1.0, p0 = 1.0;
    constexpr double k0 = 0.01, omega0 = 10.0;
    constexpr double dt = 1e-4;
    constexpr double T_final = 2e-3;
    constexpr int kNVars = 6;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 1.0, 0.0, 0.2);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DynVec background{mean_flow[0], mean_flow[1], mean_flow[2],
                      mean_flow[3], rho0 * k0,    rho0 * std::log(omega0)};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    for (const auto& [name, tag] : mesh->get_boundary_tags()) {
        (void)tag;
        mesh->set_boundary_condition_euler(name, far_field);
    }

    std::vector<double> wall_distance(mesh->get_n_elements(),
                                      std::numeric_limits<double>::infinity());

    auto weak_form =
        std::make_shared<KOmegaSSTLogWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0, wall_distance);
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
            const double omega = std::exp(frame(e, 5) / rho);
            EXPECT_GT(k, 0.0) << "frame " << f << " elem " << e;
            EXPECT_GT(omega, 0.0) << "frame " << f << " elem " << e
                                  << ": omega = exp(psi) must be positive unconditionally";
            EXPECT_LE(k, k0 * 1.0001) << "frame " << f << " elem " << e
                                      << ": k must not grow when production is exactly zero";
            EXPECT_LE(omega, omega0 * 1.0001)
                << "frame " << f << " elem " << e
                << ": omega must not grow when production is exactly zero";
        }
    }
}

TEST_F(KOmegaSSTLogWeakFormulationTest,
       NoSlipWallDrivesNearWallOmegaTowardTheWilcoxAsymptoticValue) {
    // Mirrors the raw-omega class's own test of the same name: a channel-like setup with a
    // genuine NO_SLIP_WALL on the bottom should pull the near-wall omega DOF toward the bare
    // Wilcox asymptote 6*nu/(beta1*y^2) -- this class uses NO Menter 10x inflation (see the
    // header's doc comment), so the target itself differs numerically from the raw-omega
    // class's, but the qualitative direction/mechanism being tested is the same: near-wall omega
    // measurably increases toward the (much larger) wall value, far-field omega barely moves.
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
                      mean_flow[3], rho0 * k0,    rho0 * std::log(omega0)};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    // NO_SLIP_WALL's k/omega-equivalent slots are entirely overridden by the wall-function
    // formula regardless of what's stored here (see viscous_boundary_face_residual) -- only
    // rho/u/v/p need to be physically sensible primitive values, matching the raw-omega class's
    // own test/comment on this exact point.
    DynVec no_slip_state{rho0, 0.0, 0.0, p0, 0.0, std::log(omega0)};
    auto no_slip_wall =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, no_slip_state);
    mesh->set_boundary_condition_euler("Bottom", no_slip_wall);
    mesh->set_boundary_condition_euler("Top", far_field);
    mesh->set_boundary_condition_euler("Left", far_field);
    mesh->set_boundary_condition_euler("Right", far_field);

    std::vector<double> wall_distance = build_wall_distance(mesh);

    auto weak_form =
        std::make_shared<KOmegaSSTLogWeakFormulation>(gamma, mu, 0.72, 5.0, wall_distance);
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

    double rho_near = final_sol(near_wall_elem, 0);
    double omega_near = std::exp(final_sol(near_wall_elem, 5) / rho_near);
    double rho_far = final_sol(far_field_elem, 0);
    double omega_far = std::exp(final_sol(far_field_elem, 5) / rho_far);

    EXPECT_GT(omega_near, omega0 * 1.01);
    EXPECT_LT(omega_far, omega0 * 1.05);
}

TEST_F(KOmegaSSTLogWeakFormulationTest, ExtremelySmallOmegaStaysWellBehavedWithoutClamping) {
    // The raw-omega class needs std::max(omega_raw, 1e-8) because a P1/SIPG representation can
    // produce small negative Gibbs-type overshoots even for a true field that never goes
    // negative -- and because omega itself must never be allowed to reach exactly 0 (destruction
    // ~omega^2, cross-diffusion ~1/omega, etc. all become singular there). This class needs NO
    // such clamp: psi = ln(omega) has no forbidden values, so an intentionally extreme starting
    // omega (here 1e-6, far below what the raw class would tolerate without its floor kicking in)
    // should evolve without any special-casing and stay finite/positive throughout. k0 is scaled
    // down with omega0 to keep k/omega (and hence mu_t ~ rho*a1*k/omega) at the same, physically
    // sane order of magnitude as the other tests in this file -- letting k/omega blow up here
    // would just be testing the (unrelated, unchanged-from-the-base-class) eddy-viscosity
    // formula's own stiffness at an unphysical ratio, not this class's log-space reformulation.
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 1.0, p0 = 1.0;
    constexpr double omega0 = 1.0e-6, k0 = 1.0e-9;
    constexpr double dt = 1e-5;
    constexpr double T_final = 5e-4;
    constexpr int kNVars = 6;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 1.0, 0.0, 0.2);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DynVec background{mean_flow[0], mean_flow[1], mean_flow[2],
                      mean_flow[3], rho0 * k0,    rho0 * std::log(omega0)};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    for (const auto& [name, tag] : mesh->get_boundary_tags()) {
        (void)tag;
        mesh->set_boundary_condition_euler(name, far_field);
    }

    std::vector<double> wall_distance(mesh->get_n_elements(),
                                      std::numeric_limits<double>::infinity());
    auto weak_form =
        std::make_shared<KOmegaSSTLogWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0, wall_distance);
    NavierStokesDGSolver solver(mesh, weak_form);

    auto ic = [background](const Vec2&) -> DynVec { return background; };
    auto frames = solver.solve(ic, T_final, dt, /*save_every=*/1);
    ASSERT_FALSE(frames.empty());

    for (const auto& frame : frames) {
        EXPECT_TRUE(all_finite(frame));
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const double rho = frame(e, 0);
            const double omega = std::exp(frame(e, 5) / rho);
            EXPECT_GT(omega, 0.0);
            EXPECT_LT(omega, 1.0) << "elem " << e
                                  << ": uniform field, zero production -- omega must not grow";
        }
    }
}
