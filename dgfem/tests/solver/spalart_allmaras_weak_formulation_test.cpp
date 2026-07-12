/**
 * @file spalart_allmaras_weak_formulation_test.cpp
 * @brief End-to-end integration test for SpalartAllmarasWeakFormulation, exercising the full
 * class through a real solver run (not just the pure model math already covered by
 * spalart_allmaras_model_test.cpp), mirroring k_omega_sst_weak_formulation_test.cpp's exact
 * methodology.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/utils/example_helpers.hpp>
#include <dgfem/weak_forms/spalart_allmaras_model.hpp>
#include <dgfem/weak_forms/spalart_allmaras_weak_formulation.hpp>

#include <limits>
#include <memory>
#include <stdexcept>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

class SpalartAllmarasWeakFormulationTest : public Test {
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

TEST_F(SpalartAllmarasWeakFormulationTest, ConstructorRejectsEmptyWallDistance) {
    EXPECT_THROW(SpalartAllmarasWeakFormulation(1.4, 1e-3, 0.72, 5.0, std::vector<double>{}),
                 std::invalid_argument);
}

TEST_F(SpalartAllmarasWeakFormulationTest, GetNVarsAndType) {
    SpalartAllmarasWeakFormulation wf(1.4, 1e-3, 0.72, 5.0, std::vector<double>(1, 1.0));
    EXPECT_EQ(wf.get_n_vars(), 5);
    EXPECT_EQ(wf.get_type(), "SpalartAllmaras");
}

TEST_F(SpalartAllmarasWeakFormulationTest,
       PublicMuTDiagnosticWrapperReturnsNonzeroValueNotTheInertBaseClassDefault) {
    // Regression lock for a real compatibility gap found while wiring this class into the shared
    // channel_flow_diagnostics.hpp module: NavierStokesWeakFormulation::
    // compute_turbulent_viscosity_diagnostic (used by compute_total_stress_linearity) calls
    // get_turbulent_viscosity directly, NOT compute_local_mu_t -- so this class MUST override
    // get_turbulent_viscosity itself (not just compute_local_mu_t) or that shared diagnostic
    // would silently read mu_t=0 for every SA solve, corrupting the total-stress-linearity check
    // without any visible error.
    constexpr double mu = 1.0e-4;
    constexpr double rho = 1.0;
    constexpr double nu_tilde = 1.0e-4;  // chi=1
    SpalartAllmarasWeakFormulation wf(1.4, mu, 0.72, 5.0, std::vector<double>(1, 1.0));

    double mu_t = wf.compute_turbulent_viscosity_diagnostic(/*elem_id=*/0, rho, /*k=*/nu_tilde,
                                                            /*omega=*/0.0, /*strain_rate=*/0.0);
    EXPECT_GT(mu_t, 0.0);

    const double chi = sa_chi(nu_tilde, mu / rho);
    const double fv1 = sa_fv1(chi, SAModelConstants{}.cv1);
    const double expected = sa_eddy_viscosity(rho, nu_tilde, fv1);
    EXPECT_NEAR(mu_t, expected, 1e-15);
}

TEST_F(SpalartAllmarasWeakFormulationTest, UniformFreestreamWithNoWallsLeavesNuTildeUnchanged) {
    // A uniform (spatially constant) rho/u/v/p/nu_tilde field is an exact steady Euler/NS
    // solution regardless of mu_t (zero velocity gradient -> zero viscous stress, zero
    // vorticity). Unlike k-omega SST (whose destruction term beta_star*rho*k*omega is ALWAYS
    // active regardless of wall distance), SA's production (cb1*S_hat*nu_tilde, S_hat=Omega+S_bar)
    // and destruction (cw1*fw*(nu_tilde/d)^2) BOTH vanish identically when vorticity=0 AND wall
    // distance=infinity (S_bar -> 0, and nu_tilde/d -> 0) -- so nu_tilde must stay EXACTLY
    // constant, not just decay. This is a genuine, analytically-derived correctness check that
    // production and destruction are both wired with the correct wall-distance/vorticity
    // dependence, not just "didn't crash."
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 1.0, p0 = 1.0;
    constexpr double nu_tilde0 = 0.003;  // ~3*nu for mu=1e-3, rho=1 -> nu=1e-3
    constexpr double dt = 1e-4;
    constexpr double T_final = 2e-3;
    constexpr int kNVars = 5;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, 0.1, kNVars, 0.0, 1.0, 0.0, 0.2);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DynVec background{mean_flow[0], mean_flow[1], mean_flow[2], mean_flow[3], rho0 * nu_tilde0};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    for (const auto& [name, tag] : mesh->get_boundary_tags()) {
        (void)tag;
        mesh->set_boundary_condition_euler(name, far_field);
    }

    // No NO_SLIP_WALL faces at all -> every element is infinitely far from any wall -- sa_s_bar/
    // sa_destruction handle this gracefully (nu_tilde/d^2 -> 0 as d->infinity).
    std::vector<double> wall_distance(mesh->get_n_elements(),
                                      std::numeric_limits<double>::infinity());

    auto weak_form =
        std::make_shared<SpalartAllmarasWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0, wall_distance);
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
            const double nu_tilde = frame(e, 4) / rho;
            EXPECT_NEAR(nu_tilde, nu_tilde0, nu_tilde0 * 1e-3)
                << "frame " << f << " elem " << e
                << ": nu_tilde must stay exactly constant when production and destruction are "
                   "both identically zero";
        }
    }
}

TEST_F(SpalartAllmarasWeakFormulationTest, NoSlipWallDrivesNearWallNuTildeTowardZero) {
    // A channel-like setup with a genuine NO_SLIP_WALL on the bottom: the SIPG penalty at that
    // boundary face pulls the near-wall nu_tilde DOF toward SA's exact wall condition
    // nu_tilde_wall=0 (see viscous_boundary_face_residual's NO_SLIP_WALL branch) -- measurably
    // SMALLER than the free-stream value, unlike k-omega's omega (which is pulled toward a LARGER
    // near-wall target). This checks the wall BC is actually wired in with the correct
    // sign/direction of effect.
    constexpr double gamma = 1.4;
    constexpr double mu = 1.0e-3;
    constexpr double rho0 = 1.0, u0 = 1.0, p0 = 1.0;
    constexpr double nu_tilde0 = 0.003;
    constexpr double dt = 1e-4;
    constexpr double T_final = 5e-3;
    constexpr int kNVars = 5;
    constexpr double dx = 0.1;

    auto mesh = MeshSetup::create_standard_mesh(false, 1, dx, kNVars, 0.0, 1.0, 0.0, 0.5);

    Vec4 mean_flow = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DynVec background{mean_flow[0], mean_flow[1], mean_flow[2], mean_flow[3], rho0 * nu_tilde0};
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    // NO_SLIP_WALL is consumed as raw PRIMITIVE {rho,u,v,p} (plus a passive nu_tilde slot),
    // matching KOmegaSSTWeakFormulation's own test's convention -- only rho/u/v/p need to be
    // physically sensible; nu_tilde at NO_SLIP_WALL is entirely overridden by the wall condition
    // below regardless of what is stored here.
    DynVec no_slip_state{rho0, 0.0, 0.0, p0, 0.0};
    auto no_slip_wall =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL, no_slip_state);
    mesh->set_boundary_condition_euler("Bottom", no_slip_wall);
    mesh->set_boundary_condition_euler("Top", far_field);
    mesh->set_boundary_condition_euler("Left", far_field);
    mesh->set_boundary_condition_euler("Right", far_field);

    std::vector<double> wall_distance = build_wall_distance(mesh);

    auto weak_form =
        std::make_shared<SpalartAllmarasWeakFormulation>(gamma, mu, 0.72, 5.0, wall_distance);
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
    double nu_tilde_near = final_sol(near_wall_elem, 4) / rho_near;
    double rho_far = final_sol(far_field_elem, 0);
    double nu_tilde_far = final_sol(far_field_elem, 4) / rho_far;

    // The near-wall cell's nu_tilde must have moved measurably BELOW the free-stream value
    // (pulled toward the wall target of 0); the far cell, too distant from the wall to feel much
    // effect in this short a run, stays close to the unperturbed free-stream value.
    EXPECT_LT(nu_tilde_near, nu_tilde0 * 0.99);
    EXPECT_GT(nu_tilde_far, nu_tilde0 * 0.95);
}
