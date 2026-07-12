/**
 * @file local_stability_rate_test.cpp
 * @brief Hand-derived tests for EulerWeakFormulation::compute_local_stability_rate and
 * NavierStokesWeakFormulation's viscous-aware override, plus TimestepController and
 * SSPRK3TimeIntegrator behavior -- the correctness gate for the corrected CFL/local-time-
 * stepping architecture (see the plan this session: the previous formula under-reported the
 * true explicit stability limit by ~70-100x, confirmed empirically on the turbulent channel
 * flow case).
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/time_integration/time_integrator_base.hpp>
#include <dgfem/time_integration/timestep_controller_base.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>
#include <dgfem/weak_forms/spalart_allmaras_model.hpp>
#include <dgfem/weak_forms/spalart_allmaras_weak_formulation.hpp>

#include <memory>

#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;
using namespace testing;

namespace {

// Order-1 triangle, monomial basis: phi_0 == 1, so setting only mode 0 (and leaving modes 1,2
// at their Kokkos-default-zero value) reproduces a spatially-constant field exactly -- same
// convention as make_constant_coeffs in navier_stokes_weak_formulation_test.cpp.
DView2 make_constant_coeffs(int n_basis, const Vec4& conserved_state) {
    DView2 coeffs("coeffs", n_basis, 4);
    for (int v = 0; v < 4; ++v) {
        coeffs(0, v) = conserved_state[v];
    }
    return coeffs;
}

}  // namespace

TEST(LocalStabilityRateTest, EulerAdvectiveRateMatchesHandDerivedValue) {
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr double h_elem = 0.1;

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);
    int n_basis = space->get_basis()->get_n_basis();

    Vec4 cons = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DView2 u_coeffs = make_constant_coeffs(n_basis, cons);

    EulerWeakFormulation wf(gamma);
    const auto& elem_data = mesh->get_element_data(0);
    double rate = wf.compute_local_stability_rate(0, u_coeffs, elem_data, space, h_elem);

    // Hand-derived: c = sqrt(gamma*p/rho) = sqrt(1.4) = 1.18321..., wave_speed = u0 + c,
    // rate = (2*p+1)*wave_speed/h_elem with p=1 (order-1 mesh) -> (2*1+1) = 3.
    double c = std::sqrt(gamma * p0 / rho0);
    double expected = 3.0 * (u0 + c) / h_elem;
    EXPECT_NEAR(rate, expected, 1e-8);
}

TEST(LocalStabilityRateTest, NavierStokesAddsViscousRateOnTopOfAdvective) {
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr double mu = 1.0e-3, prandtl = 0.72, sigma0 = 5.0;
    constexpr double h_elem = 0.1;

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);
    int n_basis = space->get_basis()->get_n_basis();

    Vec4 cons = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DView2 u_coeffs = make_constant_coeffs(n_basis, cons);  // uniform -> zero grad -> mu_t = 0

    NavierStokesWeakFormulation wf(gamma, mu, prandtl, sigma0);
    const auto& elem_data = mesh->get_element_data(0);
    double rate = wf.compute_local_stability_rate(0, u_coeffs, elem_data, space, h_elem);

    double c = std::sqrt(gamma * p0 / rho0);
    double advective = 3.0 * (u0 + c) / h_elem;

    // mu_t = 0 (uniform state, zero strain rate) -> mu_eff = mu.
    // nu_momentum = (4/3)*mu/rho = 1.33333e-3
    // nu_energy = gamma*(mu/prandtl)/rho = 1.4*(1e-3/0.72) = 1.94444e-3 -- the larger of the two.
    double nu_momentum = (4.0 / 3.0) * mu / rho0;
    double nu_energy = gamma * (mu / prandtl) / rho0;
    double nu_eff = std::max(nu_momentum, nu_energy);
    // (p+1)^4 with p=1 -> 2^4 = 16; c_sigma = max(sigma0, 1.0) = 5.0.
    double viscous = 5.0 * 16.0 * nu_eff / (h_elem * h_elem);
    double expected = advective + viscous;

    EXPECT_NEAR(rate, expected, 1e-6);
    // Sanity: the viscous term must be a real, non-negligible addition (this is the whole point
    // of the fix -- the previous formula omitted it entirely).
    EXPECT_GT(rate, advective * 1.01);
}

TEST(SourceJacobianDiagTest, EulerAndPlainNavierStokesDefaultToAllZero) {
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, u0 = 0.3, p0 = 1.0;
    constexpr double mu = 1.0e-3, prandtl = 0.72, sigma0 = 5.0;

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 4);
    int n_basis = space->get_basis()->get_n_basis();

    Vec4 cons = primitive_to_conserved(Vec4{rho0, u0, 0.0, p0}, gamma);
    DView2 u_coeffs = make_constant_coeffs(n_basis, cons);
    const auto& elem_data = mesh->get_element_data(0);

    EulerWeakFormulation euler_wf(gamma);
    DynVec euler_diag = euler_wf.compute_source_jacobian_diag(0, u_coeffs, elem_data, space);
    ASSERT_EQ(euler_diag.size(), 4);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(euler_diag[v], 0.0, 1e-12);
    }

    NavierStokesWeakFormulation ns_wf(gamma, mu, prandtl, sigma0);
    DynVec ns_diag = ns_wf.compute_source_jacobian_diag(0, u_coeffs, elem_data, space);
    ASSERT_EQ(ns_diag.size(), 4);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(ns_diag[v], 0.0, 1e-12);
    }
}

TEST(LocalStabilityRateTest, SpalartAllmarasAddsExtraDiffusiveRateWhenNuTildeIsZero) {
    // With nu_tilde=0 exactly: chi=0 -> fv1=0 -> mu_t=0, so the INHERITED
    // NavierStokesWeakFormulation base-class portion of SA's rate is identical to a PLAIN NS
    // instance's rate (both mu_t=0) -- isolating JUST the extra diffusive-rate term this override
    // adds (destruction is also exactly 0 here, since it's proportional to nu_tilde). This is the
    // same "zero out the eddy-viscosity-dependent term to isolate a hand-derived addition" trick
    // KOmegaSSTStabilityRateAddsSourceReactionRateOnTopOfNavierStokes uses via k=0.
    //
    // UNLIKE k-omega SST (whose own diffusivity provably never exceeds the mean-flow's bound, so
    // no extra viscous-rate term is needed), SA's own diffusivity (mu+rho*nu_tilde)/sigma with
    // sigma=2/3 CAN exceed it -- see SpalartAllmarasWeakFormulation::compute_local_stability_rate's
    // doc comment -- so this override must add an explicit extra term, confirmed here.
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, p0 = 1.0;
    constexpr double mu = 1.0e-4, prandtl = 0.72, sigma0 = 5.0;
    constexpr double h_elem = 0.1;

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 5);
    int n_basis = space->get_basis()->get_n_basis();

    DView2 u_coeffs("u_coeffs", n_basis, 5);
    Vec4 cons = primitive_to_conserved(Vec4{rho0, 0.0, 0.0, p0}, gamma);
    for (int v = 0; v < 4; ++v) {
        u_coeffs(0, v) = cons[v];
    }
    u_coeffs(0, 4) = 0.0;  // rho*nu_tilde = 0

    std::vector<double> wall_distance(mesh->get_n_elements(), 1.0);
    SpalartAllmarasWeakFormulation sa_wf(gamma, mu, prandtl, sigma0, wall_distance);
    NavierStokesWeakFormulation ns_wf(gamma, mu, prandtl, sigma0);
    const auto& elem_data = mesh->get_element_data(0);

    double sa_rate = sa_wf.compute_local_stability_rate(0, u_coeffs, elem_data, space, h_elem);
    double ns_rate = ns_wf.compute_local_stability_rate(0, u_coeffs, elem_data, space, h_elem);

    SAModelConstants c;
    const double nu = mu / rho0;
    const double c_sigma = std::max(sigma0, 1.0);
    const double expected_extra =
        c_sigma * 16.0 * (nu / c.sigma) / (h_elem * h_elem);  // (p+1)^4=16
    EXPECT_NEAR(sa_rate - ns_rate, expected_extra, 1e-6);
}

TEST(SourceJacobianDiagTest, SpalartAllmarasMatchesHandDerivedDestructionLinearization) {
    // Integration-style check (the pure sa_* formulas are independently hand-derived-value-tested
    // in spalart_allmaras_model_test.cpp): confirms the class correctly threads the extracted
    // state, molecular viscosity, and wall distance into those already-validated functions, by
    // reassembling the same expected value here from the same pure functions with the same
    // inputs, mirroring KOmegaSSTMatchesHandDerivedDestructionLinearization's role.
    constexpr double gamma = 1.4;
    constexpr double rho0 = 1.0, p0 = 1.0;
    constexpr double mu = 1.0e-4, prandtl = 0.72, sigma0 = 5.0;
    constexpr double nu_tilde0 = 1.0e-4;  // chi=1
    constexpr double y_w = 1.0;

    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(mesh->get_element_type(), 1, "monomial");
    mesh->initialize_dg_space(space, 5);
    int n_basis = space->get_basis()->get_n_basis();

    DView2 u_coeffs("u_coeffs", n_basis, 5);
    Vec4 cons = primitive_to_conserved(Vec4{rho0, 0.0, 0.0, p0}, gamma);
    for (int v = 0; v < 4; ++v) {
        u_coeffs(0, v) = cons[v];
    }
    u_coeffs(0, 4) = rho0 * nu_tilde0;

    std::vector<double> wall_distance(mesh->get_n_elements(), y_w);
    SpalartAllmarasWeakFormulation wf(gamma, mu, prandtl, sigma0, wall_distance);
    const auto& elem_data = mesh->get_element_data(0);

    DynVec diag = wf.compute_source_jacobian_diag(0, u_coeffs, elem_data, space);
    ASSERT_EQ(diag.size(), 5);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(diag[v], 0.0, 1e-15) << "index " << v;
    }

    // Reassemble the expected value from the same pure functions (uniform state -> vorticity=0).
    SAModelConstants c;
    const double nu = mu / rho0;
    const double chi = sa_chi(nu_tilde0, nu);
    const double fv1 = sa_fv1(chi, c.cv1);
    const double fv2 = sa_fv2(chi, fv1);
    const double s_bar = sa_s_bar(nu_tilde0, fv2, y_w, c.karman);
    const double s_hat = sa_s_hat(/*omega_vorticity=*/0.0, s_bar);
    const double r = sa_r(nu_tilde0, s_hat, y_w, c.karman);
    const double g = sa_g(r, c.cw2);
    const double fw = sa_fw(g, c.cw3);
    const double cw1 = sa_cw1(c);
    const double expected_diag4 = -2.0 * cw1 * fw * nu_tilde0 / (y_w * y_w);

    EXPECT_NEAR(diag[4], expected_diag4, std::abs(expected_diag4) * 1e-6 + 1e-15);
    // Sanity: destruction linearization must be strictly dissipative (<=0), matching the point-
    // implicit integrator's contract (source_jacobian_diag_func entries are <= 0 by contract).
    EXPECT_LE(diag[4], 0.0);
}

TEST(TimestepControllerTest, GlobalControllerReturnsSameDtEverywhereEqualToTheMostRestrictive) {
    GlobalTimestepController controller;
    std::vector<double> rates{10.0, 40.0, 20.0};
    auto dt = controller.compute_dt(rates, /*target_cfl=*/0.8);
    ASSERT_EQ(dt.size(), 3u);
    double expected = 0.8 / 40.0;
    for (double d : dt) {
        EXPECT_NEAR(d, expected, 1e-12);
    }
}

TEST(TimestepControllerTest, LocalControllerReturnsPerElementDt) {
    LocalTimestepController controller;
    std::vector<double> rates{10.0, 40.0, 20.0};
    auto dt = controller.compute_dt(rates, /*target_cfl=*/0.8);
    ASSERT_EQ(dt.size(), 3u);
    EXPECT_NEAR(dt[0], 0.8 / 10.0, 1e-12);
    EXPECT_NEAR(dt[1], 0.8 / 40.0, 1e-12);
    EXPECT_NEAR(dt[2], 0.8 / 20.0, 1e-12);
}

TEST(TimestepControllerTest, LocalControllerOnUniformRatesMatchesGlobalController) {
    // Invariant from the plan: on a mesh where every element has the same stability rate, Local
    // and Global must agree exactly (Local's per-element dt collapses to the same single value
    // Global would pick).
    GlobalTimestepController global_controller;
    LocalTimestepController local_controller;
    std::vector<double> rates{25.0, 25.0, 25.0, 25.0};
    auto dt_global = global_controller.compute_dt(rates, 0.7);
    auto dt_local = local_controller.compute_dt(rates, 0.7);
    ASSERT_EQ(dt_global.size(), dt_local.size());
    for (size_t i = 0; i < dt_global.size(); ++i) {
        EXPECT_NEAR(dt_global[i], dt_local[i], 1e-12);
    }
}

TEST(TimeIntegratorTest, SSPRK3WithUniformDtMatchesHandComputedForwardEulerFirstStage) {
    // A minimal, exact check of the RK3 formula's first stage (u^(1) = u^n + dt*L(u^n)) with a
    // trivial constant rhs_func, using a uniform per-element dt -- confirms the per-element-dt
    // generalization reduces to the same arithmetic as the original scalar-dt formula for a
    // single-element, single-stage-relevant check. (Full multi-stage agreement with the
    // pre-existing SSP_RK::step_rk3 is exercised indirectly by the zero-regression full test
    // suite, since CompressibleDGSolverBase::time_step_ssp_rk3 now delegates through this exact
    // class for every existing solve() call site.)
    SSPRK3TimeIntegrator integrator;
    std::vector<DView2> u_n(1, DView2("u", 1, 1));
    u_n[0](0, 0) = 2.0;
    std::vector<double> dt{0.1};

    ResidualContext ctx;
    ctx.rhs_func = [](const std::vector<DView2>& u) {
        std::vector<DView2> result(1, DView2("k", 1, 1));
        result[0](0, 0) = 5.0;  // constant residual: du/dt = 5
        return result;
    };
    ctx.rhs_at_u_n = ctx.rhs_func(u_n);  // mandatory (ResidualContext's doc comment)

    auto result = integrator.step(u_n, dt, ctx);
    // Exact for a CONSTANT rhs (all three RK3 stages reduce to the same linear combination for
    // a state-independent right-hand side): u^(n+1) = u^n + dt*rhs, i.e. 2.0 + 0.1*5.0 = 2.5.
    EXPECT_NEAR(result[0](0, 0), 2.5, 1e-12);
}
