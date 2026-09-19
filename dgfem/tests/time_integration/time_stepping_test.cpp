/**
 * @file time_stepping_test.cpp
 * @brief Direct unit tests for SSP_RK::step_rk3 (dgfem/time_integration/time_stepping.hpp).
 *
 * This header's only production consumer is AdvectionDGSolver::time_step_ssp_rk3
 * (advection_solver.cpp), which operates on a global Teuchos::RCP<TpetraMultiVector> state.
 * SSP_RK's private add_scaled()/scale() helpers are non-template overloads for exactly that
 * type, so step_rk3<SolutionType> can only be instantiated with
 * Teuchos::RCP<TpetraMultiVector> -- these tests therefore exercise the real state type
 * directly (a single-DOF serial Tpetra vector standing in for a scalar ODE state), rather than
 * going through AdvectionDGSolver or a mesh/assembler at all.
 *
 * Note: this is deliberately independent of SSPRK3TimeIntegrator
 * (time_integrator_base.cpp/hpp, exercised by local_stability_rate_test.cpp) -- that class
 * intentionally does NOT share code with SSP_RK (see time_stepping.hpp's file comment), so it
 * provides no coverage for this file.
 */

#include <cmath>
#include <dgfem/time_integration/time_stepping.hpp>
#include <dgfem/trilinos_types.hpp>

#include <functional>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

// Wrap a single scalar value in a single-DOF, single-rank TpetraMultiVector -- the smallest
// instance of SSP_RK::step_rk3's actual SolutionType (Teuchos::RCP<TpetraMultiVector>) that can
// stand in for a scalar ODE state y(t).
Teuchos::RCP<TpetraMultiVector> make_scalar_state(double value) {
    auto map = make_serial_map(1);
    DView1 v("scalar_state", 1);
    v(0) = value;
    return view_to_tpetra(v, map);
}

double get_scalar(const Teuchos::RCP<TpetraMultiVector>& u) {
    return tpetra_to_view(*u)(0);
}

using RhsFunc =
    std::function<Teuchos::RCP<TpetraMultiVector>(const Teuchos::RCP<TpetraMultiVector>&)>;

}  // namespace

TEST(SSPRKStepRK3Test, ConstantRhsAdvancesStateByExactlyRhsTimesDt) {
    // For a state-independent (constant) rhs, all three SSP-RK3 stages collapse to the same
    // linear combination as a single forward-Euler step: u^(n+1) = u^n + dt*rhs. Same sanity
    // property used for SSPRK3TimeIntegrator in local_stability_rate_test.cpp, applied here to
    // the actual SSP_RK::step_rk3 entry point.
    auto u_n = make_scalar_state(2.0);
    const double dt = 0.1;
    const double rhs_value = 5.0;

    RhsFunc rhs_func = [rhs_value](const Teuchos::RCP<TpetraMultiVector>&) {
        return make_scalar_state(rhs_value);
    };

    auto result = SSP_RK::step_rk3<Teuchos::RCP<TpetraMultiVector>>(u_n, dt, rhs_func);

    EXPECT_NEAR(get_scalar(result), 2.0 + dt * rhs_value, 1e-12);
}

TEST(SSPRKStepRK3Test, SingleStepMatchesHandDerivedThirdOrderStabilityPolynomial) {
    // dy/dt = -y, y(0) = 1. For this linear rhs, SSP-RK3's three stages reduce exactly to the
    // classical 3rd-order RK stability polynomial R(z) = 1 + z + z^2/2 + z^3/6 evaluated at
    // z = -dt, which agrees with the exact solution exp(-dt) up to and including the O(dt^3)
    // term (both are 1 - dt + dt^2/2 - dt^3/6 + ...) and first differ at O(dt^4).
    const double dt = 0.05;
    auto u_n = make_scalar_state(1.0);

    RhsFunc rhs_func = [](const Teuchos::RCP<TpetraMultiVector>& u) {
        return make_scalar_state(-get_scalar(u));
    };

    auto result = SSP_RK::step_rk3<Teuchos::RCP<TpetraMultiVector>>(u_n, dt, rhs_func);
    double numeric = get_scalar(result);

    const double z = -dt;
    double stability_poly = 1.0 + z + 0.5 * z * z + (1.0 / 6.0) * z * z * z;
    // Exact match (to round-off) against the hand-derived closed-form update -- confirms the
    // implementation performs the documented three-stage blend, not just "some" RK3 variant.
    EXPECT_NEAR(numeric, stability_poly, 1e-12);

    // And a real accuracy check against the true exact solution: the leading-order local error
    // for a 3rd-order method over one step of size dt is O(dt^4). With dt = 0.05, dt^4/24 ~=
    // 2.6e-7, so this is a tight, non-vacuous tolerance for a single step.
    double exact = std::exp(-dt);
    double expected_error_scale = std::pow(dt, 4) / 24.0;
    EXPECT_NEAR(numeric, exact, 5.0 * expected_error_scale);
}

TEST(SSPRKStepRK3Test, RepeatedStepsConvergeAtThirdOrder) {
    // Integrate dy/dt = -y from t=0 to a fixed T_final with successively halved step sizes and
    // confirm the global error shrinks like O(dt^3) (one order below the O(dt^4) local
    // truncation error, as expected for a 3rd-order one-step method applied over a fixed
    // interval with a proportionally growing number of steps).
    const double T_final = 0.5;
    const double exact_final = std::exp(-T_final);

    RhsFunc rhs_func = [](const Teuchos::RCP<TpetraMultiVector>& u) {
        return make_scalar_state(-get_scalar(u));
    };

    auto run_to_final_error = [&](int n_steps) {
        double dt = T_final / static_cast<double>(n_steps);
        auto u = make_scalar_state(1.0);
        for (int step = 0; step < n_steps; ++step) {
            u = SSP_RK::step_rk3<Teuchos::RCP<TpetraMultiVector>>(u, dt, rhs_func);
        }
        return std::abs(get_scalar(u) - exact_final);
    };

    double error_coarse = run_to_final_error(4);
    double error_mid = run_to_final_error(8);
    double error_fine = run_to_final_error(16);

    ASSERT_GT(error_coarse, 0.0);
    ASSERT_GT(error_mid, 0.0);

    double ratio_1 = error_coarse / error_mid;
    double ratio_2 = error_mid / error_fine;

    // Halving dt should shrink the error by roughly 2^3 = 8 for a 3rd-order method. Allow a
    // generous band (6-10x) to account for the finite-dt regime not yet being fully asymptotic.
    EXPECT_GT(ratio_1, 6.0);
    EXPECT_LT(ratio_1, 10.0);
    EXPECT_GT(ratio_2, 6.0);
    EXPECT_LT(ratio_2, 10.0);

    // Equivalently, the observed order log2(ratio) should be close to 3.
    double observed_order_1 = std::log2(ratio_1);
    double observed_order_2 = std::log2(ratio_2);
    EXPECT_NEAR(observed_order_1, 3.0, 0.5);
    EXPECT_NEAR(observed_order_2, 3.0, 0.5);
}
