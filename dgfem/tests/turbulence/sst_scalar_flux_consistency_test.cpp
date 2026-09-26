/**
 * @file sst_scalar_flux_consistency_test.cpp
 * @brief R1 (spec L11/L12): the rho k and rho omega advective fluxes are the continuity mass flux
 *        times the upwinded specific scalar, so a uniform k and omega stay uniform when rho varies.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/sst_consistency_checks.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

constexpr double kK = 0.04;
constexpr double kOmega = 2.0;

std::shared_ptr<DGMesh> make_mesh(bool periodic, const SSTVaryingDensityState& prm) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    auto mesh = MeshCreator::create_rectangular_mesh(0.25, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), SSTStateLayout::N_VARIABLES);
    if (periodic) {
        mesh->set_periodic_boundaries("Left", "Right");
        mesh->set_periodic_boundaries("Bottom", "Top");
    } else {
        const auto bc = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::FAR_FIELD,
            Vec4{prm.density_mean, prm.velocity_x, prm.velocity_y, prm.pressure});
        for (const auto& [name, unused] : mesh->get_boundary_tags()) {
            (void)unused;
            mesh->set_boundary_condition_euler(name, bc);
        }
    }
    return mesh;
}

std::shared_ptr<SSTCoupledResidualOperator>
make_operator(SSTOmegaVariable variable = SSTOmegaVariable::RHO_OMEGA, double omega_ref = 1.0) {
    SSTBoundaryProvider boundaries = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return kK; };
        data.omega_value = [](const Vec2&) { return kOmega; };
        return data;
    };
    // d = 1e3: F1 = tanh(arg1^4) ~ 1e-12 (beta2), so the pointwise sources are uniform.
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 1.0e3; }, std::move(boundaries), 1.0,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, variable, omega_ref);
}

void expect_uniform_specific_rates(bool periodic,
                                   SSTOmegaVariable variable = SSTOmegaVariable::RHO_OMEGA,
                                   double omega_ref = 1.0, double density_amplitude = 0.2) {
    const bool log_path = variable == SSTOmegaVariable::RHO_LOG_OMEGA;
    SSTVaryingDensityState prm;
    prm.k = kK;
    prm.column5_specific = log_path ? std::log(kOmega / omega_ref) : kOmega;
    prm.density_amplitude = density_amplitude;
    auto mesh = make_mesh(periodic, prm);
    SSTCoupledSolver solver(mesh, make_operator(variable, omega_ref));
    const auto state = sst_varying_density_state(*mesh, prm);
    const SSTSpecificRateSpread spread = sst_specific_rate_spread(solver, state);

    // Exact pointwise rates: dk/dt = -beta* k omega, d omega/dt = -beta2 omega^2 and
    // d log_omega/dt = -beta2 omega.
    const double k_rate = -SSTFrozenMeanModel::beta_star() * kK * kOmega;
    const double omega_rate =
        -SSTFrozenMeanModel::beta_outer() * kOmega * (log_path ? 1.0 : kOmega);
    std::printf("[R1 %s %s omega_ref=%g amp=%g] rho rate max %.3e; k rate in [%.15e, %.15e] "
                "(spread %.3e, exact %.6e); "
                "omega rate in [%.15e, %.15e] (spread %.3e, exact %.6e)\n",
                periodic ? "periodic" : "far-field", log_path ? "log" : "rho*omega", omega_ref,
                density_amplitude, spread.max_abs_density_rate, spread.k_rate_min,
                spread.k_rate_max, spread.k_spread(), k_rate, spread.column5_rate_min,
                spread.column5_rate_max, spread.column5_spread(), omega_rate);
    if (density_amplitude > 0.0) {
        // The density really changes in time (the check is not trivially a steady state).
        EXPECT_GT(spread.max_abs_density_rate, 1.0e-3);
    } else {
        // T7: a constant state is preserved, the mean flow does not move.
        EXPECT_LT(spread.max_abs_density_rate, 1.0e-10);  // M^{-1}-amplified round-off
    }
    EXPECT_LT(spread.k_spread(), 1.0e-10 * std::abs(k_rate));
    EXPECT_LT(spread.column5_spread(), 1.0e-10 * std::abs(omega_rate));
    EXPECT_NEAR(spread.k_rate_max, k_rate, 1.0e-10 * std::abs(k_rate));
    EXPECT_NEAR(spread.column5_rate_max, omega_rate, 1.0e-9 * std::abs(omega_rate));
}

}  // namespace

TEST(SSTScalarFluxConsistencyTest, PeriodicVaryingDensityKeepsKAndOmegaUniform) {
    expect_uniform_specific_rates(true);
}

TEST(SSTScalarFluxConsistencyTest, FarFieldVaryingDensityKeepsKAndOmegaUniform) {
    expect_uniform_specific_rates(false);
}

// R1 on the log path (spec L12: "regression test with varying rho and constant log omega"). A
// small omega_ref (log_omega = ln 200 = 5.3) makes a non-shift-invariant flux visible: the error
// would scale with |log_omega| (spec L1).
TEST(SSTScalarFluxConsistencyTest, PeriodicVaryingDensityKeepsLogOmegaUniform) {
    expect_uniform_specific_rates(true, SSTOmegaVariable::RHO_LOG_OMEGA, 0.01);
}

TEST(SSTScalarFluxConsistencyTest, FarFieldVaryingDensityKeepsLogOmegaUniform) {
    expect_uniform_specific_rates(false, SSTOmegaVariable::RHO_LOG_OMEGA, 0.01);
}

// T7: uniform rho, u, k, log_omega on a periodic and on a far-field mesh: the mean residual
// vanishes and the specific rates are the pointwise ODE rates everywhere.
TEST(SSTScalarFluxConsistencyTest, T7ConstantLogOmegaStateIsPreservedPeriodicAndFarField) {
    expect_uniform_specific_rates(true, SSTOmegaVariable::RHO_LOG_OMEGA, 1.0, 0.0);
    expect_uniform_specific_rates(false, SSTOmegaVariable::RHO_LOG_OMEGA, 1.0, 0.0);
}
