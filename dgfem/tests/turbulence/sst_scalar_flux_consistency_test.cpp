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

std::shared_ptr<SSTCoupledResidualOperator> make_operator() {
    SSTBoundaryProvider boundaries = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return kK; };
        data.omega_value = [](const Vec2&) { return kOmega; };
        return data;
    };
    // d = 1e3: F1 = tanh(arg1^4) ~ 1e-12 (beta2), so the pointwise sources are uniform.
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 1.0e3; }, std::move(boundaries));
}

void expect_uniform_specific_rates(bool periodic) {
    SSTVaryingDensityState prm;
    prm.k = kK;
    prm.column5_specific = kOmega;
    auto mesh = make_mesh(periodic, prm);
    SSTCoupledSolver solver(mesh, make_operator());
    const auto state = sst_varying_density_state(*mesh, prm);
    const SSTSpecificRateSpread spread = sst_specific_rate_spread(solver, state);

    // Exact pointwise rates: dk/dt = -beta* k omega, d omega/dt = -beta2 omega^2.
    const double k_rate = -SSTFrozenMeanModel::beta_star() * kK * kOmega;
    const double omega_rate = -SSTFrozenMeanModel::beta_outer() * kOmega * kOmega;
    std::printf("[R1 %s] rho rate max %.3e; k rate in [%.15e, %.15e] (spread %.3e, exact %.6e); "
                "omega rate in [%.15e, %.15e] (spread %.3e, exact %.6e)\n",
                periodic ? "periodic" : "far-field", spread.max_abs_density_rate, spread.k_rate_min,
                spread.k_rate_max, spread.k_spread(), k_rate, spread.column5_rate_min,
                spread.column5_rate_max, spread.column5_spread(), omega_rate);
    // The density really changes in time (the check is not trivially a steady state).
    EXPECT_GT(spread.max_abs_density_rate, 1.0e-3);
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
