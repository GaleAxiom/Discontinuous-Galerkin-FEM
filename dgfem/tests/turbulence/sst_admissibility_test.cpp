#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_admissibility.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

std::shared_ptr<DGMesh> make_mesh(int order = 1) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
    return mesh;
}

std::vector<DView2> constant_state(const std::shared_ptr<DGMesh>& mesh, double density_k = 0.04,
                                   double density_omega = 2.0) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView2 coefficients("sst_admissibility_state", n_basis, SSTStateLayout::N_VARIABLES);
    coefficients(0, SSTStateLayout::DENSITY) = 1.0;
    coefficients(0, SSTStateLayout::MOMENTUM_X) = 0.0;
    coefficients(0, SSTStateLayout::MOMENTUM_Y) = 0.0;
    coefficients(0, SSTStateLayout::MEAN_TOTAL_ENERGY) = 3.0;
    coefficients(0, SSTStateLayout::DENSITY_K) = density_k;
    coefficients(0, SSTStateLayout::DENSITY_OMEGA) = density_omega;
    return {coefficients};
}

}  // namespace

TEST(SSTAdmissibilityTest, InspectsAllQuadraturePointsAndReportsMinima) {
    auto mesh = make_mesh(2);
    const auto state = constant_state(mesh);
    const auto report = SSTAdmissibility::inspect(state, mesh->get_dg_space());

    EXPECT_TRUE(report.admissible);
    EXPECT_EQ(report.first_invalid_element, -1);
    EXPECT_EQ(report.first_invalid_quadrature_point, -1);
    EXPECT_NEAR(report.min_density, 1.0, 1e-14);
    EXPECT_NEAR(report.min_pressure, 1.2, 1e-14);
    EXPECT_NEAR(report.min_turbulent_kinetic_energy, 0.04, 1e-14);
    EXPECT_NEAR(report.min_specific_dissipation_rate, 2.0, 1e-14);
}

TEST(SSTAdmissibilityTest, DetectsInvalidReconstructedQuadratureState) {
    auto mesh = make_mesh(2);
    auto state = constant_state(mesh);
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    ASSERT_GT(n_basis, 1);

    // The modal coefficients themselves contain no negative rho*k entry at coefficient 0, but the
    // higher mode creates a negative reconstructed value at at least one volume quadrature point.
    state[0](1, SSTStateLayout::DENSITY_K) = -0.10;
    const auto report = inspect(state, mesh->get_dg_space());

    EXPECT_FALSE(report.admissible);
    EXPECT_EQ(report.first_invalid_element, 0);
    EXPECT_GE(report.first_invalid_quadrature_point, 0);
    EXPECT_EQ(report.first_failure, SSTAdmissibilityFailure::TURBULENT_KINETIC_ENERGY);
    EXPECT_LT(report.min_turbulent_kinetic_energy, 0.0);
}

TEST(SSTAdmissibilityTest, RejectsNonFiniteStateInReleaseSafePath) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    state[0](0, SSTStateLayout::DENSITY_OMEGA) = std::numeric_limits<double>::quiet_NaN();

    const auto report = SSTAdmissibility::inspect(state, mesh->get_dg_space());
    EXPECT_FALSE(report.admissible);
    EXPECT_EQ(report.first_failure, SSTAdmissibilityFailure::NONFINITE_STATE);
}

TEST(SSTAdmissibilityTest, ComputesAConservativeStepFraction) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    auto delta = constant_state(mesh, 0.04, 2.0);
    delta[0](0, SSTStateLayout::DENSITY_K) = -0.08;

    const double alpha = SSTAdmissibility::max_admissible_step(state, delta, mesh->get_dg_space());
    EXPECT_GT(alpha, 0.0);
    EXPECT_LT(alpha, 1.0);

    auto trial = constant_state(mesh);
    for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
        trial[0](0, variable) += alpha * delta[0](0, variable);
    }
    const auto report = SSTAdmissibility::inspect(trial, mesh->get_dg_space());
    EXPECT_TRUE(report.admissible);
    EXPECT_GE(report.min_turbulent_kinetic_energy, 0.5 * 0.04);
}

TEST(SSTAdmissibilityTest, ValidatesOptionsAndCoefficientDimensions) {
    auto mesh = make_mesh();
    const auto state = constant_state(mesh);

    SSTAdmissibilityOptions invalid_options;
    invalid_options.gamma = 1.0;
    EXPECT_THROW(SSTAdmissibility::inspect(state, mesh->get_dg_space(), invalid_options),
                 std::invalid_argument);

    DView2 wrong_shape("wrong_shape", 1, SSTStateLayout::N_VARIABLES - 1);
    EXPECT_THROW(SSTAdmissibility::inspect({wrong_shape}, mesh->get_dg_space()),
                 std::invalid_argument);
    EXPECT_THROW(SSTAdmissibility::inspect({}, mesh->get_dg_space()), std::invalid_argument);
}
