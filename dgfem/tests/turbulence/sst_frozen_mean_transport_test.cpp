#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_frozen_mean_transport.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <memory>
#include <stdexcept>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {
std::shared_ptr<DGMesh> make_mesh() {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1));
    return mesh;
}

SSTFrozenMeanTransport::MeanField constant_mean() {
    return [](const Vec2&) {
        return SSTFrozenMeanTransportFields{1.0, Vec2{0.0, 0.0}, 1.0e-3, 0.1, 0.0, 0.0};
    };
}

SSTFrozenMeanTransport::MeanField advecting_mean() {
    return [](const Vec2&) {
        return SSTFrozenMeanTransportFields{1.0, Vec2{1.0, 0.0}, 1.0e-3, 0.1, 0.0, 0.0};
    };
}
}  // namespace

TEST(SSTFrozenMeanTransportTest, SourceOnlyVolumeResidualUsesBothSSTEquations) {
    auto mesh = make_mesh();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView1 k("k_coefficients", n_basis);
    DView1 omega("omega_coefficients", n_basis);
    k[0] = 0.04;
    omega[0] = 2.0;

    const auto residual = SSTFrozenMeanTransport{}.compute_volume_residual(
        mesh->get_element_data(0), mesh->get_dg_space(), k, omega, constant_mean());
    // The residual is assembled as operator minus source, so pure destruction produces a
    // positive contribution that balances the time derivative.
    EXPECT_GT(residual.turbulent_kinetic_energy[0], 0.0);
    EXPECT_GT(residual.specific_dissipation_rate[0], 0.0);
}

TEST(SSTFrozenMeanTransportTest, DensityWeightedMassIsSymmetricAndPositive) {
    auto mesh = make_mesh();
    const DView2 mass = SSTFrozenMeanTransport{}.compute_density_weighted_mass_integral(
        mesh->get_element_data(0), mesh->get_dg_space(), constant_mean());
    EXPECT_NEAR(asymmetry_norm(mass), 0.0, 1e-14);
    for (int i = 0; i < static_cast<int>(mass.extent(0)); ++i) {
        EXPECT_GT(mass(i, i), 0.0);
    }
}

TEST(SSTFrozenMeanTransportTest, CrossDiffusionChangesOmegaResidual) {
    auto mesh = make_mesh();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView1 k("k_coefficients", n_basis);
    DView1 omega("omega_coefficients", n_basis);
    k[0] = 0.04;
    omega[0] = 2.0;

    auto mean = [](const Vec2&) {
        return SSTFrozenMeanTransportFields{1.0, Vec2{0.0, 0.0}, 1.0e-3, 0.1, 0.0, 0.0};
    };
    const auto without_gradient = SSTFrozenMeanTransport{}.compute_volume_residual(
        mesh->get_element_data(0), mesh->get_dg_space(), k, omega, mean);

    k[1] = 0.01;
    omega[1] = 0.02;
    const auto with_gradient = SSTFrozenMeanTransport{}.compute_volume_residual(
        mesh->get_element_data(0), mesh->get_dg_space(), k, omega, mean);
    EXPECT_NE(with_gradient.specific_dissipation_rate[0],
              without_gradient.specific_dissipation_rate[0]);
}

TEST(SSTFrozenMeanTransportTest, RejectsInvalidReconstructedTurbulenceState) {
    auto mesh = make_mesh();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView1 k("k_coefficients", n_basis);
    DView1 omega("omega_coefficients", n_basis);
    k[0] = 0.04;
    omega[0] = -2.0;
    EXPECT_THROW(SSTFrozenMeanTransport{}.compute_volume_residual(
                     mesh->get_element_data(0), mesh->get_dg_space(), k, omega, constant_mean()),
                 std::invalid_argument);
}

// D7: a negative reconstructed k is not rejected; the closure clips k_bar = max(k, 0) at every
// quadrature point and counts it.
TEST(SSTFrozenMeanTransportTest, NegativeReconstructedKIsClippedAndCounted) {
    auto mesh = make_mesh();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView1 k("k_coefficients", n_basis);
    DView1 omega("omega_coefficients", n_basis);
    k[0] = -0.01;
    omega[0] = 2.0;
    const SSTFrozenMeanTransport transport;
    SSTFrozenMeanVolumeResidual residual;
    ASSERT_NO_THROW(residual = transport.compute_volume_residual(mesh->get_element_data(0),
                                                                 mesh->get_dg_space(), k, omega,
                                                                 constant_mean()));
    const int n_quad = static_cast<int>(mesh->get_dg_space()->get_volume_quad()->weights.extent(0));
    const auto counts = transport.model().activation_counts();
    EXPECT_EQ(counts.evaluations, n_quad);
    EXPECT_EQ(counts.k_clipped, n_quad);
    for (int i = 0; i < n_basis; ++i) {
        EXPECT_TRUE(std::isfinite(residual.turbulent_kinetic_energy[i]));
        EXPECT_TRUE(std::isfinite(residual.specific_dissipation_rate[i]));
    }
}

TEST(SSTFrozenMeanTransportTest, InteriorFaceConservesConstantTransportState) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1));

    const auto& face = mesh->get_interior_faces().front();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView1 k_L("k_L", n_basis);
    DView1 omega_L("omega_L", n_basis);
    DView1 k_R("k_R", n_basis);
    DView1 omega_R("omega_R", n_basis);
    k_L[0] = k_R[0] = 0.04;
    omega_L[0] = omega_R[0] = 2.0;

    const auto residual = SSTFrozenMeanTransport{}.compute_interior_face_residual(
        face.elem_L, face.face_L, face.elem_R, face.face_R, mesh, k_L, omega_L, k_R, omega_R,
        advecting_mean(), face.permutation);
    EXPECT_NEAR(residual.turbulent_kinetic_energy_L[0] + residual.turbulent_kinetic_energy_R[0],
                0.0, 1e-12);
    EXPECT_NEAR(residual.specific_dissipation_rate_L[0] + residual.specific_dissipation_rate_R[0],
                0.0, 1e-12);
}

TEST(SSTFrozenMeanTransportTest, DirichletBoundaryPreservesMatchingConstantState) {
    auto mesh = make_mesh();
    const auto [elem_id, face_id] = mesh->get_boundary_faces().front();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView1 k("k_boundary", n_basis);
    DView1 omega("omega_boundary", n_basis);
    k[0] = 0.04;
    omega[0] = 2.0;

    SSTFrozenMeanBoundaryData boundary;
    boundary.k_value = [](const Vec2&) { return 0.04; };
    boundary.omega_value = [](const Vec2&) { return 2.0; };
    const auto residual = SSTFrozenMeanTransport{}.compute_boundary_face_residual(
        elem_id, face_id, mesh, k, omega, constant_mean(), boundary);
    for (int i = 0; i < n_basis; ++i) {
        EXPECT_NEAR(residual.turbulent_kinetic_energy[i], 0.0, 1e-12);
        EXPECT_NEAR(residual.specific_dissipation_rate[i], 0.0, 1e-12);
    }
}

TEST(SSTFrozenMeanTransportTest, NeumannBoundaryUsesDiffusiveFluxAndRobinAddsReaction) {
    auto mesh = make_mesh();
    const auto [elem_id, face_id] = mesh->get_boundary_faces().front();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView1 k("k_boundary", n_basis);
    DView1 omega("omega_boundary", n_basis);
    k[0] = 0.04;
    omega[0] = 2.0;

    SSTFrozenMeanBoundaryData neumann;
    neumann.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
    neumann.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
    const auto zero_flux = SSTFrozenMeanTransport{}.compute_boundary_face_residual(
        elem_id, face_id, mesh, k, omega, constant_mean(), neumann);
    for (int i = 0; i < n_basis; ++i) {
        EXPECT_NEAR(zero_flux.turbulent_kinetic_energy[i], 0.0, 1e-12);
        EXPECT_NEAR(zero_flux.specific_dissipation_rate[i], 0.0, 1e-12);
    }

    SSTFrozenMeanBoundaryData robin;
    robin.k_diffusion_type = ScalarDiffusionBoundaryType::ROBIN;
    robin.omega_diffusion_type = ScalarDiffusionBoundaryType::ROBIN;
    robin.k_robin_alpha = 2.0;
    robin.omega_robin_alpha = 2.0;
    const auto reaction = SSTFrozenMeanTransport{}.compute_boundary_face_residual(
        elem_id, face_id, mesh, k, omega, constant_mean(), robin);
    EXPECT_GT(reaction.turbulent_kinetic_energy[0], 0.0);
    EXPECT_GT(reaction.specific_dissipation_rate[0], 0.0);
}
