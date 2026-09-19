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
    k[0] = -0.01;
    omega[0] = 2.0;
    EXPECT_THROW(SSTFrozenMeanTransport{}.compute_volume_residual(
                     mesh->get_element_data(0), mesh->get_dg_space(), k, omega, constant_mean()),
                 std::invalid_argument);
}
