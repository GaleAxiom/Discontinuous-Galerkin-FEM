/**
 * D2 (sst_model_specification.md, "State and energy convention"): the stored rho E is the
 * mean-flow total energy and EXCLUDES rho k, and -2/3 rho k delta_ij is dropped from the mean
 * momentum and energy equations. Hence p = (gamma-1)(rho E - |rho u|^2/(2 rho)) and T = p/(rho R)
 * with R = 1 must be computed identically, and independently of rho k, by
 *  - the SST state layout (used by the coupled residual's turbulent heat flux, T = p/rho),
 *  - the inviscid flux helpers (pressure_from_conserved, conserved_to_primitive),
 *  - the laminar Navier--Stokes viscous flux (compute_primitive_gradients: p, T = p/(rho R)),
 *  - the boundary ghost-state conversions (conserved_to_primitive / primitive_to_conserved),
 *  - the VTK writer (write_euler_solution on the mean part of U6).
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/utils/vtk_writer.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>
#include <filesystem>

#include <fstream>
#include <map>
#include <string>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

constexpr double kGamma = 1.4;

class ExposedNavierStokes : public NavierStokesWeakFormulation {
public:
    ExposedNavierStokes() : NavierStokesWeakFormulation(kGamma) {}
    [[nodiscard]] std::pair<double, double> pressure_and_temperature(const Vec4& U) const {
        const GradU4 zero{Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}, Vec2{0.0, 0.0}};
        const auto data = compute_primitive_gradients(U, zero);
        return {data.p, data.temperature};
    }
};

SSTConservativeState sample_state(double rho_k) {
    // rho = 1.3, u = 0.4, v = -0.25, p = 0.9 (mean part), with a large rho k.
    const Vec4 mean = primitive_to_conserved(Vec4{1.3, 0.4, -0.25, 0.9}, kGamma);
    SSTConservativeState state;
    state.density = mean[0];
    state.momentum_x = mean[1];
    state.momentum_y = mean[2];
    state.mean_total_energy = mean[3];
    state.density_turbulent_kinetic_energy = rho_k;
    state.density_specific_dissipation_rate = 1.3 * 5.0;
    return state;
}

// Reads every SCALARS block of a legacy ASCII VTK file.
std::map<std::string, std::vector<double>> read_vtk_scalars(const std::string& path) {
    std::ifstream file(path);
    std::map<std::string, std::vector<double>> result;
    std::string token;
    int n_points = 0;
    while (file >> token) {
        if (token == "POINT_DATA") {
            file >> n_points;
        } else if (token == "SCALARS") {
            std::string name, type;
            int components = 0;
            file >> name >> type >> components;
            std::string lookup, table;
            file >> lookup >> table;
            std::vector<double> values(n_points);
            for (double& value : values) {
                file >> value;
            }
            result[name] = values;
        }
    }
    return result;
}

}  // namespace

TEST(SSTEnergyConventionTest, PressureAndTemperatureAgreeAcrossFluxesAndBoundaries) {
    const double expected_p = 0.9;
    const double expected_T = 0.9 / 1.3;
    const ExposedNavierStokes navier_stokes;
    ASSERT_DOUBLE_EQ(navier_stokes.get_gas_constant(), 1.0);  // T = p/rho, as in the residual

    for (double rho_k : {1.0e-8, 0.5, 5.0}) {
        const SSTConservativeState state = sample_state(rho_k);
        const Vec4 mean{state.density, state.momentum_x, state.momentum_y, state.mean_total_energy};

        const double p_layout = SSTStateLayout::pressure(state, kGamma);
        const double p_flux = pressure_from_conserved(mean[0], mean[1], mean[2], mean[3], kGamma);
        const double p_primitive = conserved_to_primitive(mean, kGamma)[3];
        const auto [p_ns, T_ns] = navier_stokes.pressure_and_temperature(mean);
        // Boundary ghost states are built as primitive_to_conserved of a (modified) primitive
        // vector from conserved_to_primitive; the round trip must not change p.
        const Vec4 ghost = primitive_to_conserved(conserved_to_primitive(mean, kGamma), kGamma);
        const double p_ghost =
            pressure_from_conserved(ghost[0], ghost[1], ghost[2], ghost[3], kGamma);

        EXPECT_NEAR(p_layout, expected_p, 1e-14) << "rho k = " << rho_k;
        EXPECT_NEAR(p_flux, p_layout, 1e-14);
        EXPECT_NEAR(p_primitive, p_layout, 1e-14);
        EXPECT_NEAR(p_ns, p_layout, 1e-14);
        EXPECT_NEAR(p_ghost, p_layout, 1e-14);
        EXPECT_NEAR(T_ns, p_layout / state.density, 1e-14);
        EXPECT_NEAR(T_ns, expected_T, 1e-14);
    }
}

TEST(SSTEnergyConventionTest, VtkWriterPressureAndTemperatureMatchTheSolver) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const double phi0 = mesh->get_dg_space()->get_volume_basis_values()(0, 0);

    const SSTConservativeState state = sample_state(5.0);
    const DynVec u6 = SSTStateLayout::pack(state);
    // Constant state: only mode 0 is set (coefficient = value / phi0).
    DView2 flat("sst_flat", mesh->get_n_elements(), n_basis * 4);
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        for (int v = 0; v < 4; ++v) {
            flat(e, v) = u6[v] / phi0;  // mean part of U6 only: rho E excludes rho k
        }
    }
    const auto dir = std::filesystem::temp_directory_path() / "dgfem_sst_energy_convention";
    std::filesystem::create_directories(dir);
    const std::string stem = (dir / "sst_mean").string();
    VTKWriter::write_euler_solution(mesh, flat, stem, kGamma, 2);
    const auto scalars = read_vtk_scalars(stem + ".vtk");
    ASSERT_TRUE(scalars.count("pressure"));
    ASSERT_TRUE(scalars.count("temperature"));
    ASSERT_FALSE(scalars.at("pressure").empty());

    const double p_solver = SSTStateLayout::pressure(state, kGamma);
    for (double p : scalars.at("pressure")) {
        EXPECT_NEAR(p, p_solver, 1e-9 * p_solver);
    }
    for (double T : scalars.at("temperature")) {
        EXPECT_NEAR(T, p_solver / state.density, 1e-9 * p_solver / state.density);
    }
    std::filesystem::remove_all(dir);
}
