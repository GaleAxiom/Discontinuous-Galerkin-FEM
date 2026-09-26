#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

std::shared_ptr<DGMesh> make_mesh(double cell_size = 1.0) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {
    }
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(cell_size, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    return mesh;
}

Vec4 mean_state(double rho = 1.0, double pressure = 1.2) {
    return primitive_to_conserved(Vec4{rho, 0.0, 0.0, pressure});
}

DView2 constant_state(const std::shared_ptr<DGMesh>& mesh, double rho = 1.0,
                      double k = 0.04, double omega = 2.0) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const Vec4 mean = mean_state(rho);
    DView2 state("sst_coupled_constant_state", n_basis, SSTStateLayout::N_VARIABLES);
    for (int v = 0; v < 4; ++v) {
        state(0, v) = mean[v];
    }
    state(0, SSTStateLayout::DENSITY_K) = rho * k;
    state(0, SSTStateLayout::DENSITY_OMEGA) = rho * omega;
    return state;
}

void set_far_field_boundaries(const std::shared_ptr<DGMesh>& mesh) {
    const auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                             Vec4{1.0, 0.0, 0.0, 1.2});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, bc);
    }
}

SSTBoundaryProvider matching_turbulence_boundary() {
    return [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.04; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        return data;
    };
}

std::shared_ptr<SSTCoupledResidualOperator> make_operator() {
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0,
        [](const Vec2&) { return 0.1; }, matching_turbulence_boundary());
}

}  // namespace

TEST(SSTCoupledResidualTest, KeepsTheMeanResidualOnTheExistingFourStatePath) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    auto op = make_operator();
    const DView2 coupled = op->volume_residual(0, state, mesh->get_element_data(0),
                                               mesh->get_dg_space());

    NavierStokesWeakFormulation mean_form(1.4, 1.0e-3, 0.72, 5.0);
    DView2 mean("mean_state", state.extent(0), 4);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    const DView2 expected_volume =
        mean_form.volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    const DView2 expected_viscous = mean_form.viscous_volume_residual(
        0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            EXPECT_NEAR(coupled(i, v), expected_volume(i, v) + expected_viscous(i, v), 1e-13);
        }
    }
}

TEST(SSTCoupledResidualTest, NonuniformMeanFlowActivatesTurbulentStressAndHeatFlux) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    // Legendre order-1 quad modes are [P0(x)P0(y), P1(x)P0(y), P0(x)P1(y), ...].
    // A small wall-normal momentum mode gives a positive, spatially varying shear state while
    // leaving density, mean energy, k, and omega positive at every quadrature point.
    state(2, SSTStateLayout::MOMENTUM_X) = 0.2;
    auto op = make_operator();
    const DView2 coupled = op->volume_residual(0, state, mesh->get_element_data(0),
                                               mesh->get_dg_space());

    DView2 mean("mean_state", state.extent(0), 4);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    NavierStokesWeakFormulation mean_form(1.4, 1.0e-3, 0.72, 5.0);
    const DView2 laminar_volume =
        mean_form.volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    const DView2 laminar_viscous = mean_form.viscous_volume_residual(
        0, mean, mesh->get_element_data(0), mesh->get_dg_space());

    double largest_turbulent_difference = 0.0;
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 1; v < 4; ++v) {
            largest_turbulent_difference =
                std::max(largest_turbulent_difference,
                         std::abs(coupled(i, v) - laminar_volume(i, v) - laminar_viscous(i, v)));
        }
    }
    EXPECT_GT(largest_turbulent_difference, 1e-10);
}

TEST(SSTCoupledResidualTest, ZeroTurbulentFluxScaleRecoversTheLaminarMeanResidual) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    state(2, SSTStateLayout::MOMENTUM_X) = 0.2;
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        matching_turbulence_boundary(), 0.0);
    const DView2 coupled = op->volume_residual(0, state, mesh->get_element_data(0),
                                               mesh->get_dg_space());

    DView2 mean("mean_state", state.extent(0), 4);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    NavierStokesWeakFormulation mean_form(1.4, 1.0e-3, 0.72, 5.0);
    const DView2 laminar_volume =
        mean_form.volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    const DView2 laminar_viscous = mean_form.viscous_volume_residual(
        0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            EXPECT_NEAR(coupled(i, v), laminar_volume(i, v) + laminar_viscous(i, v), 1e-13);
        }
    }
}

TEST(SSTCoupledResidualTest, ConservesInteriorTurbulenceFluxForAConstantState) {
    auto mesh = make_mesh(0.5);
    ASSERT_FALSE(mesh->get_interior_faces().empty());
    auto op = make_operator();
    const auto& face = mesh->get_interior_faces().front();
    const DView2 state_L = constant_state(mesh);
    const DView2 state_R = constant_state(mesh);
    const auto residual = op->interior_face_residual(
        face.elem_L, face.elem_R, state_L, state_R,
        mesh->get_element_face_data(face.elem_L, face.face_L),
        mesh->get_element_face_data(face.elem_R, face.face_R), mesh->get_dg_space(), face.permutation);

    EXPECT_NEAR(std::get<0>(residual)(0, SSTStateLayout::DENSITY_K) +
                    std::get<1>(residual)(0, SSTStateLayout::DENSITY_K),
                0.0, 1e-12);
    EXPECT_NEAR(std::get<0>(residual)(0, SSTStateLayout::DENSITY_OMEGA) +
                    std::get<1>(residual)(0, SSTStateLayout::DENSITY_OMEGA),
                0.0, 1e-12);
}

TEST(SSTCoupledResidualTest, MatchingBoundaryDataHasNoBoundaryResidualForAConstantState) {
    auto mesh = make_mesh();
    set_far_field_boundaries(mesh);
    auto op = make_operator();
    const auto [elem_id, face_id] = mesh->get_boundary_faces().front();
    const DView2 state = constant_state(mesh);
    const DView2 residual = op->boundary_face_residual(
        elem_id, face_id, state, mesh->get_element_face_data(elem_id, face_id),
        mesh->get_boundary_condition_euler(elem_id, face_id), mesh->get_dg_space());

    for (int i = 0; i < static_cast<int>(residual.extent(0)); ++i) {
        EXPECT_NEAR(residual(i, SSTStateLayout::DENSITY_K), 0.0, 1e-12);
        EXPECT_NEAR(residual(i, SSTStateLayout::DENSITY_OMEGA), 0.0, 1e-12);
    }
}

TEST(SSTCoupledResidualTest, SourceUsesTheEvaluatorConservativeUnitsWithoutAnExtraDensity) {
    auto mesh = make_mesh();
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        matching_turbulence_boundary());
    const DView2 state = constant_state(mesh, 2.0);
    const DView2 residual =
        op->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space());

    SSTFrozenMeanState model_state;
    model_state.density = 2.0;
    model_state.turbulent_kinetic_energy = 0.04;
    model_state.specific_dissipation_rate = 2.0;
    model_state.molecular_viscosity = 1.0e-3;
    model_state.wall_distance = 0.1;
    const double expected_source = SSTFrozenMeanModel{}.evaluate(model_state).sources.source_k();
    double element_measure = 0.0;
    const auto& element = mesh->get_element_data(0);
    const auto& weights = mesh->get_dg_space()->get_volume_quad()->weights;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        element_measure += weights[q] * std::abs(element.J_det_vol(q, 0));
    }
    EXPECT_NEAR(residual(0, SSTStateLayout::DENSITY_K), expected_source * element_measure, 1e-12);
}

TEST(SSTCoupledResidualTest, GenericAssemblerAllocatesSixStateResidualsAndOrdinaryMassBlocks) {
    auto mesh = make_mesh();
    set_far_field_boundaries(mesh);
    auto op = make_operator();
    DGResidualAssembler assembler(mesh, op);
    std::vector<DView2> state{constant_state(mesh)};
    const auto residual = assembler.assemble(state);
    const auto mass_inverse = assembler.assemble_mass_inverse_blocks();

    ASSERT_EQ(residual.size(), 1U);
    ASSERT_EQ(mass_inverse.size(), 1U);
    EXPECT_EQ(residual[0].extent(1), static_cast<std::size_t>(SSTStateLayout::N_VARIABLES));
    EXPECT_EQ(mass_inverse[0].extent(0), mesh->get_dg_space()->get_basis()->get_n_basis());
    EXPECT_EQ(mass_inverse[0].extent(1), mesh->get_dg_space()->get_basis()->get_n_basis());
    EXPECT_NEAR(residual[0](0, SSTStateLayout::DENSITY_K),
                op->volume_residual(0, state[0], mesh->get_element_data(0),
                                    mesh->get_dg_space())(0, SSTStateLayout::DENSITY_K),
                1e-12);
}

TEST(SSTCoupledResidualTest, RejectsAnInadmissibleReconstructedState) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    state(0, SSTStateLayout::DENSITY_OMEGA) = -1.0;
    auto op = make_operator();
    EXPECT_THROW(
        static_cast<void>(op->volume_residual(0, state, mesh->get_element_data(0),
                                              mesh->get_dg_space())),
        std::invalid_argument);
}
