#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/assembler.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/weak_forms/scalar_advection_diffusion_weak_formulation.hpp>

#include <memory>
#include <stdexcept>

#include <gmsh.h>
#include <gtest/gtest.h>

#include "../test_helpers.h"

using namespace dgfem;

namespace {
std::shared_ptr<DGMesh> make_quad_mesh(int cells_per_side = 1) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    const double dx = 1.0 / static_cast<double>(cells_per_side);
    auto mesh = MeshCreator::create_rectangular_mesh(dx, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1));
    return mesh;
}

std::shared_ptr<DGMesh> make_single_quad_mesh() {
    return make_quad_mesh();
}

std::shared_ptr<DGMesh> make_mapped_quad_mesh() {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 2.0, 3.0, -1.0, 0.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1));
    return mesh;
}

double matrix_norm(const DView2& matrix) {
    return frobenius_norm(matrix);
}
}  // namespace

TEST(ScalarAdvectionDiffusionWeakFormulationTest, RejectsInvalidConstruction) {
    EXPECT_THROW(ScalarAdvectionDiffusionWeakFormulation(Vec2{1.0, 0.0}, 0.0),
                 std::invalid_argument);
    EXPECT_THROW(ScalarAdvectionDiffusionWeakFormulation(Vec2{1.0, 0.0}, -1.0),
                 std::invalid_argument);
    EXPECT_THROW(ScalarAdvectionDiffusionWeakFormulation(
                     Vec2{1.0, 0.0}, [](const Vec2&) { return 1.0; }, 0.0),
                 std::invalid_argument);
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, RejectsInvalidDiffusionAtAssembly) {
    auto mesh = make_single_quad_mesh();
    ScalarAdvectionDiffusionWeakFormulation weak_form(Vec2{1.0, 0.0},
                                                      [](const Vec2&) { return 0.0; });
    EXPECT_THROW(weak_form.compute_volume_integral(mesh->get_element_data(0), mesh->get_dg_space()),
                 std::invalid_argument);
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, VolumeDiffusionScalesWithCoefficient) {
    auto mesh = make_single_quad_mesh();
    auto space = mesh->get_dg_space();
    const auto& element_data = mesh->get_element_data(0);

    ScalarAdvectionDiffusionWeakFormulation unit(Vec2{0.0, 0.0}, 1.0);
    ScalarAdvectionDiffusionWeakFormulation doubled(Vec2{0.0, 0.0}, 2.0);

    DView2 unit_matrix = unit.compute_volume_integral(element_data, space);
    DView2 doubled_matrix = doubled.compute_volume_integral(element_data, space);
    ASSERT_EQ(unit_matrix.extent(0), doubled_matrix.extent(0));
    ASSERT_EQ(unit_matrix.extent(1), doubled_matrix.extent(1));
    for (int i = 0; i < static_cast<int>(unit_matrix.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(unit_matrix.extent(1)); ++j) {
            EXPECT_NEAR(doubled_matrix(i, j), 2.0 * unit_matrix(i, j), 1e-12);
        }
    }
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, VariableDiffusionIsEvaluatedAtQuadraturePoints) {
    auto mesh = make_single_quad_mesh();
    auto space = mesh->get_dg_space();
    const auto& element_data = mesh->get_element_data(0);

    ScalarAdvectionDiffusionWeakFormulation constant(Vec2{0.0, 0.0}, 1.0);
    ScalarAdvectionDiffusionWeakFormulation variable(
        Vec2{0.0, 0.0}, [](const Vec2& x) { return 1.0 + x[0] + 2.0 * x[1]; });

    DView2 constant_matrix = constant.compute_volume_integral(element_data, space);
    DView2 variable_matrix = variable.compute_volume_integral(element_data, space);
    DView2 difference("variable_minus_constant", variable_matrix.extent(0),
                      variable_matrix.extent(1));
    for (int i = 0; i < static_cast<int>(difference.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(difference.extent(1)); ++j) {
            difference(i, j) = variable_matrix(i, j) - constant_matrix(i, j);
        }
    }
    EXPECT_GT(matrix_norm(difference), 1e-10);
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, InteriorDiffusionFaceCancelsForConstantState) {
    auto mesh = make_quad_mesh(2);
    ScalarAdvectionDiffusionWeakFormulation weak_form(Vec2{0.0, 0.0}, 1.0);

    const auto& faces = mesh->get_interior_faces();
    ASSERT_FALSE(faces.empty());
    const auto& face = faces.front();
    auto blocks = weak_form.compute_interior_face_integral(face.elem_L, face.face_L, face.elem_R,
                                                           face.face_R, mesh, face.permutation);
    const auto& [ll, lr, rl, rr] = blocks;
    for (int i = 0; i < static_cast<int>(ll.extent(0)); ++i) {
        // Legendre coefficients are modal: the constant state is the P_0 coefficient only,
        // rather than a vector of all ones.
        EXPECT_NEAR(ll(i, 0) + lr(i, 0), 0.0, 1e-12);
    }
    for (int i = 0; i < static_cast<int>(rr.extent(0)); ++i) {
        EXPECT_NEAR(rl(i, 0) + rr(i, 0), 0.0, 1e-12);
    }
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, NeumannBoundaryAddsFluxWithoutPenaltyMatrix) {
    auto mesh = make_single_quad_mesh();
    ScalarAdvectionDiffusionWeakFormulation weak_form(Vec2{0.0, 0.0}, 1.0, 10.0,
                                                      ScalarDiffusionBoundaryType::NEUMANN);

    auto [matrix, rhs] =
        weak_form.compute_boundary_face_integral(0, 0, mesh, [](const Vec2&) { return 2.0; });
    EXPECT_NEAR(frobenius_norm(matrix), 0.0, 1e-12);
    EXPECT_GT(norm(rhs), 0.0);
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, DirichletBoundaryProducesSIPGMatrixAndRhs) {
    auto mesh = make_single_quad_mesh();
    ScalarAdvectionDiffusionWeakFormulation weak_form(Vec2{0.0, 0.0}, 1.0);

    auto [matrix, rhs] =
        weak_form.compute_boundary_face_integral(0, 0, mesh, [](const Vec2&) { return 1.0; });
    EXPECT_GT(frobenius_norm(matrix), 0.0);
    EXPECT_GT(norm(rhs), 0.0);
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, AssemblesThroughGenericTimeDependentPath) {
    auto mesh = make_single_quad_mesh();
    auto weak_form = std::make_shared<ScalarAdvectionDiffusionWeakFormulation>(Vec2{1.0, 0.0}, 0.5);
    DGAssembler assembler(mesh, weak_form);

    assembler.assemble(nullptr, [](const Vec2&) { return 1.0; });
    EXPECT_EQ(assembler.get_weak_form_type(), "ScalarAdvectionDiffusion");

    const DView2 matrix = tpetra_to_dense(*assembler.get_system_matrix());
    const DView2 mass = tpetra_to_dense(*assembler.assemble_mass_matrix());
    EXPECT_EQ(matrix.extent(0), mass.extent(0));
    EXPECT_EQ(matrix.extent(1), mass.extent(1));
    EXPECT_GT(frobenius_norm(matrix), 0.0);
    for (int i = 0; i < static_cast<int>(mass.extent(0)); ++i) {
        EXPECT_GT(mass(i, i), 0.0);
    }
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest,
     GenericSourceHookMatchesMappedPhysicalQuadrature) {
    auto mesh = make_mapped_quad_mesh();
    auto weak_form = std::make_shared<ScalarAdvectionDiffusionWeakFormulation>(Vec2{0.0, 0.0}, 1.0);
    DGAssembler assembler(mesh, weak_form);
    const auto source = [](const Vec2& x) { return x[0] - 2.0 * x[1]; };

    assembler.assemble(source, nullptr);
    const auto rhs = tpetra_to_view(*assembler.get_rhs());
    for (int elem_id = 0; elem_id < mesh->get_n_elements(); ++elem_id) {
        const DView1 expected = weak_form->compute_source_integral(elem_id, source, mesh);
        const auto dofs = assembler.get_dof_indices(elem_id, 0);
        ASSERT_EQ(expected.extent(0), dofs.size());
        for (int basis = 0; basis < static_cast<int>(expected.extent(0)); ++basis) {
            EXPECT_NEAR(rhs[dofs[basis]], expected[basis], 1e-12);
        }
    }
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, MeshNeumannBoundaryOverridesDefaultDirichlet) {
    auto mesh = make_single_quad_mesh();
    const auto neumann = make_neumann_bc(2.0);
    mesh->set_boundary_condition("Bottom", neumann);
    mesh->set_boundary_condition("Top", neumann);
    mesh->set_boundary_condition("Left", neumann);
    mesh->set_boundary_condition("Right", neumann);

    auto weak_form = std::make_shared<ScalarAdvectionDiffusionWeakFormulation>(Vec2{0.0, 0.0}, 1.0);
    DGAssembler assembler(mesh, weak_form);
    assembler.assemble();

    const DView2 assembled = tpetra_to_dense(*assembler.get_system_matrix());
    const DView2 volume =
        weak_form->compute_volume_integral(mesh->get_element_data(0), mesh->get_dg_space());
    ASSERT_EQ(assembled.extent(0), volume.extent(0));
    for (int i = 0; i < static_cast<int>(volume.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(volume.extent(1)); ++j) {
            EXPECT_NEAR(assembled(i, j), volume(i, j), 1e-12);
        }
    }
    EXPECT_GT(norm(tpetra_to_view(*assembler.get_rhs())), 0.0);
}

TEST(ScalarAdvectionDiffusionWeakFormulationTest, MeshRobinBoundaryAddsReactionMatrix) {
    auto mesh = make_single_quad_mesh();
    const auto robin = make_robin_bc(2.0, 3.0);
    mesh->set_boundary_condition("Bottom", robin);
    mesh->set_boundary_condition("Top", robin);
    mesh->set_boundary_condition("Left", robin);
    mesh->set_boundary_condition("Right", robin);

    auto weak_form = std::make_shared<ScalarAdvectionDiffusionWeakFormulation>(Vec2{0.0, 0.0}, 1.0);
    DGAssembler assembler(mesh, weak_form);
    assembler.assemble();

    EXPECT_GT(frobenius_norm(tpetra_to_dense(*assembler.get_system_matrix())), 0.0);
    EXPECT_GT(norm(tpetra_to_view(*assembler.get_rhs())), 0.0);
}
