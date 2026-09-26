#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <memory>
#include <utility>
#include <vector>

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
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    return mesh;
}

SSTCoupledSolver::State constant_state(const std::shared_ptr<DGMesh>& mesh) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView2 element("sst_solver_state", n_basis, SSTStateLayout::N_VARIABLES);
    element(0, SSTStateLayout::DENSITY) = 1.0;
    element(0, SSTStateLayout::MEAN_TOTAL_ENERGY) = 3.0;
    element(0, SSTStateLayout::DENSITY_K) = 0.04;
    element(0, SSTStateLayout::DENSITY_OMEGA) = 2.0;
    return {element};
}

void set_boundaries(const std::shared_ptr<DGMesh>& mesh) {
    const Vec4 primitive{1.0, 0.0, 0.0, 1.2};
    const auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                             primitive_to_conserved(primitive));
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, bc);
    }
}

std::shared_ptr<SSTCoupledResidualOperator> make_operator() {
    SSTBoundaryProvider turbulence_boundaries = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.04; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        return data;
    };
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        std::move(turbulence_boundaries));
}

}  // namespace

TEST(SSTCoupledSolverTest, UsesOrdinarySixComponentMassAndReturnsACompleteRhs) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    const auto rhs = solver.compute_rhs(state);

    ASSERT_EQ(rhs.size(), 1U);
    EXPECT_EQ(rhs[0].extent(1), static_cast<std::size_t>(SSTStateLayout::N_VARIABLES));
    EXPECT_NE(rhs[0](0, SSTStateLayout::DENSITY_K), 0.0);
    EXPECT_NE(rhs[0](0, SSTStateLayout::DENSITY_OMEGA), 0.0);
}

TEST(SSTCoupledSolverTest, SSPRKAndPointImplicitAdvancePreserveAdmissibility) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    const std::vector<double> dt{1.0e-5};

    const auto explicit_step = solver.advance(state, dt);
    const auto point_implicit_step = solver.advance_point_implicit(state, dt);
    EXPECT_TRUE(SSTAdmissibility::inspect(explicit_step, mesh->get_dg_space()).admissible);
    EXPECT_TRUE(SSTAdmissibility::inspect(point_implicit_step, mesh->get_dg_space()).admissible);
}

TEST(SSTCoupledSolverTest, ComputesAPhysicalStepFractionForANegativeTurbulenceUpdate) {
    auto mesh = make_mesh();
    set_boundaries(mesh);
    auto solver = SSTCoupledSolver(mesh, make_operator());
    const auto state = constant_state(mesh);
    auto delta = constant_state(mesh);
    delta[0](0, SSTStateLayout::DENSITY_K) = -0.08;

    const double alpha = solver.max_admissible_step(state, delta);
    EXPECT_GT(alpha, 0.0);
    EXPECT_LT(alpha, 1.0);
}
