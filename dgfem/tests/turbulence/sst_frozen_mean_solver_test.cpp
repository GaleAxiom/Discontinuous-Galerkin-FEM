#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_frozen_mean_solver.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <memory>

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
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1));
    return mesh;
}

SSTFrozenMeanTransport::MeanField mean_field() {
    return [](const Vec2&) {
        return SSTFrozenMeanTransportFields{1.0, Vec2{0.0, 0.0}, 1.0e-3, 0.1, 0.0, 0.0};
    };
}

SSTFrozenMeanSolver::State constant_state(const std::shared_ptr<DGMesh>& mesh) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    SSTFrozenMeanSolver::State state(mesh->get_n_elements());
    for (DView2& element : state) {
        element = DView2("sst_solver_state", n_basis, 2);
        element(0, 0) = 0.04;
        element(0, 1) = 2.0;
    }
    return state;
}

SSTFrozenMeanSolver::BoundaryProvider matching_boundary() {
    return [](int, int) {
        SSTFrozenMeanBoundaryData boundary;
        boundary.k_value = [](const Vec2&) { return 0.04; };
        boundary.omega_value = [](const Vec2&) { return 2.0; };
        return boundary;
    };
}
}  // namespace

TEST(SSTFrozenMeanSolverTest, ComputesMassInvertedSourceRhsForBothVariables) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    const auto rhs = solver.compute_rhs(constant_state(mesh));

    ASSERT_EQ(rhs.size(), static_cast<size_t>(mesh->get_n_elements()));
    EXPECT_LT(rhs[0](0, 0), 0.0);
    EXPECT_LT(rhs[0](0, 1), 0.0);
}

TEST(SSTFrozenMeanSolverTest, SourceOnlyRhsMatchesFrozenMeanEvaluator) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field(), matching_boundary());
    const auto rhs = solver.compute_rhs(constant_state(mesh));

    SSTFrozenMeanState state;
    state.density = 1.0;
    state.turbulent_kinetic_energy = 0.04;
    state.specific_dissipation_rate = 2.0;
    state.molecular_viscosity = 1.0e-3;
    state.wall_distance = 0.1;
    state.strain_rate = 0.0;
    state.vorticity = 0.0;
    const auto evaluation = SSTFrozenMeanModel{}.evaluate(state);

    EXPECT_NEAR(rhs[0](0, 0), evaluation.sources.source_k() / state.density, 1e-12);
    EXPECT_NEAR(rhs[0](0, 1), evaluation.sources.source_omega() / state.density, 1e-12);
}

TEST(SSTFrozenMeanSolverTest, SSPRKAdvanceRetainsPositiveTurbulenceState) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    const auto state = constant_state(mesh);
    const auto advanced = solver.advance(state, std::vector<double>(state.size(), 1.0e-3));

    for (const DView2& element : advanced) {
        EXPECT_GT(element(0, 0), 0.0);
        EXPECT_GT(element(0, 1), 0.0);
    }
}

TEST(SSTFrozenMeanSolverTest, PointImplicitAdvanceRetainsPositiveTurbulenceState) {
    auto mesh = make_mesh();
    SSTFrozenMeanSolver solver(mesh, mean_field());
    const auto state = constant_state(mesh);
    const auto advanced =
        solver.advance_point_implicit(state, std::vector<double>(state.size(), 1.0));

    for (const DView2& element : advanced) {
        EXPECT_GT(element(0, 0), 0.0);
        EXPECT_GT(element(0, 1), 0.0);
    }
}
