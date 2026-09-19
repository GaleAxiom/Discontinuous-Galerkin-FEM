#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/scalar_advection_diffusion_solver.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <memory>
#include <utility>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {
struct ErrorPair {
    double l2;
    double h1;
};

std::shared_ptr<DGMesh> make_mesh(int cells_per_side, int order) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    const double dx = 1.0 / static_cast<double>(cells_per_side);
    auto mesh = MeshCreator::create_rectangular_mesh(dx, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
    return mesh;
}

std::shared_ptr<DGMesh> make_graded_anisotropic_mesh(int order) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(0.25, false, 0.0, 1.0, 0.0, 0.5,
                                                     MeshGrading::ProgressionToBottom, 3.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
    return mesh;
}

double exact(const Vec2& x) {
    return std::sin(M_PI * x[0]) * std::sin(M_PI * x[1]);
}

Vec2 exact_gradient(const Vec2& x) {
    return Vec2{M_PI * std::cos(M_PI * x[0]) * std::sin(M_PI * x[1]),
                M_PI * std::sin(M_PI * x[0]) * std::cos(M_PI * x[1])};
}

ErrorPair solve_error(int cells_per_side, int order) {
    auto mesh = make_mesh(cells_per_side, order);
    ScalarAdvectionDiffusionDGSolver solver(mesh, Vec2{0.0, 0.0}, 1.0);
    solver.set_verbose(false);
    solver.solve([](const Vec2& x) { return 2.0 * M_PI * M_PI * exact(x); },
                 [](const Vec2& x) { return exact(x); });
    const auto errors = solver.compute_error(exact, exact_gradient);
    return {errors.at("L2"), errors.at("H1")};
}

ErrorPair solve_variable_coefficient_error(int cells_per_side) {
    auto mesh = make_mesh(cells_per_side, 1);
    const auto diffusion = [](const Vec2& x) { return 1.0 + x[0]; };
    ScalarAdvectionDiffusionDGSolver solver(
        mesh, [](const Vec2&) { return Vec2{0.0, 0.0}; }, diffusion);
    solver.set_verbose(false);
    solver.solve(
        [diffusion](const Vec2& x) {
            const double u_x = M_PI * std::cos(M_PI * x[0]) * std::sin(M_PI * x[1]);
            return 2.0 * M_PI * M_PI * diffusion(x) * exact(x) - u_x;
        },
        [](const Vec2& x) { return exact(x); });
    const auto errors = solver.compute_error(exact, exact_gradient);
    return {errors.at("L2"), errors.at("H1")};
}

ErrorPair solve_graded_anisotropic_error() {
    auto mesh = make_graded_anisotropic_mesh(1);
    const auto diffusion = [](const Vec2& x) { return 1.0 + 0.5 * x[0]; };
    const auto exact_graded = [](const Vec2& x) {
        return std::sin(M_PI * x[0]) * std::sin(2.0 * M_PI * x[1]);
    };
    const auto gradient_graded = [](const Vec2& x) {
        return Vec2{M_PI * std::cos(M_PI * x[0]) * std::sin(2.0 * M_PI * x[1]),
                    2.0 * M_PI * std::sin(M_PI * x[0]) * std::cos(2.0 * M_PI * x[1])};
    };
    ScalarAdvectionDiffusionDGSolver solver(
        mesh, [](const Vec2&) { return Vec2{0.0, 0.0}; }, diffusion);
    solver.set_verbose(false);
    solver.solve(
        [diffusion, exact_graded](const Vec2& x) {
            const double u_x = M_PI * std::cos(M_PI * x[0]) * std::sin(2.0 * M_PI * x[1]);
            return 5.0 * M_PI * M_PI * diffusion(x) * exact_graded(x) - 0.5 * u_x;
        },
        exact_graded);
    const auto errors = solver.compute_error(exact_graded, gradient_graded);
    return {errors.at("L2"), errors.at("H1")};
}
}  // namespace

TEST(ScalarAdvectionDiffusionConvergenceTest, HRefinementHasExpectedSIPGScaling) {
    const ErrorPair coarse = solve_error(1, 1);
    const ErrorPair fine = solve_error(2, 1);
    const double l2_rate = std::log(coarse.l2 / fine.l2) / std::log(2.0);
    const double h1_rate = std::log(coarse.h1 / fine.h1) / std::log(2.0);

    EXPECT_GT(l2_rate, 1.25);
    EXPECT_GT(h1_rate, 0.75);
}

TEST(ScalarAdvectionDiffusionConvergenceTest, PRefinementImprovesSmoothManufacturedSolution) {
    const ErrorPair linear = solve_error(1, 1);
    const ErrorPair quadratic = solve_error(1, 2);

    EXPECT_LT(quadratic.l2, 0.35 * linear.l2);
    EXPECT_LT(quadratic.h1, 0.55 * linear.h1);
}

TEST(ScalarAdvectionDiffusionConvergenceTest, VariableDiffusionRetainsManufacturedHScaling) {
    const ErrorPair coarse = solve_variable_coefficient_error(1);
    const ErrorPair fine = solve_variable_coefficient_error(2);
    const double l2_rate = std::log(coarse.l2 / fine.l2) / std::log(2.0);
    const double h1_rate = std::log(coarse.h1 / fine.h1) / std::log(2.0);

    EXPECT_GT(l2_rate, 1.0);
    EXPECT_GT(h1_rate, 0.6);
}

TEST(ScalarAdvectionDiffusionConvergenceTest,
     VariableDiffusionRemainsStableOnGradedAnisotropicMesh) {
    const ErrorPair error = solve_graded_anisotropic_error();
    EXPECT_TRUE(std::isfinite(error.l2));
    EXPECT_TRUE(std::isfinite(error.h1));
    EXPECT_LT(error.l2, 0.2);
    EXPECT_LT(error.h1, 2.0);
}
