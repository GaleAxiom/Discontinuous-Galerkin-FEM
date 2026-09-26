/**
 * @file scalar_advection_inflow_test.cpp
 * @brief Regression tests for the advective inflow boundary datum of the scalar
 * advection-diffusion SIPG operator with a non-zero advection velocity.
 *
 * The volume term is -(u beta, grad v), so the face flux enters the left-hand side as
 * +<beta.n u_hat, v>. On outflow (beta.n >= 0) u_hat = u stays on the LHS; on inflow u_hat = g is
 * data and must move to the right-hand side as -<beta.n g, v>. Every older scalar test used
 * beta = 0, so the inflow branch was never exercised.
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/scalar_advection_diffusion_solver.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

std::shared_ptr<DGMesh> make_unit_square(int cells_per_side, int order) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {  // NOLINT(bugprone-empty-catch): gmsh may not be initialized yet
    }
    gmsh::initialize();
    const double dx = 1.0 / static_cast<double>(cells_per_side);
    auto mesh = MeshCreator::create_rectangular_mesh(dx, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
    return mesh;
}

// Smooth manufactured solution that is NON-zero on the inflow boundaries (x=0 and y=0 for
// beta=(1,0.5)), so a wrong-sign inflow datum cannot hide behind g=0.
constexpr double kA = 1.3 * M_PI;
constexpr double kB = 1.1 * M_PI;

double mms_exact(const Vec2& x) {
    return std::cos(kA * x[0] + 0.2) * std::sin(kB * x[1] + 0.4) + 0.5;
}

Vec2 mms_gradient(const Vec2& x) {
    return Vec2{-kA * std::sin(kA * x[0] + 0.2) * std::sin(kB * x[1] + 0.4),
                kB * std::cos(kA * x[0] + 0.2) * std::cos(kB * x[1] + 0.4)};
}

double mms_laplacian(const Vec2& x) {
    return -(kA * kA + kB * kB) * (mms_exact(x) - 0.5);
}

double solve_mms_l2(int cells_per_side, int order, const Vec2& beta, double diffusion) {
    auto mesh = make_unit_square(cells_per_side, order);
    ScalarAdvectionDiffusionDGSolver solver(mesh, beta, diffusion);
    solver.set_verbose(false);
    (void)solver.solve(
        [beta, diffusion](const Vec2& x) {
            return dot(beta, mms_gradient(x)) - diffusion * mms_laplacian(x);
        },
        mms_exact);
    return solver.compute_error(mms_exact, mms_gradient).at("L2");
}

}  // namespace

TEST(ScalarAdvectionInflowTest, NearlyPureAdvectionTransportsConstantInflowValue) {
    // -k Lap u + beta.grad u = 0 with u = g on the boundary has the exact solution u == g.
    // With k -> 0 the diffusive Dirichlet terms are negligible, so the interior value is set
    // entirely by the advective inflow datum.
    constexpr double g = 2.0;
    const Vec2 beta{1.0, 0.5};
    auto mesh = make_unit_square(4, 1);
    ScalarAdvectionDiffusionDGSolver solver(mesh, beta, 1.0e-10);
    solver.set_verbose(false);
    (void)solver.solve([](const Vec2&) { return 0.0; }, [](const Vec2&) { return g; });

    const double l2 = solver.compute_error([](const Vec2&) { return g; }).at("L2");
    EXPECT_LT(l2, 1.0e-8) << "Constant inflow value g=" << g << " is not transported (L2 error "
                          << l2 << "); a sign error in the inflow datum yields u ~ -g";
}

TEST(ScalarAdvectionInflowTest, AdvectionDominatedManufacturedSolutionConvergesAtOptimalRate) {
    // Mesh Peclet number |beta| h / k ~ 140-280 on these meshes: advection dominated, where the
    // upwind-DG L2 estimate is O(h^(p+1/2)) (p+1 is often observed but not guaranteed). Measured
    // on these levels: p=1 -> 2.02, p=2 -> 2.40 (and 2.55 on the next level, 8->16). With the
    // wrong-sign inflow datum the errors stay O(1) with rates 0.2 / 0.4.
    const Vec2 beta{1.0, 0.5};
    constexpr double k = 1.0e-3;
    for (int order = 1; order <= 2; ++order) {
        const double coarse = solve_mms_l2(4, order, beta, k);
        const double fine = solve_mms_l2(8, order, beta, k);
        const double rate = std::log(coarse / fine) / std::log(2.0);
        EXPECT_GT(rate, order + 0.35) << "p=" << order << " L2 errors " << coarse << " -> " << fine
                                      << " (rate " << rate << ")";
        EXPECT_LT(fine, 0.05) << "p=" << order;
    }
}
