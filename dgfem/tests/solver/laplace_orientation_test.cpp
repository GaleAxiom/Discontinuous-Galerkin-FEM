/**
 * @file laplace_orientation_test.cpp
 * @brief The Laplace DG solution must not depend on the vertex winding of the elements.
 *
 * A clockwise element has a negative Jacobian determinant. Every integral must weight with
 * |J_det|; using the signed value flips that element's contribution.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/dg_solver.hpp>

#include <map>
#include <memory>
#include <string>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

enum class Winding { CounterClockwise, Clockwise, Alternating };

// Structured n x n quad mesh of the unit square with the requested element vertex winding.
std::shared_ptr<DGMesh> make_structured_quad_mesh(int n, Winding winding) {
    DView2 vertices("vertices", (n + 1) * (n + 1), 2);
    auto vid = [n](int i, int j) { return j * (n + 1) + i; };
    for (int j = 0; j <= n; ++j) {
        for (int i = 0; i <= n; ++i) {
            set_row2(vertices, vid(i, j),
                     Vec2{static_cast<double>(i) / n, static_cast<double>(j) / n});
        }
    }

    IView2 elements("elements", n * n, 4);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) {
            const int e = j * n + i;
            const bool clockwise = winding == Winding::Clockwise ||
                                   (winding == Winding::Alternating && (i + j) % 2 == 1);
            const int ccw[4] = {vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)};
            const int cw[4] = {vid(i, j), vid(i, j + 1), vid(i + 1, j + 1), vid(i + 1, j)};
            for (int k = 0; k < 4; ++k) {
                elements(e, k) = clockwise ? cw[k] : ccw[k];
            }
        }
    }

    std::map<std::string, int> tags = {{"Bottom", 1}, {"Right", 2}, {"Top", 3}, {"Left", 4}};
    std::map<int, std::vector<std::pair<int, int>>> edges;
    for (int i = 0; i < n; ++i) {
        edges[1].push_back({vid(i, 0), vid(i + 1, 0)});
        edges[2].push_back({vid(n, i), vid(n, i + 1)});
        edges[3].push_back({vid(i, n), vid(i + 1, n)});
        edges[4].push_back({vid(0, i), vid(0, i + 1)});
    }
    IView1 element_tags("element_tags", n * n);
    auto mesh = std::make_shared<DGMesh>(vertices, elements, element_tags, tags, edges);
    auto zero = make_dirichlet_bc(0.0);
    for (const auto& [name, id] : tags) {
        (void)id;
        mesh->set_boundary_condition(name, zero);
    }
    return mesh;
}

double exact(const Vec2& x) {
    return std::sin(M_PI * x[0]) * std::sin(M_PI * x[1]);
}

std::map<std::string, double> solve_on(Winding winding, int n, int order) {
    auto mesh = make_structured_quad_mesh(n, winding);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), 1);
    LaplaceDGSolver solver(mesh, 10.0);
    solver.set_verbose(false);
    (void)solver.solve([](const Vec2& x) { return 2.0 * M_PI * M_PI * exact(x); });
    return solver.compute_error(exact);
}

}  // namespace

TEST(LaplaceOrientationTest, ClockwiseMeshGivesSameSolutionAsCounterClockwise) {
    const double ccw = solve_on(Winding::CounterClockwise, 4, 2).at("L2");
    const double cw = solve_on(Winding::Clockwise, 4, 2).at("L2");
    const double mixed = solve_on(Winding::Alternating, 4, 2).at("L2");

    EXPECT_LT(ccw, 1e-2) << "sanity: the counter-clockwise mesh should already be accurate";
    EXPECT_NEAR(cw, ccw, 1e-10 + 1e-8 * ccw) << "clockwise mesh L2 error " << cw << " vs " << ccw;
    EXPECT_NEAR(mixed, ccw, 1e-10 + 1e-8 * ccw)
        << "mixed-winding mesh L2 error " << mixed << " vs " << ccw;
}
