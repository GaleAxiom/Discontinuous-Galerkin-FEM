/**
 * @file s4_laplace_clockwise.cpp
 * @brief Verification driver: SIPG Laplace -Lap u = 2 pi^2 sin(pi x) sin(pi y), u=0 on the
 * boundary, on the SAME structured 8x8 quad grid stored with counter-clockwise, clockwise and
 * alternating element vertex winding.
 *
 * Usage: s4_laplace_clockwise <output_dir>
 * Writes <output_dir>/laplace_{ccw,cw,mixed}_p2_n8.vtk (numerical, analytical, error).
 */

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <filesystem>

#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

using namespace dgfem;

namespace {

enum class Winding { CounterClockwise, Clockwise, Alternating };

std::shared_ptr<DGMesh> make_mesh(int n, Winding winding) {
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
            const bool cw = winding == Winding::Clockwise ||
                            (winding == Winding::Alternating && (i + j) % 2 == 1);
            const int ccw_ids[4] = {vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)};
            const int cw_ids[4] = {vid(i, j), vid(i, j + 1), vid(i + 1, j + 1), vid(i + 1, j)};
            for (int k = 0; k < 4; ++k) {
                elements(j * n + i, k) = cw ? cw_ids[k] : ccw_ids[k];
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
    for (const auto& entry : tags) {
        mesh->set_boundary_condition(entry.first, zero);
    }
    return mesh;
}

double exact(const Vec2& x) {
    return std::sin(M_PI * x[0]) * std::sin(M_PI * x[1]);
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " <output_dir>" << std::endl;
        return 2;
    }
    const std::filesystem::path out(argv[1]);
    std::filesystem::create_directories(out);
    std::cout << std::scientific << std::setprecision(6);

    const std::vector<std::pair<std::string, Winding>> cases = {{"ccw", Winding::CounterClockwise},
                                                                {"cw", Winding::Clockwise},
                                                                {"mixed", Winding::Alternating}};
    for (const auto& [name, winding] : cases) {
        auto mesh = make_mesh(8, winding);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 1);
        LaplaceDGSolver solver(mesh, 10.0);
        solver.set_verbose(false);
        const DView1 u = solver.solve([](const Vec2& x) { return 2.0 * M_PI * M_PI * exact(x); });
        VTKWriter::write_with_analytical(mesh, u, exact,
                                         (out / ("laplace_" + name + "_p2_n8")).string(), 4);
        const auto err = solver.compute_error(exact);
        std::cout << "RESULT winding=" << name << " p=2 n=8 L2=" << err.at("L2") << std::endl;
    }
    return 0;
}
