/**
 * @file periodic_mesh_test.cpp
 * @brief Regression tests for DGMesh::set_periodic_boundaries keeping every face list consistent.
 *
 * After pairing, a periodic face is an interior face. It must drop out of BOTH boundary lists
 * (get_boundary_faces() and get_boundary_face_data()); otherwise any assembler that loops over
 * get_boundary_faces() applies a boundary flux on top of the interior flux (the time-dependent
 * scalar weak forms), or hits the PERIODIC boundary condition and throws (DGResidualAssembler).
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <memory>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

std::shared_ptr<DGMesh> make_periodic_square(int cells_per_side, int order, bool both = true) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {  // NOLINT(bugprone-empty-catch): gmsh may not be initialized yet
    }
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0 / cells_per_side, false);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
    mesh->set_periodic_boundaries("Left", "Right");
    if (both) {
        mesh->set_periodic_boundaries("Bottom", "Top");
    }
    return mesh;
}

// Minimal residual operator: zero volume/interior contributions, and a boundary residual that
// refuses periodic faces exactly like the Euler, Navier-Stokes and SST operators do.
class RejectPeriodicOperator : public DGResidualOperator {
public:
    [[nodiscard]] int get_n_vars() const noexcept override { return 1; }
    [[nodiscard]] DView2 volume_residual(int, const DView2& state, const ElementData&,
                                         std::shared_ptr<DGSpace>) const override {
        return DView2("vol", state.extent(0), 1);
    }
    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int, int, const DView2& state_L, const DView2& state_R, const FaceData&,
                           const FaceData&, std::shared_ptr<DGSpace>,
                           const IView1&) const override {
        return {DView2("L", state_L.extent(0), 1), DView2("R", state_R.extent(0), 1)};
    }
    [[nodiscard]] DView2 boundary_face_residual(int, int, const DView2& state, const FaceData&,
                                                std::shared_ptr<BoundaryConditionEuler> bc,
                                                std::shared_ptr<DGSpace>) const override {
        if (bc && bc->get_type() == BCTypeEuler::PERIODIC) {
            throw std::runtime_error("PERIODIC face reached the boundary loop");
        }
        return DView2("bnd", state.extent(0), 1);
    }
    // Allocation-free variants: DGResidualAssembler calls these inside Kokkos::parallel_for,
    // where the allocating defaults would deadlock under Kokkos::OpenMP.
    void volume_residual_into(int, const DView2&, const ElementData&,
                              const std::shared_ptr<DGSpace>&, const DView2& out) const override {
        zero(out);
    }
    void interior_face_residual_into(int, int, const DView2&, const DView2&, const FaceData&,
                                     const FaceData&, const std::shared_ptr<DGSpace>&,
                                     const IView1&, const DView2& out_L,
                                     const DView2& out_R) const override {
        zero(out_L);
        zero(out_R);
    }
    void boundary_face_residual_into(int, int, const DView2&, const FaceData&,
                                     const std::shared_ptr<BoundaryConditionEuler>& bc,
                                     const std::shared_ptr<DGSpace>&,
                                     const DView2& out) const override {
        if (bc && bc->get_type() == BCTypeEuler::PERIODIC) {
            throw std::runtime_error("PERIODIC face reached the boundary loop");
        }
        zero(out);
    }

private:
    static void zero(const DView2& out) {
        for (int i = 0; i < static_cast<int>(out.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(out.extent(1)); ++j) {
                out(i, j) = 0.0;
            }
        }
    }
};

double integrate_mean(const std::shared_ptr<DGMesh>& mesh, const DView1& coeffs) {
    const auto dg_space = mesh->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    double total = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            double u = 0.0;
            for (int i = 0; i < n_basis; ++i) {
                u += coeffs[e * n_basis + i] * phi(q, i);
            }
            total += weights[q] * std::abs(elem.J_det_vol(q, 0)) * u;
        }
    }
    return total;
}

double l2_error(const std::shared_ptr<DGMesh>& mesh, const DView1& coeffs,
                const std::function<double(const Vec2&)>& exact) {
    const auto dg_space = mesh->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    double sum = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            double u = 0.0;
            for (int i = 0; i < n_basis; ++i) {
                u += coeffs[e * n_basis + i] * phi(q, i);
            }
            const double diff = u - exact(row2(elem.quad_points_vol, q));
            sum += weights[q] * std::abs(elem.J_det_vol(q, 0)) * diff * diff;
        }
    }
    return std::sqrt(sum);
}

// Shifted so the mean is non-zero: a spurious outflow boundary term then visibly drains mass.
double sine_wave(const Vec2& x) {
    return 1.0 + 0.5 * std::sin(2.0 * M_PI * (x[0] + x[1]));
}

struct AdvectionResult {
    double mass_initial;
    double mass_final;
    double l2;
};

AdvectionResult advect_one_period(int cells_per_side, int order) {
    auto mesh = make_periodic_square(cells_per_side, order);
    AdvectionDGSolver solver(mesh, Vec2{1.0, 1.0});
    solver.set_verbose(false);
    const double h = 1.0 / cells_per_side;
    const double dt_target = 0.1 * h / (2.0 * order + 1.0);
    const int n_steps = static_cast<int>(std::ceil(1.0 / dt_target));
    const double dt = 1.0 / n_steps;  // lands exactly on T=1, one full period for beta=(1,1)
    auto frames = solver.solve(sine_wave, 1.0 - 0.5 * dt, dt, nullptr, n_steps + 1);
    const DView1 u0 = tpetra_to_view(*frames.front());
    const DView1 uT = tpetra_to_view(*frames.back());
    return {integrate_mean(mesh, u0), integrate_mean(mesh, uT), l2_error(mesh, uT, sine_wave)};
}

}  // namespace

TEST(PeriodicMeshTest, BoundaryFaceListsStayConsistentAfterPairing) {
    for (const int cells : {2, 3, 4}) {
        auto mesh = make_periodic_square(cells, 1, /*both=*/false);
        EXPECT_EQ(mesh->get_boundary_faces().size(), mesh->get_boundary_face_data().size())
            << cells << "x" << cells << " mesh, Left/Right periodic";
        for (const auto& [elem, face] : mesh->get_boundary_faces()) {
            EXPECT_TRUE(mesh->is_boundary_face(elem, face))
                << "periodic face (" << elem << "," << face << ") still listed as boundary";
        }

        mesh->set_periodic_boundaries("Bottom", "Top");
        EXPECT_TRUE(mesh->get_boundary_faces().empty()) << cells << "x" << cells;
        EXPECT_TRUE(mesh->get_boundary_face_data().empty()) << cells << "x" << cells;
        // Fully periodic quad mesh: every face is interior, each counted once.
        EXPECT_EQ(mesh->get_interior_faces().size(),
                  static_cast<size_t>(2 * mesh->get_n_elements()))
            << cells << "x" << cells;
    }
}

TEST(PeriodicMeshTest, ResidualAssemblerDoesNotVisitPeriodicFacesAsBoundaries) {
    auto mesh = make_periodic_square(3, 1);
    DGResidualAssembler assembler(mesh, std::make_shared<RejectPeriodicOperator>());
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    std::vector<DView2> state(mesh->get_n_elements());
    for (auto& s : state) {
        s = DView2("state", n_basis, 1);
    }
    EXPECT_NO_THROW((void)assembler.assemble(state));
}

TEST(PeriodicMeshTest, PeriodicAdvectionConservesMassAndConverges) {
    const AdvectionResult coarse = advect_one_period(4, 1);
    const AdvectionResult fine = advect_one_period(8, 1);

    EXPECT_NEAR(coarse.mass_initial, 1.0, 1e-12);
    EXPECT_NEAR(coarse.mass_final, coarse.mass_initial, 1e-11)
        << "mass drifts on a fully periodic mesh";
    EXPECT_NEAR(fine.mass_final, fine.mass_initial, 1e-11)
        << "mass drifts on a fully periodic mesh";

    const double rate = std::log(coarse.l2 / fine.l2) / std::log(2.0);
    EXPECT_GT(rate, 1.6) << "L2 errors " << coarse.l2 << " -> " << fine.l2;
    EXPECT_LT(fine.l2, 0.05);
}
