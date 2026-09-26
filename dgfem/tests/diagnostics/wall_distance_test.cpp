/**
 * @file wall_distance_test.cpp
 * @brief Brute-force wall distance (restored from 952da26 and adapted to a pointwise field).
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <algorithm>
#include <memory>
#include <stdexcept>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

class WallDistanceTest : public testing::Test {
protected:
    void SetUp() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {}
        gmsh::initialize();
    }
    void TearDown() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {}
    }

    // Channel [0,2]x[0,1] with no-slip walls at y = 0 ("Bottom") and y = 1 ("Top").
    static std::shared_ptr<DGMesh> make_channel(double dx, bool triangles) {
        auto mesh = MeshCreator::create_rectangular_mesh(dx, triangles, 0.0, 2.0, 0.0, 1.0);
        mesh->initialize_dg_space(std::make_shared<DGSpace>(triangles ? "triangle" : "quad", 1));
        const auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                   Vec4{1.0, 0.0, 0.0, 1.0});
        const auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                                        Vec4{1.0, 0.0, 0.0, 1.0});
        mesh->set_boundary_condition_euler("Bottom", wall);
        mesh->set_boundary_condition_euler("Top", wall);
        mesh->set_boundary_condition_euler("Left", far_field);
        mesh->set_boundary_condition_euler("Right", far_field);
        return mesh;
    }
};

double analytic_channel_distance(const Vec2& x) {
    return std::min(x[1], 1.0 - x[1]);
}

}  // namespace

namespace {

double max_quadrature_error(const std::shared_ptr<DGMesh>& mesh) {
    const auto d = make_wall_distance_field(mesh);
    double max_error = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& points = mesh->get_element_data(e).quad_points_vol;
        for (int q = 0; q < static_cast<int>(points.extent(0)); ++q) {
            const Vec2 x = row2(points, q);
            max_error = std::max(max_error, std::abs(d(x) - analytic_channel_distance(x)));
        }
    }
    return max_error;
}

}  // namespace

TEST_F(WallDistanceTest, MatchesAnalyticChannelDistanceOnQuads) {
    EXPECT_LT(max_quadrature_error(make_channel(0.25, false)), 1e-12);
}

TEST_F(WallDistanceTest, MatchesAnalyticChannelDistanceOnTriangles) {
    EXPECT_LT(max_quadrature_error(make_channel(0.25, true)), 1e-12);
}

TEST_F(WallDistanceTest, IsExactlyZeroOnWallFacesAndPositiveOnInflowFaces) {
    auto mesh = make_channel(0.5, false);
    const auto d = make_wall_distance_field(mesh);
    for (const auto& face : mesh->get_boundary_face_data()) {
        const auto& points = mesh->get_element_face_data(face.elem_L, face.face_L).quad_points;
        for (int q = 0; q < static_cast<int>(points.extent(0)); ++q) {
            const Vec2 x = row2(points, q);
            if (face.bc_euler->get_type() == BCTypeEuler::NO_SLIP_WALL) {
                EXPECT_NEAR(d(x), 0.0, 1e-14);
            } else {
                EXPECT_NEAR(d(x), analytic_channel_distance(x), 1e-12);
            }
        }
    }
}

TEST_F(WallDistanceTest, PerElementCentroidDistanceAndTagSelection) {
    auto mesh = make_channel(0.25, false);
    const auto centroid_distance = build_wall_distance(mesh);
    ASSERT_EQ(static_cast<int>(centroid_distance.size()), mesh->get_n_elements());
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const DView2 vertices = mesh->get_element_vertices(e);
        Vec2 c{0.0, 0.0};
        for (int i = 0; i < static_cast<int>(vertices.extent(0)); ++i) {
            c += row2(vertices, i);
        }
        c /= static_cast<double>(vertices.extent(0));
        EXPECT_NEAR(centroid_distance[e], analytic_channel_distance(c), 1e-12);
    }

    // Selecting only the bottom wall by tag gives d = y.
    const auto bottom_only = make_wall_distance_field(collect_wall_segments(mesh, {"Bottom"}));
    EXPECT_NEAR(bottom_only(Vec2{1.3, 0.8}), 0.8, 1e-14);
    // Beyond the end of a wall segment the distance is to its end point.
    EXPECT_NEAR(distance_to_wall_segments(Vec2{3.0, 0.0}, collect_wall_segments(mesh, {"Bottom"})),
                1.0, 1e-14);
}

TEST_F(WallDistanceTest, MeshWithoutWallsIsRejectedByTheField) {
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1));
    EXPECT_THROW(static_cast<void>(make_wall_distance_field(mesh)), std::invalid_argument);
    for (const double d : build_wall_distance(mesh)) {
        EXPECT_TRUE(std::isinf(d));
    }
}
