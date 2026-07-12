/**
 * @file wall_distance_test.cpp
 * @brief Unit tests for the brute-force geometric wall-distance computation (Phase 2 of the
 * k-omega SST plan), a prerequisite for the F1/F2 blending functions in Phase 1.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <limits>
#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

class WallDistanceTest : public Test {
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
};

}  // namespace

TEST_F(WallDistanceTest, NoWallsGivesInfiniteDistanceEverywhere) {
    // dx=0.2 over a 1x0.2 domain -> a single row of 5 quad elements; no boundary tagged
    // NO_SLIP_WALL (leave every tag at its default/unset BC).
    auto mesh =
        MeshCreator::create_rectangular_mesh(0.2, /*use_triangles=*/false, 0.0, 1.0, 0.0, 0.2);
    auto space = std::make_shared<DGSpace>("quad", 1);
    mesh->initialize_dg_space(space, 4);
    mesh->build_precomputed_faces();

    std::vector<double> distance = build_wall_distance(mesh);
    ASSERT_EQ(static_cast<int>(distance.size()), mesh->get_n_elements());
    for (double d : distance) {
        EXPECT_TRUE(std::isinf(d));
    }
}

TEST_F(WallDistanceTest, DistanceIncreasesMonotonicallyAwayFromTheWall) {
    // dx=0.1 over a 1x0.5 domain -> 10x5 quad elements. Tag "Bottom" (y=0) as NO_SLIP_WALL;
    // every other side gets a harmless FAR_FIELD placeholder so set_boundary_condition_euler
    // has something consistent to work with (only Bottom's type matters to build_wall_distance).
    auto mesh =
        MeshCreator::create_rectangular_mesh(0.1, /*use_triangles=*/false, 0.0, 1.0, 0.0, 0.5);
    auto space = std::make_shared<DGSpace>("quad", 1);
    mesh->initialize_dg_space(space, 4);
    // build_precomputed_faces() must run BEFORE set_boundary_condition_euler(): the BC pointer
    // is only retroactively attached to already-built FaceConnectivity entries (see
    // DGMesh::set_boundary_condition_euler's "Update precomputed boundary face data" loop) --
    // calling it in the other order leaves every face's bc_euler null.
    mesh->build_precomputed_faces();

    auto wall_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                            Vec4{1.0, 0.0, 0.0, 1.0});
    auto far_field_bc =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, Vec4{1.0, 0.0, 0.0, 1.0});
    mesh->set_boundary_condition_euler("Bottom", wall_bc);
    mesh->set_boundary_condition_euler("Top", far_field_bc);
    mesh->set_boundary_condition_euler("Left", far_field_bc);
    mesh->set_boundary_condition_euler("Right", far_field_bc);

    std::vector<double> distance = build_wall_distance(mesh);
    ASSERT_EQ(static_cast<int>(distance.size()), mesh->get_n_elements());

    // Group elements by row (approximate y-centroid, since a structured 10x5 quad mesh gives
    // exactly 5 distinct row heights: 0.05, 0.15, 0.25, 0.35, 0.45) and check the distance for
    // each row matches the analytic centroid-to-wall-line distance (the wall sits exactly at
    // y=0, so this is exactly the row's y-centroid) with a loose tolerance (the wall "point" is
    // the mean of the face's quadrature points, not the exact geometric midpoint, but for an
    // order-1 quad's straight bottom edge these coincide up to quadrature placement, which is
    // symmetric about the true midpoint).
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double y_c = 0.0;
        for (int i = 0; i < n_verts; ++i) {
            y_c += vertices(i, 1);
        }
        y_c /= n_verts;

        EXPECT_NEAR(distance[e], y_c, 1e-9) << "element " << e << " at y_centroid=" << y_c
                                            << " expected distance ~= y_centroid "
                                               "(wall is the y=0 line)";
    }
}

TEST_F(WallDistanceTest, SublayerAdjacencyFlagsFirstLayerPlusDistanceBand) {
    // 10x5 quad mesh over 1x0.5, Bottom = NO_SLIP_WALL. Rows sit at y-centroids 0.05, 0.15,
    // 0.25, 0.35, 0.45. With sublayer_thickness = 0.2, the distance criterion flags rows 1-2
    // (0.05, 0.15); the first-layer criterion independently flags row 1. Rows 3-5 stay unflagged.
    auto mesh =
        MeshCreator::create_rectangular_mesh(0.1, /*use_triangles=*/false, 0.0, 1.0, 0.0, 0.5);
    auto space = std::make_shared<DGSpace>("quad", 1);
    mesh->initialize_dg_space(space, 4);
    mesh->build_precomputed_faces();
    auto wall_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                            Vec4{1.0, 0.0, 0.0, 1.0});
    mesh->set_boundary_condition_euler("Bottom", wall_bc);

    std::vector<double> distance = build_wall_distance(mesh);
    std::vector<std::uint8_t> band = build_wall_adjacency(mesh, distance, 0.2);
    ASSERT_EQ(static_cast<int>(band.size()), mesh->get_n_elements());

    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double y_c = 0.0;
        for (int i = 0; i < n_verts; ++i) {
            y_c += vertices(i, 1);
        }
        y_c /= n_verts;
        const bool expected = y_c <= 0.2;
        EXPECT_EQ(band[e] != 0, expected)
            << "element " << e << " at y_centroid=" << y_c << " (threshold 0.2)";
    }

    // The band overload must be a superset of the first-layer-only version.
    std::vector<std::uint8_t> first_layer = build_wall_adjacency(mesh);
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        if (first_layer[e]) {
            EXPECT_TRUE(band[e]) << "element " << e;
        }
    }
}

TEST_F(WallDistanceTest, ReturnsOnePerElement) {
    auto mesh =
        MeshCreator::create_rectangular_mesh(0.25, /*use_triangles=*/false, 0.0, 1.0, 0.0, 0.5);
    auto space = std::make_shared<DGSpace>("quad", 1);
    mesh->initialize_dg_space(space, 4);
    mesh->build_precomputed_faces();
    auto wall_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                            Vec4{1.0, 0.0, 0.0, 1.0});
    mesh->set_boundary_condition_euler("Bottom", wall_bc);

    std::vector<double> distance = build_wall_distance(mesh);
    EXPECT_EQ(static_cast<int>(distance.size()), mesh->get_n_elements());
}
