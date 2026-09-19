#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>

#include <memory>
#include <set>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "test_helpers.h"

using namespace dgfem;

namespace {

// create_test_mesh() (test_helpers.h) builds two triangles splitting the unit square along its
// diagonal: elem0 = {v0,v1,v2} = (0,0),(1,0),(1,1); elem1 = {v0,v2,v3} = (0,0),(1,1),(0,1).
// elem0's face2 (v2->v0) and elem1's face0 (v0->v2) are the same physical diagonal edge -- the
// mesh's only interior face. The four boundary tags ("bottom","right","top","left") each cover
// exactly one edge: elem0 face0=bottom, elem0 face1=right, elem1 face1=top, elem1 face2=left.
// This gives fully deterministic connectivity/geometry to assert on, without depending on GMSH's
// element/vertex ordering.
std::shared_ptr<DGMesh> make_mesh_with_space(int n_vars = 1) {
    auto mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>("triangle", 1);
    mesh->initialize_dg_space(space, n_vars);
    return mesh;
}

}  // namespace

TEST(DGMeshBoundaryConditionTest, SetAndGetRoundTripsToBoundaryFace) {
    auto mesh = make_mesh_with_space();
    mesh->set_boundary_condition("bottom", make_dirichlet_bc(3.5));

    ASSERT_TRUE(mesh->is_boundary_face(0, 0)) << "elem0 face0 is the bottom edge";
    auto bc = mesh->get_boundary_condition(0, 0);
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::DIRICHLET);
    EXPECT_DOUBLE_EQ(bc->get_value(), 3.5);
}

TEST(DGMeshBoundaryConditionTest, SetThrowsOnUnknownTag) {
    auto mesh = make_mesh_with_space();
    EXPECT_THROW(mesh->set_boundary_condition("nonexistent", make_dirichlet_bc(1.0)),
                 std::invalid_argument);
}

TEST(DGMeshBoundaryConditionTest, GetReturnsNullForInteriorFace) {
    auto mesh = make_mesh_with_space();
    mesh->set_boundary_condition("bottom", make_dirichlet_bc(1.0));

    ASSERT_FALSE(mesh->is_boundary_face(0, 2)) << "elem0 face2 is the shared diagonal";
    EXPECT_EQ(mesh->get_boundary_condition(0, 2), nullptr);
}

TEST(DGMeshBoundaryConditionTest, GetReflectsConditionSetByCreateTestMesh) {
    // create_test_mesh() (test_helpers.h) itself calls set_boundary_condition(tag,
    // make_dirichlet_bc(0.0)) for all four tags -- a fresh mesh from it should already round
    // trip that value, independent of anything a later set_boundary_condition call overwrites.
    auto mesh = make_mesh_with_space();
    ASSERT_TRUE(mesh->is_boundary_face(1, 1)) << "elem1 face1 is the top edge";
    auto bc = mesh->get_boundary_condition(1, 1);
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::DIRICHLET);
    EXPECT_DOUBLE_EQ(bc->get_value(), 0.0);
}

TEST(DGMeshBoundaryConditionEulerTest, SetAndGetByTagNameRoundTrips) {
    auto mesh = make_mesh_with_space();
    DynVec state{1.0, 2.0, 0.0, 5.0};
    auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, state);
    mesh->set_boundary_condition_euler("left", bc);

    auto retrieved = mesh->get_boundary_condition_euler("left");
    ASSERT_NE(retrieved, nullptr);
    EXPECT_EQ(retrieved, bc);
    EXPECT_EQ(retrieved->get_type(), BCTypeEuler::FAR_FIELD);
}

TEST(DGMeshBoundaryConditionEulerTest, GetByTagNameReturnsNullForUnknownTag) {
    auto mesh = make_mesh_with_space();
    EXPECT_EQ(mesh->get_boundary_condition_euler("nonexistent"), nullptr);
}

TEST(DGMeshBoundaryConditionEulerTest, GetByElementFaceMatchesGetByTagName) {
    auto mesh = make_mesh_with_space();
    DynVec state{0.0, 0.0, 0.0, 1.0};
    auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, state);
    mesh->set_boundary_condition_euler("right", bc);

    ASSERT_TRUE(mesh->is_boundary_face(0, 1)) << "elem0 face1 is the right edge";
    EXPECT_EQ(mesh->get_boundary_condition_euler(0, 1), bc);
    // Interior face: no boundary tag, so the (elem,face) overload must return null rather than
    // forwarding an empty tag name to the by-name lookup.
    EXPECT_EQ(mesh->get_boundary_condition_euler(0, 2), nullptr);
}

TEST(DGMeshFaceBoundaryTagTest, ReturnsTagNameForEachBoundaryFace) {
    auto mesh = make_mesh_with_space();
    EXPECT_EQ(mesh->get_face_boundary_tag(0, 0), "bottom");
    EXPECT_EQ(mesh->get_face_boundary_tag(0, 1), "right");
    EXPECT_EQ(mesh->get_face_boundary_tag(1, 1), "top");
    EXPECT_EQ(mesh->get_face_boundary_tag(1, 2), "left");
}

TEST(DGMeshFaceBoundaryTagTest, ReturnsEmptyStringForInteriorFace) {
    auto mesh = make_mesh_with_space();
    EXPECT_EQ(mesh->get_face_boundary_tag(0, 2), "");
    EXPECT_EQ(mesh->get_face_boundary_tag(1, 0), "");
}

TEST(DGMeshNeighborConnectivityTest, SharedDiagonalFaceIsMutuallyConsistent) {
    auto mesh = make_mesh_with_space();

    auto neighbors_0 = mesh->get_element_neighbors(0);
    auto neighbors_1 = mesh->get_element_neighbors(1);
    ASSERT_EQ(neighbors_0.size(), 3u);
    ASSERT_EQ(neighbors_1.size(), 3u);

    // elem0's face2 and elem1's face0 are the same physical diagonal: each side's neighbor
    // entry must point back at the other element's exact local face index (not just "some"
    // neighbor).
    EXPECT_EQ(neighbors_0[2].first, 1);
    EXPECT_EQ(neighbors_0[2].second, 0);
    EXPECT_EQ(neighbors_1[0].first, 0);
    EXPECT_EQ(neighbors_1[0].second, 2);

    // Every other face of both elements is a domain boundary (sentinel -1).
    EXPECT_EQ(neighbors_0[0].first, -1);
    EXPECT_EQ(neighbors_0[1].first, -1);
    EXPECT_EQ(neighbors_1[1].first, -1);
    EXPECT_EQ(neighbors_1[2].first, -1);
}

TEST(DGMeshNeighborConnectivityTest, GetElementNeighborsThrowsOnOutOfRangeElement) {
    auto mesh = make_mesh_with_space();
    EXPECT_THROW(mesh->get_element_neighbors(-1), std::out_of_range);
    EXPECT_THROW(mesh->get_element_neighbors(mesh->get_n_elements()), std::out_of_range);
}

TEST(DGMeshPrecomputedFaceConnectivityTest, InteriorFaceMatchesSharedDiagonal) {
    auto mesh = make_mesh_with_space();
    const auto& interior = mesh->get_interior_faces();
    ASSERT_EQ(interior.size(), 1u) << "the diagonal is the mesh's only interior face";

    const auto& fc = interior[0];
    EXPECT_EQ(fc.elem_L, 0);
    EXPECT_EQ(fc.elem_R, 1);
    EXPECT_EQ(fc.face_L, 2);
    EXPECT_EQ(fc.face_R, 0);
    EXPECT_FALSE(fc.is_boundary);
    // Order-1 triangle face quadrature has order+1 = 2 points; the cached permutation must be
    // sized to match.
    EXPECT_EQ(fc.permutation.extent(0), 2u);
}

TEST(DGMeshPrecomputedFaceConnectivityTest, BoundaryFacesCoverAllFourTagsExactlyOnce) {
    auto mesh = make_mesh_with_space();
    const auto& boundary = mesh->get_boundary_face_data();
    ASSERT_EQ(boundary.size(), 4u);

    std::set<std::string> tags;
    for (const auto& fc : boundary) {
        EXPECT_TRUE(fc.is_boundary);
        tags.insert(fc.bc_tag);
    }
    std::set<std::string> expected_tags = {"bottom", "right", "top", "left"};
    EXPECT_EQ(tags, expected_tags);
}
