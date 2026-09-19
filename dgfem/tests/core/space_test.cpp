#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>

#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

// Physical unit square [0,1]^2 with vertices in the same winding order as ReferenceQuad's
// (-1,-1),(1,-1),(1,1),(-1,1), so the mapping from reference to physical is a simple affine
// scale-by-1/2 with no rotation -- gives an exactly-known constant Jacobian determinant and
// axis-aligned outward normals to assert on.
DView2 unit_square_vertices() {
    DView2 vertices("vertices", 4, 2);
    set_row2(vertices, 0, Vec2{0.0, 0.0});
    set_row2(vertices, 1, Vec2{1.0, 0.0});
    set_row2(vertices, 2, Vec2{1.0, 1.0});
    set_row2(vertices, 3, Vec2{0.0, 1.0});
    return vertices;
}

// A second unit square immediately to the right of unit_square_vertices(), sharing the edge
// x=1. Physical vertex order again matches ReferenceQuad's winding.
DView2 adjacent_right_square_vertices() {
    DView2 vertices("vertices", 4, 2);
    set_row2(vertices, 0, Vec2{1.0, 0.0});
    set_row2(vertices, 1, Vec2{2.0, 0.0});
    set_row2(vertices, 2, Vec2{2.0, 1.0});
    set_row2(vertices, 3, Vec2{1.0, 1.0});
    return vertices;
}

}  // namespace

TEST(DGSpaceConstructionTest, ThrowsOnUnknownElementType) {
    EXPECT_THROW(DGSpace("hexagon", 1), std::invalid_argument);
}

TEST(DGSpaceConstructionTest, ThrowsOnOrderOutOfRange) {
    EXPECT_THROW(DGSpace("quad", 0), std::invalid_argument);
    EXPECT_THROW(DGSpace("quad", 11), std::invalid_argument);
}

TEST(DGSpaceComputeElementDataTest, JacobianDeterminantIsConstantForUnitSquareQuad) {
    DGSpace space("quad", 1);
    DView2 vertices = unit_square_vertices();

    ElementData data = space.compute_element_data(vertices);

    // Reference quad spans [-1,1]^2 (area 4); the physical unit square has area 1, and the
    // affine map has no rotation, so |J_T_det| = 1/4 = 0.25 at every quadrature point.
    ASSERT_GT(data.J_det_vol.extent(0), 0u);
    for (int q = 0; q < static_cast<int>(data.J_det_vol.extent(0)); ++q) {
        EXPECT_NEAR(data.J_det_vol(q, 0), 0.25, 1e-12) << "quad point " << q;
    }
}

TEST(DGSpaceComputeElementDataTest, VolumeBasisValuesMatchRawLegendreTensorProduct) {
    // LegendreBasis is an unnormalized tensor product P_i(xi)*P_j(eta): mode 0 (i=0,j=0) is
    // identically 1, mode 1 (i=1,j=0) is exactly xi, mode 2 (i=0,j=1) is exactly eta -- so the
    // precomputed volume basis values can be checked exactly against the quadrature points
    // instead of only inferring correctness transitively through solver output.
    DGSpace space("quad", 1);
    const auto& phi_vol = space.get_volume_basis_values();
    const auto& quad = *space.get_volume_quad();

    ASSERT_EQ(phi_vol.extent(1), 4u) << "order-1 quad space should have 4 basis functions";
    for (int q = 0; q < quad.size(); ++q) {
        EXPECT_DOUBLE_EQ(phi_vol(q, 0), 1.0) << "constant mode at quad point " << q;
        EXPECT_DOUBLE_EQ(phi_vol(q, 1), quad.points(q, 0)) << "xi mode at quad point " << q;
        EXPECT_DOUBLE_EQ(phi_vol(q, 2), quad.points(q, 1)) << "eta mode at quad point " << q;
    }
}

TEST(DGSpaceComputeFaceDataTest, OutwardNormalsAndGeometryForUnitSquareQuad) {
    DGSpace space("quad", 1);
    DView2 vertices = unit_square_vertices();

    struct Expected {
        int face_id;
        Vec2 normal;
    };
    // face 0 = bottom (y=0), 1 = right (x=1), 2 = top (y=1), 3 = left (x=0).
    std::vector<Expected> expected = {
        {0, Vec2{0.0, -1.0}}, {1, Vec2{1.0, 0.0}}, {2, Vec2{0.0, 1.0}}, {3, Vec2{-1.0, 0.0}}};

    for (const auto& e : expected) {
        FaceData data = space.compute_face_data(vertices, e.face_id);
        EXPECT_NEAR(data.normal(0, 0), e.normal[0], 1e-12) << "face " << e.face_id;
        EXPECT_NEAR(data.normal(1, 0), e.normal[1], 1e-12) << "face " << e.face_id;
        EXPECT_NEAR(scalar_of(data.length), 1.0, 1e-12) << "face " << e.face_id;
        // Unit square: element area / edge length = 1, so h_perp == edge length here.
        EXPECT_NEAR(scalar_of(data.h_perp), 1.0, 1e-12) << "face " << e.face_id;
        EXPECT_NEAR(scalar_of(data.is_boundary), 1.0, 1e-12)
            << "no neighbor_info passed -> treated as boundary, face " << e.face_id;
    }
}

TEST(DGSpaceComputeFacePermutationTest, ReversedForGeometricallyAdjacentQuads) {
    DGSpace space("quad", 1);
    DView2 left_vertices = unit_square_vertices();
    DView2 right_vertices = adjacent_right_square_vertices();

    // left element's face 1 (right edge, v1->v2 = (1,0)->(1,1)) is shared with right element's
    // face 3 (left edge, v3->v0 = (1,1)->(1,0)) -- same physical edge traversed in opposite
    // directions, so the permutation must reverse the face quadrature point order.
    IView1 perm = space.compute_face_permutation(1, left_vertices, 3, right_vertices);
    int n_quad = space.get_face_quad()->size();

    ASSERT_EQ(static_cast<int>(perm.extent(0)), n_quad);
    for (int i = 0; i < n_quad; ++i) {
        EXPECT_EQ(perm[i], n_quad - 1 - i) << "index " << i;
    }
}

TEST(DGSpaceComputeFacePermutationTest, IdentityForSameOrientationEdges) {
    DGSpace space("quad", 1);
    DView2 vertices = unit_square_vertices();

    // Same element, same face, on both sides: the two edges are geometrically identical (same
    // direction), so the permutation should be the identity.
    IView1 perm = space.compute_face_permutation(1, vertices, 1, vertices);
    int n_quad = space.get_face_quad()->size();

    ASSERT_EQ(static_cast<int>(perm.extent(0)), n_quad);
    for (int i = 0; i < n_quad; ++i) {
        EXPECT_EQ(perm[i], i) << "index " << i;
    }
}

TEST(DGSpaceMapFaceQuadPointTest, QuadFacesMatchKnownReferenceEdgeParametrization) {
    DGSpace space("quad", 1);

    Vec2 bottom = space.map_face_quad_point(0, 0.3);
    EXPECT_DOUBLE_EQ(bottom[0], 0.3);
    EXPECT_DOUBLE_EQ(bottom[1], -1.0);

    Vec2 right = space.map_face_quad_point(1, 0.3);
    EXPECT_DOUBLE_EQ(right[0], 1.0);
    EXPECT_DOUBLE_EQ(right[1], 0.3);

    Vec2 top = space.map_face_quad_point(2, 0.3);
    EXPECT_DOUBLE_EQ(top[0], -0.3);
    EXPECT_DOUBLE_EQ(top[1], 1.0);

    Vec2 left = space.map_face_quad_point(3, 0.3);
    EXPECT_DOUBLE_EQ(left[0], -1.0);
    EXPECT_DOUBLE_EQ(left[1], -0.3);
}

TEST(DGSpaceMapFaceQuadPointTest, QuadThrowsOnInvalidFaceId) {
    DGSpace space("quad", 1);
    EXPECT_THROW(space.map_face_quad_point(4, 0.0), std::out_of_range);
    EXPECT_THROW(space.map_face_quad_point(-1, 0.0), std::out_of_range);
}

TEST(DGSpaceMapFaceQuadPointTest, TriangleFacesMatchKnownReferenceEdgeParametrization) {
    DGSpace space("triangle", 1);

    // t = 0.5*(s+1), so s=0.4 -> t=0.7.
    Vec2 bottom = space.map_face_quad_point(0, 0.4);
    EXPECT_NEAR(bottom[0], 0.7, 1e-12);
    EXPECT_NEAR(bottom[1], 0.0, 1e-12);

    Vec2 diagonal = space.map_face_quad_point(1, 0.4);
    EXPECT_NEAR(diagonal[0], 0.3, 1e-12);
    EXPECT_NEAR(diagonal[1], 0.7, 1e-12);

    Vec2 left = space.map_face_quad_point(2, 0.4);
    EXPECT_NEAR(left[0], 0.0, 1e-12);
    EXPECT_NEAR(left[1], 0.3, 1e-12);
}

TEST(DGSpaceMapFaceQuadPointTest, TriangleThrowsOnInvalidFaceId) {
    DGSpace space("triangle", 1);
    EXPECT_THROW(space.map_face_quad_point(3, 0.0), std::out_of_range);
}
