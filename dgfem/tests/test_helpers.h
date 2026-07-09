#pragma once

#include "dgfem/core/mesh.hpp"
#include "dgfem/boundary/conditions.hpp"
#include "dgfem/kokkos_math.hpp"
#include <memory>
#include <map>
#include <string>

// Inline function to prevent duplicate symbol errors
inline std::shared_ptr<dgfem::DGMesh> create_test_mesh() {
    dgfem::DView2 vertices("vertices", 4, 2);
    dgfem::set_row2(vertices, 0, dgfem::Vec2{0.0, 0.0});
    dgfem::set_row2(vertices, 1, dgfem::Vec2{1.0, 0.0});
    dgfem::set_row2(vertices, 2, dgfem::Vec2{1.0, 1.0});
    dgfem::set_row2(vertices, 3, dgfem::Vec2{0.0, 1.0});

    dgfem::IView2 elements("elements", 2, 3);
    elements(0, 0) = 0; elements(0, 1) = 1; elements(0, 2) = 2;
    elements(1, 0) = 0; elements(1, 1) = 2; elements(1, 2) = 3;

    dgfem::IView1 element_tags("element_tags", elements.extent(0));
    std::map<std::string, int> boundary_tags = {
        {"bottom", 1},
        {"right", 2},
        {"top", 3},
        {"left", 4}
    };

    // Boundary edges: map from physical tag to list of (vertex_id, vertex_id) edge pairs --
    // DGMesh::identify_boundary_faces matches mesh faces by sorted vertex-pair signature (see
    // mesh.cpp), NOT by (element_id, local_face_id) as this dict's entries used to claim. The
    // old (element_id, local_face_id)-shaped entries were silently reinterpreted as degenerate
    // or wrong vertex-pair signatures: tag 1 ({0,0}) and tag 2's second entry ({1,1}) were
    // self-loops that could never match any real edge, tag 2's {0,1} accidentally tagged the
    // BOTTOM edge as "right", and tag 3's {1,2} tagged the RIGHT edge as "top" -- net effect,
    // the top and left edges were never tagged at all (any test iterating literally every
    // boundary face, e.g. checking each one's BC was actually applied, would find one or more
    // faces with a null bc_euler despite calling set_boundary_condition_euler/set_all_boundaries
    // for every named tag). Corrected here to real vertex pairs matching this mesh's own
    // vertices (0,0)=v0, (1,0)=v1, (1,1)=v2, (0,1)=v3.
    std::map<int, std::vector<std::pair<int, int>>> boundary_edges = {
        {1, {{0, 1}}}, // bottom: v0-v1
        {2, {{1, 2}}}, // right: v1-v2
        {3, {{2, 3}}}, // top: v2-v3
        {4, {{0, 3}}}  // left: v0-v3
    };

    // Create the DGMesh
    auto mesh = std::make_shared<dgfem::DGMesh>(vertices, elements, element_tags, boundary_tags, boundary_edges);

    // Set up boundary conditions for each face
    auto dirichlet = dgfem::make_dirichlet_bc(0.0);

    // Set boundary conditions for each face
    mesh->set_boundary_condition("bottom", dirichlet); // bottom edge of element 0
    mesh->set_boundary_condition("right", dirichlet);  // right edge of elements 0 and 1
    mesh->set_boundary_condition("top", dirichlet);    // top edge of element 1
    mesh->set_boundary_condition("left", dirichlet);   // left edge of elements 0 and

    return mesh;
}

