/**
 * @file wall_distance.cpp
 * @brief Implementation of brute-force geometric wall-distance computation.
 */

#include "dgfem/solver/wall_distance.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/kokkos_math.hpp"

#include <cmath>

#include <algorithm>
#include <limits>

namespace dgfem {

std::vector<double> build_wall_distance(const std::shared_ptr<DGMesh>& mesh) {
    const int n_elem = mesh->get_n_elements();
    std::vector<double> distance(n_elem, std::numeric_limits<double>::infinity());

    // Collect one reference point per NO_SLIP_WALL boundary face (the mean of its physical-space
    // face quadrature points, i.e. an approximate face midpoint) once, up front.
    std::vector<Vec2> wall_points;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (!face.bc_euler || face.bc_euler->get_type() != BCTypeEuler::NO_SLIP_WALL) {
            continue;
        }
        const auto& face_data = mesh->get_element_face_data(face.elem_L, face.face_L);
        const DView2& quad_points = face_data.at("quad_points");
        const int n_quad = static_cast<int>(quad_points.extent(0));
        Vec2 mid{0.0, 0.0};
        for (int q = 0; q < n_quad; ++q) {
            mid[0] += quad_points(q, 0);
            mid[1] += quad_points(q, 1);
        }
        mid[0] /= n_quad;
        mid[1] /= n_quad;
        wall_points.push_back(mid);
    }

    if (wall_points.empty()) {
        return distance;  // no walls in this mesh: every element stays at +infinity
    }

    for (int e = 0; e < n_elem; ++e) {
        DView2 vertices = mesh->get_element_vertices(e);
        const int n_verts = static_cast<int>(vertices.extent(0));
        Vec2 centroid{0.0, 0.0};
        for (int i = 0; i < n_verts; ++i) {
            centroid[0] += vertices(i, 0);
            centroid[1] += vertices(i, 1);
        }
        centroid[0] /= n_verts;
        centroid[1] /= n_verts;

        double min_d = std::numeric_limits<double>::infinity();
        for (const Vec2& wp : wall_points) {
            const double dx = centroid[0] - wp[0];
            const double dy = centroid[1] - wp[1];
            min_d = std::min(min_d, std::sqrt(dx * dx + dy * dy));
        }
        distance[e] = min_d;
    }

    return distance;
}

std::vector<std::uint8_t> build_wall_adjacency(const std::shared_ptr<DGMesh>& mesh) {
    std::vector<std::uint8_t> adjacent(mesh->get_n_elements(), 0);
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_euler && face.bc_euler->get_type() == BCTypeEuler::NO_SLIP_WALL) {
            adjacent[face.elem_L] = 1;
        }
    }
    return adjacent;
}

std::vector<std::uint8_t> build_wall_adjacency(const std::shared_ptr<DGMesh>& mesh,
                                               const std::vector<double>& wall_distance,
                                               double sublayer_thickness) {
    // Union of the first-cell layer (always treated, whatever its size -- this is Menter's
    // baseline first-cell-center prescription) and every cell whose centroid sits inside the
    // caller-specified sublayer band (see the header doc for why the whole band must be
    // prescribed, not solved, on wall-resolved meshes).
    std::vector<std::uint8_t> adjacent = build_wall_adjacency(mesh);
    const int n_elem = mesh->get_n_elements();
    for (int e = 0; e < n_elem && e < static_cast<int>(wall_distance.size()); ++e) {
        if (wall_distance[e] <= sublayer_thickness) {
            adjacent[e] = 1;
        }
    }
    return adjacent;
}

}  // namespace dgfem
