/**
 * @file wall_distance.cpp
 * @brief Brute-force geometric wall-distance computation.
 */

#include "dgfem/diagnostics/wall_distance.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/reference/elements.hpp"

#include <cmath>

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dgfem {
namespace {

template <typename Predicate>
std::vector<WallSegment> collect_segments(const std::shared_ptr<DGMesh>& mesh, Predicate is_wall) {
    if (!mesh || !mesh->get_dg_space() || !mesh->get_dg_space()->get_ref_element()) {
        throw std::invalid_argument("Wall distance requires a mesh with an initialized DG space");
    }
    const auto reference = mesh->get_dg_space()->get_ref_element();
    std::vector<WallSegment> segments;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (!is_wall(face)) {
            continue;
        }
        const DView2 vertices = mesh->get_element_vertices(face.elem_L);
        const auto [i0, i1] = reference->edge_vertices(face.face_L);
        segments.push_back({row2(vertices, i0), row2(vertices, i1)});
    }
    return segments;
}

}  // namespace

std::vector<WallSegment> collect_no_slip_wall_segments(const std::shared_ptr<DGMesh>& mesh) {
    return collect_segments(mesh, [](const DGMesh::FaceConnectivity& face) {
        return face.bc_euler && face.bc_euler->get_type() == BCTypeEuler::NO_SLIP_WALL;
    });
}

std::vector<WallSegment> collect_wall_segments(const std::shared_ptr<DGMesh>& mesh,
                                               const std::set<std::string>& wall_tags) {
    return collect_segments(mesh, [&](const DGMesh::FaceConnectivity& face) {
        return wall_tags.count(mesh->get_face_boundary_tag(face.elem_L, face.face_L)) > 0;
    });
}

double distance_to_wall_segments(const Vec2& x, const std::vector<WallSegment>& segments) {
    double best = std::numeric_limits<double>::infinity();
    for (const WallSegment& segment : segments) {
        const Vec2 edge = segment.b - segment.a;
        const Vec2 offset = x - segment.a;
        const double length_squared = dot(edge, edge);
        const double t =
            length_squared > 0.0 ? std::clamp(dot(offset, edge) / length_squared, 0.0, 1.0) : 0.0;
        const Vec2 closest = segment.a + t * edge;
        best = std::min(best, norm(x - closest));
    }
    return best;
}

std::function<double(const Vec2&)> make_wall_distance_field(std::vector<WallSegment> segments) {
    if (segments.empty()) {
        throw std::invalid_argument("Wall-distance field requires at least one wall face");
    }
    auto shared = std::make_shared<const std::vector<WallSegment>>(std::move(segments));
    return [shared](const Vec2& x) { return distance_to_wall_segments(x, *shared); };
}

std::function<double(const Vec2&)> make_wall_distance_field(const std::shared_ptr<DGMesh>& mesh) {
    return make_wall_distance_field(collect_no_slip_wall_segments(mesh));
}

std::vector<double> build_wall_distance(const std::shared_ptr<DGMesh>& mesh) {
    const std::vector<WallSegment> segments = collect_no_slip_wall_segments(mesh);
    std::vector<double> distance(mesh->get_n_elements(), std::numeric_limits<double>::infinity());
    if (segments.empty()) {
        return distance;
    }
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const DView2 vertices = mesh->get_element_vertices(e);
        Vec2 centroid{0.0, 0.0};
        const int n_vertices = static_cast<int>(vertices.extent(0));
        for (int i = 0; i < n_vertices; ++i) {
            centroid += row2(vertices, i);
        }
        centroid /= static_cast<double>(n_vertices);
        distance[e] = distance_to_wall_segments(centroid, segments);
    }
    return distance;
}

}  // namespace dgfem
