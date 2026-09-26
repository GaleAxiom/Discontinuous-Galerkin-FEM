/**
 * @file wall_distance.hpp
 * @brief Brute-force geometric wall distance for the SST blending functions.
 *
 * Restored from the utility deleted in commit 952da26 and adapted: instead of one centroid
 * value per element it now returns a pointwise field d(x) (exact Euclidean distance to the
 * nearest straight wall face segment), which is what SSTCoupledResidualOperator evaluates at
 * every volume and face quadrature point. d(x) = 0 exactly on the wall faces themselves; the
 * residual applies its own documented wall-distance floor there.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <functional>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace dgfem {

class DGMesh;

/** One straight wall face, stored by its two physical end points. */
struct WallSegment {
    Vec2 a{0.0, 0.0};
    Vec2 b{0.0, 0.0};
};

/**
 * @brief Collect the boundary faces whose Euler boundary condition is NO_SLIP_WALL.
 *
 * Requires mesh->initialize_dg_space() and that the Euler boundary conditions have been attached
 * (DGMesh::set_boundary_condition_euler after build_precomputed_faces, which
 * initialize_dg_space performs).
 */
[[nodiscard]] std::vector<WallSegment>
collect_no_slip_wall_segments(const std::shared_ptr<DGMesh>& mesh);

/** @brief Collect the boundary faces carrying any of the given boundary tag names. */
[[nodiscard]] std::vector<WallSegment>
collect_wall_segments(const std::shared_ptr<DGMesh>& mesh, const std::set<std::string>& wall_tags);

/** @brief Minimum Euclidean distance from x to the segments (+infinity if there are none). */
[[nodiscard]] double distance_to_wall_segments(const Vec2& x,
                                               const std::vector<WallSegment>& segments);

/**
 * @brief Pointwise wall-distance field d(x) over the given wall segments (brute force,
 * O(n_wall_faces) per evaluation). Throws std::invalid_argument when there are no segments:
 * a missing wall must never silently become a finite distance.
 */
[[nodiscard]] std::function<double(const Vec2&)>
make_wall_distance_field(std::vector<WallSegment> segments);

/** @brief Convenience overload: field over every NO_SLIP_WALL face of the mesh. */
[[nodiscard]] std::function<double(const Vec2&)>
make_wall_distance_field(const std::shared_ptr<DGMesh>& mesh);

/**
 * @brief Distance from each element centroid to the nearest NO_SLIP_WALL face (legacy per-element
 * helper). Every entry is +infinity if the mesh has no NO_SLIP_WALL faces.
 */
[[nodiscard]] std::vector<double> build_wall_distance(const std::shared_ptr<DGMesh>& mesh);

}  // namespace dgfem
