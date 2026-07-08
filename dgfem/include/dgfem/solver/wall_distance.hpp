/**
 * @file wall_distance.hpp
 * @brief Brute-force geometric distance from each element's centroid to the nearest
 * NO_SLIP_WALL-tagged boundary face, needed by k-omega SST's F1/F2 blending functions.
 */

#pragma once

#include <memory>
#include <vector>

namespace dgfem {

class DGMesh;

/**
 * @brief Computes, for every element, the Euclidean distance from its centroid to the nearest
 * NO_SLIP_WALL-tagged boundary face (approximated by the mean of that face's physical-space
 * quadrature points) -- sufficiently accurate for a brute-force wall-distance estimate at this
 * codebase's mesh scale; see the k-omega SST plan's "Future Work" section for a PDE-based
 * (Eikonal/Poisson) alternative that would scale better to complex unstructured geometry.
 *
 * Computed once as a preprocessing pass and cached by the caller, mirroring
 * neighbor_connectivity.hpp's build-once-and-cache pattern. Requires
 * mesh->initialize_dg_space() and mesh->build_precomputed_faces() to already have been called
 * (uses get_boundary_face_data()).
 *
 * If the mesh has no NO_SLIP_WALL boundary faces at all, every element's distance is
 * std::numeric_limits<double>::infinity() (there is no wall to be near) -- callers relying on a
 * finite value (e.g. computing 1/d^2 in a blending function) must handle that case explicitly.
 */
[[nodiscard]] std::vector<double> build_wall_distance(const std::shared_ptr<DGMesh>& mesh);

}  // namespace dgfem
