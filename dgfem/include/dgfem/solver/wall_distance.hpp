/**
 * @file wall_distance.hpp
 * @brief Brute-force geometric distance from each element's centroid to the nearest
 * NO_SLIP_WALL-tagged boundary face, needed by k-omega SST's F1/F2 blending functions.
 */

#pragma once

#include <cstdint>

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

/**
 * @brief Marks, for every element, whether it OWNS a NO_SLIP_WALL boundary face (1) or not (0).
 * Companion to build_wall_distance, same preprocessing-pass/cache-by-caller pattern and the same
 * mesh-initialization preconditions. Needed by k-omega SST's first-cell omega wall treatment
 * (see KOmegaSSTWeakFormulation::set_wall_adjacency), which must act on exactly the wall-adjacent
 * cell layer -- something the distance field alone cannot identify robustly on a graded mesh.
 */
[[nodiscard]] std::vector<std::uint8_t> build_wall_adjacency(const std::shared_ptr<DGMesh>& mesh);

/**
 * @brief Marks every element that either owns a NO_SLIP_WALL boundary face OR whose centroid
 * wall distance is <= sublayer_thickness -- i.e. the whole viscous-sublayer band of cells, not
 * just the first layer. Companion overload for wall-RESOLVED (graded) meshes, where several cell
 * layers sit inside the viscous sublayer.
 *
 * Rationale: KOmegaSSTWeakFormulation's omega wall treatment relaxes each flagged cell toward
 * the analytic near-wall solution omega = 6*nu/(beta1*y_c^2). On a wall-resolved mesh, applying
 * that to ONLY the first cell leaves cells 2..N to *solve* omega through its 1/y^2 region --
 * which a P1 DG representation provably cannot do (omega drops ~a decade per graded cell, so any
 * linear-per-cell representation's far-side trace undershoots NEGATIVE), producing a persistent
 * band of negative omega cell means through the buffer layer (confirmed empirically on the
 * graded flat-plate mesh: steady omega means of -1000..-10 across y+ ~ 2..28). Realizability
 * clipping then zeroes k's destruction term there and drops the eddy viscosity into its
 * S*F2-limiter branch with an undamped k, inflating buffer-layer mu_t ~5-15x and wall shear by
 * ~60%. Prescribing omega analytically throughout the sublayer (the standard practice in
 * production RANS codes -- Menter 1994 specifies omega, rather than solving for it, at
 * sublayer-resolved near-wall points) removes the unrepresentable 1/y^2 stretch from the solved
 * system entirely; above the sublayer omega decays ~1/y, which P1 cells represent fine.
 *
 * Callers choose sublayer_thickness in physical units; the classical sublayer extent y+ <~ 6
 * gives sublayer_thickness = 6*nu/u_tau for a known/target friction velocity.
 */
[[nodiscard]] std::vector<std::uint8_t>
build_wall_adjacency(const std::shared_ptr<DGMesh>& mesh, const std::vector<double>& wall_distance,
                     double sublayer_thickness);

}  // namespace dgfem
