/**
 * @file element_adjacency.hpp
 * @brief Element face-adjacency lists for coloured finite-difference Jacobians (W5).
 *
 * Shared by CompressibleDGSolverBase (four-state Newton path) and SSTCoupledSolver (six-state
 * implicit steady path): both feed ResidualContext::element_adjacency / the coloured FD Jacobian
 * (dgfem/time_integration/colored_fd_jacobian.hpp).
 */

#pragma once

#include <vector>

namespace dgfem {

class DGMesh;

/**
 * adjacency[e] lists every element that shares an interior face with e (periodic faces included,
 * because the mesh stores them as interior faces), without duplicates and without e itself. This
 * is exactly the single-hop coupling of a DG residual assembled by DGResidualAssembler or
 * DGAssembler::assemble_euler_residual: an interior face couples only elem_L and elem_R, so the
 * residual of e depends on e and adjacency[e] only. (Operators with a lifted gradient, such as the
 * SST BR2 source, still satisfy this: the lifting of e uses the traces of e and its face
 * neighbours.) Entries are in first-seen face order.
 */
[[nodiscard]] std::vector<std::vector<int>> build_face_adjacency(const DGMesh& mesh);

}  // namespace dgfem
