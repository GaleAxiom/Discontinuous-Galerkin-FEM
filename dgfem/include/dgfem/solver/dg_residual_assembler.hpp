/**
 * @file dg_residual_assembler.hpp
 * @brief Generic nonlinear DG residual assembly without Euler downcasts.
 */

#pragma once

#include "dgfem/solver/dg_residual_operator.hpp"

#include <cstdint>

#include <memory>
#include <vector>

namespace dgfem {

class DGMesh;

class DGResidualAssembler {
public:
    DGResidualAssembler(std::shared_ptr<DGMesh> mesh, std::shared_ptr<DGResidualOperator> op);

    [[nodiscard]] std::vector<DView2> assemble(const std::vector<DView2>& state) const;

    /**
     * Same result as assemble(state), bitwise, computed by re-evaluating only what can differ
     * from the base evaluation (the last full assemble on this assembler): the operator's
     * pre-pass (prepare_residual_local) and volume terms of the changed elements and their face
     * neighbours, and the faces touching a changed element; the other rows are the base rows.
     * Falls back to a full evaluation (which becomes the new base) when there is no base, more
     * than half of the elements changed, or the operator has no prepare_residual_local. For FD
     * Jacobian probes, which perturb a few elements of the base state at a time.
     * "Bitwise" covers the returned residual only. Diagnostic counters incremented per point
     * evaluation (SST model activation counts / k_clip activations, k_clipped_solver,
     * wall-distance floor activations) count only the re-evaluated points, so their totals
     * differ from a run with full evaluations; wall-clock times differ too.
     * The base is discarded automatically when the mesh configuration (DGMesh::generation(),
     * boundary conditions included) or the operator settings
     * (DGResidualOperator::settings_generation()) changed since it was taken.
     */
    [[nodiscard]] std::vector<DView2> assemble_localized(const std::vector<DView2>& state) const;

    /**
     * Zero-allocation localized assembly into pre-sized `residual_out` (reusing Views across
     * calls). Returns true when the localized path ran (populating `affected_out` with elements
     * whose residual changed; when `copy_unchanged` is false, unaffected entries of `residual_out`
     * are not written). Returns false when falling back to a full assembly (all entries of
     * `residual_out` are written and `affected_out` is filled with 0..n_elem-1).
     */
    bool assemble_localized_into(const std::vector<DView2>& state,
                                 std::vector<DView2>& residual_out, std::vector<int>& affected_out,
                                 bool copy_unchanged = true) const;

    /// Forget the base evaluation (the next assemble_localized evaluates in full).
    void invalidate_base() const noexcept { base_valid_ = false; }

    /// Evaluation counters (diagnostics): full evaluations and localized re-evaluations.
    [[nodiscard]] long long full_evaluations() const noexcept { return n_full_; }
    [[nodiscard]] long long localized_evaluations() const noexcept { return n_localized_; }
    void record_localized_evaluation() const noexcept { ++n_localized_; }

    /// Read-only accessors to the cached base evaluation (used by fused color-probe callers).
    [[nodiscard]] bool has_valid_base() const noexcept;
    [[nodiscard]] const std::vector<DView2>& base_volume() const noexcept { return base_volume_; }
    [[nodiscard]] const std::vector<DView2>& base_face_L() const noexcept { return face_buf_L_; }
    [[nodiscard]] const std::vector<DView2>& base_face_R() const noexcept { return face_buf_R_; }
    [[nodiscard]] const std::vector<DView2>& base_bface() const noexcept { return bface_buf_; }
    [[nodiscard]] const std::vector<std::vector<int>>& element_interior_faces() const {
        build_element_face_lists();
        return element_interior_faces_;
    }
    [[nodiscard]] const std::vector<std::vector<int>>& element_boundary_faces() const {
        build_element_face_lists();
        return element_boundary_faces_;
    }

    [[nodiscard]] std::vector<DView2> assemble_mass_inverse_blocks() const;

    [[nodiscard]] std::shared_ptr<DGMesh> mesh() const noexcept { return mesh_; }
    [[nodiscard]] std::shared_ptr<DGResidualOperator> op() const noexcept { return op_; }

private:
    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<DGResidualOperator> op_;
    // Per-face output slots reused across assemble() calls (filled in parallel, scattered
    // serially; see the threading notes in dg_residual_assembler.cpp). Not part of the
    // assembler's value -> mutable; makes assemble() non-re-entrant on one instance.
    mutable std::vector<DView2> face_buf_L_;
    mutable std::vector<DView2> face_buf_R_;
    mutable std::vector<DView2> bface_buf_;
    // Localized re-evaluation (assemble_localized): base evaluation copies, element -> face lists
    // (ascending face index) and work buffers. Serial-only bookkeeping, sized outside the loops.
    void validate_state(const std::vector<DView2>& state) const;
    [[nodiscard]] std::vector<DView2> assemble_full(const std::vector<DView2>& state) const;
    void assemble_full_into(const std::vector<DView2>& state,
                            std::vector<DView2>& residual_out) const;
    void build_element_face_lists() const;
    mutable bool base_valid_ = false;
    mutable std::uint64_t base_mesh_generation_ = 0;
    mutable std::uint64_t base_settings_generation_ = 0;
    mutable std::uint64_t face_lists_generation_ = 0;
    mutable long long n_full_ = 0;
    mutable long long n_localized_ = 0;
    mutable std::vector<DView2> base_state_;
    mutable std::vector<DView2> base_volume_;
    mutable std::vector<DView2> base_residual_;
    mutable std::vector<DView2> local_volume_;
    mutable std::vector<DView2> local_face_L_;
    mutable std::vector<DView2> local_face_R_;
    mutable std::vector<DView2> local_bface_;
    mutable std::vector<std::vector<int>> element_interior_faces_;
    mutable std::vector<std::vector<int>> element_boundary_faces_;
    mutable std::vector<int> changed_;
    mutable std::vector<int> affected_;
    mutable std::vector<int> changed_faces_;
    mutable std::vector<int> changed_bfaces_;
    mutable std::vector<char> affected_mark_;
    mutable std::vector<char> face_changed_;
    mutable std::vector<char> bface_changed_;
};

}  // namespace dgfem
