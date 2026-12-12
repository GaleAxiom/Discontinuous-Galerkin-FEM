/**
 * @file dg_residual_assembler.cpp
 * @brief Generic nonlinear DG residual assembly implementation.
 *
 * OpenMP SUPPORT: OpenMP builds are supported for the SA-neg and SST (SSTCoupledResidualOperator,
 * W41) paths and, via the same allocation-free discipline, for the Euler/laminar assembler path
 * (DGAssembler::assemble_euler_residual).
 *
 * THREADING RULE: NO Kokkos::View allocation or deallocation inside any Kokkos::parallel_for
 * (or other Kokkos parallel dispatch) body. A labelled View constructor / deep_copy dispatches a
 * nested kernel on the host execution space and deadlocks under Kokkos::OpenMP (even with
 * OMP_NUM_THREADS=1). All outputs (residual, face_buf_*) are sized SERIALLY before the loops;
 * operator temporaries live in per-thread scratch pre-sized by
 * DGResidualOperator::reserve_thread_scratch (also serial). Loop bodies call only the *_into
 * operator variants, which write into those buffers.
 *
 * Threading model (assemble), mirroring assembler.cpp (assemble_euler_residual):
 *  - prepare_residual is called once, SERIALLY, before any loop; the caches it builds are
 *    read-only inside the loops.
 *  - All Kokkos::parallel_for run on the host default execution space (Serial or OpenMP).
 *  - Volume kernels write only their own element's residual -> race-free.
 *  - Face kernels write only a per-face slot (face_buf_L_/face_buf_R_/bface_buf_, deep
 *    copies); the accumulation into the element residuals is a SERIAL scatter in face-index
 *    order (interior, then boundary) -- the original summation order, so Serial and OpenMP
 *    results are bit-identical to the pre-threading code.
 *  - Requires DGResidualOperator::{volume,interior_face,boundary_face}_residual to be
 *    re-entrant (per-thread scratch only; see SANeg/SSTCoupledResidualOperator).
 *  - assemble() itself is not re-entrant (the per-face buffers are members): do not call it
 *    concurrently on the same assembler.
 */

#include "dgfem/solver/dg_residual_assembler.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/first_error.hpp"

#include <cstddef>
#include <cstring>

#include <exception>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <tuple>

namespace dgfem {

namespace {

/// SERIAL ONLY: size every per-face slot to (rows, cols) before the parallel loops.
void size_blocks(std::vector<DView2>& blocks, std::size_t n, int rows, int cols) {
    blocks.resize(n);
    for (DView2& block : blocks) {
        if (static_cast<int>(block.extent(0)) != rows ||
            static_cast<int>(block.extent(1)) != cols) {
            block = DView2("dg_residual_face_block", rows, cols);
        }
    }
}

/// SERIAL ONLY: size every block slot to (rows, cols) without zero-init (callers overwrite).
void size_blocks_uninit(std::vector<DView2>& blocks, std::size_t n, int rows, int cols) {
    blocks.resize(n);
    for (DView2& block : blocks) {
        if (static_cast<int>(block.extent(0)) != rows ||
            static_cast<int>(block.extent(1)) != cols) {
            block =
                DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "dg_residual"), rows, cols);
        }
    }
}

/// dst <- src element-wise (same shape; no allocation, safe inside parallel bodies).
void copy_block(const DView2& dst, const DView2& src) {
    for (int i = 0; i < static_cast<int>(dst.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(dst.extent(1)); ++j) {
            dst(i, j) = src(i, j);
        }
    }
}

}  // namespace

DGResidualAssembler::DGResidualAssembler(std::shared_ptr<DGMesh> mesh,
                                         std::shared_ptr<DGResidualOperator> op)
    : mesh_(std::move(mesh)), op_(std::move(op)) {
    if (!mesh_ || !mesh_->get_dg_space() || !op_) {
        throw std::invalid_argument("DG residual assembler requires a mesh and operator");
    }
    if (op_->get_n_vars() <= 0) {
        throw std::invalid_argument("DG residual operator must expose at least one variable");
    }
}

void DGResidualAssembler::validate_state(const std::vector<DView2>& state) const {
    if (static_cast<int>(state.size()) != mesh_->get_n_elements()) {
        throw std::invalid_argument("DG residual state element count mismatch");
    }
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = op_->get_n_vars();
    for (const DView2& element : state) {
        if (static_cast<int>(element.extent(0)) != n_basis ||
            static_cast<int>(element.extent(1)) != n_vars) {
            throw std::invalid_argument("DG residual state shape mismatch");
        }
    }
}

bool DGResidualAssembler::has_valid_base() const noexcept {
    return base_valid_ && static_cast<int>(base_state_.size()) == mesh_->get_n_elements() &&
           base_mesh_generation_ == mesh_->generation() &&
           base_settings_generation_ == op_->settings_generation();
}

void DGResidualAssembler::build_element_face_lists() const {
    const int n_elem = mesh_->get_n_elements();
    if (face_lists_generation_ == mesh_->generation() &&
        static_cast<int>(element_interior_faces_.size()) == n_elem) {
        return;
    }
    element_interior_faces_.assign(static_cast<size_t>(n_elem), {});
    element_boundary_faces_.assign(static_cast<size_t>(n_elem), {});
    const auto& interior_faces = mesh_->get_interior_faces();
    for (int f = 0; f < static_cast<int>(interior_faces.size()); ++f) {
        element_interior_faces_[interior_faces[f].elem_L].push_back(f);
        if (interior_faces[f].elem_R != interior_faces[f].elem_L) {
            element_interior_faces_[interior_faces[f].elem_R].push_back(f);
        }
    }
    const auto& boundary_faces = mesh_->get_boundary_faces();
    for (int b = 0; b < static_cast<int>(boundary_faces.size()); ++b) {
        element_boundary_faces_[boundary_faces[b].first].push_back(b);
    }
    face_lists_generation_ = mesh_->generation();
}

std::vector<DView2> DGResidualAssembler::assemble(const std::vector<DView2>& state) const {
    validate_state(state);
    return assemble_full(state);
}

std::vector<DView2> DGResidualAssembler::assemble_full(const std::vector<DView2>& state) const {
    const int n_elem = mesh_->get_n_elements();
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = op_->get_n_vars();
    std::vector<DView2> residual(n_elem);
    for (DView2& element : residual) {
        element = DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "dg_residual"), n_basis,
                         n_vars);  // serial; every entry is written by the gather
    }
    assemble_full_into(state, residual);
    return residual;
}

void DGResidualAssembler::assemble_full_into(const std::vector<DView2>& state,
                                             std::vector<DView2>& residual) const {
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = op_->get_n_vars();
    ++n_full_;
    // SERIAL: builds the operator's per-assembly caches (lifts, mass inverses, AV eps). They
    // are read-only during the parallel loops below.
    op_->prepare_residual(state, *mesh_);
    // SERIAL: pre-size the operator's per-thread scratch (no View allocation in the loops).
    op_->reserve_thread_scratch(
        n_basis, static_cast<int>(mesh_->get_dg_space()->get_volume_quad()->weights.extent(0)));

    const int n_elem = mesh_->get_n_elements();
    size_blocks_uninit(residual, static_cast<std::size_t>(n_elem), n_basis, n_vars);
    // Base copies of this evaluation (state, volume terms, face slots, result) for the localized
    // re-evaluation (assemble_localized). Sized once, serially.
    size_blocks(base_state_, static_cast<size_t>(n_elem), n_basis, n_vars);
    size_blocks(base_volume_, static_cast<size_t>(n_elem), n_basis, n_vars);
    size_blocks(base_residual_, static_cast<size_t>(n_elem), n_basis, n_vars);
    base_valid_ = false;

    const std::shared_ptr<DGSpace> dg_space = mesh_->get_dg_space();
    FirstError error;

    // Volume terms: each iteration overwrites only its own (preallocated) volume slot.
    Kokkos::parallel_for("dg_residual_volume", n_elem, [&](const int elem_id) {
        try {
            op_->volume_residual_into(elem_id, state[elem_id], mesh_->get_element_data(elem_id),
                                      dg_space, base_volume_[elem_id]);
        } catch (...) {
            error.capture(static_cast<std::size_t>(elem_id));
        }
    });
    error.rethrow();

    // Interior faces: compute into per-face slots in parallel ...
    const auto& interior_faces = mesh_->get_interior_faces();
    const std::size_t n_if = interior_faces.size();
    size_blocks(face_buf_L_, n_if, n_basis, n_vars);
    size_blocks(face_buf_R_, n_if, n_basis, n_vars);
    Kokkos::parallel_for("dg_residual_interior_faces", n_if, [&](const std::size_t idx) {
        try {
            const auto& face = interior_faces[idx];
            op_->interior_face_residual_into(
                face.elem_L, face.elem_R, state[face.elem_L], state[face.elem_R],
                mesh_->get_element_face_data(face.elem_L, face.face_L),
                mesh_->get_element_face_data(face.elem_R, face.face_R), dg_space, face.permutation,
                face_buf_L_[idx], face_buf_R_[idx]);
        } catch (...) {
            error.capture(idx);
        }
    });
    error.rethrow();

    // Boundary faces: same pattern (several boundary faces can share one corner element).
    const auto& boundary_faces = mesh_->get_boundary_faces();
    const std::size_t n_bf = boundary_faces.size();
    size_blocks(bface_buf_, n_bf, n_basis, n_vars);
    Kokkos::parallel_for("dg_residual_boundary_faces", n_bf, [&](const std::size_t idx) {
        try {
            const int elem_id = boundary_faces[idx].first;
            const int face_id = boundary_faces[idx].second;
            op_->boundary_face_residual_into(
                elem_id, face_id, state[elem_id], mesh_->get_element_face_data(elem_id, face_id),
                mesh_->get_boundary_condition_euler(elem_id, face_id), dg_space, bface_buf_[idx]);
        } catch (...) {
            error.capture(idx);
        }
    });
    error.rethrow();

    // ... then gather per element: volume, then its interior faces in face-index order, then its
    // boundary faces in index order -- the same per-element summation order as the original
    // serial scatter (interior faces, then boundary faces, each in index order), so the result
    // is bit-identical under Serial and OpenMP. Rows are independent -> parallel.
    build_element_face_lists();
    Kokkos::parallel_for("dg_residual_gather", n_elem, [&](const int e) {
        DView2& row = residual[e];
        copy_block(row, base_volume_[e]);
        for (const int f : element_interior_faces_[e]) {
            if (interior_faces[f].elem_L == e) {
                axpy(row, 1.0, face_buf_L_[f]);
            }
            if (interior_faces[f].elem_R == e) {
                axpy(row, 1.0, face_buf_R_[f]);
            }
        }
        for (const int b : element_boundary_faces_[e]) {
            axpy(row, 1.0, bface_buf_[b]);
        }
        copy_block(base_residual_[e], row);
        copy_block(base_state_[e], state[e]);
    });
    base_valid_ = true;
    base_mesh_generation_ = mesh_->generation();
    base_settings_generation_ = op_->settings_generation();
}

std::vector<DView2>
DGResidualAssembler::assemble_localized(const std::vector<DView2>& state) const {
    validate_state(state);
    const int n_elem = mesh_->get_n_elements();
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = op_->get_n_vars();
    std::vector<DView2> residual(n_elem);
    for (DView2& element : residual) {
        element =
            DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "dg_residual"), n_basis, n_vars);
    }
    std::vector<int> affected_tmp;
    (void)assemble_localized_into(state, residual, affected_tmp, /*copy_unchanged=*/true);
    return residual;
}

bool DGResidualAssembler::assemble_localized_into(const std::vector<DView2>& state,
                                                  std::vector<DView2>& residual,
                                                  std::vector<int>& affected_out,
                                                  bool copy_unchanged) const {
    validate_state(state);
    const int n_elem = mesh_->get_n_elements();
    auto fallback_full = [&]() {
        assemble_full_into(state, residual);
        affected_out.resize(static_cast<std::size_t>(n_elem));
        for (int e = 0; e < n_elem; ++e) {
            affected_out[static_cast<std::size_t>(e)] = e;
        }
        return false;
    };
    // The base is reusable only for the same mesh configuration (boundary conditions included)
    // and the same operator settings.
    if (!base_valid_ || static_cast<int>(base_state_.size()) != n_elem ||
        base_mesh_generation_ != mesh_->generation() ||
        base_settings_generation_ != op_->settings_generation()) {
        return fallback_full();
    }
    // Elements whose coefficients differ (bitwise) from the base evaluation's state.
    changed_.clear();
    for (int e = 0; e < n_elem; ++e) {
        const DView2& a = state[e];
        const DView2& b = base_state_[e];
        bool differs = false;
        if (a.span_is_contiguous() && b.span_is_contiguous()) {
            differs = std::memcmp(a.data(), b.data(), a.span() * sizeof(double)) != 0;
        } else {
            for (size_t i = 0; i < a.extent(0) && !differs; ++i) {
                for (size_t j = 0; j < a.extent(1); ++j) {
                    const double av = a(i, j);
                    const double bv = b(i, j);
                    if (std::memcmp(&av, &bv, sizeof(double)) != 0) {
                        differs = true;
                        break;
                    }
                }
            }
        }
        if (differs) {
            changed_.push_back(e);
        }
    }
    // Beyond a fraction of the elements the localized pass saves little: full evaluation (which
    // also makes this state the new base).
    if (2 * static_cast<int>(changed_.size()) > n_elem) {
        return fallback_full();
    }
    build_element_face_lists();
    const auto& interior_faces = mesh_->get_interior_faces();
    const auto& boundary_faces = mesh_->get_boundary_faces();
    const std::size_t n_if = interior_faces.size();
    const std::size_t n_bf = boundary_faces.size();
    // affected = changed + face neighbours: their pre-pass data (e.g. BR2 lifts) and residual
    // rows can change; every other row is the base row. Changed faces: those touching a changed
    // element (face terms depend on the two adjacent states only).
    affected_mark_.assign(static_cast<size_t>(n_elem), 0);
    face_changed_.assign(n_if, 0);
    bface_changed_.assign(n_bf, 0);
    for (const int e : changed_) {
        affected_mark_[e] = 1;
        for (const int f : element_interior_faces_[e]) {
            face_changed_[f] = 1;
            affected_mark_[interior_faces[f].elem_L] = 1;
            affected_mark_[interior_faces[f].elem_R] = 1;
        }
        for (const int b : element_boundary_faces_[e]) {
            bface_changed_[b] = 1;
        }
    }
    affected_.clear();
    for (int e = 0; e < n_elem; ++e) {
        if (affected_mark_[e] != 0) {
            affected_.push_back(e);
        }
    }
    // SERIAL: refresh the operator's pre-pass data of the affected elements only.
    if (!op_->prepare_residual_local(state, *mesh_, affected_)) {
        return fallback_full();
    }
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = op_->get_n_vars();
    op_->reserve_thread_scratch(
        n_basis, static_cast<int>(mesh_->get_dg_space()->get_volume_quad()->weights.extent(0)));
    size_blocks(local_volume_, static_cast<size_t>(n_elem), n_basis, n_vars);
    size_blocks(local_face_L_, n_if, n_basis, n_vars);
    size_blocks(local_face_R_, n_if, n_basis, n_vars);
    size_blocks(local_bface_, n_bf, n_basis, n_vars);
    size_blocks_uninit(residual, static_cast<size_t>(n_elem), n_basis, n_vars);
    changed_faces_.clear();
    for (std::size_t f = 0; f < n_if; ++f) {
        if (face_changed_[f] != 0) {
            changed_faces_.push_back(static_cast<int>(f));
        }
    }
    changed_bfaces_.clear();
    for (std::size_t b = 0; b < n_bf; ++b) {
        if (bface_changed_[b] != 0) {
            changed_bfaces_.push_back(static_cast<int>(b));
        }
    }

    ++n_localized_;
    const std::shared_ptr<DGSpace> dg_space = mesh_->get_dg_space();
    FirstError error;
    Kokkos::parallel_for("dg_residual_volume_local", affected_.size(), [&](const std::size_t k) {
        const int elem_id = affected_[k];
        try {
            op_->volume_residual_into(elem_id, state[elem_id], mesh_->get_element_data(elem_id),
                                      dg_space, local_volume_[elem_id]);
        } catch (...) {
            error.capture(static_cast<std::size_t>(elem_id));
        }
    });
    error.rethrow();
    Kokkos::parallel_for(
        "dg_residual_interior_faces_local", changed_faces_.size(), [&](const std::size_t k) {
            const int idx = changed_faces_[k];
            try {
                const auto& face = interior_faces[idx];
                op_->interior_face_residual_into(
                    face.elem_L, face.elem_R, state[face.elem_L], state[face.elem_R],
                    mesh_->get_element_face_data(face.elem_L, face.face_L),
                    mesh_->get_element_face_data(face.elem_R, face.face_R), dg_space,
                    face.permutation, local_face_L_[idx], local_face_R_[idx]);
            } catch (...) {
                error.capture(static_cast<std::size_t>(idx));
            }
        });
    error.rethrow();
    Kokkos::parallel_for("dg_residual_boundary_faces_local", changed_bfaces_.size(),
                         [&](const std::size_t k) {
                             const int idx = changed_bfaces_[k];
                             try {
                                 const int elem_id = boundary_faces[idx].first;
                                 const int face_id = boundary_faces[idx].second;
                                 op_->boundary_face_residual_into(
                                     elem_id, face_id, state[elem_id],
                                     mesh_->get_element_face_data(elem_id, face_id),
                                     mesh_->get_boundary_condition_euler(elem_id, face_id),
                                     dg_space, local_bface_[idx]);
                             } catch (...) {
                                 error.capture(static_cast<std::size_t>(idx));
                             }
                         });
    error.rethrow();

    // Gather: affected rows re-summed in the full pass's order (fresh terms where changed, base
    // terms elsewhere) -> bitwise the full evaluation; other rows are the base rows.
    if (copy_unchanged) {
        Kokkos::parallel_for("dg_residual_gather_local", n_elem, [&](const int e) {
            DView2& row = residual[e];
            if (affected_mark_[e] == 0) {
                copy_block(row, base_residual_[e]);
                return;
            }
            copy_block(row, local_volume_[e]);
            for (const int f : element_interior_faces_[e]) {
                const bool fresh = face_changed_[f] != 0;
                if (interior_faces[f].elem_L == e) {
                    axpy(row, 1.0, fresh ? local_face_L_[f] : face_buf_L_[f]);
                }
                if (interior_faces[f].elem_R == e) {
                    axpy(row, 1.0, fresh ? local_face_R_[f] : face_buf_R_[f]);
                }
            }
            for (const int b : element_boundary_faces_[e]) {
                axpy(row, 1.0, bface_changed_[b] != 0 ? local_bface_[b] : bface_buf_[b]);
            }
        });
    } else {
        Kokkos::parallel_for(
            "dg_residual_gather_affected", affected_.size(), [&](const std::size_t k) {
                const int e = affected_[k];
                DView2& row = residual[e];
                copy_block(row, local_volume_[e]);
                for (const int f : element_interior_faces_[e]) {
                    const bool fresh = face_changed_[f] != 0;
                    if (interior_faces[f].elem_L == e) {
                        axpy(row, 1.0, fresh ? local_face_L_[f] : face_buf_L_[f]);
                    }
                    if (interior_faces[f].elem_R == e) {
                        axpy(row, 1.0, fresh ? local_face_R_[f] : face_buf_R_[f]);
                    }
                }
                for (const int b : element_boundary_faces_[e]) {
                    axpy(row, 1.0, bface_changed_[b] != 0 ? local_bface_[b] : bface_buf_[b]);
                }
            });
    }
    affected_out = affected_;
    return true;
}

std::vector<DView2> DGResidualAssembler::assemble_mass_inverse_blocks() const {
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    std::vector<DView2> inverse(mesh_->get_n_elements());
    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        DView2 mass("dg_residual_mass", n_basis, n_basis);
        Kokkos::deep_copy(mass, 0.0);
        const auto& element = mesh_->get_element_data(elem_id);
        const DView1& weights = mesh_->get_dg_space()->get_volume_quad()->weights;
        const DView2& phi = mesh_->get_dg_space()->get_volume_basis_values();
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double weight = weights[q] * std::abs(element.J_det_vol(q, 0));
            for (int i = 0; i < n_basis; ++i) {
                for (int j = 0; j < n_basis; ++j) {
                    mass(i, j) += weight * phi(q, i) * phi(q, j);
                }
            }
        }
        inverse[elem_id] = invert_dense(mass);
    }
    return inverse;
}

}  // namespace dgfem
