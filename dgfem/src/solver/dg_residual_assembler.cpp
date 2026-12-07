/**
 * @file dg_residual_assembler.cpp
 * @brief Generic nonlinear DG residual assembly implementation.
 *
 * OpenMP SUPPORT: OpenMP builds are supported for the SA-neg and SST (SSTCoupledResidualOperator,
 * W41) paths; the Euler/laminar assembler path still allocates inside parallel loops (use the
 * Serial build for it).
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

#include <cstddef>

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

/// Exceptions must not escape an OpenMP parallel region (std::terminate). Each loop body
/// captures here; the exception of the LOWEST iteration index is kept (deterministic, and the
/// same exception the old sequential loop threw first), then rethrown after the loop.
class FirstError {
public:
    void capture(std::size_t idx) {
        const std::lock_guard<std::mutex> lock(mutex_);
        if (idx < idx_) {
            idx_ = idx;
            error_ = std::current_exception();
        }
    }
    void rethrow() {
        if (error_) {
            std::exception_ptr e = error_;
            error_ = nullptr;
            idx_ = std::numeric_limits<std::size_t>::max();
            std::rethrow_exception(e);
        }
    }

private:
    std::mutex mutex_;
    std::size_t idx_ = std::numeric_limits<std::size_t>::max();
    std::exception_ptr error_;
};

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

std::vector<DView2> DGResidualAssembler::assemble(const std::vector<DView2>& state) const {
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

    // SERIAL: builds the operator's per-assembly caches (lifts, mass inverses, AV eps). They
    // are read-only during the parallel loops below.
    op_->prepare_residual(state, *mesh_);
    // SERIAL: pre-size the operator's per-thread scratch (no View allocation in the loops).
    op_->reserve_thread_scratch(
        n_basis, static_cast<int>(mesh_->get_dg_space()->get_volume_quad()->weights.extent(0)));

    const int n_elem = mesh_->get_n_elements();
    std::vector<DView2> residual(n_elem);
    for (DView2& element : residual) {
        element = DView2("dg_residual", n_basis, n_vars);  // zero-initialized; serial
    }

    const std::shared_ptr<DGSpace> dg_space = mesh_->get_dg_space();
    FirstError error;

    // Volume terms: each iteration overwrites only its own (preallocated) element residual.
    Kokkos::parallel_for("dg_residual_volume", n_elem, [&](const int elem_id) {
        try {
            op_->volume_residual_into(elem_id, state[elem_id], mesh_->get_element_data(elem_id),
                                      dg_space, residual[elem_id]);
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

    // ... then scatter serially in the original loop order (interior faces, then boundary
    // faces, each in index order): same per-element summation order as the old sequential
    // loops, so the result is bit-identical under Serial and OpenMP.
    for (std::size_t idx = 0; idx < n_if; ++idx) {
        const auto& face = interior_faces[idx];
        axpy(residual[face.elem_L], 1.0, face_buf_L_[idx]);
        axpy(residual[face.elem_R], 1.0, face_buf_R_[idx]);
    }
    for (std::size_t idx = 0; idx < n_bf; ++idx) {
        axpy(residual[boundary_faces[idx].first], 1.0, bface_buf_[idx]);
    }
    return residual;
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
