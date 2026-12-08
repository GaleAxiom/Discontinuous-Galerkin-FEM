/**
 * @file assembler.cpp
 * @brief Implementation of DG assembler
 *
 * OpenMP SUPPORT: OpenMP builds are supported for the Euler / Navier-Stokes assembler path.
 * THREADING RULE: NO Kokkos::View allocation or deallocation inside a Kokkos::parallel_for body
 * (Kokkos::OpenMP holds the instance mutex for the whole kernel and a View construction or
 * destruction fences on that same mutex -> deadlock, even with one thread). All per-face output
 * buffers are sized SERIALLY before the loops and the weak form's per-thread scratch is pre-sized
 * by EulerWeakFormulation::reserve_thread_scratch (also serial), so the kernel bodies only reuse
 * existing storage.
 *
 * Threading model (assemble_euler_residual, the residual hot path):
 *  - Every Kokkos::parallel_for here runs on the host default execution space (Kokkos::Serial
 *    or Kokkos::OpenMP; both are supported).
 *  - Volume kernels write only their own element's residual -> race-free.
 *  - Face kernels (interior faces touch two elements, and several boundary faces can share one
 *    corner element) write ONLY a per-face output slot (face_buf_*_). The accumulation into
 *    residuals_out is then done by a SERIAL scatter in face-index order, inviscid pass before
 *    viscous pass, i.e. exactly the summation order of the original sequential loops. The
 *    result is therefore bit-identical between Serial and OpenMP and to the pre-threading code.
 *  - Weak-form scratch buffers are per-thread (PerThreadScratch, kokkos_math.hpp); a kernel's
 *    returned DView2 is the calling thread's scratch, so it is copied into its owned slot
 *    before the same thread evaluates another kernel.
 *  - Nested KokkosBlas::gemm calls inside a kernel run serially within the calling OpenMP
 *    thread (Kokkos executes nested host dispatch inline).
 *  - Exceptions thrown by a kernel body (e.g. NonPhysicalStateError) are captured per iteration
 *    (FirstError) and rethrown after the loop; they must not escape an OpenMP region.
 * Not parallel: assemble_mass_matrix / add_to_* / finalize_assembly (shared Tpetra objects).
 */

#include "dgfem/solver/assembler.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/first_error.hpp"

#include <map>
#include <stdexcept>
#include <vector>

namespace dgfem {

std::string DGAssembler::get_weak_form_type() const {
    if (!weak_form_) {
        return "None";
    }
    return weak_form_->get_type();
}

void DGAssembler::assemble(std::function<double(const Vec2&)> source_func,
                           std::function<double(const Vec2&)> bc_func) {
    if (!weak_form_) {
        throw std::runtime_error("Weak formulation not set");
    }

    // Delegate assembly to the weak formulation
    weak_form_->assemble(*this, source_func, bc_func);
}

Teuchos::RCP<TpetraCrsMatrix> DGAssembler::assemble_mass_matrix() {
    // Use polymorphism to work with any time-dependent weak formulation
    // This replaces the old approach of checking for specific formulation types
    if (!weak_form_) {
        throw std::runtime_error("Weak formulation not set");
    }

    if (!weak_form_->is_time_dependent()) {
        throw std::runtime_error("Mass matrix assembly requires a time-dependent weak formulation");
    }

    // Cast to TimeDependentWeakFormulation to access compute_mass_integral
    auto time_dep_weak_form = std::dynamic_pointer_cast<TimeDependentWeakFormulation>(weak_form_);
    if (!time_dep_weak_form) {
        throw std::runtime_error("Failed to cast to TimeDependentWeakFormulation");
    }

    int n_basis = dg_space_->get_basis()->get_n_basis();
    // Block-diagonal (mass integrals never couple different elements): n_basis nonzeros/row.
    auto mass_matrix = Teuchos::rcp(new TpetraCrsMatrix(map_, n_basis));

    // Not converted to Kokkos::parallel_for: unlike the residual-assembly loops below,
    // each iteration here calls mass_matrix->insertGlobalValues(...), mutating a single
    // shared Tpetra object rather than writing into an independent per-element output
    // slot -- parallelizing this would need per-row synchronization, not just an
    // index-safe output buffer.
    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        auto dof_indices = get_dof_indices(elem_id, 0);
        const auto& elem_data = mesh_->get_element_data(elem_id);

        DView2 M_local = time_dep_weak_form->compute_mass_integral(elem_data, dg_space_);

        for (int i = 0; i < n_basis; ++i) {
            std::vector<TpetraGlobalOrdinal> cols;
            std::vector<TpetraScalar> vals;
            for (int j = 0; j < n_basis; ++j) {
                if (std::abs(M_local(i, j)) > 1e-14) {
                    cols.push_back(dof_indices[j]);
                    vals.push_back(M_local(i, j));
                }
            }
            mass_matrix->insertGlobalValues(dof_indices[i], cols, vals);
        }
    }
    mass_matrix->fillComplete();
    return mass_matrix;
}

void DGAssembler::distribute_solution(const TpetraMultiVector& solution) {
    if (static_cast<int>(solution.getGlobalLength()) != n_dofs_) {
        throw std::invalid_argument("Solution vector size mismatch");
    }

    auto mesh_solution = mesh_->get_solution();
    int n_basis = dg_space_->get_basis()->get_n_basis();
    auto view = solution.getLocalViewHost(Tpetra::Access::ReadOnly);

    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        auto dof_indices = get_dof_indices(elem_id, 0);
        DView1 elem_coeffs("elem_coeffs", n_basis);

        for (int i = 0; i < n_basis; ++i) {
            elem_coeffs[i] = view(dof_indices[i], 0);
        }

        mesh_solution->set_element_coeffs(elem_id, 0, elem_coeffs);
    }
}

std::vector<int> DGAssembler::get_dof_indices(int elem_id, int var_id) const {
    if (!weak_form_) {
        throw std::runtime_error("Weak formulation not set");
    }
    if (elem_id < 0 || elem_id >= mesh_->get_n_elements()) {
        throw std::out_of_range("Element index out of range");
    }
    const int n_vars = weak_form_->get_n_vars();
    if (var_id < 0 || var_id >= n_vars) {
        throw std::out_of_range("Variable index out of range");
    }
    int n_basis = dg_space_->get_basis()->get_n_basis();
    std::vector<int> indices(n_basis);

    for (int i = 0; i < n_basis; ++i) {
        indices[i] = elem_id * n_basis * n_vars + i * n_vars + var_id;
    }

    return indices;
}

void DGAssembler::add_to_matrix(int elem_i, int elem_j, const DView2& K_local) {
    auto dofs_i = get_dof_indices(elem_i, 0);
    auto dofs_j = get_dof_indices(elem_j, 0);

    for (int i = 0; i < static_cast<int>(dofs_i.size()); ++i) {
        for (int j = 0; j < static_cast<int>(dofs_j.size()); ++j) {
            if (std::abs(K_local(i, j)) > 1e-14) {
                triplets_.emplace_back(dofs_i[i], dofs_j[j], K_local(i, j));
            }
        }
    }
}

void DGAssembler::add_to_rhs(int elem_id, const DView1& F_local) {
    auto dof_indices = get_dof_indices(elem_id, 0);
    if (static_cast<int>(F_local.extent(0)) != static_cast<int>(dof_indices.size())) {
        throw std::invalid_argument("Local RHS size does not match the DG basis size");
    }
    auto view = rhs_->getLocalViewHost(Tpetra::Access::ReadWrite);

    for (int i = 0; i < static_cast<int>(dof_indices.size()); ++i) {
        view(dof_indices[i], 0) += F_local[i];
    }
}

void DGAssembler::clear_assembly_data() {
    triplets_.clear();
    rhs_->putScalar(0.0);
}

void DGAssembler::finalize_assembly() {
    // Group triplets by row so each row's nonzero columns can be inserted together, and so
    // system_matrix_ can be constructed with an exact per-row entry count -- Tpetra::CrsMatrix
    // has no direct (row, col, value) triplet-list constructor like Eigen::setFromTriplets(),
    // and (unlike Eigen) its constructor fixes each row's storage capacity up front.
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
    for (const auto& t : triplets_) {
        rows[t.row][t.col] += t.value;
    }

    std::vector<size_t> num_entries_per_row(n_dofs_, 0);
    for (const auto& [row, cols] : rows) {
        num_entries_per_row[row] = cols.size();
    }
    system_matrix_ = Teuchos::rcp(
        new TpetraCrsMatrix(map_, Teuchos::ArrayView<const size_t>(num_entries_per_row)));
    for (const auto& [row, cols] : rows) {
        std::vector<TpetraGlobalOrdinal> col_ids;
        std::vector<TpetraScalar> values;
        col_ids.reserve(cols.size());
        values.reserve(cols.size());
        for (const auto& [col, value] : cols) {
            col_ids.push_back(col);
            values.push_back(value);
        }
        system_matrix_->insertGlobalValues(row, col_ids, values);
    }
    system_matrix_->fillComplete();
}

namespace {

/// SERIAL ONLY: size every per-face slot to (rows, cols) before the parallel loops.
void size_blocks(std::vector<DView2>& blocks, std::size_t n, int rows, int cols) {
    blocks.resize(n);
    for (DView2& block : blocks) {
        if (static_cast<int>(block.extent(0)) != rows ||
            static_cast<int>(block.extent(1)) != cols) {
            block = DView2("face_block", rows, cols);
        }
    }
}

/// dst <- src. Plain loops, not Kokkos::deep_copy: called from inside parallel kernels on tiny
/// (n_basis x n_vars) blocks, where deep_copy's generic dispatch and fence are pure overhead (and
/// a View allocation there would deadlock under Kokkos::OpenMP). `dst` must be pre-sized to
/// src's shape (size_blocks / the residuals_out sizing above); a mismatch is a logic error.
void copy_block(const DView2& dst, const DView2& src) {
    const int rows = static_cast<int>(src.extent(0));
    const int cols = static_cast<int>(src.extent(1));
    if (static_cast<int>(dst.extent(0)) != rows || static_cast<int>(dst.extent(1)) != cols) {
        throw std::logic_error("assemble_euler_residual: residual block shape mismatch");
    }
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            dst(i, j) = src(i, j);
        }
    }
}

}  // namespace

void DGAssembler::assemble_euler_residual(const std::vector<DView2>& u_coeffs,
                                          std::vector<DView2>& residuals_out) {
    // Thread-safe under any host Kokkos backend -- see the threading-model note at the top of
    // this file (per-face buffers + serial scatter; per-thread weak-form scratch).
    int n_elem = mesh_->get_n_elements();
    int n_basis = dg_space_->get_basis()->get_n_basis();
    int n_vars = euler_weak_form_->get_n_vars();

    residuals_out.resize(n_elem);
    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        auto& elem_residual = residuals_out[elem_id];
        if (static_cast<int>(elem_residual.extent(0)) != n_basis ||
            static_cast<int>(elem_residual.extent(1)) != n_vars) {
            elem_residual = DView2("elem_residual", n_basis, n_vars);
        } else {
            Kokkos::deep_copy(elem_residual, 0.0);
        }
    }

    const bool has_viscous_terms = euler_weak_form_->has_viscous_terms();

    // SERIAL: pre-size the weak form's per-thread scratch (no View allocation in the loops).
    euler_weak_form_->reserve_thread_scratch(
        n_basis, n_vars, static_cast<int>(dg_space_->get_volume_quad()->weights.extent(0)));

    FirstError error;

    // Volume contributions (element-local writes only). Copy (not `=`) into the pre-sized slot:
    // `volume_residual` returns the calling thread's scratch buffer, so a plain View assignment
    // would alias residuals_out[elem_id] to storage the next call on this thread overwrites.
    Kokkos::parallel_for("assemble_volume_residual", n_elem, [&](const int elem_id) {
        try {
            const auto& elem_data = mesh_->get_element_data(elem_id);
            copy_block(residuals_out[elem_id],
                       euler_weak_form_->volume_residual(elem_id, u_coeffs[elem_id], elem_data,
                                                         dg_space_));
            if (has_viscous_terms) {
                DView2 R_visc = euler_weak_form_->viscous_volume_residual(
                    elem_id, u_coeffs[elem_id], elem_data, dg_space_);
                axpy(residuals_out[elem_id], 1.0, R_visc);
            }
        } catch (...) {
            error.capture(static_cast<std::size_t>(elem_id));
        }
    });
    error.rethrow();

    // Interior faces: compute into per-face slots in parallel ...
    const auto& interior_faces = mesh_->get_interior_faces();
    const size_t n_if = interior_faces.size();
    size_blocks(face_buf_L_, n_if, n_basis, n_vars);
    size_blocks(face_buf_R_, n_if, n_basis, n_vars);
    if (has_viscous_terms) {
        size_blocks(face_buf_visc_L_, n_if, n_basis, n_vars);
        size_blocks(face_buf_visc_R_, n_if, n_basis, n_vars);
    }
    Kokkos::parallel_for("assemble_interior_face_residual", n_if, [&](const size_t idx) {
        try {
            const auto& face = interior_faces[idx];
            const auto& face_data_L = mesh_->get_element_face_data(face.elem_L, face.face_L);
            const auto& face_data_R = mesh_->get_element_face_data(face.elem_R, face.face_R);
            {
                auto [R_L, R_R] = euler_weak_form_->interior_face_residual(
                    face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R],
                    face_data_L, face_data_R, dg_space_, face.permutation);
                copy_block(face_buf_L_[idx], R_L);
                copy_block(face_buf_R_[idx], R_R);
            }
            if (has_viscous_terms) {
                auto [R_L, R_R] = euler_weak_form_->viscous_interior_face_residual(
                    face.elem_L, face.elem_R, u_coeffs[face.elem_L], u_coeffs[face.elem_R],
                    face_data_L, face_data_R, dg_space_, face.permutation);
                copy_block(face_buf_visc_L_[idx], R_L);
                copy_block(face_buf_visc_R_[idx], R_R);
            }
        } catch (...) {
            error.capture(idx);
        }
    });
    error.rethrow();

    // Boundary faces: same pattern (several boundary faces can share a corner element).
    const auto& boundary_faces = mesh_->get_boundary_face_data();
    const size_t n_bf = boundary_faces.size();
    size_blocks(bface_buf_, n_bf, n_basis, n_vars);
    if (has_viscous_terms) {
        size_blocks(bface_buf_visc_, n_bf, n_basis, n_vars);
    }
    Kokkos::parallel_for("assemble_boundary_face_residual", n_bf, [&](const size_t idx) {
        try {
            const auto& face = boundary_faces[idx];
            if (!face.bc_euler) {
                return;
            }
            const auto& face_data = mesh_->get_element_face_data(face.elem_L, face.face_L);
            copy_block(bface_buf_[idx], euler_weak_form_->boundary_face_residual(
                                            face.elem_L, u_coeffs[face.elem_L], face_data,
                                            face.bc_euler, dg_space_));
            if (has_viscous_terms) {
                copy_block(bface_buf_visc_[idx], euler_weak_form_->viscous_boundary_face_residual(
                                                     face.elem_L, u_coeffs[face.elem_L], face_data,
                                                     face.bc_euler, dg_space_));
            }
        } catch (...) {
            error.capture(idx);
        }
    });
    error.rethrow();

    // ... then scatter serially, in the original loop order (inviscid interior, viscous
    // interior, inviscid boundary, viscous boundary), so the per-element summation order --
    // and hence the result, bit for bit -- matches the original sequential assembly.
    for (size_t idx = 0; idx < n_if; ++idx) {
        const auto& face = interior_faces[idx];
        axpy(residuals_out[face.elem_L], 1.0, face_buf_L_[idx]);
        axpy(residuals_out[face.elem_R], 1.0, face_buf_R_[idx]);
    }
    if (has_viscous_terms) {
        for (size_t idx = 0; idx < n_if; ++idx) {
            const auto& face = interior_faces[idx];
            axpy(residuals_out[face.elem_L], 1.0, face_buf_visc_L_[idx]);
            axpy(residuals_out[face.elem_R], 1.0, face_buf_visc_R_[idx]);
        }
    }
    for (size_t idx = 0; idx < n_bf; ++idx) {
        const auto& face = boundary_faces[idx];
        if (face.bc_euler) {
            axpy(residuals_out[face.elem_L], 1.0, bface_buf_[idx]);
        }
    }
    if (has_viscous_terms) {
        for (size_t idx = 0; idx < n_bf; ++idx) {
            const auto& face = boundary_faces[idx];
            if (face.bc_euler) {
                axpy(residuals_out[face.elem_L], 1.0, bface_buf_visc_[idx]);
            }
        }
    }
}

}  // namespace dgfem
