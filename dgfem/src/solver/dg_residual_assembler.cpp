/**
 * @file dg_residual_assembler.cpp
 * @brief Generic nonlinear DG residual assembly implementation.
 */

#include "dgfem/solver/dg_residual_assembler.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"

#include <stdexcept>

namespace dgfem {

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

    std::vector<DView2> residual(mesh_->get_n_elements());
    for (DView2& element : residual) {
        element = DView2("dg_residual", n_basis, n_vars);
        Kokkos::deep_copy(element, 0.0);
    }

    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        axpy(residual[elem_id], 1.0,
             op_->volume_residual(elem_id, state[elem_id], mesh_->get_element_data(elem_id),
                                  mesh_->get_dg_space()));
    }

    for (const auto& face : mesh_->get_interior_faces()) {
        const auto local = op_->interior_face_residual(
            face.elem_L, face.elem_R, state[face.elem_L], state[face.elem_R],
            mesh_->get_element_face_data(face.elem_L, face.face_L),
            mesh_->get_element_face_data(face.elem_R, face.face_R), mesh_->get_dg_space(),
            face.permutation);
        axpy(residual[face.elem_L], 1.0, std::get<0>(local));
        axpy(residual[face.elem_R], 1.0, std::get<1>(local));
    }

    for (const auto& [elem_id, face_id] : mesh_->get_boundary_faces()) {
        axpy(residual[elem_id], 1.0,
             op_->boundary_face_residual(elem_id, face_id, state[elem_id],
                                         mesh_->get_element_face_data(elem_id, face_id),
                                         mesh_->get_boundary_condition_euler(elem_id, face_id),
                                         mesh_->get_dg_space()));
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
