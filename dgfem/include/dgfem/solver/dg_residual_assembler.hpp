/**
 * @file dg_residual_assembler.hpp
 * @brief Generic nonlinear DG residual assembly without Euler downcasts.
 */

#pragma once

#include "dgfem/solver/dg_residual_operator.hpp"

#include <memory>
#include <vector>

namespace dgfem {

class DGMesh;

class DGResidualAssembler {
public:
    DGResidualAssembler(std::shared_ptr<DGMesh> mesh, std::shared_ptr<DGResidualOperator> op);

    [[nodiscard]] std::vector<DView2> assemble(const std::vector<DView2>& state) const;

    [[nodiscard]] std::vector<DView2> assemble_mass_inverse_blocks() const;

    [[nodiscard]] std::shared_ptr<DGMesh> mesh() const noexcept { return mesh_; }
    [[nodiscard]] std::shared_ptr<DGResidualOperator> op() const noexcept { return op_; }

private:
    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<DGResidualOperator> op_;
};

}  // namespace dgfem
