/**
 * @file sst_coupled_solver.hpp
 * @brief Standalone six-state SST solver driver.
 */

#pragma once

#include "dgfem/solver/dg_residual_assembler.hpp"
#include "dgfem/time_integration/time_integrator_base.hpp"
#include "dgfem/turbulence/sst_admissibility.hpp"
#include "dgfem/turbulence/sst_coupled_residual.hpp"

#include <memory>
#include <vector>

namespace dgfem {

/**
 * @brief Six-state U6 driver with ordinary mass, SSPRK3, and point-implicit SSPRK3 stepping.
 *
 * The state uses SSTStateLayout's conservative ordering. This class deliberately does not derive
 * from CompressibleDGSolverBase: that legacy solver owns a four-variable Euler/Navier--Stokes
 * assembler and its reconstruction hooks, whereas the coupled U6 path has its own residual and
 * ordinary (unweighted) six-component mass handling.
 */
class SSTCoupledSolver {
public:
    using State = std::vector<DView2>;

    SSTCoupledSolver(std::shared_ptr<DGMesh> mesh,
                     std::shared_ptr<SSTCoupledResidualOperator> residual_operator);

    [[nodiscard]] State compute_rhs(const State& state) const;
    [[nodiscard]] State advance(const State& state, const std::vector<double>& dt) const;
    [[nodiscard]] State advance_point_implicit(const State& state,
                                               const std::vector<double>& dt) const;
    [[nodiscard]] double max_admissible_step(const State& state, const State& delta) const;

    [[nodiscard]] std::shared_ptr<DGMesh> mesh() const noexcept { return mesh_; }
    [[nodiscard]] std::shared_ptr<SSTCoupledResidualOperator> residual_operator() const noexcept {
        return residual_operator_;
    }

private:
    void validate_state(const State& state, const char* name) const;
    void validate_timesteps(const State& state, const std::vector<double>& dt) const;
    [[nodiscard]] std::vector<DynVec>
    source_jacobian_diag(const State& state) const;

    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<SSTCoupledResidualOperator> residual_operator_;
    DGResidualAssembler assembler_;
    std::vector<DView2> mass_inverse_blocks_;
};

}  // namespace dgfem
