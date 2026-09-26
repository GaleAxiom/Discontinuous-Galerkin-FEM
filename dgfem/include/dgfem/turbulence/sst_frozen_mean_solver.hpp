/**
 * @file sst_frozen_mean_solver.hpp
 * @brief Frozen-mean k/omega residual assembly and SSPRK3 driver.
 */

#pragma once

#include "dgfem/time_integration/time_integrator_base.hpp"
#include "dgfem/turbulence/sst_frozen_mean_transport.hpp"
#include "dgfem/turbulence/sst_step_control_stats.hpp"

#include <functional>
#include <memory>
#include <vector>

namespace dgfem {

/**
 * @brief Standalone frozen-mean transport driver for the two SST turbulence variables.
 *
 * The state is stored as one (n_basis x 2) view per element with columns k and omega. The class
 * assembles the nonlinear spatial residual from SSTFrozenMeanTransport, applies the local
 * density-weighted mass inverse, and advances with SSPRK3. It is intentionally not coupled to
 * the existing four-variable solver or its Euler downcasts.
 */
class SSTFrozenMeanSolver {
public:
    using State = std::vector<DView2>;
    using BoundaryProvider = std::function<SSTFrozenMeanBoundaryData(int elem_id, int face_id)>;

    SSTFrozenMeanSolver(std::shared_ptr<DGMesh> mesh, SSTFrozenMeanTransport::MeanField mean_field,
                        BoundaryProvider boundary_provider = {}, double penalty_prefactor = 10.0,
                        SSTFrozenMeanModel model = SSTFrozenMeanModel{});

    [[nodiscard]] State compute_rhs(const State& state) const;

    [[nodiscard]] State advance(const State& state, const std::vector<double>& dt) const;

    /** Advance with the project's point-implicit SSPRK source correction. */
    [[nodiscard]] State advance_point_implicit(const State& state,
                                               const std::vector<double>& dt) const;

    /**
     * Largest alpha in [0,1] keeping omega admissible along state + alpha delta at every volume
     * quadrature point AND every face-quadrature trace (omega > 1e-12 and a 0.5
     * fraction-to-boundary margin). k is only required to be finite: a negative k is clipped
     * inside the closure (decision D7), never rejected.
     */
    [[nodiscard]] double max_admissible_step(const State& state, const State& delta) const;

    /** Step-fraction, D7 k-clip and production-limiter counts since the last reset. */
    [[nodiscard]] const SSTStepControlStats& step_control_stats() const noexcept { return stats_; }
    void reset_step_control_stats() const;

    [[nodiscard]] const SSTFrozenMeanModel& model() const noexcept { return transport_.model(); }

private:
    void validate_state(const State& state, const char* name) const;
    [[nodiscard]] static DView1 column(const DView2& state, int variable);
    [[nodiscard]] State assemble_spatial_residual(const State& state) const;
    [[nodiscard]] std::vector<DynVec> source_jacobian_diag(const State& state) const;
    [[nodiscard]] bool admissible_trial(const State& state, const State& delta, double alpha) const;

    std::shared_ptr<DGMesh> mesh_;
    SSTFrozenMeanTransport transport_;
    SSTFrozenMeanTransport::MeanField mean_field_;
    BoundaryProvider boundary_provider_;
    std::vector<DView2> mass_inverse_blocks_;
    mutable SSTStepControlStats stats_;
};

}  // namespace dgfem
