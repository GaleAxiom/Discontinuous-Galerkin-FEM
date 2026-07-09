/**
 * @file time_integrator_base.hpp
 * @brief Strategy interface for advancing the compressible solver's per-element state given a
 * per-element dt and a residual (rhs) function -- independent of HOW dt was chosen (that's
 * TimestepController's job, see timestep_controller_base.hpp). SSP-RK3 (wrapping the existing
 * SSP_RK::step_rk3 formula, generalized to per-element dt) is the only implementation today;
 * this interface's purpose is to let a future scheme (implicit, point-implicit stiff-source
 * treatment) be added as a pure addition, with no existing caller touched.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <functional>
#include <string>
#include <vector>

namespace dgfem {

class TimeIntegrator {
public:
    virtual ~TimeIntegrator() = default;
    [[nodiscard]] virtual std::string get_type() const = 0;

    // u_n: current per-element state. dt: one entry per element (uniform for global
    // time-stepping, distinct for local -- always per-element, so this interface never needs to
    // distinguish the two cases). rhs_func: du/dt = L(u), i.e. mass-matrix-inverted residual --
    // the COMPLETE residual, source terms included (an operator-split stiff-source correction
    // hook used to live here; it was removed because splitting a source term out of the RK
    // stages integrates it with inconsistent weights, converging to a fixed point of the WRONG
    // equations -- see KOmegaSSTWeakFormulation::compute_local_stability_rate's rationale).
    // limiter_func: optional post-stage projection (slope limiter), applied identically to how
    // the existing SSP_RK::step_rk3 already supports it.
    [[nodiscard]] virtual std::vector<DView2>
    step(const std::vector<DView2>& u_n, const std::vector<double>& dt,
        std::function<std::vector<DView2>(const std::vector<DView2>&)> rhs_func,
        std::function<std::vector<DView2>(const std::vector<DView2>&)> limiter_func) const = 0;
};

class SSPRK3TimeIntegrator : public TimeIntegrator {
public:
    [[nodiscard]] std::string get_type() const override { return "SSPRK3"; }
    [[nodiscard]] std::vector<DView2>
    step(const std::vector<DView2>& u_n, const std::vector<double>& dt,
        std::function<std::vector<DView2>(const std::vector<DView2>&)> rhs_func,
        std::function<std::vector<DView2>(const std::vector<DView2>&)> limiter_func) const override;
};

}  // namespace dgfem
