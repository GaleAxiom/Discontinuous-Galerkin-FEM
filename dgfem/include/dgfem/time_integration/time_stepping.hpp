/**
 * @file time_stepping.hpp
 * @brief SSP-RK3 for a global Tpetra state vector -- currently AdvectionDGSolver's only
 * remaining consumer (advection_solver.cpp). CompressibleDGSolverBase's own SSP-RK3
 * (SSPRK3TimeIntegrator, time_integrator_base.cpp) intentionally does NOT reuse this: it
 * operates on a different state representation (per-element std::vector<DView2>, not a global
 * Tpetra::MultiVector) and fuses each stage's blend into a single allocation/pass instead of
 * three chained scale()/add_scaled() calls, a real measured perf win for that hot path (see
 * time_integrator_base.cpp's file comment) -- not something that would help this Tpetra-vector
 * path, which allocates a full global vector regardless. The two are the same formula on two
 * genuinely different data representations, not an accidental fork.
 */

#pragma once

#include "dgfem/trilinos_types.hpp"

#include <functional>

namespace dgfem {

/**
 * @brief Strong Stability Preserving Runge-Kutta schemes
 *
 * SSP-RK methods preserve stability properties (like positivity or TVD)
 * of forward Euler under a CFL condition.
 */
class SSP_RK {
public:
    /**
     * @brief Third-order SSP-RK3 scheme (SSP(3,3))
     *
     * Optimal SSP coefficient is 1. Time evolution:
     *   u^(1) = u^n + dt*L(u^n)
     *   u^(2) = 3/4*u^n + 1/4*u^(1) + 1/4*dt*L(u^(1))
     *   u^(n+1) = 1/3*u^n + 2/3*u^(2) + 2/3*dt*L(u^(2))
     *
     * @param u_n Current solution
     * @param dt Time step size
     * @param rhs_func Function computing du/dt = L(u)
     * @param limiter_func Optional post-stage projection (e.g. a slope limiter), applied after
     * each of the three stage updates below -- the standard "SSP-RK + limiter each stage"
     * RKDG recipe (Cockburn & Shu 1998). Defaults to no limiting, so existing call sites are
     * unaffected.
     * @return Solution at next time step
     */
    template <typename SolutionType>
    static SolutionType
    step_rk3(const SolutionType& u_n, double dt,
             std::function<SolutionType(const SolutionType&)> rhs_func,
             std::function<SolutionType(const SolutionType&)> limiter_func = nullptr) {
        auto apply_limiter = [&](const SolutionType& u) {
            return limiter_func ? limiter_func(u) : u;
        };

        // Stage 1
        SolutionType k1 = rhs_func(u_n);
        SolutionType u1 = apply_limiter(add_scaled(u_n, dt, k1));

        // Stage 2
        SolutionType k2 = rhs_func(u1);
        SolutionType u2 = apply_limiter(add_scaled(scale(0.75, u_n), 0.25, add_scaled(u1, dt, k2)));

        // Stage 3
        SolutionType k3 = rhs_func(u2);
        SolutionType u_np1 =
            apply_limiter(add_scaled(scale(1.0 / 3.0, u_n), 2.0 / 3.0, add_scaled(u2, dt, k3)));

        return u_np1;
    }

private:
    // Helper for a global Tpetra vector: result = a + alpha*b
    static Teuchos::RCP<TpetraMultiVector> add_scaled(const Teuchos::RCP<TpetraMultiVector>& a,
                                                      double alpha,
                                                      const Teuchos::RCP<TpetraMultiVector>& b) {
        auto result = Teuchos::rcp(new TpetraMultiVector(*a, Teuchos::Copy));
        result->update(alpha, *b, 1.0);
        return result;
    }

    // Helper for a global Tpetra vector: result = alpha*a
    static Teuchos::RCP<TpetraMultiVector> scale(double alpha,
                                                 const Teuchos::RCP<TpetraMultiVector>& a) {
        auto result = Teuchos::rcp(new TpetraMultiVector(*a, Teuchos::Copy));
        result->scale(alpha);
        return result;
    }
};

}  // namespace dgfem
