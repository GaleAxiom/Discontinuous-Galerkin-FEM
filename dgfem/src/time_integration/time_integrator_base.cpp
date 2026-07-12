/**
 * @file time_integrator_base.cpp
 * @brief Implementation of SSPRK3TimeIntegrator: the same SSP-RK3 formula as
 * SSP_RK::step_rk3 (time_stepping.hpp), generalized to a per-element dt from the start (rather
 * than templating/overloading the existing scalar-dt-only helper, since this interface is
 * purpose-built for the compressible per-element StateVector, not shared with the Tpetra/
 * global-vector path AdvectionDGSolver alone still uses).
 */

#include "dgfem/time_integration/time_integrator_base.hpp"

namespace dgfem {

namespace {

// result = a + dt[e]*k, per element (stage 1's blend -- no second base term).
std::vector<DView2> add_scaled_local(const std::vector<DView2>& a, const std::vector<double>& dt,
                                     const std::vector<DView2>& k) {
    std::vector<DView2> result(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        result[e] = DView2("rk_tmp", a[e].extent(0), a[e].extent(1));
        const double dt_e = dt[e];
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(a[e].extent(1)); ++j) {
                result[e](i, j) = a[e](i, j) + dt_e * k[e](i, j);
            }
        }
    }
    return result;
}

// result = c_a*a + c_b*(b + dt[e]*k), per element, in ONE pass with ONE allocation -- stage 2/3's
// blend. Previously computed as three chained calls (scale(c_a,a), add_scaled_local(b,dt,k),
// add_scaled_scalar(...)), each allocating its own n_elements-worth of Kokkos::View buffers and
// sweeping every element's data separately: 3 allocations and 3 full memory passes per stage for
// what is algebraically one expression. Confirmed via profiling (real wall-clock instrumentation,
// not just a sampling profiler) that Kokkos::View construction is a dominant per-step cost --
// each named View allocation goes through Kokkos' reference-counted allocation-record bookkeeping
// on top of the underlying aligned heap allocation. Fusing preserves the exact same floating-
// point operation order as the original chain (c_a*a[e](i,j) + c_b*(b[e](i,j) + dt_e*k[e](i,j))),
// so results are bit-identical, not just numerically close.
std::vector<DView2> blend_stage(double c_a, const std::vector<DView2>& a, double c_b,
                                const std::vector<DView2>& b, const std::vector<double>& dt,
                                const std::vector<DView2>& k) {
    std::vector<DView2> result(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        result[e] = DView2("rk_tmp", a[e].extent(0), a[e].extent(1));
        const double dt_e = dt[e];
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(a[e].extent(1)); ++j) {
                result[e](i, j) = c_a * a[e](i, j) + c_b * (b[e](i, j) + dt_e * k[e](i, j));
            }
        }
    }
    return result;
}

}  // namespace

std::vector<DView2> SSPRK3TimeIntegrator::step(const std::vector<DView2>& u_n,
                                               const std::vector<double>& dt,
                                               const ResidualContext& ctx) const {
    const auto& rhs_func = ctx.rhs_func;
    const auto& limiter_func = ctx.limiter_func;
    auto apply_post_stage = [&](const std::vector<DView2>& u) {
        return limiter_func ? limiter_func(u) : u;
    };

    // u^(1) = u^n + dt*L(u^n) -- ctx.rhs_at_u_n is mandatory (see ResidualContext's doc comment):
    // the caller always supplies rhs_func(u_n) already computed, so stage 1 never redundantly
    // re-assembles it.
    std::vector<DView2> u1 = apply_post_stage(add_scaled_local(u_n, dt, ctx.rhs_at_u_n));

    // u^(2) = 3/4*u^n + 1/4*u^(1) + 1/4*dt*L(u^(1))
    std::vector<DView2> k2 = rhs_func(u1);
    std::vector<DView2> u2 = apply_post_stage(blend_stage(0.75, u_n, 0.25, u1, dt, k2));

    // u^(n+1) = 1/3*u^n + 2/3*u^(2) + 2/3*dt*L(u^(2))
    std::vector<DView2> k3 = rhs_func(u2);
    std::vector<DView2> u_np1 =
        apply_post_stage(blend_stage(1.0 / 3.0, u_n, 2.0 / 3.0, u2, dt, k3));

    return u_np1;
}

}  // namespace dgfem
