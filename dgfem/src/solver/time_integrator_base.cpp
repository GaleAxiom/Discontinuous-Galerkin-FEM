/**
 * @file time_integrator_base.cpp
 * @brief Implementation of SSPRK3TimeIntegrator: the same SSP-RK3 formula as
 * SSP_RK::step_rk3 (time_stepping.hpp), generalized to a per-element dt from the start (rather
 * than templating/overloading the existing scalar-dt-only helper, since this interface is
 * purpose-built for the compressible per-element StateVector, not shared with the Tpetra/
 * global-vector path AdvectionDGSolver alone still uses).
 */

#include "dgfem/solver/time_integrator_base.hpp"

namespace dgfem {

namespace {

// result = a + dt[e]*b, per element.
std::vector<DView2> add_scaled_local(const std::vector<DView2>& a, const std::vector<double>& dt,
                                     const std::vector<DView2>& b) {
    std::vector<DView2> result(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        result[e] = DView2("rk_tmp", a[e].extent(0), a[e].extent(1));
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(a[e].extent(1)); ++j) {
                result[e](i, j) = a[e](i, j) + dt[e] * b[e](i, j);
            }
        }
    }
    return result;
}

// result = a + alpha*b, per element, alpha a plain scalar (used for the SSP blend coefficients,
// which are NOT timestep-related and must stay uniform regardless of local vs. global dt).
std::vector<DView2> add_scaled_scalar(const std::vector<DView2>& a, double alpha,
                                      const std::vector<DView2>& b) {
    std::vector<DView2> result(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        result[e] = DView2("rk_tmp", a[e].extent(0), a[e].extent(1));
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(a[e].extent(1)); ++j) {
                result[e](i, j) = a[e](i, j) + alpha * b[e](i, j);
            }
        }
    }
    return result;
}

std::vector<DView2> scale(double alpha, const std::vector<DView2>& a) {
    std::vector<DView2> result(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        result[e] = DView2("rk_tmp", a[e].extent(0), a[e].extent(1));
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(a[e].extent(1)); ++j) {
                result[e](i, j) = alpha * a[e](i, j);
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

    // u^(1) = u^n + dt*L(u^n)
    std::vector<DView2> k1 = rhs_func(u_n);
    std::vector<DView2> u1 = apply_post_stage(add_scaled_local(u_n, dt, k1));

    // u^(2) = 3/4*u^n + 1/4*u^(1) + 1/4*dt*L(u^(1))
    std::vector<DView2> k2 = rhs_func(u1);
    std::vector<DView2> u2 =
        apply_post_stage(add_scaled_scalar(scale(0.75, u_n), 0.25, add_scaled_local(u1, dt, k2)));

    // u^(n+1) = 1/3*u^n + 2/3*u^(2) + 2/3*dt*L(u^(2))
    std::vector<DView2> k3 = rhs_func(u2);
    std::vector<DView2> u_np1 = apply_post_stage(
        add_scaled_scalar(scale(1.0 / 3.0, u_n), 2.0 / 3.0, add_scaled_local(u2, dt, k3)));

    return u_np1;
}

}  // namespace dgfem
