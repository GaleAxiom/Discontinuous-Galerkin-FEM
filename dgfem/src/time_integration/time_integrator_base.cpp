/**
 * @file time_integrator_base.cpp
 * @brief Implementation of SSPRK3TimeIntegrator: the same SSP-RK3 formula as
 * SSP_RK::step_rk3 (time_stepping.hpp), generalized to a per-element dt from the start (rather
 * than templating/overloading the existing scalar-dt-only helper, since this interface is
 * purpose-built for the compressible per-element StateVector, not shared with the Tpetra/
 * global-vector path AdvectionDGSolver alone still uses).
 */

#include "dgfem/time_integration/time_integrator_base.hpp"

#include <algorithm>
#include <stdexcept>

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

std::vector<DView2> blend_base(double c_a, const std::vector<DView2>& a, double c_b,
                               const std::vector<DView2>& b) {
    std::vector<DView2> result(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        result[e] = DView2("rk_base", a[e].extent(0), a[e].extent(1));
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(a[e].extent(1)); ++j) {
                result[e](i, j) = c_a * a[e](i, j) + c_b * b[e](i, j);
            }
        }
    }
    return result;
}

std::vector<DView2> scaled_increment(const std::vector<DView2>& rhs,
                                     const std::vector<double>& dt) {
    std::vector<DView2> result(rhs.size());
    for (size_t e = 0; e < rhs.size(); ++e) {
        result[e] = DView2("rk_increment", rhs[e].extent(0), rhs[e].extent(1));
        for (int i = 0; i < static_cast<int>(rhs[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(rhs[e].extent(1)); ++j) {
                result[e](i, j) = dt[e] * rhs[e](i, j);
            }
        }
    }
    return result;
}

std::vector<DView2> apply_admissibility_step(
    const std::vector<DView2>& base, const std::vector<DView2>& rhs, const std::vector<double>& dt,
    const std::function<double(const std::vector<DView2>&, const std::vector<DView2>&)>&
        max_physical_step) {
    if (!max_physical_step) {
        return add_scaled_local(base, dt, rhs);
    }
    const std::vector<DView2> delta = scaled_increment(rhs, dt);
    const double alpha = max_physical_step(base, delta);
    if (!is_finite_strict(alpha) || alpha < 0.0) {
        throw std::runtime_error("SSPRK3 admissibility hook returned an invalid step fraction");
    }
    const double bounded_alpha = std::min(alpha, 1.0);
    std::vector<DView2> result(base.size());
    for (size_t e = 0; e < base.size(); ++e) {
        result[e] = DView2("rk_admissible_stage", base[e].extent(0), base[e].extent(1));
        for (int i = 0; i < static_cast<int>(base[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(base[e].extent(1)); ++j) {
                result[e](i, j) = base[e](i, j) + bounded_alpha * delta[e](i, j);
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
    const auto& max_physical_step = ctx.max_physical_step;
    auto apply_post_stage = [&](const std::vector<DView2>& u) {
        return limiter_func ? limiter_func(u) : u;
    };

    // u^(1) = u^n + dt*L(u^n) -- ctx.rhs_at_u_n is mandatory (see ResidualContext's doc comment):
    // the caller always supplies rhs_func(u_n) already computed, so stage 1 never redundantly
    // re-assembles it.
    std::vector<DView2> u1 =
        apply_post_stage(apply_admissibility_step(u_n, ctx.rhs_at_u_n, dt, max_physical_step));

    // u^(2) = 3/4*u^n + 1/4*u^(1) + 1/4*dt*L(u^(1))
    std::vector<DView2> k2 = rhs_func(u1);
    std::vector<DView2> base2 = blend_base(0.75, u_n, 0.25, u1);
    std::vector<double> dt2 = dt;
    for (double& value : dt2) {
        value *= 0.25;
    }
    std::vector<DView2> u2 =
        apply_post_stage(apply_admissibility_step(base2, k2, dt2, max_physical_step));

    // u^(n+1) = 1/3*u^n + 2/3*u^(2) + 2/3*dt*L(u^(2))
    std::vector<DView2> k3 = rhs_func(u2);
    std::vector<DView2> base3 = blend_base(1.0 / 3.0, u_n, 2.0 / 3.0, u2);
    std::vector<double> dt3 = dt;
    for (double& value : dt3) {
        value *= 2.0 / 3.0;
    }
    std::vector<DView2> u_np1 =
        apply_post_stage(apply_admissibility_step(base3, k3, dt3, max_physical_step));

    return u_np1;
}

}  // namespace dgfem
