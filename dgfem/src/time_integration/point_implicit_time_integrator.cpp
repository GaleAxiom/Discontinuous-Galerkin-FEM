/**
 * @file point_implicit_time_integrator.cpp
 * @brief Implementation of PointImplicitTimeIntegrator (point-implicit SSP-RK3).
 */

#include "dgfem/time_integration/point_implicit_time_integrator.hpp"

#include <algorithm>
#include <stdexcept>

namespace dgfem {

namespace {

// One point-implicit-corrected Shu-Osher sub-step: result = prev + dt_local[e]*R[e]/denom,
// where denom = max(1 - dt_local[e]*J[e][v], 1.0) per (element, variable) -- J empty means "no
// Jacobian info", i.e. denom == 1 everywhere, which makes this identical to plain
// prev + dt_local*R (the same add_scaled_local time_integrator_base.cpp's SSP-RK3 uses).
std::vector<DView2> corrected_sub_step(const std::vector<DView2>& prev,
                                       const std::vector<double>& dt_local,
                                       const std::vector<DView2>& R, const std::vector<DynVec>& J) {
    std::vector<DView2> result(prev.size());
    for (size_t e = 0; e < prev.size(); ++e) {
        const int n_basis = static_cast<int>(prev[e].extent(0));
        const int n_vars = static_cast<int>(prev[e].extent(1));
        result[e] = DView2("pi_tmp", n_basis, n_vars);
        for (int v = 0; v < n_vars; ++v) {
            const double j_v = J.empty() ? 0.0 : J[e][v];
            const double denom = std::max(1.0 - dt_local[e] * j_v, 1.0);
            for (int i = 0; i < n_basis; ++i) {
                result[e](i, v) = prev[e](i, v) + dt_local[e] * R[e](i, v) / denom;
            }
        }
    }
    return result;
}

// result = alpha*a + beta*b, per element (plain scalar Shu-Osher blend coefficients -- NOT
// timestep-related, must stay uniform regardless of local vs. global dt, exactly matching
// time_integrator_base.cpp's add_scaled_scalar).
std::vector<DView2> blend(double alpha, const std::vector<DView2>& a, double beta,
                          const std::vector<DView2>& b) {
    std::vector<DView2> result(a.size());
    for (size_t e = 0; e < a.size(); ++e) {
        result[e] = DView2("pi_tmp", a[e].extent(0), a[e].extent(1));
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(a[e].extent(1)); ++j) {
                result[e](i, j) = alpha * a[e](i, j) + beta * b[e](i, j);
            }
        }
    }
    return result;
}

std::vector<double> scale_dt(double alpha, const std::vector<double>& dt) {
    std::vector<double> result(dt.size());
    for (size_t e = 0; e < dt.size(); ++e) {
        result[e] = alpha * dt[e];
    }
    return result;
}

std::vector<DView2> apply_admissibility_step(
    const std::vector<DView2>& base, const std::vector<DView2>& candidate,
    const std::function<double(const std::vector<DView2>&, const std::vector<DView2>&)>&
        max_physical_step) {
    if (!max_physical_step) {
        return candidate;
    }

    std::vector<DView2> delta(candidate.size());
    for (size_t e = 0; e < candidate.size(); ++e) {
        delta[e] = DView2("point_implicit_delta", candidate[e].extent(0), candidate[e].extent(1));
        for (int i = 0; i < static_cast<int>(candidate[e].extent(0)); ++i) {
            for (int v = 0; v < static_cast<int>(candidate[e].extent(1)); ++v) {
                delta[e](i, v) = candidate[e](i, v) - base[e](i, v);
            }
        }
    }

    const double alpha = max_physical_step(base, delta);
    if (!is_finite_strict(alpha) || alpha < 0.0) {
        throw std::runtime_error("Point-implicit admissibility hook returned an invalid step");
    }
    const double bounded_alpha = std::min(alpha, 1.0);
    std::vector<DView2> result(candidate.size());
    for (size_t e = 0; e < candidate.size(); ++e) {
        result[e] = DView2("point_implicit_admissible_stage", candidate[e].extent(0),
                           candidate[e].extent(1));
        for (int i = 0; i < static_cast<int>(candidate[e].extent(0)); ++i) {
            for (int v = 0; v < static_cast<int>(candidate[e].extent(1)); ++v) {
                result[e](i, v) = base[e](i, v) + bounded_alpha * delta[e](i, v);
            }
        }
    }
    return result;
}

}  // namespace

std::vector<DView2> PointImplicitTimeIntegrator::step(const std::vector<DView2>& u_n,
                                                      const std::vector<double>& dt,
                                                      const ResidualContext& ctx) const {
    const auto& rhs_func = ctx.rhs_func;
    const auto& limiter_func = ctx.limiter_func;
    const auto& jac_func = ctx.source_jacobian_diag_func;
    const auto& max_physical_step = ctx.max_physical_step;
    auto apply_post_stage = [&](const std::vector<DView2>& base,
                                const std::vector<DView2>& candidate) {
        auto admissible = apply_admissibility_step(base, candidate, max_physical_step);
        return limiter_func ? limiter_func(admissible) : admissible;
    };
    auto jacobian_at = [&](const std::vector<DView2>& u) -> std::vector<DynVec> {
        return jac_func ? jac_func(u) : std::vector<DynVec>{};
    };

    // Stage 1: u^(1) = u^n + dt*L(u^n), corrected in place at THIS stage's own dt. ctx.rhs_at_u_n
    // is mandatory (see ResidualContext's doc comment): the caller always supplies rhs_func(u_n)
    // already computed, so stage 1 never redundantly re-assembles it.
    std::vector<DynVec> J1 = jacobian_at(u_n);
    std::vector<DView2> u1 = apply_post_stage(u_n, corrected_sub_step(u_n, dt, ctx.rhs_at_u_n, J1));

    // Stage 2: u^(2) = 3/4*u^n + 1/4*u^(1) + 1/4*dt*L(u^(1)), corrected at stage dt/4.
    std::vector<DView2> R2 = rhs_func(u1);
    std::vector<DynVec> J2 = jacobian_at(u1);
    std::vector<double> dt_quarter = scale_dt(0.25, dt);
    std::vector<DView2> u_blend2 = blend(0.75, u_n, 0.25, u1);
    std::vector<DView2> u2 =
        apply_post_stage(u_blend2, corrected_sub_step(u_blend2, dt_quarter, R2, J2));

    // Stage 3: u^(n+1) = 1/3*u^n + 2/3*u^(2) + 2/3*dt*L(u^(2)), corrected at stage 2/3*dt.
    std::vector<DView2> R3 = rhs_func(u2);
    std::vector<DynVec> J3 = jacobian_at(u2);
    std::vector<double> dt_two_thirds = scale_dt(2.0 / 3.0, dt);
    std::vector<DView2> u_blend3 = blend(1.0 / 3.0, u_n, 2.0 / 3.0, u2);
    std::vector<DView2> u_np1 =
        apply_post_stage(u_blend3, corrected_sub_step(u_blend3, dt_two_thirds, R3, J3));

    return u_np1;
}

}  // namespace dgfem
