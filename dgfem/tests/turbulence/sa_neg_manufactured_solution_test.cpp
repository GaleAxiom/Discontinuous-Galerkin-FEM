/**
 * @file sa_neg_manufactured_solution_test.cpp
 * @brief SA-neg MMS: the AD forcing (templated closure) against the PRODUCTION SANegModel with
 *        finite-difference gradients, and the assembled forcing balancing the residual of the
 *        projected exact solution (with an imbalance that shrinks under refinement).
 */

#include <cmath>
#include <dgfem/diagnostics/sa_neg_manufactured_solution.hpp>
#include <dgfem/turbulence/sa_neg_model.hpp>

#include <algorithm>
#include <array>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

/** 4th-order central difference of a scalar function along direction dir. */
template <class F>
double fd4(const F& f, const Vec2& x, int dir, double h) {
    const auto at = [&](double s) {
        Vec2 y = x;
        y[dir] += s;
        return f(y);
    };
    return (-at(2.0 * h) + 8.0 * at(h) - 8.0 * at(-h) + at(-2.0 * h)) / (12.0 * h);
}

/** Production SA-neg evaluation at x from the exact primitive fields (FD gradients). */
SANegPointOutput production_closure(const SANegManufacturedSolution& sol, const Vec2& x) {
    constexpr double h = 1.0e-3;
    const auto q = sol.primitive(x);
    const auto field = [&sol](int c) {
        return [&sol, c](const Vec2& y) { return sol.primitive(y)[c]; };
    };
    SANegPointInput in{};
    in.rho = q[0];
    in.nu_tilde = q[4];
    in.mu = sol.parameters().molecular_viscosity;
    in.vorticity = std::abs(fd4(field(2), x, 0, h) - fd4(field(1), x, 1, h));
    in.wall_distance = sol.wall_distance(x);
    in.grad_nu_tilde = {fd4(field(4), x, 0, h), fd4(field(4), x, 1, h)};
    in.grad_rho = {fd4(field(0), x, 0, h), fd4(field(0), x, 1, h)};
    return sol.model().evaluate(in);
}

std::vector<Vec2> sample_points() {
    std::vector<Vec2> points;
    for (int i = 0; i < 7; ++i) {
        for (int j = 0; j < 7; ++j) {
            points.push_back(Vec2{0.07 + 0.141 * i, 0.05 + 0.147 * j});
        }
    }
    return points;
}

void check_family(SANegManufacturedFamily family, bool include_ft2) {
    SANegManufacturedParameters prm;
    prm.family = family;
    prm.include_ft2 = include_ft2;
    const SANegManufacturedSolution sol(prm);
    int n_negative = 0;
    int n_positive = 0;
    for (const Vec2& x : sample_points()) {
        SCOPED_TRACE(::testing::Message() << "x=(" << x[0] << "," << x[1] << ")");
        const auto terms = sol.terms(x);
        for (double f : terms.forcing) {
            ASSERT_TRUE(std::isfinite(f));
        }
        const double nt = sol.primitive(x)[4];
        if (std::abs(nt) < 0.05 * prm.nu_tilde0) {
            continue;  // the FD stencil would straddle the branch switch
        }
        (nt < 0.0 ? n_negative : n_positive) += 1;

        // Model source and mu_t: templated closure == production SANegModel::evaluate.
        const SANegPointOutput ref = production_closure(sol, x);
        const double scale = std::max(
            {std::abs(ref.production), std::abs(ref.destruction), std::abs(ref.source), 1.0e-12});
        EXPECT_NEAR(terms.model_source[4], ref.source, 1.0e-7 * scale);
        EXPECT_NEAR(terms.mu_t, ref.mu_t, 1.0e-12 + 1.0e-10 * std::abs(ref.mu_t));

        // nu~ flux divergence: FD of rho u nu~ - D_prod grad nu~ (D_prod from the production
        // model).
        const auto flux = [&sol](int dir) {
            return [&sol, dir](const Vec2& y) {
                const auto q = sol.primitive(y);
                const SANegPointOutput out = production_closure(sol, y);
                const auto nt_of = [&sol](const Vec2& z) { return sol.primitive(z)[4]; };
                return q[0] * q[1 + dir] * q[4] -
                       out.diffusion_coefficient * fd4(nt_of, y, dir, 1.0e-3);
            };
        };
        const double div_fd = fd4(flux(0), x, 0, 2.0e-3) + fd4(flux(1), x, 1, 2.0e-3);
        EXPECT_NEAR(terms.flux_divergence[4], div_fd, 1.0e-6 * std::max(std::abs(div_fd), 1.0e-6));
    }
    EXPECT_GT(n_positive, 0);
    if (family == SANegManufacturedFamily::CROSSING) {
        EXPECT_GT(n_negative, 0) << "crossing family must reach the negative branch";
    } else {
        EXPECT_EQ(n_negative, 0);
    }
}

}  // namespace

TEST(SANegManufacturedSolution, PositiveFamilyMatchesProductionClosure) {
    check_family(SANegManufacturedFamily::POSITIVE, false);
}

TEST(SANegManufacturedSolution, CrossingFamilyMatchesProductionClosure) {
    check_family(SANegManufacturedFamily::CROSSING, false);
    check_family(SANegManufacturedFamily::CROSSING, true);
}

TEST(SANegManufacturedSolution, ForcingBalancesProjectedResidual) {
    for (auto family : {SANegManufacturedFamily::POSITIVE, SANegManufacturedFamily::CROSSING}) {
        SCOPED_TRACE(to_string(family));
        SANegManufacturedParameters prm;
        prm.family = family;
        constexpr int order = 2;
        const auto unforced = sa_neg_manufactured_projected_residual(prm, 4, order, 0.0);
        const auto coarse = sa_neg_manufactured_projected_residual(prm, 4, order, 1.0);
        const auto fine = sa_neg_manufactured_projected_residual(prm, 8, order, 1.0);
        for (int v = 0; v < SANegStateLayout::N_VARIABLES; ++v) {
            SCOPED_TRACE(v);
            ASSERT_TRUE(std::isfinite(coarse[v]) && std::isfinite(fine[v]));
            // The forcing removes most of the residual of the exact solution...
            EXPECT_LT(coarse[v], 0.3 * unforced[v]);
            // ...and the remaining truncation imbalance decreases with h.
            EXPECT_LT(fine[v], 0.7 * coarse[v]);
        }
    }
}
