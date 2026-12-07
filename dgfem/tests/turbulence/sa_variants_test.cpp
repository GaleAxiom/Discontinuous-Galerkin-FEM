/**
 * @file sa_variants_test.cpp
 * @brief SA-comp and SA-QCR2000 variants of the SA-neg model (NASA TMR spalart.html,
 *        sections "SA-comp" and "SA-QCR2000").
 */

#include <cmath>
#include <dgfem/turbulence/sa_neg_model.hpp>

#include <array>
#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

SANegPointInput base_input(double vel_grad_sq, double a2) {
    SANegPointInput in{1.2, 3.0e-4, 1.8e-5, 250.0, 0.01, {0.1, -0.2}, {0.05, 0.3}};
    in.velocity_gradient_sq = vel_grad_sq;
    in.sound_speed_sq = a2;
    return in;
}

SANegModel comp_model() {
    SANegVariants v;
    v.compressibility_correction = true;
    return SANegModel(SANegConstants{}, false, v);
}

using Mat2 = std::array<std::array<double, 2>, 2>;

// Generic index-loop reference: tau_ij - ccr1 (O_ik tau_jk + O_jk tau_ik),
// O_ik = 2 W_ik / sqrt(du_m/dx_n du_m/dx_n), W_ik = (du_i/dx_k - du_k/dx_i)/2.
Mat2 reference_qcr(const Mat2& tau, const Mat2& grad, double ccr1) {
    double norm2 = 0.0;
    for (int m = 0; m < 2; ++m) {
        for (int n = 0; n < 2; ++n) {
            norm2 += grad[m][n] * grad[m][n];
        }
    }
    Mat2 O{};
    for (int i = 0; i < 2; ++i) {
        for (int k = 0; k < 2; ++k) {
            O[i][k] = norm2 > 0.0 ? (grad[i][k] - grad[k][i]) / std::sqrt(norm2) : 0.0;
        }
    }
    Mat2 out{};
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            double c = 0.0;
            for (int k = 0; k < 2; ++k) {
                c += O[i][k] * tau[j][k] + O[j][k] * tau[i][k];
            }
            out[i][j] = tau[i][j] - ccr1 * c;
        }
    }
    return out;
}

Mat2 boussinesq(const Mat2& g, double mu_t) {
    const double div = g[0][0] + g[1][1];
    return Mat2{{{2.0 * mu_t * g[0][0] - 2.0 / 3.0 * mu_t * div, mu_t * (g[0][1] + g[1][0])},
                 {mu_t * (g[0][1] + g[1][0]), 2.0 * mu_t * g[1][1] - 2.0 / 3.0 * mu_t * div}}};
}

}  // namespace

TEST(SAVariants, DefaultsAreOff) {
    const SANegModel model;
    EXPECT_FALSE(model.variants().compressibility_correction);
    EXPECT_FALSE(model.variants().qcr2000);
    EXPECT_DOUBLE_EQ(model.constants().c5, 3.5);
    EXPECT_DOUBLE_EQ(model.constants().ccr1, 0.3);
    // Off: velocity-gradient / sound-speed inputs are ignored (bit-identical output).
    const auto a = model.evaluate(base_input(0.0, 0.0));
    const auto b = model.evaluate(base_input(1.0e6, 1.0));
    EXPECT_EQ(a.source, b.source);
    EXPECT_EQ(a.destruction, b.destruction);
    EXPECT_EQ(b.compressibility_destruction, 0.0);
}

TEST(SAVariants, CompZeroForUniformFlow) {
    const auto off = SANegModel{}.evaluate(base_input(0.0, 340.0 * 340.0));
    const auto on = comp_model().evaluate(base_input(0.0, 340.0 * 340.0));
    EXPECT_EQ(on.compressibility_destruction, 0.0);
    EXPECT_DOUBLE_EQ(on.source, off.source);
    EXPECT_DOUBLE_EQ(on.destruction, off.destruction);
}

TEST(SAVariants, CompMatchesHandFormula) {
    const double grad_sq = 4.0e4, a2 = 300.0 * 300.0;
    const auto in = base_input(grad_sq, a2);
    const auto off = SANegModel{}.evaluate(in);
    const auto on = comp_model().evaluate(in);
    const double expected = 3.5 * in.rho * in.nu_tilde * in.nu_tilde * grad_sq / a2;
    EXPECT_NEAR(on.compressibility_destruction, expected, 1e-14 * std::abs(expected));
    EXPECT_NEAR(off.source - on.source, expected, 1e-12 * std::abs(off.source) + 1e-20);
    EXPECT_NEAR(on.destruction - off.destruction, expected,
                1e-12 * std::abs(off.destruction) + 1e-20);
    EXPECT_DOUBLE_EQ(on.production, off.production);
    EXPECT_DOUBLE_EQ(on.mu_t, off.mu_t);
}

TEST(SAVariants, CompRequiresPositiveSoundSpeed) {
    EXPECT_THROW((void)comp_model().evaluate(base_input(1.0, 0.0)), std::invalid_argument);
}

TEST(SAVariants, QcrZeroRotationLeavesStressUnchanged) {
    // Pure strain (symmetric gradient): W = 0 -> O = 0.
    const std::array<double, 2> gu{2.0, 0.7}, gv{0.7, -1.0};
    const double o = sa_qcr2000_rotation(gu, gv);
    EXPECT_EQ(o, 0.0);
    const SAStress2 tau{1.3, -0.4, 2.1};
    const SAStress2 q = sa_qcr2000_correct(tau, o, 0.3);
    EXPECT_EQ(q.xx, tau.xx);
    EXPECT_EQ(q.xy, tau.xy);
    EXPECT_EQ(q.yy, tau.yy);
    // Zero gradient guard.
    EXPECT_EQ(sa_qcr2000_rotation({0.0, 0.0}, {0.0, 0.0}), 0.0);
}

TEST(SAVariants, QcrSimpleShearByHand) {
    // u = (gamma y, 0): grad u = [[0, gamma], [0, 0]], |grad u| = gamma, W_xy = gamma/2,
    // O_xy = 1, O_yx = -1. Boussinesq: tau_xy = mu_t gamma, tau_xx = tau_yy = 0.
    // QCR: xx = -2 ccr1 mu_t gamma, yy = +2 ccr1 mu_t gamma, xy = mu_t gamma.
    const double gamma = 50.0, mu_t = 2.0e-3, ccr1 = 0.3;
    const double o = sa_qcr2000_rotation({0.0, gamma}, {0.0, 0.0});
    EXPECT_DOUBLE_EQ(o, 1.0);
    const SAStress2 q = sa_qcr2000_correct(SAStress2{0.0, mu_t * gamma, 0.0}, o, ccr1);
    EXPECT_DOUBLE_EQ(q.xx, -2.0 * ccr1 * mu_t * gamma);
    EXPECT_DOUBLE_EQ(q.yy, 2.0 * ccr1 * mu_t * gamma);
    EXPECT_DOUBLE_EQ(q.xy, mu_t * gamma);
}

TEST(SAVariants, QcrMatchesIndexReferenceGeneralGradient) {
    const Mat2 g{{{0.3, 1.7}, {-0.9, -0.5}}};
    const double mu_t = 1.5e-3, ccr1 = 0.3;
    const Mat2 tau = boussinesq(g, mu_t);
    const Mat2 ref = reference_qcr(tau, g, ccr1);
    const double o = sa_qcr2000_rotation(g[0], g[1]);
    const SAStress2 q = sa_qcr2000_correct(SAStress2{tau[0][0], tau[0][1], tau[1][1]}, o, ccr1);
    EXPECT_NEAR(q.xx, ref[0][0], 1e-15);
    EXPECT_NEAR(q.xy, ref[0][1], 1e-15);
    EXPECT_NEAR(q.xy, ref[1][0], 1e-15);
    EXPECT_NEAR(q.yy, ref[1][1], 1e-15);
}

TEST(SAVariants, QcrLinearInPassedGradientWithFrozenRotation) {
    // O frozen from the point gradient; tau built from a different (e.g. jump) gradient g.
    const double o = sa_qcr2000_rotation({0.2, 3.0}, {-0.4, 0.1});
    const double mu_t = 7.0e-4, ccr1 = 0.3;
    const Mat2 g{{{0.6, -1.1}, {2.3, 0.4}}};
    for (const double alpha : {-2.5, 0.0, 0.37, 4.0}) {
        Mat2 ag = g;
        for (auto& row : ag) {
            for (auto& v : row) {
                v *= alpha;
            }
        }
        const Mat2 t1 = boussinesq(g, mu_t);
        const Mat2 t2 = boussinesq(ag, mu_t);
        const SAStress2 q1 = sa_qcr2000_correct(SAStress2{t1[0][0], t1[0][1], t1[1][1]}, o, ccr1);
        const SAStress2 q2 = sa_qcr2000_correct(SAStress2{t2[0][0], t2[0][1], t2[1][1]}, o, ccr1);
        EXPECT_NEAR(q2.xx, alpha * q1.xx, 1e-15);
        EXPECT_NEAR(q2.xy, alpha * q1.xy, 1e-15);
        EXPECT_NEAR(q2.yy, alpha * q1.yy, 1e-15);
    }
}
