#include <cmath>
#include <dgfem/turbulence/sa_neg_model.hpp>

#include <algorithm>
#include <array>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

// Independent restatement of the TMR "SA" formulas (positive branch, noft2) used as reference.
struct RefPositive {
    double S_tilde;
    double r;
    double fw;
    double P;  // kinematic
    double D;  // kinematic
    bool modified_branch;
};

RefPositive reference_positive(double rho, double nt, double mu, double omega, double d) {
    const double cb1 = 0.1355, sigma = 2.0 / 3.0, cb2 = 0.622, kappa = 0.41, cw2 = 0.3, cw3 = 2.0,
                 cv1 = 7.1, cv2 = 0.7, cv3 = 0.9;
    const double cw1 = cb1 / (kappa * kappa) + (1.0 + cb2) / sigma;
    const double chi = nt / (mu / rho);
    const double fv1 = std::pow(chi, 3) / (std::pow(chi, 3) + std::pow(cv1, 3));
    const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
    const double S_bar = nt * fv2 / (kappa * kappa * d * d);
    RefPositive ref{};
    ref.modified_branch = S_bar < -cv2 * omega;
    ref.S_tilde = ref.modified_branch ? omega + omega * (cv2 * cv2 * omega + cv3 * S_bar) /
                                                    ((cv3 - 2.0 * cv2) * omega - S_bar)
                                      : omega + S_bar;
    ref.r = std::min(nt / (ref.S_tilde * kappa * kappa * d * d), 10.0);
    const double g = ref.r + cw2 * (std::pow(ref.r, 6) - ref.r);
    ref.fw =
        g * std::pow((1.0 + std::pow(cw3, 6)) / (std::pow(g, 6) + std::pow(cw3, 6)), 1.0 / 6.0);
    ref.P = cb1 * ref.S_tilde * nt;
    ref.D = cw1 * ref.fw * (nt / d) * (nt / d);
    return ref;
}

SANegPointInput make_input(double rho, double nt, double mu, double omega, double d) {
    return SANegPointInput{rho, nt, mu, omega, d, {0.0, 0.0}, {0.0, 0.0}};
}

}  // namespace

TEST(SANegModel, Cw1MatchesDefinition) {
    const SANegConstants c;
    EXPECT_NEAR(c.cw1(), 0.1355 / (0.41 * 0.41) + 1.622 / (2.0 / 3.0), 1e-14);
}

TEST(SANegModel, Fv1IsHalfAtChiEqualCv1) {
    const double rho = 1.2, mu = 1.8e-5;
    const double nu = mu / rho;
    const double nt = 7.1 * nu;
    const double mu_t = sa_neg_eddy_viscosity(rho, nt, mu);
    EXPECT_NEAR(mu_t / (rho * nt), 0.5, 1e-14);
    const SANegModel model;
    const auto out = model.evaluate(make_input(rho, nt, mu, 10.0, 0.01));
    EXPECT_NEAR(out.chi, 7.1, 1e-12);
    EXPECT_NEAR(out.mu_t, 0.5 * rho * nt, 1e-14 * rho * nt);
}

TEST(SANegModel, EddyViscosityZeroForNegativeNuTilde) {
    EXPECT_EQ(sa_neg_eddy_viscosity(1.0, -1e-4, 1e-5), 0.0);
    EXPECT_EQ(sa_neg_eddy_viscosity(1.0, 0.0, 1e-5), 0.0);
    const SANegModel model;
    EXPECT_EQ(model.evaluate(make_input(1.0, -1e-4, 1e-5, 10.0, 0.01)).mu_t, 0.0);
}

TEST(SANegModel, DiffusionCoefficientContinuousAcrossZero) {
    const SANegModel model;
    const double rho = 1.1, mu = 2e-5, sigma = 2.0 / 3.0;
    const double ref = mu / sigma;
    const auto at0 = model.evaluate(make_input(rho, 0.0, mu, 10.0, 0.01));
    EXPECT_NEAR(at0.diffusion_coefficient, ref, 1e-15);
    const double eps = 1e-12;
    const auto plus = model.evaluate(make_input(rho, eps, mu, 10.0, 0.01));
    const auto minus = model.evaluate(make_input(rho, -eps, mu, 10.0, 0.01));
    EXPECT_NEAR(plus.diffusion_coefficient, ref, 1e-9 * ref);
    EXPECT_NEAR(minus.diffusion_coefficient, ref, 1e-9 * ref);
    // fn -> 1 as chi -> 0-: the negative-side slope matches the positive side (fn = 1).
    EXPECT_NEAR((plus.diffusion_coefficient - ref) / eps, rho / sigma, 1e-6 * rho / sigma);
    EXPECT_NEAR((ref - minus.diffusion_coefficient) / eps, rho / sigma, 1e-6 * rho / sigma);
}

TEST(SANegModel, NegativeBranchSourceMatchesHandFormula) {
    const double cb1 = 0.1355, sigma = 2.0 / 3.0, cb2 = 0.622, kappa = 0.41, ct3 = 1.2, cn1 = 16.0;
    const double cw1 = cb1 / (kappa * kappa) + (1.0 + cb2) / sigma;
    const double rho = 1.1, mu = 2e-5, nt = -3e-5, omega = 50.0, d = 0.02;
    const std::array<double, 2> gn{0.3, -0.7};
    const std::array<double, 2> gr{-2.0, 0.5};
    const double nu = mu / rho;
    const double chi = nt / nu;
    const double fn = (cn1 + chi * chi * chi) / (cn1 - chi * chi * chi);
    const double P = cb1 * (1.0 - ct3) * omega * nt;
    const double D = -cw1 * (nt / d) * (nt / d);
    const double expected = rho * (P - D) + rho * cb2 / sigma * (gn[0] * gn[0] + gn[1] * gn[1]) -
                            (nu + nt * fn) / sigma * (gr[0] * gn[0] + gr[1] * gn[1]);

    const SANegModel model;
    const auto out = model.evaluate(SANegPointInput{rho, nt, mu, omega, d, gn, gr});
    EXPECT_NEAR(out.production, rho * P, 1e-12 * std::abs(rho * P));
    EXPECT_NEAR(out.destruction, rho * D, 1e-12 * std::abs(rho * D));
    EXPECT_NEAR(out.source, expected, 1e-12 * std::abs(expected));
    EXPECT_NEAR(out.diffusion_coefficient, (mu + rho * nt * fn) / sigma, 1e-15);
    EXPECT_EQ(out.mu_t, 0.0);
}

TEST(SANegModel, PositiveBranchNormalSTilde) {
    const double rho = 1.2, mu = 1.8e-5, nt = 5.0 * mu / rho, omega = 1000.0, d = 1e-3;
    const auto ref = reference_positive(rho, nt, mu, omega, d);
    ASSERT_FALSE(ref.modified_branch);
    ASSERT_LT(ref.r, 10.0);
    const SANegModel model;
    const auto out = model.evaluate(make_input(rho, nt, mu, omega, d));
    EXPECT_NEAR(out.production, rho * ref.P, 1e-12 * std::abs(rho * ref.P));
    EXPECT_NEAR(out.destruction, rho * ref.D, 1e-12 * std::abs(rho * ref.D));
    EXPECT_NEAR(out.source, rho * (ref.P - ref.D), 1e-12 * std::abs(rho * ref.P));
}

TEST(SANegModel, PositiveBranchModifiedSTilde) {
    const double rho = 1.2, mu = 1.8e-5, nt = 5.0 * mu / rho, omega = 100.0, d = 1e-3;
    const auto ref = reference_positive(rho, nt, mu, omega, d);
    ASSERT_TRUE(ref.modified_branch);
    ASSERT_GT(ref.S_tilde, 0.0);
    const SANegModel model;
    const auto out = model.evaluate(make_input(rho, nt, mu, omega, d));
    EXPECT_NEAR(out.production, rho * ref.P, 1e-12 * std::abs(rho * ref.P));
    EXPECT_NEAR(out.destruction, rho * ref.D, 1e-12 * std::abs(rho * ref.D));
}

TEST(SANegModel, RIsClippedAtTen) {
    const double rho = 1.0, mu = 1e-5, nt = 1e-3, omega = 0.1, d = 0.01;
    const double kappa = 0.41;
    const double chi = nt * rho / mu;
    const double fv1 = std::pow(chi, 3) / (std::pow(chi, 3) + std::pow(7.1, 3));
    const double fv2 = 1.0 - chi / (1.0 + chi * fv1);
    const double S_tilde = omega + nt * fv2 / (kappa * kappa * d * d);
    ASSERT_GT(nt / (S_tilde * kappa * kappa * d * d), 10.0);  // unclipped r exceeds the clip
    const double r = 10.0;
    const double g = r + 0.3 * (std::pow(r, 6) - r);
    const double fw = g * std::pow(65.0 / (std::pow(g, 6) + 64.0), 1.0 / 6.0);
    const SANegConstants c;
    const double expected_D = rho * c.cw1() * fw * (nt / d) * (nt / d);
    const SANegModel model;
    const auto out = model.evaluate(make_input(rho, nt, mu, omega, d));
    EXPECT_NEAR(out.destruction, expected_D, 1e-12 * expected_D);
    // A further increase of nu~/(S~ d^2) leaves fw unchanged (saturated at r = 10).
    const auto out2 = model.evaluate(make_input(rho, nt, mu, 0.5 * omega, d));
    EXPECT_NEAR(out2.destruction, expected_D, 1e-12 * expected_D);
}

TEST(SANegModel, FiniteAtZeroWallDistanceAndZeroNuTilde) {
    const SANegModel model;
    const SANegModel model_ft2(SANegConstants{}, true);
    const std::array<double, 2> gn{1.0, 2.0};
    const std::array<double, 2> gr{0.5, -0.5};
    for (const auto* m : {&model, &model_ft2}) {
        for (double nt : {0.0, 1e-4, -1e-4}) {
            for (double d : {0.0, 1e-3}) {
                const auto out = m->evaluate(SANegPointInput{1.0, nt, 1e-5, 100.0, d, gn, gr});
                EXPECT_TRUE(std::isfinite(out.source)) << nt << " " << d;
                EXPECT_TRUE(std::isfinite(out.production));
                EXPECT_TRUE(std::isfinite(out.destruction));
                EXPECT_TRUE(std::isfinite(out.diffusion_coefficient));
                EXPECT_TRUE(std::isfinite(out.mu_t));
            }
        }
        // nu~ = 0, zero vorticity, zero distance: P = D = 0 exactly.
        const auto z = m->evaluate(SANegPointInput{1.0, 0.0, 1e-5, 0.0, 0.0, gn, gr});
        EXPECT_EQ(z.production, 0.0);
        EXPECT_EQ(z.destruction, 0.0);
    }
}

TEST(SANegModel, Ft2ReducesProductionWhenEnabled) {
    const double rho = 1.0, mu = 1e-5, nt = 2e-5, omega = 100.0, d = 1e-3;
    const SANegModel off;
    const SANegModel on(SANegConstants{}, true);
    const double chi = nt * rho / mu;
    const double ft2 = 1.2 * std::exp(-0.5 * chi * chi);
    const auto a = off.evaluate(make_input(rho, nt, mu, omega, d));
    const auto b = on.evaluate(make_input(rho, nt, mu, omega, d));
    EXPECT_NEAR(b.production, (1.0 - ft2) * a.production, 1e-12 * std::abs(a.production));
}
