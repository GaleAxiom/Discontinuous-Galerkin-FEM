/**
 * @file sst_manufactured_source_check_test.cpp
 * @brief W7b item 1: the manufactured strong form (SSTManufacturedSolution::terms, nested
 *        forward-mode AD of a templated closure) against an INDEPENDENT finite-difference
 *        evaluation of the same strong form built from the production pieces.
 *
 * The independent evaluation at a point x uses only the exact conserved state
 * SSTManufacturedSolution::conserved (and the primitive p, rho for the temperature):
 *   - conserved gradients by 4th-order central differences;
 *   - inviscid flux: EulerWeakFormulation::get_fluxes (production);
 *   - laminar viscous flux and Fourier heat flux: NavierStokesWeakFormulation::viscous_flux
 *     (production; it builds T = p/(rho R) internally with its own gas constant);
 *   - mu_t, sigma_k/omega blending, sources: SSTFrozenMeanModel::evaluate / evaluate_log_omega
 *     (production closure, the same inputs SSTCoupledResidualOperator::evaluate_point passes);
 *   - turbulent stress mu_t (2S - 2/3 div I) and heat flux -mu_t gamma/(Pr_t (gamma-1)) grad T with
 *     T = p/rho taken from the MMS primitive fields and differentiated by FD (the MMS temperature
 *     convention, checked against the production gas constant separately);
 *   - flux divergence and dU/dt by a second 4th-order FD.
 * FD truncation with h = 2e-3 is ~h^4 f^(5) ~ 1e-10 relative and round-off ~eps/h^2 ~ 3e-11, so the
 * relative tolerance 1e-7 is ~1000x above the FD error while every checked term (see
 * expect_every_term_is_detectable) is required to be >= 1e3 x the tolerance: deleting any one of
 * them is detected.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/diagnostics/sst_manufactured_solution.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

#include <algorithm>
#include <array>
#include <functional>
#include <random>
#include <string>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

constexpr int kVars = 6;
using Arr6 = std::array<double, kVars>;

/** 4th-order central difference of a vector-valued function of one scalar. */
template <class F>
auto fd4(const F& f, double h) {
    const auto fp2 = f(2.0 * h);
    const auto fp1 = f(h);
    const auto fm1 = f(-h);
    const auto fm2 = f(-2.0 * h);
    auto out = fp1;
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = (-fp2[i] + 8.0 * fp1[i] - 8.0 * fm1[i] + fm2[i]) / (12.0 * h);
    }
    return out;
}

struct PointEvaluation {
    Arr6 Hx{};  ///< F_inv - F_visc (x)
    Arr6 Hy{};
    Arr6 model_source{};
    // Individual term magnitudes for the sensitivity check.
    double production_k = 0.0;
    double destruction_k = 0.0;
    double production_5 = 0.0;
    double destruction_5 = 0.0;
    double cross_diffusion_5 = 0.0;
    double gradient_5 = 0.0;  ///< Gamma_omega |grad log omega|^2 (log path)
    double mu_t = 0.0;
    double F1 = 0.0;
    // Turbulent-only energy heat flux (x, y), for its divergence magnitude.
    std::array<double, 2> turbulent_heat_flux{};
    std::array<double, 2> laminar_heat_flux{};
};

class IndependentStrongForm {
public:
    IndependentStrongForm(const SSTManufacturedSolution& solution, double t, double h)
        : sol_(solution), prm_(solution.parameters()), t_(t), h_(h),
          laminar_(prm_.gamma, prm_.molecular_viscosity, prm_.prandtl, 5.0) {}

    [[nodiscard]] Arr6 conserved(const Vec2& x) const { return sol_.conserved(x, t_); }

    /** MMS temperature T = p / rho (R = 1) of the primitive fields. */
    [[nodiscard]] std::array<double, 1> temperature(const Vec2& x) const {
        const auto q = sol_.primitive(x, t_);
        return {q[3] / q[0]};
    }

    template <class F>
    [[nodiscard]] auto gradient(const F& f, const Vec2& x) const {
        const auto dx = fd4([&](double s) { return f(Vec2{x[0] + s, x[1]}); }, h_);
        const auto dy = fd4([&](double s) { return f(Vec2{x[0], x[1] + s}); }, h_);
        return std::make_pair(dx, dy);
    }

    [[nodiscard]] PointEvaluation evaluate(const Vec2& x) const {
        const Arr6 U = conserved(x);
        // Not a structured binding: Apple clang with -fopenmp cannot capture those in lambdas.
        const auto gradU = gradient([&](const Vec2& y) { return conserved(y); }, x);
        const auto& Ux = gradU.first;
        const auto& Uy = gradU.second;
        const auto [Tx, Ty] = gradient([&](const Vec2& y) { return temperature(y); }, x);

        const double rho = U[0];
        const double u = U[1] / rho;
        const double v = U[2] / rho;
        const double k = U[4] / rho;
        const double phi5 = U[5] / rho;
        const auto grad_primitive = [&](int column, double value) {
            return Vec2{(Ux[column] - value * Ux[0]) / rho, (Uy[column] - value * Uy[0]) / rho};
        };
        const Vec2 gu = grad_primitive(1, u);
        const Vec2 gv = grad_primitive(2, v);
        const Vec2 gk = grad_primitive(4, k);
        const Vec2 g5 = grad_primitive(5, phi5);
        const double d = sol_.wall_distance(x);

        PointEvaluation out;
        double Gamma_k = 0.0;
        double Gamma_w = 0.0;
        SSTFrozenMeanModel model;
        const double vorticity = std::abs(gv[0] - gu[1]);
        if (prm_.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA) {
            SSTLogOmegaState s;
            s.density = rho;
            s.turbulent_kinetic_energy = k;
            s.log_omega = phi5;
            s.omega_ref = prm_.omega_ref;
            s.molecular_viscosity = prm_.molecular_viscosity;
            s.wall_distance = d;
            s.strain_xx = gu[0];
            s.strain_yy = gv[1];
            s.strain_xy = 0.5 * (gu[1] + gv[0]);
            s.vorticity = vorticity;
            s.grad_turbulent_kinetic_energy = gk;
            s.grad_log_omega = g5;
            const auto e = model.evaluate_log_omega(s);
            EXPECT_FALSE(e.realizability_clipped) << "realizability limiter active at the MMS";
            const auto& c = e.closure;
            out.mu_t = c.coefficients.turbulent_viscosity;
            out.F1 = c.coefficients.F1;
            Gamma_k = c.coefficients.diffusion_k;
            Gamma_w = c.coefficients.diffusion_omega;
            out.model_source[4] = c.sources.source_k();
            out.model_source[5] = e.sources.total();
            out.production_k = c.sources.production_k;
            out.destruction_k = c.sources.destruction_k;
            out.production_5 = e.sources.production;
            out.destruction_5 = e.sources.destruction;
            out.cross_diffusion_5 = e.sources.cross_diffusion;
            out.gradient_5 = e.sources.gradient;
            EXPECT_FALSE(c.production_limited);
        } else {
            SSTFrozenMeanState s;
            s.density = rho;
            s.turbulent_kinetic_energy = k;
            s.specific_dissipation_rate = phi5;
            s.molecular_viscosity = prm_.molecular_viscosity;
            s.wall_distance = d;
            // Same input as SSTCoupledResidualOperator::evaluate_point: sqrt(S_ij S_ij).
            s.strain_rate =
                std::sqrt(gu[0] * gu[0] + gv[1] * gv[1] + 0.5 * (gu[1] + gv[0]) * (gu[1] + gv[0]));
            s.vorticity = vorticity;
            s.velocity_divergence = gu[0] + gv[1];
            s.grad_turbulent_kinetic_energy = gk;
            s.grad_specific_dissipation_rate = g5;
            const auto c = model.evaluate(s);
            out.mu_t = c.coefficients.turbulent_viscosity;
            out.F1 = c.coefficients.F1;
            Gamma_k = c.coefficients.diffusion_k;
            Gamma_w = c.coefficients.diffusion_omega;
            out.model_source[4] = c.sources.source_k();
            out.model_source[5] = c.sources.source_omega();
            out.production_k = c.sources.production_k;
            out.destruction_k = c.sources.destruction_k;
            out.production_5 = c.sources.production_omega;
            out.destruction_5 = c.sources.destruction_omega;
            out.cross_diffusion_5 = c.sources.cross_diffusion_omega;
            EXPECT_FALSE(c.production_limited);
        }

        // Inviscid and laminar viscous fluxes from the production four-state formulation.
        const DynVec U4{U[0], U[1], U[2], U[3]};
        const auto [Fi, Gi] = laminar_.get_fluxes(U4);
        const GradUDyn grad4{Vec2{Ux[0], Uy[0]}, Vec2{Ux[1], Uy[1]}, Vec2{Ux[2], Uy[2]},
                             Vec2{Ux[3], Uy[3]}};
        const auto [Fv, Gv] = laminar_.viscous_flux(U4, grad4, true);
        const auto [Fv_nq, Gv_nq] = laminar_.viscous_flux(U4, grad4, false);
        out.laminar_heat_flux = {Fv_nq[3] - Fv[3], Gv_nq[3] - Gv[3]};  // q (Fourier)

        // Turbulent stress and heat flux (D2: no -2/3 rho k), mu_t from the production closure.
        const double mu_t = out.mu_t;
        const double div = gu[0] + gv[1];
        const double txx = mu_t * (2.0 * gu[0] - 2.0 / 3.0 * div);
        const double tyy = mu_t * (2.0 * gv[1] - 2.0 / 3.0 * div);
        const double txy = mu_t * (gu[1] + gv[0]);
        const double kt = mu_t * prm_.gamma / (prm_.turbulent_prandtl * (prm_.gamma - 1.0));
        const double qx = -kt * Tx[0];
        const double qy = -kt * Ty[0];
        out.turbulent_heat_flux = {qx, qy};

        for (int c = 0; c < 4; ++c) {
            out.Hx[c] = Fi[c] - Fv[c];
            out.Hy[c] = Gi[c] - Gv[c];
        }
        out.Hx[1] -= txx;
        out.Hx[2] -= txy;
        out.Hx[3] -= u * txx + v * txy - qx;
        out.Hy[1] -= txy;
        out.Hy[2] -= tyy;
        out.Hy[3] -= u * txy + v * tyy - qy;
        out.Hx[4] = U[1] * k - Gamma_k * gk[0];
        out.Hy[4] = U[2] * k - Gamma_k * gk[1];
        out.Hx[5] = U[1] * phi5 - Gamma_w * g5[0];
        out.Hy[5] = U[2] * phi5 - Gamma_w * g5[1];
        return out;
    }

    [[nodiscard]] Arr6 flux_divergence(const Vec2& x) const {
        const auto dHx = fd4([&](double s) { return evaluate(Vec2{x[0] + s, x[1]}).Hx; }, h_);
        const auto dHy = fd4([&](double s) { return evaluate(Vec2{x[0], x[1] + s}).Hy; }, h_);
        Arr6 out{};
        for (int c = 0; c < kVars; ++c) {
            out[c] = dHx[c] + dHy[c];
        }
        return out;
    }

    /** div of a two-component flux-like field returned by `pick`. */
    template <class Pick>
    [[nodiscard]] double divergence_of(const Vec2& x, const Pick& pick) const {
        const auto dx = fd4(
            [&](double s) {
                return std::array<double, 1>{pick(evaluate(Vec2{x[0] + s, x[1]}))[0]};
            },
            h_);
        const auto dy = fd4(
            [&](double s) {
                return std::array<double, 1>{pick(evaluate(Vec2{x[0], x[1] + s}))[1]};
            },
            h_);
        return dx[0] + dy[0];
    }

    [[nodiscard]] Arr6 time_derivative(const Vec2& x) const {
        return fd4([&](double s) { return sol_.conserved(x, t_ + s); }, h_);
    }

private:
    const SSTManufacturedSolution& sol_;
    SSTManufacturedParameters prm_;
    double t_;
    double h_;
    NavierStokesWeakFormulation laminar_;
};

struct CheckSummary {
    double max_rel_flux = 0.0;
    double max_rel_source = 0.0;
    double max_rel_time = 0.0;
    double max_rel_forcing = 0.0;
    double min_F1 = 1.0;
    double max_F1 = 0.0;
    double min_mut_ratio = 1e300;
    double max_mut_ratio = 0.0;
    // Smallest relative size (term / equation scale) seen for each individually checked term.
    double min_rel_production_k = 1e300;
    double min_rel_destruction_k = 1e300;
    double min_rel_production_5 = 1e300;
    double min_rel_destruction_5 = 1e300;
    double max_rel_cross_5 = 0.0;
    double max_rel_gradient_5 = 0.0;
    double max_rel_turbulent_heat_div = 0.0;
    double max_rel_laminar_heat_div = 0.0;
    int points = 0;
};

constexpr double kTolerance = 1.0e-7;
constexpr double kStep = 2.0e-3;

CheckSummary check_against_fd(const SSTManufacturedParameters& parameters, int n_points,
                              unsigned seed) {
    const SSTManufacturedSolution solution(parameters);
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> coordinate(0.03, 0.97);
    std::uniform_real_distribution<double> time(0.0, 0.8);
    CheckSummary summary;
    int attempts = 0;
    while (summary.points < n_points && attempts < 20 * n_points) {
        ++attempts;
        const Vec2 x{coordinate(rng), coordinate(rng)};
        const double t = time(rng);
        // Stay away from the kinks of max(A, B) and min(., C): the FD stencil (+-4h) must not
        // straddle a switch of the non-smooth closure.
        const auto info = solution.closure_info(x, t);
        if (std::abs(std::log(info.arg_ratio)) < 0.05 || std::abs(std::log(info.cd_ratio)) < 0.05) {
            continue;
        }
        ++summary.points;
        const IndependentStrongForm independent(solution, t, kStep);
        const auto terms = solution.terms(x, t);
        const auto at_x = independent.evaluate(x);
        const Arr6 div = independent.flux_divergence(x);
        const Arr6 dUdt = independent.time_derivative(x);
        summary.min_F1 = std::min(summary.min_F1, at_x.F1);
        summary.max_F1 = std::max(summary.max_F1, at_x.F1);
        const double ratio = at_x.mu_t / parameters.molecular_viscosity;
        summary.min_mut_ratio = std::min(summary.min_mut_ratio, ratio);
        summary.max_mut_ratio = std::max(summary.max_mut_ratio, ratio);
        for (int c = 0; c < kVars; ++c) {
            const double scale =
                std::max({std::abs(terms.flux_divergence[c]), std::abs(terms.time_derivative[c]),
                          std::abs(terms.model_source[c]), 1.0e-14});
            const double forcing_fd = dUdt[c] + div[c] - at_x.model_source[c];
            const double e_flux = std::abs(terms.flux_divergence[c] - div[c]) / scale;
            const double e_source = std::abs(terms.model_source[c] - at_x.model_source[c]) / scale;
            const double e_time = std::abs(terms.time_derivative[c] - dUdt[c]) / scale;
            const double e_forcing = std::abs(terms.forcing[c] - forcing_fd) / scale;
            EXPECT_LT(e_flux, kTolerance)
                << "flux divergence, eq " << c << " at (" << x[0] << ", " << x[1] << ", t=" << t
                << "): AD " << terms.flux_divergence[c] << " FD " << div[c];
            EXPECT_LT(e_source, kTolerance)
                << "model source, eq " << c << ": AD " << terms.model_source[c] << " production "
                << at_x.model_source[c];
            EXPECT_LT(e_time, kTolerance) << "dU/dt, eq " << c;
            EXPECT_LT(e_forcing, kTolerance) << "forcing, eq " << c;
            summary.max_rel_flux = std::max(summary.max_rel_flux, e_flux);
            summary.max_rel_source = std::max(summary.max_rel_source, e_source);
            summary.max_rel_time = std::max(summary.max_rel_time, e_time);
            summary.max_rel_forcing = std::max(summary.max_rel_forcing, e_forcing);
            if (c == 3) {
                const double qt = independent.divergence_of(
                    x, [](const PointEvaluation& p) { return p.turbulent_heat_flux; });
                const double ql = independent.divergence_of(
                    x, [](const PointEvaluation& p) { return p.laminar_heat_flux; });
                summary.max_rel_turbulent_heat_div =
                    std::max(summary.max_rel_turbulent_heat_div, std::abs(qt) / scale);
                summary.max_rel_laminar_heat_div =
                    std::max(summary.max_rel_laminar_heat_div, std::abs(ql) / scale);
            }
            if (c == 4) {
                summary.min_rel_production_k =
                    std::min(summary.min_rel_production_k, std::abs(at_x.production_k) / scale);
                summary.min_rel_destruction_k =
                    std::min(summary.min_rel_destruction_k, std::abs(at_x.destruction_k) / scale);
            }
            if (c == 5) {
                summary.min_rel_production_5 =
                    std::min(summary.min_rel_production_5, std::abs(at_x.production_5) / scale);
                summary.min_rel_destruction_5 =
                    std::min(summary.min_rel_destruction_5, std::abs(at_x.destruction_5) / scale);
                summary.max_rel_cross_5 =
                    std::max(summary.max_rel_cross_5, std::abs(at_x.cross_diffusion_5) / scale);
                summary.max_rel_gradient_5 =
                    std::max(summary.max_rel_gradient_5, std::abs(at_x.gradient_5) / scale);
            }
        }
    }
    EXPECT_EQ(summary.points, n_points);
    return summary;
}

void expect_every_term_is_detectable(const CheckSummary& s, bool log_path) {
    // Each term must be far above the tolerance, so that deleting it fails the check above.
    const double detectable = 1.0e3 * kTolerance;
    EXPECT_GT(s.min_rel_production_k, detectable);
    EXPECT_GT(s.min_rel_destruction_k, detectable);
    EXPECT_GT(s.min_rel_production_5, detectable);
    EXPECT_GT(s.min_rel_destruction_5, detectable);
    EXPECT_GT(s.max_rel_cross_5, detectable);
    EXPECT_GT(s.max_rel_turbulent_heat_div, detectable);
    EXPECT_GT(s.max_rel_laminar_heat_div, detectable);
    if (log_path) {
        EXPECT_GT(s.max_rel_gradient_5, detectable);
    }
    // The blending must actually vary and mu_t/mu be O(1-10).
    EXPECT_LT(s.min_F1, 0.2);
    EXPECT_GT(s.max_F1, 0.5);
    EXPECT_GT(s.min_mut_ratio, 1.0);
    EXPECT_LT(s.max_mut_ratio, 20.0);
}

std::string describe(const CheckSummary& s) {
    char buffer[512];
    std::snprintf(buffer, sizeof(buffer),
                  "points=%d max rel diff: flux %.2e source %.2e dU/dt %.2e forcing %.2e | F1 "
                  "[%.3g, %.3g] mu_t/mu [%.3g, %.3g] | smallest term/scale: P_k %.2e D_k %.2e "
                  "P_5 %.2e D_5 %.2e; largest: CD_5 %.2e grad_5 %.2e div q_t %.2e div q_l %.2e",
                  s.points, s.max_rel_flux, s.max_rel_source, s.max_rel_time, s.max_rel_forcing,
                  s.min_F1, s.max_F1, s.min_mut_ratio, s.max_mut_ratio, s.min_rel_production_k,
                  s.min_rel_destruction_k, s.min_rel_production_5, s.min_rel_destruction_5,
                  s.max_rel_cross_5, s.max_rel_gradient_5, s.max_rel_turbulent_heat_div,
                  s.max_rel_laminar_heat_div);
    return buffer;
}

SSTManufacturedParameters all_six(SSTOmegaVariable omega_variable) {
    SSTManufacturedParameters p;
    p.which = SSTManufacturedCase::ALL;
    p.omega_variable = omega_variable;
    // Notional wall closer than the W7 default (0.45) so that F1 spans ~1e-2..1 over the square
    // with max(A, B) = A everywhere (A/B = 4.4 d >= 1.3 for d >= 0.3).
    p.wall_offset = 0.3;
    return p;
}

}  // namespace

TEST(SSTManufacturedSourceCheckTest, MmsTemperatureConventionMatchesProductionGasConstant) {
    // The MMS builds p = rho T with R = 1 and the heat flux from grad T; the production laminar
    // and turbulent heat fluxes use T = p / (rho R) with the NavierStokesWeakFormulation gas
    // constant. They agree only if R = 1 there.
    const NavierStokesWeakFormulation laminar(1.4, 1.0e-3, 0.72, 5.0);
    EXPECT_DOUBLE_EQ(laminar.get_gas_constant(), 1.0);
    const SSTManufacturedSolution solution(all_six(SSTOmegaVariable::RHO_LOG_OMEGA));
    const Vec2 x{0.3, 0.6};
    const auto q = solution.primitive(x, 0.2);
    // Production heat flux of the exact state vs -kappa grad(p/rho) of the MMS fields.
    IndependentStrongForm independent(solution, 0.2, kStep);
    const auto point = independent.evaluate(x);
    const auto [Tx, Ty] =
        independent.gradient([&](const Vec2& y) { return independent.temperature(y); }, x);
    const double kappa = 1.0e-3 * 1.4 / (0.72 * 0.4);
    EXPECT_NEAR(point.laminar_heat_flux[0], -kappa * Tx[0], 1.0e-9);
    EXPECT_NEAR(point.laminar_heat_flux[1], -kappa * Ty[0], 1.0e-9);
    EXPECT_GT(std::abs(point.laminar_heat_flux[0]) + std::abs(point.laminar_heat_flux[1]), 1.0e-6);
    EXPECT_GT(q[3], 0.0);
}

TEST(SSTManufacturedSourceCheckTest, LogOmegaStrongFormMatchesFiniteDifferences) {
    const auto s = check_against_fd(all_six(SSTOmegaVariable::RHO_LOG_OMEGA), 30, 1234U);
    expect_every_term_is_detectable(s, true);
    RecordProperty("summary", describe(s));
    std::printf("log-omega: %s\n", describe(s).c_str());
}

TEST(SSTManufacturedSourceCheckTest, RhoOmegaStrongFormMatchesFiniteDifferences) {
    const auto s = check_against_fd(all_six(SSTOmegaVariable::RHO_OMEGA), 30, 4321U);
    expect_every_term_is_detectable(s, false);
    std::printf("rho-omega: %s\n", describe(s).c_str());
}

TEST(SSTManufacturedSourceCheckTest, FrozenCasesHaveZeroTimeDerivativeOfFrozenColumns) {
    for (const auto which : {SSTManufacturedCase::K_ONLY, SSTManufacturedCase::OMEGA_ONLY}) {
        auto p = all_six(SSTOmegaVariable::RHO_LOG_OMEGA);
        p.which = which;
        const SSTManufacturedSolution solution(p);
        const auto terms = solution.terms(Vec2{0.4, 0.7}, 0.3);
        for (int c = 0; c < kVars; ++c) {
            if (!solution.evolves(c)) {
                EXPECT_EQ(terms.time_derivative[c], 0.0) << to_string(which) << " column " << c;
            }
        }
    }
}
