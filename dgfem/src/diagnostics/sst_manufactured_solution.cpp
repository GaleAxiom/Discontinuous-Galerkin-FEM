/**
 * @file sst_manufactured_solution.cpp
 * @brief W7 time-accurate manufactured-solution gates of the coupled SST discretisation.
 */

#include "dgfem/diagnostics/sst_manufactured_solution.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/diagnostics/ns_manufactured_solution.hpp"
#include "dgfem/diagnostics/sst_consistency_checks.hpp"
#include "dgfem/diagnostics/sst_log_omega_verification.hpp"
#include "dgfem/quadrature/factory.hpp"
#include "dgfem/reference/mapping.hpp"
#include "dgfem/solver/dg_residual_assembler.hpp"
#include "dgfem/turbulence/sst_boundary.hpp"
#include "dgfem/turbulence/sst_frozen_mean_model.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <cmath>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dgfem {
namespace {

constexpr int kVars = SSTStateLayout::N_VARIABLES;

// ---------------------------------------------------------------------------------------------
// Forward-mode dual number with three directions (x, y, t). Nesting D3<D3<double>> gives every
// first and second derivative in one pass.
// ---------------------------------------------------------------------------------------------

template <class S>
struct D3 {
    S v{};
    std::array<S, 3> d{};
    D3() : v(S(0.0)), d{S(0.0), S(0.0), S(0.0)} {}
    D3(double c) : v(S(c)), d{S(0.0), S(0.0), S(0.0)} {}  // NOLINT(google-explicit-constructor)
    D3(S value, std::array<S, 3> derivative) : v(std::move(value)), d(std::move(derivative)) {}
};

template <class S, class F>
D3<S> chain(const D3<S>& a, S value, const F& derivative_factor) {
    return {std::move(value),
            {derivative_factor * a.d[0], derivative_factor * a.d[1], derivative_factor * a.d[2]}};
}

template <class S>
D3<S> operator+(const D3<S>& a, const D3<S>& b) {
    return {a.v + b.v, {a.d[0] + b.d[0], a.d[1] + b.d[1], a.d[2] + b.d[2]}};
}
template <class S>
D3<S> operator-(const D3<S>& a, const D3<S>& b) {
    return {a.v - b.v, {a.d[0] - b.d[0], a.d[1] - b.d[1], a.d[2] - b.d[2]}};
}
template <class S>
D3<S> operator-(const D3<S>& a) {
    return {-a.v, {-a.d[0], -a.d[1], -a.d[2]}};
}
template <class S>
D3<S> operator*(const D3<S>& a, const D3<S>& b) {
    return {
        a.v * b.v,
        {a.d[0] * b.v + a.v * b.d[0], a.d[1] * b.v + a.v * b.d[1], a.d[2] * b.v + a.v * b.d[2]}};
}
template <class S>
D3<S> operator/(const D3<S>& a, const D3<S>& b) {
    const S inv = S(1.0) / b.v;
    const S q = a.v * inv;
    return {
        q, {(a.d[0] - q * b.d[0]) * inv, (a.d[1] - q * b.d[1]) * inv, (a.d[2] - q * b.d[2]) * inv}};
}
template <class S>
D3<S> operator+(const D3<S>& a, double b) {
    return {a.v + b, a.d};
}
template <class S>
D3<S> operator+(double a, const D3<S>& b) {
    return {a + b.v, b.d};
}
template <class S>
D3<S> operator-(const D3<S>& a, double b) {
    return {a.v - b, a.d};
}
template <class S>
D3<S> operator-(double a, const D3<S>& b) {
    return {a - b.v, {-b.d[0], -b.d[1], -b.d[2]}};
}
template <class S>
D3<S> operator*(const D3<S>& a, double b) {
    return {a.v * b, {a.d[0] * b, a.d[1] * b, a.d[2] * b}};
}
template <class S>
D3<S> operator*(double a, const D3<S>& b) {
    return b * a;
}
template <class S>
D3<S> operator/(const D3<S>& a, double b) {
    return a * (1.0 / b);
}
template <class S>
D3<S> operator/(double a, const D3<S>& b) {
    return D3<S>(a) / b;
}

template <class S>
D3<S> sin(const D3<S>& a) {
    using std::cos;
    using std::sin;
    return chain(a, S(sin(a.v)), S(cos(a.v)));
}
template <class S>
D3<S> cos(const D3<S>& a) {
    using std::cos;
    using std::sin;
    return chain(a, S(cos(a.v)), S(-sin(a.v)));
}
template <class S>
D3<S> exp(const D3<S>& a) {
    using std::exp;
    const S e = exp(a.v);
    return chain(a, e, e);
}
template <class S>
D3<S> log(const D3<S>& a) {
    using std::log;
    return chain(a, S(log(a.v)), S(S(1.0) / a.v));
}
template <class S>
D3<S> sqrt(const D3<S>& a) {
    using std::sqrt;
    const S s = sqrt(a.v);
    return chain(a, s, S(S(0.5) / s));
}
template <class S>
D3<S> tanh(const D3<S>& a) {
    using std::tanh;
    const S th = tanh(a.v);
    return chain(a, th, S(S(1.0) - th * th));
}

double value_of(double a) {
    return a;
}
template <class S>
double value_of(const D3<S>& a) {
    return value_of(a.v);
}

template <class T>
T smax(const T& a, const T& b) {
    return value_of(a) >= value_of(b) ? a : b;
}
template <class T>
T smin(const T& a, const T& b) {
    return value_of(a) <= value_of(b) ? a : b;
}
template <class T>
T sabs(const T& a) {
    return value_of(a) < 0.0 ? T(-a) : a;
}

// ---------------------------------------------------------------------------------------------
// Manufactured fields {rho, u, v, T, k, omega, d}
// ---------------------------------------------------------------------------------------------

enum Field : int { RHO = 0, U = 1, V = 2, TEMP = 3, K = 4, W = 5, DIST = 6, N_FIELDS = 7 };

template <class T>
std::array<T, N_FIELDS> fields(const SSTManufacturedParameters& prm, const T& x, const T& y,
                               const T& t) {
    using std::cos;
    using std::sin;
    const double pi = M_PI;
    const bool all = prm.which == SSTManufacturedCase::ALL;
    // Frozen variables are steady (their time argument is 0); a steady solution has t = 0 always.
    const T tt = prm.steady ? T(0.0) : t;
    const T tm = all ? tt : T(0.0);
    const T tk = (all || prm.which == SSTManufacturedCase::K_ONLY) ? tt : T(0.0);
    const T tw = (all || prm.which == SSTManufacturedCase::OMEGA_ONLY) ? tt : T(0.0);
    const double T0 = 1.0 / prm.gamma;
    std::array<T, N_FIELDS> f;
    f[RHO] = 1.0 + prm.rho_amplitude * sin(pi * x + 0.5 + 0.8 * tm) * cos(pi * y + 0.25);
    f[U] = 0.5 + prm.velocity_amplitude * cos(pi * x + 0.6 * tm) * sin(pi * y + 0.3);
    f[V] = 0.15 + prm.velocity_amplitude * sin(pi * x + 0.2) * cos(pi * y - 0.5 * tm);
    if (prm.linear_velocity) {
        f[U] = 0.5 + prm.velocity_amplitude * (0.8 * x + 0.6 * y - 0.7);
        f[V] = 0.15 + prm.velocity_amplitude * (0.5 * x - 0.8 * y + 0.15);
    }
    f[TEMP] = T0 * (1.0 + 0.1 * cos(pi * x + 0.1 - 0.4 * tm) * sin(pi * y + 0.7));
    f[K] =
        prm.k0 * (1.0 + prm.k_amplitude * sin(pi * x + 0.4 + 0.7 * tk) * cos(0.8 * pi * y + 0.2));
    f[W] = prm.omega0 *
           (1.0 + prm.omega_amplitude * cos(0.9 * pi * x - 0.3 + 0.5 * tw) * sin(pi * y + 0.9));
    f[DIST] = y + prm.wall_offset;
    return f;
}

// ---------------------------------------------------------------------------------------------
// Strong form (TMR SST, spec "Strong form", "Blending and eddy viscosity", L2/L3)
// ---------------------------------------------------------------------------------------------

template <class S>
struct StrongForm {
    std::array<S, kVars> U;
    std::array<S, kVars> Hx;  ///< F_inv - F_visc, x component
    std::array<S, kVars> Hy;
    std::array<S, kVars> source;  ///< model source (columns 4, 5)
    SSTManufacturedClosureInfo info;
};

template <class S>
StrongForm<S> strong_form(const SSTManufacturedParameters& prm, const std::array<S, N_FIELDS>& f,
                          const std::array<S, N_FIELDS>& fx, const std::array<S, N_FIELDS>& fy) {
    using M = SSTFrozenMeanModel;
    const double gamma = prm.gamma;
    const double mu = prm.molecular_viscosity;
    const S& rho = f[RHO];
    const S& u = f[U];
    const S& v = f[V];
    const S& temperature = f[TEMP];
    const S& k = f[K];
    const S& w = f[W];
    const S& d = f[DIST];
    const S &ux = fx[U], &uy = fy[U], &vx = fx[V], &vy = fy[V];
    const S &Tx = fx[TEMP], &Ty = fy[TEMP];
    const S &kx = fx[K], &ky = fy[K], &wx = fx[W], &wy = fy[W];
    if (!(value_of(k) > 0.0) || !(value_of(w) > 0.0) || !(value_of(rho) > 0.0)) {
        throw std::logic_error("SST manufactured solution: k, omega, rho must be positive");
    }

    const bool log_path = prm.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA;
    using std::log;
    const S phi5 = log_path ? S(log(w / prm.omega_ref)) : w;
    const S phi5x = log_path ? S(wx / w) : wx;
    const S phi5y = log_path ? S(wy / w) : wy;

    const S p = rho * temperature;
    const S rhoE = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v);
    const S nu = mu / rho;

    // Blending (spec "Blending and eddy viscosity").
    using std::sqrt;
    using std::tanh;
    const S sqrt_k = sqrt(k);
    const S A = sqrt_k / (M::beta_star() * w * d);
    const S B = 500.0 * nu / (d * d * w);
    const S grad_k_dot_grad_w = kx * wx + ky * wy;
    const S cd_kw = smax(S(2.0 * M::sigma_omega2() * rho * grad_k_dot_grad_w / w), S(1.0e-20));
    const S C = 4.0 * rho * M::sigma_omega2() * k / (cd_kw * d * d);
    const S max_AB = smax(A, B);
    const S arg1 = smin(max_AB, C);
    const S arg1_sq = arg1 * arg1;
    const S F1 = tanh(arg1_sq * arg1_sq);
    const S arg2 = smax(S(2.0 * A), B);
    const S F2 = tanh(arg2 * arg2);
    const S vorticity = sabs(S(vx - uy));
    const S denominator = smax(S(M::a1() * w), S(vorticity * F2));
    const S mu_t = rho * M::a1() * k / denominator;

    const auto blend = [&F1](double inner, double outer) {
        return F1 * inner + (1.0 - F1) * outer;
    };
    const S sigma_k = blend(M::sigma_k_inner(), M::sigma_k_outer());
    const S sigma_w = blend(M::sigma_omega_inner(), M::sigma_omega_outer());
    const S beta = blend(M::beta_inner(), M::beta_outer());
    // gamma_{1,2} = beta_{1,2}/beta* - sigma_w{1,2} kappa^2/sqrt(beta*) (TMR SST), recomputed here.
    const double kappa2 = M::kappa() * M::kappa();
    const double gamma1 = M::beta_inner() / M::beta_star() - M::sigma_omega_inner() * kappa2 / 0.3;
    const double gamma2 = M::beta_outer() / M::beta_star() - M::sigma_omega_outer() * kappa2 / 0.3;
    const S gamma_b = blend(gamma1, gamma2);
    const S Gamma_k = mu + sigma_k * mu_t;
    const S Gamma_w = mu + sigma_w * mu_t;

    // Production (SST, D1 STRESS form): P = 2 mu_t S_ij S_ij - 2/3 mu_t div^2 - 2/3 rho k div.
    const S Sxy = 0.5 * (uy + vx);
    const S SS = ux * ux + vy * vy + 2.0 * Sxy * Sxy;
    const S div = ux + vy;
    const S P = 2.0 * mu_t * SS - (2.0 / 3.0) * mu_t * div * div - (2.0 / 3.0) * rho * k * div;
    const S limit = 20.0 * M::beta_star() * rho * w * k;
    const S Pk = smin(P, limit);
    const S source_k = Pk - M::beta_star() * rho * k * w;
    const S P_w = gamma_b * rho * P / mu_t;  // unlimited P
    const S cross = 2.0 * (1.0 - F1) * rho * M::sigma_omega2() * grad_k_dot_grad_w / w;
    S source_5;
    if (log_path) {
        // Spec L2 boxed equation: sources divided by omega, plus Gamma_w |grad log omega|^2.
        source_5 = P_w / w - beta * rho * w + cross / w +
                   (1.0 - prm.test_omit_gradient_term) * Gamma_w * (phi5x * phi5x + phi5y * phi5y);
    } else {
        source_5 = P_w - beta * rho * w * w + cross;
    }

    // Mean-flow viscous fluxes with mu + mu_t, heat flux (mu/Pr + mu_t/Pr_t) gamma/(gamma-1).
    const S mu_eff = mu + mu_t;
    const S tau_xx = mu_eff * (2.0 * ux - (2.0 / 3.0) * div);
    const S tau_yy = mu_eff * (2.0 * vy - (2.0 / 3.0) * div);
    const S tau_xy = mu_eff * (uy + vx);
    const S conductivity =
        (mu / prm.prandtl + mu_t / prm.turbulent_prandtl) * (gamma / (gamma - 1.0));
    const S qx = -(conductivity * Tx);
    const S qy = -(conductivity * Ty);

    StrongForm<S> out;
    out.U = {rho, rho * u, rho * v, rhoE, rho * k, rho * phi5};
    out.Hx = {rho * u,
              rho * u * u + p - tau_xx,
              rho * u * v - tau_xy,
              u * (rhoE + p) - (u * tau_xx + v * tau_xy - qx),
              rho * u * k - Gamma_k * kx,
              rho * u * phi5 - Gamma_w * phi5x};
    out.Hy = {rho * v,
              rho * u * v - tau_xy,
              rho * v * v + p - tau_yy,
              v * (rhoE + p) - (u * tau_xy + v * tau_yy - qy),
              rho * v * k - Gamma_k * ky,
              rho * v * phi5 - Gamma_w * phi5y};
    out.source = {S(0.0), S(0.0), S(0.0), S(0.0), source_k, source_5};

    SSTManufacturedClosureInfo& info = out.info;
    info.F1 = value_of(F1);
    info.F2 = value_of(F2);
    info.mu_t = value_of(mu_t);
    info.arg_ratio = value_of(A) / value_of(B);
    info.cd_ratio = value_of(C) / value_of(max_AB);
    const double vf2 = value_of(vorticity) * value_of(F2);
    info.viscosity_limiter_ratio =
        vf2 > 0.0 ? M::a1() * value_of(w) / vf2 : std::numeric_limits<double>::infinity();
    info.production_limiter_ratio =
        value_of(P) > 0.0 ? value_of(limit) / value_of(P) : std::numeric_limits<double>::infinity();
    const double lambda_max =
        SSTFrozenMeanModel::strain_lambda_max(value_of(ux), value_of(vy), value_of(Sxy));
    info.realizability_ratio = lambda_max > 0.0 ? value_of(w) / (3.0 * lambda_max)
                                                : std::numeric_limits<double>::infinity();
    return out;
}

using D = D3<double>;
using DD = D3<D>;

/** Evaluates the strong form at (x, y, t) with all derivatives. */
StrongForm<D> evaluate_strong_form(const SSTManufacturedParameters& prm, const Vec2& xy, double t) {
    const auto seed = [](double value, int direction) {
        D inner(value, {0.0, 0.0, 0.0});
        inner.d[direction] = 1.0;
        DD outer(inner, {D(0.0), D(0.0), D(0.0)});
        outer.d[direction] = D(1.0);
        return outer;
    };
    const auto f = fields<DD>(prm, seed(xy[0], 0), seed(xy[1], 1), seed(t, 2));
    std::array<D, N_FIELDS> value;
    std::array<D, N_FIELDS> grad_x;
    std::array<D, N_FIELDS> grad_y;
    for (int i = 0; i < N_FIELDS; ++i) {
        value[i] = f[i].v;      // (f, f_x, f_y, f_t)
        grad_x[i] = f[i].d[0];  // (f_x, f_xx, f_xy, f_xt)
        grad_y[i] = f[i].d[1];  // (f_y, f_yx, f_yy, f_yt)
    }
    return strong_form<D>(prm, value, grad_x, grad_y);
}

void validate(const SSTManufacturedParameters& prm) {
    for (double value : {prm.omega_ref, prm.gamma - 1.0, prm.molecular_viscosity, prm.prandtl,
                         prm.turbulent_prandtl, prm.k0, prm.omega0, prm.wall_offset}) {
        if (!(value > 0.0) || !std::isfinite(value)) {
            throw std::invalid_argument("SST manufactured solution: invalid parameters");
        }
    }
    if (!(prm.k_amplitude >= 0.0 && prm.k_amplitude < 1.0) ||
        !(prm.omega_amplitude >= 0.0 && prm.omega_amplitude < 1.0)) {
        throw std::invalid_argument("SST manufactured solution: amplitudes must be in [0, 1)");
    }
}

}  // namespace

std::string to_string(SSTManufacturedCase which) {
    switch (which) {
    case SSTManufacturedCase::K_ONLY:
        return "k_only";
    case SSTManufacturedCase::OMEGA_ONLY:
        return "omega_only";
    case SSTManufacturedCase::ALL:
        return "all";
    }
    return "unknown";
}

SSTManufacturedSolution::SSTManufacturedSolution(const SSTManufacturedParameters& parameters)
    : prm_(parameters) {
    validate(prm_);
}

bool SSTManufacturedSolution::evolves(int column) const noexcept {
    switch (prm_.which) {
    case SSTManufacturedCase::K_ONLY:
        return column == SSTStateLayout::DENSITY_K;
    case SSTManufacturedCase::OMEGA_ONLY:
        return column == SSTStateLayout::DENSITY_OMEGA;
    case SSTManufacturedCase::ALL:
        return column >= 0 && column < kVars;
    }
    return false;
}

std::array<double, 6> SSTManufacturedSolution::primitive(const Vec2& x, double t) const {
    const auto f = fields<double>(prm_, x[0], x[1], t);
    return {f[RHO], f[U], f[V], f[RHO] * f[TEMP], f[K], f[W]};
}

std::array<double, 6> SSTManufacturedSolution::conserved(const Vec2& x, double t) const {
    const auto q = primitive(x, t);
    const double rho = q[0];
    const double phi5 = prm_.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA
                            ? std::log(q[5] / prm_.omega_ref)
                            : q[5];
    return {rho,        rho * q[1],
            rho * q[2], q[3] / (prm_.gamma - 1.0) + 0.5 * rho * (q[1] * q[1] + q[2] * q[2]),
            rho * q[4], rho * phi5};
}

SSTManufacturedTerms SSTManufacturedSolution::terms(const Vec2& x, double t) const {
    const StrongForm<D> sf = evaluate_strong_form(prm_, x, t);
    SSTManufacturedTerms out;
    for (int v = 0; v < kVars; ++v) {
        out.conserved[v] = sf.U[v].v;
        out.time_derivative[v] = sf.U[v].d[2];
        out.flux_divergence[v] = sf.Hx[v].d[0] + sf.Hy[v].d[1];
        out.model_source[v] = sf.source[v].v;
        out.forcing[v] = out.time_derivative[v] + out.flux_divergence[v] - out.model_source[v];
    }
    return out;
}

std::array<double, 6> SSTManufacturedSolution::source(const Vec2& x, double t) const {
    return terms(x, t).forcing;
}

SSTManufacturedClosureInfo SSTManufacturedSolution::closure_info(const Vec2& x, double t) const {
    return evaluate_strong_form(prm_, x, t).info;
}

// ---------------------------------------------------------------------------------------------
// Residual wrapper
// ---------------------------------------------------------------------------------------------

SSTManufacturedResidualOperator::SSTManufacturedResidualOperator(
    std::shared_ptr<SSTCoupledResidualOperator> base,
    std::shared_ptr<const SSTManufacturedSolution> solution, std::shared_ptr<double> time)
    : base_(std::move(base)), solution_(std::move(solution)), time_(std::move(time)) {
    if (!base_ || !solution_ || !time_) {
        throw std::invalid_argument("SST manufactured operator: null base, solution or time");
    }
}

DView2 SSTManufacturedResidualOperator::volume_residual(int elem_id, const DView2& state,
                                                        const ElementData& elem_data,
                                                        std::shared_ptr<DGSpace> dg_space) const {
    DView2 R = base_->volume_residual(elem_id, state, elem_data, dg_space);
    add_forcing(elem_data, dg_space, R);
    return R;
}

void SSTManufacturedResidualOperator::volume_residual_into(int elem_id, const DView2& state,
                                                           const ElementData& elem_data,
                                                           const std::shared_ptr<DGSpace>& dg_space,
                                                           const DView2& out) const {
    base_->volume_residual_into(elem_id, state, elem_data, dg_space, out);
    add_forcing(elem_data, dg_space, out);
}

void SSTManufacturedResidualOperator::add_forcing(const ElementData& elem_data,
                                                  const std::shared_ptr<DGSpace>& dg_space,
                                                  const DView2& R) const {
    const int n_basis = static_cast<int>(R.extent(0));
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const auto S = solution_->source(row2(elem_data.quad_points_vol, q), *time_);
        const double w = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < kVars; ++v) {
                R(i, v) += w * phi(q, i) * S[v];
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------------------------

namespace {

using State = std::vector<DView2>;

State project_exact(const DGMesh& mesh, const SSTManufacturedSolution& solution, double t) {
    const int n_elem = mesh.get_n_elements();
    const int n_basis = mesh.get_dg_space()->get_basis()->get_n_basis();
    State state;
    state.reserve(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        DView2 c("sst_mms_state", n_basis, kVars);
        for (int v = 0; v < kVars; ++v) {
            const auto coefficients = sst_project_scalar(
                mesh, e, [&](const Vec2& x) { return solution.conserved(x, t)[v]; });
            for (int i = 0; i < n_basis; ++i) {
                c(i, v) = coefficients[i];
            }
        }
        state.push_back(c);
    }
    return state;
}

struct ErrorNorms {
    std::array<double, 6> conserved{};
    double k = 0.0;
    double phi5 = 0.0;
};

/**
 * L2 errors on an over-integrated (p+3)^2 Gauss rule mapped to every element, independent of the
 * solver's (p+1)^2 rule: for tensor Q_p the solver rule has exactly n_basis points, so the L2
 * projection interpolates the exact solution there and its error (the leading ~P_{p+1} part of
 * any DG error) is invisible on that rule (W7b: the W7 gates measured on the solver rule).
 */
ErrorNorms l2_errors(const DGMesh& mesh, const State& state, const SSTManufacturedSolution& sol,
                     double t) {
    const auto space = mesh.get_dg_space();
    const auto basis = space->get_basis();
    const auto mapping = space->get_mapping();
    const int n_basis = basis->get_n_basis();
    const auto rule = QuadratureFactory::gauss_legendre_quad(space->get_order() + 3);
    const int n_q = static_cast<int>(rule->weights.extent(0));
    std::vector<DView1> phi(n_q);
    for (int q = 0; q < n_q; ++q) {
        phi[q] = basis->evaluate(row2(rule->points, q));
    }
    ErrorNorms norms;
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const DView2 vertices = mesh.get_element_vertices(e);
        for (int q = 0; q < n_q; ++q) {
            const MappingData map = mapping->compute_mapping(vertices, row2(rule->points, q));
            std::array<double, 6> Uh{};
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < kVars; ++v) {
                    Uh[v] += phi[q][i] * state[e](i, v);
                }
            }
            const auto Ue = sol.conserved(map.x_phys, t);
            const double w = rule->weights[q] * std::abs(map.J_T_det);
            for (int v = 0; v < kVars; ++v) {
                norms.conserved[v] += w * (Uh[v] - Ue[v]) * (Uh[v] - Ue[v]);
            }
            const double dk = Uh[4] / Uh[0] - Ue[4] / Ue[0];
            const double d5 = Uh[5] / Uh[0] - Ue[5] / Ue[0];
            norms.k += w * dk * dk;
            norms.phi5 += w * d5 * d5;
        }
    }
    for (double& value : norms.conserved) {
        value = std::sqrt(value);
    }
    norms.k = std::sqrt(norms.k);
    norms.phi5 = std::sqrt(norms.phi5);
    return norms;
}

/** Ranges of the exact closure at the volume quadrature points, and the optional error VTK. */
void closure_ranges_and_vtk(const std::shared_ptr<DGMesh>& mesh, const State& state,
                            const SSTManufacturedSolution& sol, double t_final,
                            const std::string& vtk_error_file, SSTManufacturedResult& result) {
    const SSTManufacturedParameters& prm = sol.parameters();
    const auto* solution = &sol;
    const int n_elem = mesh->get_n_elements();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const double inf = std::numeric_limits<double>::infinity();
    result.F1_min = result.mu_t_ratio_min = result.arg_ratio_min = result.cd_ratio_min = inf;
    result.viscosity_limiter_ratio_min = result.production_limiter_ratio_min = inf;
    result.realizability_ratio_min = inf;
    result.F1_max = result.mu_t_ratio_max = -inf;
    const auto space = mesh->get_dg_space();
    const DView2& phi = space->get_volume_basis_values();
    const int n_q = static_cast<int>(phi.extent(0));
    constexpr int n_fields = kVars + 6;
    const bool write_vtk = !vtk_error_file.empty();
    DView2 flat("sst_mms_error_flat", n_elem, write_vtk ? n_basis * n_fields : 1);
    for (int e = 0; e < n_elem; ++e) {
        const auto& elem = mesh->get_element_data(e);
        std::vector<std::vector<double>> values(n_fields, std::vector<double>(n_q, 0.0));
        for (int q = 0; q < n_q; ++q) {
            const Vec2 x = row2(elem.quad_points_vol, q);
            const auto info = solution->closure_info(x, t_final);
            result.F1_min = std::min(result.F1_min, info.F1);
            result.F1_max = std::max(result.F1_max, info.F1);
            const double ratio = info.mu_t / prm.molecular_viscosity;
            result.mu_t_ratio_min = std::min(result.mu_t_ratio_min, ratio);
            result.mu_t_ratio_max = std::max(result.mu_t_ratio_max, ratio);
            result.arg_ratio_min = std::min(result.arg_ratio_min, info.arg_ratio);
            result.cd_ratio_min = std::min(result.cd_ratio_min, info.cd_ratio);
            result.viscosity_limiter_ratio_min =
                std::min(result.viscosity_limiter_ratio_min, info.viscosity_limiter_ratio);
            result.production_limiter_ratio_min =
                std::min(result.production_limiter_ratio_min, info.production_limiter_ratio);
            result.realizability_ratio_min =
                std::min(result.realizability_ratio_min, info.realizability_ratio);
            if (write_vtk) {
                const auto Ue = solution->conserved(x, t_final);
                for (int v = 0; v < kVars; ++v) {
                    double Uh = 0.0;
                    for (int i = 0; i < n_basis; ++i) {
                        Uh += phi(q, i) * state[e](i, v);
                    }
                    values[v][q] = Uh - Ue[v];
                }
                double rho_h = 0.0;
                double rho_k_h = 0.0;
                double rho_5_h = 0.0;
                for (int i = 0; i < n_basis; ++i) {
                    rho_h += phi(q, i) * state[e](i, 0);
                    rho_k_h += phi(q, i) * state[e](i, 4);
                    rho_5_h += phi(q, i) * state[e](i, 5);
                }
                values[kVars][q] = info.F1;
                values[kVars + 1][q] = ratio;
                values[kVars + 2][q] = rho_k_h / rho_h - Ue[4] / Ue[0];
                values[kVars + 3][q] = rho_5_h / rho_h - Ue[5] / Ue[0];
                values[kVars + 4][q] = rho_k_h / rho_h;
                values[kVars + 5][q] = rho_5_h / rho_h;
            }
        }
        if (write_vtk) {
            for (int f = 0; f < n_fields; ++f) {
                const auto c = sst_project_quadrature_values(*mesh, e, values[f]);
                for (int i = 0; i < n_basis; ++i) {
                    flat(e, i * n_fields + f) = c[i];
                }
            }
        }
    }
    if (write_vtk) {
        const bool log_path = prm.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA;
        const std::string c5 = log_path ? "err_rho_log_omega" : "err_rho_omega";
        const std::string s5 = log_path ? "err_log_omega" : "err_omega";
        const std::string h5 = log_path ? "log_omega_h" : "omega_h";
        VTKWriter::write_flat_matrix_solution(mesh, flat,
                                              {"err_rho", "err_rho_u", "err_rho_v", "err_rho_E",
                                               "err_rho_k", c5, "F1", "mu_t_over_mu", "err_k", s5,
                                               "k_h", h5},
                                              vtk_error_file, 3);
    }
}

struct MmsSetup {
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<double> time;
    std::shared_ptr<SSTCoupledResidualOperator> base;
    std::shared_ptr<SSTManufacturedResidualOperator> op;
};

/** Unit-square quad mesh, exact FAR_FIELD mean data and k/omega Dirichlet data on all sides, the
 *  coupled SST operator with the analytic wall distance, and the forcing wrapper. */
MmsSetup make_setup(const std::shared_ptr<const SSTManufacturedSolution>& solution, int cells,
                    int order, double distortion, double penalty_prefactor) {
    const SSTManufacturedParameters& prm = solution->parameters();
    MmsSetup setup;
    auto mesh = make_unit_square_quad_mesh(cells, distortion);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), kVars);
    auto time = std::make_shared<double>(0.0);
    const auto far_field = std::make_shared<BoundaryConditionEuler>(
        BCTypeEuler::FAR_FIELD, [solution, time](const Vec2& x) {
            const auto q = solution->primitive(x, *time);
            return DynVec{q[0], q[1], q[2], q[3]};  // PRIMITIVE {rho, u, v, p}
        });
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, far_field);
    }
    SSTBoundaryProvider boundaries = [solution, time](int, int) {
        SSTTurbulenceBoundaryData data;  // Dirichlet k/omega; inflow reuses the Dirichlet values
        data.k_value = [solution, time](const Vec2& x) { return solution->primitive(x, *time)[4]; };
        data.omega_value = [solution, time](const Vec2& x) {
            return solution->primitive(x, *time)[5];
        };
        return data;
    };
    setup.base = std::make_shared<SSTCoupledResidualOperator>(
        prm.gamma, prm.molecular_viscosity, prm.prandtl, prm.turbulent_prandtl, penalty_prefactor,
        [solution](const Vec2& x) { return solution->wall_distance(x); }, std::move(boundaries),
        1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, prm.omega_variable,
        prm.omega_ref);
    setup.op = std::make_shared<SSTManufacturedResidualOperator>(setup.base, solution, time);
    setup.mesh = mesh;
    setup.time = time;
    return setup;
}

}  // namespace

SSTManufacturedResult run_sst_manufactured(const SSTManufacturedOptions& opts) {
    if (opts.cells_per_side < 1 || opts.order < 1 || !(opts.t_final > 0.0) || !(opts.cfl > 0.0)) {
        throw std::invalid_argument("run_sst_manufactured: invalid options");
    }
    const auto clock_start = std::chrono::steady_clock::now();
    const SSTManufacturedParameters& prm = opts.solution;
    auto solution = std::make_shared<const SSTManufacturedSolution>(prm);

    MmsSetup setup = make_setup(solution, opts.cells_per_side, opts.order, opts.distortion,
                                opts.penalty_prefactor);
    setup.base->set_model_velocity_gradient(opts.model_velocity_gradient);
    auto mesh = setup.mesh;
    auto time = setup.time;
    auto base = setup.base;
    auto op = setup.op;
    DGResidualAssembler assembler(mesh, op);
    const std::vector<DView2> mass_inverse = assembler.assemble_mass_inverse_blocks();

    State state = project_exact(*mesh, *solution, 0.0);
    const int n_elem = mesh->get_n_elements();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();

    SSTManufacturedResult result;
    result.cells_per_side = opts.cells_per_side;
    result.order = opts.order;
    result.h = 1.0 / opts.cells_per_side;
    {
        SSTCoupledSolver stability(mesh, base);
        double dt = opts.cfl * stability.max_stable_dt(state, 1.0);
        if (opts.max_dt > 0.0) {
            dt = std::min(dt, opts.max_dt);
        }
        result.n_steps = static_cast<int>(std::ceil(opts.t_final / dt));
        result.dt = opts.t_final / result.n_steps;
    }
    base->model().reset_activation_counts();

    const auto rhs = [&](const State& U, double t) {
        *time = t;
        const State R = assembler.assemble(U);
        State out(R.size());
        for (int e = 0; e < n_elem; ++e) {
            out[e] = DView2("sst_mms_rhs", n_basis, kVars);
            gemm('N', 'N', 1.0, mass_inverse[e], R[e], 0.0, out[e]);
            for (int v = 0; v < kVars; ++v) {
                if (!solution->evolves(v)) {
                    for (int i = 0; i < n_basis; ++i) {
                        out[e](i, v) = 0.0;
                    }
                }
            }
        }
        return out;
    };
    const auto combine = [&](double a, const State& A, double b, const State& B, double c,
                             const State& L) {
        State out(A.size());
        for (int e = 0; e < n_elem; ++e) {
            out[e] = DView2("sst_mms_stage", n_basis, kVars);
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < kVars; ++v) {
                    out[e](i, v) = a * A[e](i, v) + b * B[e](i, v) + c * L[e](i, v);
                }
            }
        }
        return out;
    };
    const double dt = result.dt;
    for (int step = 0; step < result.n_steps; ++step) {
        const double t = step * dt;
        // SSPRK3 (Shu--Osher); stage times t, t + dt, t + dt/2.
        const State u1 = combine(1.0, state, 0.0, state, dt, rhs(state, t));
        const State u2 = combine(0.75, state, 0.25, u1, 0.25 * dt, rhs(u1, t + dt));
        state = combine(1.0 / 3.0, state, 2.0 / 3.0, u2, 2.0 / 3.0 * dt, rhs(u2, t + 0.5 * dt));
    }
    const double t_final = result.n_steps * dt;

    const ErrorNorms errors = l2_errors(*mesh, state, *solution, t_final);
    const ErrorNorms projection_errors =
        l2_errors(*mesh, project_exact(*mesh, *solution, t_final), *solution, t_final);
    result.l2_error = errors.conserved;
    result.l2_projection_error = projection_errors.conserved;
    result.l2_error_k = errors.k;
    result.l2_error_phi5 = errors.phi5;

    const auto counts = base->model().activation_counts();
    result.k_clipped = counts.k_clipped;
    result.production_limited = counts.production_limited;
    result.realizability_clipped = counts.omega_realizability_clipped;
    result.evaluations = counts.evaluations;

    closure_ranges_and_vtk(mesh, state, *solution, t_final, opts.vtk_error_file, result);
    result.wall_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - clock_start).count();
    return result;
}

// ---------------------------------------------------------------------------------------------
// Steady driver (W7b): explicit SSPRK3 pseudo-time marching with local time steps
// ---------------------------------------------------------------------------------------------

namespace {

/** Per-column L2 norm of a DG field given by its coefficients. */
std::array<double, 6> l2_norms(const DGMesh& mesh, const State& field) {
    const auto space = mesh.get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int n_basis = space->get_basis()->get_n_basis();
    std::array<double, 6> norms{};
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const auto& elem = mesh.get_element_data(e);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
            for (int v = 0; v < kVars; ++v) {
                double value = 0.0;
                for (int i = 0; i < n_basis; ++i) {
                    value += phi(q, i) * field[e](i, v);
                }
                norms[v] += w * value * value;
            }
        }
    }
    for (double& value : norms) {
        value = std::sqrt(value);
    }
    return norms;
}

}  // namespace

namespace {

/** DIAGNOSTIC ONLY (W7c): per (element, volume point) {grad u, grad v} of the frozen mean for
 *  SSTManufacturedGradOverride::EXACT / LIFTED (see the header). */
SSTCoupledResidualOperator::DiagnosticVelocityGradientTable
diagnostic_velocity_gradients(const DGMesh& mesh, const SSTManufacturedSolution& solution,
                              const State& state, const std::vector<DView2>& mass_inverse,
                              SSTManufacturedGradOverride mode) {
    const auto space = mesh.get_dg_space();
    const int n_elem = mesh.get_n_elements();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView2& phi = space->get_volume_basis_values();
    const int n_q = static_cast<int>(phi.extent(0));
    SSTCoupledResidualOperator::DiagnosticVelocityGradientTable table(
        n_elem, std::vector<std::array<Vec2, 2>>(n_q));
    if (mode == SSTManufacturedGradOverride::EXACT) {
        // 4th-order central differences of the analytic u, v (step 1e-3: error ~1e-12).
        const double h = 1.0e-3;
        const auto uv = [&solution](double x, double y) {
            const auto q = solution.primitive(Vec2{x, y}, 0.0);
            return std::array<double, 2>{q[1], q[2]};
        };
        for (int e = 0; e < n_elem; ++e) {
            const auto& elem = mesh.get_element_data(e);
            for (int q = 0; q < n_q; ++q) {
                const Vec2 x = row2(elem.quad_points_vol, q);
                for (int d = 0; d < 2; ++d) {
                    const double dx = d == 0 ? h : 0.0;
                    const double dy = d == 1 ? h : 0.0;
                    const auto p1 = uv(x[0] + dx, x[1] + dy);
                    const auto m1 = uv(x[0] - dx, x[1] - dy);
                    const auto p2 = uv(x[0] + 2 * dx, x[1] + 2 * dy);
                    const auto m2 = uv(x[0] - 2 * dx, x[1] - 2 * dy);
                    for (int c = 0; c < 2; ++c) {
                        table[e][q][c][d] = (8.0 * (p1[c] - m1[c]) - (p2[c] - m2[c])) / (12.0 * h);
                    }
                }
            }
        }
        return table;
    }
    // LIFTED: lifting r_c of columns c = rho, rho u, rho v with b_i = -sum_f int_f (U_K - U_hat)
    // phi_i n_K, U_hat = trace average (interior) / exact value (boundary); same face measure as
    // SSTCoupledResidualOperator::prepare_residual.
    constexpr int kLiftVars = 3;  // DENSITY, MOMENTUM_X, MOMENTUM_Y
    std::vector<DView2> rhs(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        rhs[e] = DView2("sst_mms_diag_lift_rhs", n_basis, 2 * kLiftVars);
        Kokkos::deep_copy(rhs[e], 0.0);
    }
    const DView1& face_weights = space->get_face_quad()->weights;
    const auto trace = [n_basis](const DView2& coefficients, const DView2& fphi, int q) {
        std::array<double, kLiftVars> value{};
        for (int i = 0; i < n_basis; ++i) {
            for (int c = 0; c < kLiftVars; ++c) {
                value[c] += fphi(q, i) * coefficients(i, c);
            }
        }
        return value;
    };
    const auto add_face = [&](int elem, const FaceData& fd, int q,
                              const std::array<double, kLiftVars>& jump, double weight) {
        const Vec2 normal = to_vec2(fd.normal);
        for (int i = 0; i < n_basis; ++i) {
            for (int c = 0; c < kLiftVars; ++c) {
                const double value = -weight * jump[c] * fd.phi(q, i);
                rhs[elem](i, 2 * c) += value * normal[0];
                rhs[elem](i, 2 * c + 1) += value * normal[1];
            }
        }
    };
    for (const auto& face : mesh.get_interior_faces()) {
        const FaceData& fL = mesh.get_element_face_data(face.elem_L, face.face_L);
        const FaceData& fR = mesh.get_element_face_data(face.elem_R, face.face_R);
        const double length = scalar_of(fL.length);
        for (int q = 0; q < static_cast<int>(face_weights.extent(0)); ++q) {
            const int q_R = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
            const auto uL = trace(state[face.elem_L], fL.phi, q);
            const auto uR = trace(state[face.elem_R], fR.phi, q_R);
            std::array<double, kLiftVars> jL{};
            std::array<double, kLiftVars> jR{};
            for (int c = 0; c < kLiftVars; ++c) {
                jL[c] = 0.5 * (uL[c] - uR[c]);
                jR[c] = -jL[c];
            }
            const double weight = face_weights[q] * length * 0.5;
            add_face(face.elem_L, fL, q, jL, weight);
            add_face(face.elem_R, fR, q_R, jR, weight);
        }
    }
    for (const auto& [elem_id, face_id] : mesh.get_boundary_faces()) {
        const FaceData& fd = mesh.get_element_face_data(elem_id, face_id);
        const double length = scalar_of(fd.length);
        for (int q = 0; q < static_cast<int>(face_weights.extent(0)); ++q) {
            const auto exact = solution.conserved(row2(fd.quad_points, q), 0.0);
            const auto u = trace(state[elem_id], fd.phi, q);
            std::array<double, kLiftVars> jump{};
            for (int c = 0; c < kLiftVars; ++c) {
                jump[c] = u[c] - exact[c];
            }
            add_face(elem_id, fd, q, jump, face_weights[q] * length * 0.5);
        }
    }
    for (int e = 0; e < n_elem; ++e) {
        const auto& elem = mesh.get_element_data(e);
        DView2 lift("sst_mms_diag_lift", n_basis, 2 * kLiftVars);
        gemm('N', 'N', 1.0, mass_inverse[e], rhs[e], 0.0, lift);
        for (int q = 0; q < n_q; ++q) {
            std::array<double, kLiftVars> value{};
            std::array<Vec2, kLiftVars> grad{};
            for (int i = 0; i < n_basis; ++i) {
                const Vec2 grad_phi = row2(elem.dphi_dx_vol, q * n_basis + i);
                for (int c = 0; c < kLiftVars; ++c) {
                    value[c] += phi(q, i) * state[e](i, c);
                    // Componentwise: the local AD operator* hides dgfem's Vec2 operators here.
                    for (int d = 0; d < 2; ++d) {
                        grad[c][d] += state[e](i, c) * grad_phi[d] + phi(q, i) * lift(i, 2 * c + d);
                    }
                }
            }
            const double rho = value[0];
            for (int c = 0; c < 2; ++c) {
                const double velocity = value[c + 1] / rho;
                for (int d = 0; d < 2; ++d) {
                    table[e][q][c][d] = (grad[c + 1][d] - velocity * grad[0][d]) / rho;
                }
            }
        }
    }
    return table;
}

}  // namespace

SSTManufacturedSteadyResult run_sst_manufactured_steady(const SSTManufacturedSteadyOptions& opts) {
    if (opts.cells_per_side < 1 || opts.order < 1 || !(opts.cfl > 0.0) || opts.check_interval < 1 ||
        opts.max_steps < 1 || !(opts.residual_tolerance > 0.0)) {
        throw std::invalid_argument("run_sst_manufactured_steady: invalid options");
    }
    const auto clock_start = std::chrono::steady_clock::now();
    const auto elapsed = [&clock_start] {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - clock_start)
            .count();
    };
    SSTManufacturedParameters prm = opts.solution;
    prm.steady = true;
    auto solution = std::make_shared<const SSTManufacturedSolution>(prm);
    MmsSetup setup = make_setup(solution, opts.cells_per_side, opts.order, opts.distortion,
                                opts.penalty_prefactor);
    setup.base->set_model_velocity_gradient(opts.model_velocity_gradient);
    const auto& mesh = setup.mesh;
    DGResidualAssembler assembler(mesh, setup.op);
    const std::vector<DView2> mass_inverse = assembler.assemble_mass_inverse_blocks();
    const int n_elem = mesh->get_n_elements();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();

    State state = project_exact(*mesh, *solution, 0.0);
    if (opts.grad_override != SSTManufacturedGradOverride::NONE) {
        // DIAGNOSTIC ONLY (W7c): the mean columns are frozen, so the table stays valid.
        for (int v = 0; v < 4; ++v) {
            if (solution->evolves(v)) {
                throw std::invalid_argument(
                    "run_sst_manufactured_steady: grad_override needs a frozen mean");
            }
        }
        setup.base->set_diagnostic_model_velocity_gradient(diagnostic_velocity_gradients(
            *mesh, *solution, state, mass_inverse, opts.grad_override));
    }
    std::vector<double> dt;
    {
        SSTCoupledSolver stability(mesh, setup.base);
        dt = stability.local_max_stable_dt(state, opts.cfl);
    }
    setup.base->model().reset_activation_counts();

    const auto rhs = [&](const State& U) {
        const State R = assembler.assemble(U);
        State out(R.size());
        for (int e = 0; e < n_elem; ++e) {
            out[e] = DView2("sst_mms_rhs", n_basis, kVars);
            gemm('N', 'N', 1.0, mass_inverse[e], R[e], 0.0, out[e]);
            for (int v = 0; v < kVars; ++v) {
                if (!solution->evolves(v)) {
                    for (int i = 0; i < n_basis; ++i) {
                        out[e](i, v) = 0.0;
                    }
                }
            }
        }
        return out;
    };
    // out = a A + b B + c dt_e L (element-local dt).
    const auto combine = [&](double a, const State& A, double b, const State& B, double c,
                             const State& L) {
        State out(A.size());
        for (int e = 0; e < n_elem; ++e) {
            out[e] = DView2("sst_mms_stage", n_basis, kVars);
            const double cd = c * dt[e];
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < kVars; ++v) {
                    out[e](i, v) = a * A[e](i, v) + b * B[e](i, v) + cd * L[e](i, v);
                }
            }
        }
        return out;
    };
    const auto normalised = [&](const std::array<double, 6>& norms,
                                const std::array<double, 6>& reference) {
        double r = 0.0;
        for (int v = 0; v < kVars; ++v) {
            if (solution->evolves(v) && reference[v] > 0.0) {
                r = std::max(r, norms[v] / reference[v]);
            }
        }
        return r;
    };
    // Error of the evolved variables only (frozen columns keep their projection error).
    const auto error_measure = [&](const ErrorNorms& e) {
        double m = 0.0;
        if (solution->evolves(4)) {
            m = std::max(m, e.k);
        }
        if (solution->evolves(5)) {
            m = std::max(m, e.phi5);
        }
        for (int v = 0; v < kVars; ++v) {
            if (solution->evolves(v)) {
                m = std::max(m, e.conserved[v]);
            }
        }
        return m;
    };

    SSTManufacturedSteadyResult out;
    out.n_elements = n_elem;
    out.n_dofs = n_elem * n_basis * kVars;
    State L = rhs(state);
    out.initial_residual = l2_norms(*mesh, L);
    std::ofstream history;
    if (!opts.history_file.empty()) {
        history.open(opts.history_file);
        history.precision(12);
        history << "step,wall_seconds,normalised_residual,err_k,err_phi5,err_rho,err_rho_u,"
                   "err_rho_v,err_rho_E,iteration_error_ratio\n";
    }
    double r = 1.0;
    double r_min = 1.0;
    std::vector<double> r_min_history;
    std::vector<double> error_history;
    // Iteration-error estimate: per-column change of U over each check interval.
    State previous_check_state = state;
    std::vector<std::array<double, 6>> change_history;
    int small_iteration_error_checks = 0;
    int step = 0;
    while (true) {
        if (step % opts.check_interval == 0) {
            if (step > 0) {
                change_history.push_back(
                    l2_norms(*mesh, combine(1.0, state, -1.0, previous_check_state, 0.0, L)));
                previous_check_state = state;
            }
            const auto norms = l2_norms(*mesh, L);
            r = normalised(norms, out.initial_residual);
            out.final_residual = norms;
            r_min = std::min(r_min, r);
            r_min_history.push_back(r_min);
            const ErrorNorms errors = l2_errors(*mesh, state, *solution, 0.0);
            const double error = error_measure(errors);
            error_history.push_back(error);
            out.iteration_error_ratio = std::numeric_limits<double>::infinity();
            const std::size_t n_changes = change_history.size();
            if (n_changes >= 4) {
                double ratio = 0.0;
                for (int v = 0; v < kVars; ++v) {
                    if (!solution->evolves(v)) {
                        continue;
                    }
                    double rho = 0.0;
                    for (std::size_t j = n_changes - 3; j < n_changes; ++j) {
                        rho = std::max(rho, change_history[j][v] /
                                                std::max(change_history[j - 1][v], 1e-300));
                    }
                    const double estimate = rho < 1.0 ? change_history.back()[v] * rho / (1.0 - rho)
                                                      : std::numeric_limits<double>::infinity();
                    ratio = std::max(ratio, estimate / std::max(errors.conserved[v], 1e-300));
                }
                out.iteration_error_ratio = ratio;
            }
            small_iteration_error_checks =
                out.iteration_error_ratio <= opts.iteration_error_fraction
                    ? small_iteration_error_checks + 1
                    : 0;
            const std::size_t lag =
                std::min<std::size_t>(error_history.size() - 1, opts.plateau_checks);
            out.error_change = std::abs(error - error_history[error_history.size() - 1 - lag]) /
                               std::max(error, 1e-300);
            if (history.is_open()) {
                history << step << ',' << elapsed() << ',' << r << ',' << errors.k << ','
                        << errors.phi5;
                for (int v = 0; v < 4; ++v) {
                    history << ',' << errors.conserved[v];
                }
                history << ',' << out.iteration_error_ratio << '\n';
            }
            if (!std::isfinite(r)) {
                throw std::runtime_error("run_sst_manufactured_steady: residual is not finite");
            }
            if (r <= opts.residual_tolerance) {
                out.converged = true;
                break;
            }
            if (opts.iteration_error_fraction > 0.0 && small_iteration_error_checks >= 3) {
                out.converged = true;
                out.stopped_by_iteration_error = true;
                break;
            }
            const int n_checks = static_cast<int>(r_min_history.size());
            if (n_checks > opts.plateau_checks && r_min <= opts.plateau_threshold &&
                r_min > opts.plateau_factor * r_min_history[n_checks - 1 - opts.plateau_checks]) {
                out.plateau = true;
                break;
            }
            if (step >= opts.max_steps || elapsed() > opts.max_wall_seconds) {
                break;
            }
        }
        // SSPRK3 (Shu--Osher) with element-local pseudo-time steps.
        const State u1 = combine(1.0, state, 0.0, state, 1.0, L);
        const State u2 = combine(0.75, state, 0.25, u1, 0.25, rhs(u1));
        state = combine(1.0 / 3.0, state, 2.0 / 3.0, u2, 2.0 / 3.0, rhs(u2));
        L = rhs(state);
        ++step;
    }
    out.normalised_residual = r;

    SSTManufacturedResult& result = out.errors;
    result.cells_per_side = opts.cells_per_side;
    result.order = opts.order;
    result.h = 1.0 / opts.cells_per_side;
    result.n_steps = step;
    result.dt = *std::min_element(dt.begin(), dt.end());
    const ErrorNorms errors = l2_errors(*mesh, state, *solution, 0.0);
    const ErrorNorms projection_errors =
        l2_errors(*mesh, project_exact(*mesh, *solution, 0.0), *solution, 0.0);
    result.l2_error = errors.conserved;
    result.l2_projection_error = projection_errors.conserved;
    result.l2_error_k = errors.k;
    result.l2_error_phi5 = errors.phi5;
    const auto counts = setup.base->model().activation_counts();
    result.k_clipped = counts.k_clipped;
    result.production_limited = counts.production_limited;
    result.realizability_clipped = counts.omega_realizability_clipped;
    result.evaluations = counts.evaluations;
    closure_ranges_and_vtk(mesh, state, *solution, 0.0, opts.vtk_error_file, result);
    result.wall_seconds = elapsed();
    return out;
}

}  // namespace dgfem
