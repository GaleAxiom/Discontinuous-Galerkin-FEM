/**
 * @file sa_neg_manufactured_solution.cpp
 * @brief Steady manufactured-solution verification of the coupled SA-neg discretisation.
 *
 * The dual-number machinery and the steady pseudo-time driver are copy-adaptations of
 * sst_manufactured_solution.cpp (SST files untouched); the SA-neg closure is a templated copy of
 * SANegModel::evaluate (sa_neg_model.cpp), checked against it in sa_neg_manufactured_solution_test.
 */

#include "dgfem/diagnostics/sa_neg_manufactured_solution.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/diagnostics/ns_manufactured_solution.hpp"
#include "dgfem/diagnostics/sst_consistency_checks.hpp"
#include "dgfem/quadrature/factory.hpp"
#include "dgfem/reference/mapping.hpp"
#include "dgfem/solver/dg_residual_assembler.hpp"
#include "dgfem/solver/ptc_problem_builder.hpp"

#include <cmath>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dgfem {
namespace {

constexpr int kVars = SANegStateLayout::N_VARIABLES;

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

template <class T>
T pow_pos(const T& a, double e) {
    using std::exp;
    using std::log;
    return exp(e * log(a));
}

// ---------------------------------------------------------------------------------------------
// Manufactured fields {rho, u, v, T, nu_tilde, d} (steady; SST MMS mean flow at t = 0)
// ---------------------------------------------------------------------------------------------

enum Field : int { RHO = 0, U = 1, V = 2, TEMP = 3, NT = 4, DIST = 5, N_FIELDS = 6 };

template <class T>
std::array<T, N_FIELDS> fields(const SANegManufacturedParameters& prm, const T& x, const T& y) {
    using std::cos;
    using std::sin;
    const double pi = M_PI;
    const double T0 = 1.0 / prm.gamma;
    std::array<T, N_FIELDS> f;
    f[RHO] = 1.0 + prm.rho_amplitude * sin(pi * x + 0.5) * cos(pi * y + 0.25);
    f[U] = 0.5 + prm.velocity_amplitude * cos(pi * x) * sin(pi * y + 0.3);
    f[V] = 0.15 + prm.velocity_amplitude * sin(pi * x + 0.2) * cos(pi * y);
    f[TEMP] = T0 * (1.0 + 0.1 * cos(pi * x + 0.1) * sin(pi * y + 0.7));
    if (prm.family == SANegManufacturedFamily::POSITIVE) {
        f[NT] = prm.nu_tilde0 *
                (1.0 + prm.nu_tilde_amplitude * sin(0.9 * pi * x + 0.4) * cos(0.8 * pi * y + 0.2));
    } else {
        f[NT] = prm.nu_tilde0 *
                (prm.nu_tilde_offset + sin(1.4 * pi * x - 0.5) * cos(0.8 * pi * y + 0.2));
    }
    f[DIST] = y + prm.wall_offset;
    return f;
}

// ---------------------------------------------------------------------------------------------
// Templated SA-neg closure: a line-by-line copy of SANegModel::evaluate (sa_neg_model.cpp).
// ---------------------------------------------------------------------------------------------

template <class S>
struct ClosureOut {
    S mu_t;
    S diffusion_coefficient;
    S source;
};

template <class S>
ClosureOut<S> sa_neg_closure(const SANegConstants& c, bool include_ft2, const S& rho, const S& nt,
                             double mu, const S& vorticity, const S& wall_distance,
                             const std::array<S, 2>& gn, const std::array<S, 2>& gr) {
    constexpr double kRClip = 10.0;
    const S nu = mu / rho;
    const S chi = nt / nu;
    const S chi3 = chi * chi * chi;
    const S omega = sabs(vorticity);
    const S d = smax(wall_distance, S(SANegModel::kMinWallDistance));
    const double kappa2 = c.kappa * c.kappa;
    const S kd2 = kappa2 * d * d;
    const S nt_over_d2 = (nt / d) * (nt / d);
    const double cv1_3 = c.cv1 * c.cv1 * c.cv1;

    S fn(1.0);
    S P(0.0);
    S D(0.0);
    S mu_t(0.0);
    if (value_of(nt) >= 0.0) {
        const S fv1 = chi3 / (chi3 + cv1_3);
        const S fv2 = 1.0 - chi / (1.0 + chi * fv1);
        using std::exp;
        const S ft2 = include_ft2 ? S(c.ct3 * exp(-c.ct4 * chi * chi)) : S(0.0);

        const S S_bar = nt * fv2 / kd2;
        S S_tilde(0.0);
        if (value_of(S_bar) >= -c.cv2 * value_of(omega)) {
            S_tilde = omega + S_bar;
        } else {
            S_tilde = omega + omega * (c.cv2 * c.cv2 * omega + c.cv3 * S_bar) /
                                  ((c.cv3 - 2.0 * c.cv2) * omega - S_bar);
        }
        S r(kRClip);
        const S denom = S_tilde * kd2;
        if (value_of(denom) > 0.0 && value_of(nt) < kRClip * value_of(denom)) {
            r = nt / denom;
        }
        const S r2 = r * r;
        const S r6 = r2 * r2 * r2;
        const S g = r + c.cw2 * (r6 - r);
        const double cw3_6 = std::pow(c.cw3, 6);
        const S g2 = g * g;
        const S g6 = g2 * g2 * g2;
        const S fw = g * pow_pos(S((1.0 + cw3_6) / (g6 + cw3_6)), 1.0 / 6.0);

        P = c.cb1 * (1.0 - ft2) * S_tilde * nt;
        D = (c.cw1() * fw - c.cb1 * ft2 / kappa2) * nt_over_d2;
        mu_t = rho * nt * fv1;  // sa_neg_eddy_viscosity: 0 for nu~ <= 0 (fv1(0) = 0)
    } else {
        fn = (c.cn1 + chi3) / (c.cn1 - chi3);
        P = c.cb1 * (1.0 - c.ct3) * omega * nt;
        D = -c.cw1() * nt_over_d2;
    }
    const S grad_nt2 = gn[0] * gn[0] + gn[1] * gn[1];
    const S grad_rho_dot_grad_nt = gr[0] * gn[0] + gr[1] * gn[1];

    ClosureOut<S> out;
    out.mu_t = mu_t;
    out.diffusion_coefficient = (mu + rho * nt * fn) / c.sigma;
    out.source = rho * P - rho * D + rho * c.cb2 / c.sigma * grad_nt2 -
                 (nu + nt * fn) / c.sigma * grad_rho_dot_grad_nt;
    return out;
}

// ---------------------------------------------------------------------------------------------
// Strong form (SANegCoupledResidualOperator: laminar NS + turbulent stress/heat flux + nu~ eq.)
// ---------------------------------------------------------------------------------------------

template <class S>
struct StrongForm {
    std::array<S, kVars> U;
    std::array<S, kVars> Hx;  ///< F_inv - F_visc, x component
    std::array<S, kVars> Hy;
    std::array<S, kVars> source;
    double mu_t = 0.0;
    double vorticity = 0.0;
};

template <class S>
StrongForm<S> strong_form(const SANegManufacturedParameters& prm, const std::array<S, N_FIELDS>& f,
                          const std::array<S, N_FIELDS>& fx, const std::array<S, N_FIELDS>& fy) {
    const double gamma = prm.gamma;
    const double mu = prm.molecular_viscosity;
    const S& rho = f[RHO];
    const S& u = f[U];
    const S& v = f[V];
    const S& temperature = f[TEMP];
    const S& nt = f[NT];
    const S &ux = fx[U], &uy = fy[U], &vx = fx[V], &vy = fy[V];
    const S &Tx = fx[TEMP], &Ty = fy[TEMP];
    if (!(value_of(rho) > 0.0) || !(value_of(temperature) > 0.0)) {
        throw std::logic_error("SA-neg manufactured solution: rho, T must be positive");
    }
    const S p = rho * temperature;
    const S rhoE = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v);
    const S vorticity = vx - uy;
    const ClosureOut<S> cl =
        sa_neg_closure<S>(prm.constants, prm.include_ft2, rho, nt, mu, vorticity, f[DIST],
                          {fx[NT], fy[NT]}, {fx[RHO], fy[RHO]});
    const S& mu_t = cl.mu_t;
    const S div = ux + vy;
    const S mu_eff = mu + mu_t;
    const S tau_xx = mu_eff * (2.0 * ux - (2.0 / 3.0) * div);
    const S tau_yy = mu_eff * (2.0 * vy - (2.0 / 3.0) * div);
    const S tau_xy = mu_eff * (uy + vx);
    const S conductivity =
        (mu / prm.prandtl + mu_t / prm.turbulent_prandtl) * (gamma / (gamma - 1.0));
    const S qx = -(conductivity * Tx);
    const S qy = -(conductivity * Ty);

    StrongForm<S> out;
    out.U = {rho, rho * u, rho * v, rhoE, rho * nt};
    out.Hx = {rho * u, rho * u * u + p - tau_xx, rho * u * v - tau_xy,
              u * (rhoE + p) - (u * tau_xx + v * tau_xy - qx),
              rho * u * nt - cl.diffusion_coefficient * fx[NT]};
    out.Hy = {rho * v, rho * u * v - tau_xy, rho * v * v + p - tau_yy,
              v * (rhoE + p) - (u * tau_xy + v * tau_yy - qy),
              rho * v * nt - cl.diffusion_coefficient * fy[NT]};
    out.source = {S(0.0), S(0.0), S(0.0), S(0.0), cl.source};
    out.mu_t = value_of(mu_t);
    out.vorticity = value_of(sabs(vorticity));
    return out;
}

using D = D3<double>;
using DD = D3<D>;

StrongForm<D> evaluate_strong_form(const SANegManufacturedParameters& prm, const Vec2& xy) {
    const auto seed = [](double value, int direction) {
        D inner(value, {0.0, 0.0, 0.0});
        inner.d[direction] = 1.0;
        DD outer(inner, {D(0.0), D(0.0), D(0.0)});
        outer.d[direction] = D(1.0);
        return outer;
    };
    const auto f = fields<DD>(prm, seed(xy[0], 0), seed(xy[1], 1));
    std::array<D, N_FIELDS> value;
    std::array<D, N_FIELDS> grad_x;
    std::array<D, N_FIELDS> grad_y;
    for (int i = 0; i < N_FIELDS; ++i) {
        value[i] = f[i].v;
        grad_x[i] = f[i].d[0];
        grad_y[i] = f[i].d[1];
    }
    return strong_form<D>(prm, value, grad_x, grad_y);
}

void validate(const SANegManufacturedParameters& prm) {
    for (double value : {prm.gamma - 1.0, prm.molecular_viscosity, prm.prandtl,
                         prm.turbulent_prandtl, prm.nu_tilde0, prm.wall_offset}) {
        if (!(value > 0.0) || !std::isfinite(value)) {
            throw std::invalid_argument("SA-neg manufactured solution: invalid parameters");
        }
    }
    if (!(prm.nu_tilde_amplitude >= 0.0 && prm.nu_tilde_amplitude < 1.0)) {
        throw std::invalid_argument("SA-neg manufactured solution: amplitude must be in [0, 1)");
    }
}

}  // namespace

std::string to_string(SANegManufacturedFamily family) {
    return family == SANegManufacturedFamily::POSITIVE ? "positive" : "crossing";
}

SANegManufacturedFamily parse_sa_neg_manufactured_family(const std::string& text) {
    if (text == "positive") {
        return SANegManufacturedFamily::POSITIVE;
    }
    if (text == "crossing") {
        return SANegManufacturedFamily::CROSSING;
    }
    throw std::invalid_argument("SA-neg manufactured family must be positive|crossing, got " +
                                text);
}

SANegManufacturedSolution::SANegManufacturedSolution(const SANegManufacturedParameters& parameters)
    : prm_(parameters) {
    validate(prm_);
}

std::array<double, 5> SANegManufacturedSolution::primitive(const Vec2& x) const {
    const auto f = fields<double>(prm_, x[0], x[1]);
    return {f[RHO], f[U], f[V], f[RHO] * f[TEMP], f[NT]};
}

std::array<double, 5> SANegManufacturedSolution::conserved(const Vec2& x) const {
    const auto q = primitive(x);
    const double rho = q[0];
    return {rho, rho * q[1], rho * q[2],
            q[3] / (prm_.gamma - 1.0) + 0.5 * rho * (q[1] * q[1] + q[2] * q[2]), rho * q[4]};
}

SANegManufacturedTerms SANegManufacturedSolution::terms(const Vec2& x) const {
    const StrongForm<D> sf = evaluate_strong_form(prm_, x);
    SANegManufacturedTerms out;
    for (int v = 0; v < kVars; ++v) {
        out.conserved[v] = sf.U[v].v;
        out.flux_divergence[v] = sf.Hx[v].d[0] + sf.Hy[v].d[1];
        out.model_source[v] = sf.source[v].v;
        out.forcing[v] = out.flux_divergence[v] - out.model_source[v];
    }
    out.nu_tilde = out.conserved[4] / out.conserved[0];
    out.mu_t = sf.mu_t;
    out.vorticity = sf.vorticity;
    return out;
}

std::array<double, 5> SANegManufacturedSolution::source(const Vec2& x) const {
    return terms(x).forcing;
}

// ---------------------------------------------------------------------------------------------
// Residual wrapper
// ---------------------------------------------------------------------------------------------

SANegManufacturedResidualOperator::SANegManufacturedResidualOperator(
    std::shared_ptr<SANegCoupledResidualOperator> base,
    std::shared_ptr<const SANegManufacturedSolution> solution, double forcing_scale)
    : base_(std::move(base)), solution_(std::move(solution)), forcing_scale_(forcing_scale) {
    if (!base_ || !solution_) {
        throw std::invalid_argument("SA-neg manufactured operator: null base or solution");
    }
}

void SANegManufacturedResidualOperator::add_forcing(const ElementData& elem_data,
                                                    const std::shared_ptr<DGSpace>& dg_space,
                                                    const DView2& R) const {
    if (forcing_scale_ == 0.0) {
        return;
    }
    const int n_basis = static_cast<int>(R.extent(0));
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const auto S = solution_->source(row2(elem_data.quad_points_vol, q));
        const double w = forcing_scale_ * weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < kVars; ++v) {
                R(i, v) += w * phi(q, i) * S[v];
            }
        }
    }
}

DView2 SANegManufacturedResidualOperator::volume_residual(int elem_id, const DView2& state,
                                                          const ElementData& elem_data,
                                                          std::shared_ptr<DGSpace> dg_space) const {
    DView2 R = base_->volume_residual(elem_id, state, elem_data, dg_space);
    add_forcing(elem_data, dg_space, R);
    return R;
}

void SANegManufacturedResidualOperator::volume_residual_into(
    int elem_id, const DView2& state, const ElementData& elem_data,
    const std::shared_ptr<DGSpace>& dg_space, const DView2& out) const {
    base_->volume_residual_into(elem_id, state, elem_data, dg_space, out);
    add_forcing(elem_data, dg_space, out);
}

// ---------------------------------------------------------------------------------------------
// Driver (copy-adaptation of run_sst_manufactured_steady)
// ---------------------------------------------------------------------------------------------

namespace {

using State = std::vector<DView2>;

State project_exact(const DGMesh& mesh, const SANegManufacturedSolution& solution) {
    const int n_elem = mesh.get_n_elements();
    const int n_basis = mesh.get_dg_space()->get_basis()->get_n_basis();
    State state;
    state.reserve(n_elem);
    for (int e = 0; e < n_elem; ++e) {
        DView2 c("sa_mms_state", n_basis, kVars);
        for (int v = 0; v < kVars; ++v) {
            const auto coefficients = sst_project_scalar(
                mesh, e, [&](const Vec2& x) { return solution.conserved(x)[v]; });
            for (int i = 0; i < n_basis; ++i) {
                c(i, v) = coefficients[i];
            }
        }
        state.push_back(c);
    }
    return state;
}

struct ErrorNorms {
    std::array<double, 5> conserved{};
    double nu_tilde = 0.0;
    double nu_tilde_min = 0.0;
    double nu_tilde_max = 0.0;
    double negative_fraction = 0.0;
};

/** L2 errors on an over-integrated (p+3)^2 Gauss rule (see sst_manufactured_solution.cpp). */
ErrorNorms l2_errors(const DGMesh& mesh, const State& state, const SANegManufacturedSolution& sol) {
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
    norms.nu_tilde_min = std::numeric_limits<double>::infinity();
    norms.nu_tilde_max = -std::numeric_limits<double>::infinity();
    long n_points = 0;
    long n_negative = 0;
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const DView2 vertices = mesh.get_element_vertices(e);
        for (int q = 0; q < n_q; ++q) {
            const MappingData map = mapping->compute_mapping(vertices, row2(rule->points, q));
            std::array<double, 5> Uh{};
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < kVars; ++v) {
                    Uh[v] += phi[q][i] * state[e](i, v);
                }
            }
            const auto Ue = sol.conserved(map.x_phys);
            const double w = rule->weights[q] * std::abs(map.J_T_det);
            for (int v = 0; v < kVars; ++v) {
                norms.conserved[v] += w * (Uh[v] - Ue[v]) * (Uh[v] - Ue[v]);
            }
            const double nt_exact = Ue[4] / Ue[0];
            const double dn = Uh[4] / Uh[0] - nt_exact;
            norms.nu_tilde += w * dn * dn;
            norms.nu_tilde_min = std::min(norms.nu_tilde_min, nt_exact);
            norms.nu_tilde_max = std::max(norms.nu_tilde_max, nt_exact);
            ++n_points;
            n_negative += nt_exact < 0.0 ? 1 : 0;
        }
    }
    for (double& value : norms.conserved) {
        value = std::sqrt(value);
    }
    norms.nu_tilde = std::sqrt(norms.nu_tilde);
    norms.negative_fraction =
        n_points > 0 ? static_cast<double>(n_negative) / static_cast<double>(n_points) : 0.0;
    return norms;
}

/** Per-column L2 norm of a DG field given by its coefficients. */
std::array<double, 5> l2_norms(const DGMesh& mesh, const State& field) {
    const auto space = mesh.get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int n_basis = space->get_basis()->get_n_basis();
    std::array<double, 5> norms{};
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

struct MmsSetup {
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<SANegCoupledResidualOperator> base;
    std::shared_ptr<SANegManufacturedResidualOperator> op;
};

/** Unit-square quad mesh, exact FAR_FIELD mean data and exact Dirichlet/inflow nu~ on all sides,
 *  the coupled SA-neg operator with the analytic wall distance, and the forcing wrapper. */
MmsSetup make_setup(const std::shared_ptr<const SANegManufacturedSolution>& solution, int cells,
                    int order, double distortion, double penalty_prefactor, double forcing_scale) {
    const SANegManufacturedParameters& prm = solution->parameters();
    MmsSetup setup;
    auto mesh = make_unit_square_quad_mesh(cells, distortion);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), kVars);
    const auto far_field =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, [solution](const Vec2& x) {
            const auto q = solution->primitive(x);
            return DynVec{q[0], q[1], q[2], q[3]};  // PRIMITIVE {rho, u, v, p}
        });
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, far_field);
    }
    SANegBoundaryProvider boundaries = [solution](int, int) {
        SANegTurbulenceBoundaryData data;  // Dirichlet nu~ (any sign); inflow takes the same value
        data.diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
        data.value = [solution](const Vec2& x) { return solution->primitive(x)[4]; };
        data.advective_inflow = data.value;
        return data;
    };
    setup.base = std::make_shared<SANegCoupledResidualOperator>(
        prm.gamma, prm.molecular_viscosity, prm.prandtl, prm.turbulent_prandtl, penalty_prefactor,
        [solution](const Vec2& x) { return solution->wall_distance(x); }, std::move(boundaries),
        1.0, SANegCoupledResidualOperator::kDefaultWallDistanceFloor, solution->model());
    setup.op =
        std::make_shared<SANegManufacturedResidualOperator>(setup.base, solution, forcing_scale);
    setup.mesh = mesh;
    return setup;
}

/** h_elem as SSTCoupledSolver::local_stability_rates: shortest vertex-to-vertex distance. */
double element_h(const DGMesh& mesh, int e) {
    const DView2 vertices = mesh.get_element_vertices(e);
    const int n_vertices = static_cast<int>(vertices.extent(0));
    double h = std::numeric_limits<double>::max();
    for (int i = 0; i < n_vertices; ++i) {
        for (int j = i + 1; j < n_vertices; ++j) {
            h = std::min(
                h, std::hypot(vertices(i, 0) - vertices(j, 0), vertices(i, 1) - vertices(j, 1)));
        }
    }
    return h;
}

State mass_inverse_times(const std::vector<DView2>& mass_inverse, const State& R) {
    State out(R.size());
    for (std::size_t e = 0; e < R.size(); ++e) {
        out[e] = DView2("sa_mms_rhs", R[e].extent(0), kVars);
        gemm('N', 'N', 1.0, mass_inverse[e], R[e], 0.0, out[e]);
    }
    return out;
}

}  // namespace

std::array<double, 5>
sa_neg_manufactured_projected_residual(const SANegManufacturedParameters& parameters,
                                       int cells_per_side, int order, double forcing_scale,
                                       double distortion) {
    auto solution = std::make_shared<const SANegManufacturedSolution>(parameters);
    MmsSetup setup = make_setup(solution, cells_per_side, order, distortion, 5.0, forcing_scale);
    DGResidualAssembler assembler(setup.mesh, setup.op);
    const std::vector<DView2> mass_inverse = assembler.assemble_mass_inverse_blocks();
    const State state = project_exact(*setup.mesh, *solution);
    return l2_norms(*setup.mesh, mass_inverse_times(mass_inverse, assembler.assemble(state)));
}

SANegManufacturedSteadyResult
run_sa_neg_manufactured_steady(const SANegManufacturedSteadyOptions& opts) {
    if (opts.cells_per_side < 1 || opts.order < 1 || !(opts.cfl > 0.0) || opts.check_interval < 1 ||
        opts.max_steps < 1 || !(opts.residual_tolerance > 0.0)) {
        throw std::invalid_argument("run_sa_neg_manufactured_steady: invalid options");
    }
    const auto clock_start = std::chrono::steady_clock::now();
    const auto elapsed = [&clock_start] {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - clock_start)
            .count();
    };
    auto solution = std::make_shared<const SANegManufacturedSolution>(opts.solution);
    MmsSetup setup = make_setup(solution, opts.cells_per_side, opts.order, opts.distortion,
                                opts.penalty_prefactor, 1.0);
    setup.base->set_use_lifted_gradients(opts.lifted_model_gradients);
    const auto& mesh = setup.mesh;
    DGResidualAssembler assembler(mesh, setup.op);
    const std::vector<DView2> mass_inverse = assembler.assemble_mass_inverse_blocks();
    const int n_elem = mesh->get_n_elements();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const auto dg_space = mesh->get_dg_space();

    State state = project_exact(*mesh, *solution);
    const State projected = state;
    std::vector<double> dt(n_elem);
    setup.base->prepare_residual(state, *mesh);
    for (int e = 0; e < n_elem; ++e) {
        dt[e] = opts.cfl / setup.base->local_stability_rate(e, state[e], mesh->get_element_data(e),
                                                            dg_space, element_h(*mesh, e));
    }

    const auto rhs = [&](const State& U) {
        return mass_inverse_times(mass_inverse, assembler.assemble(U));
    };
    const auto combine = [&](double a, const State& A, double b, const State& B, double c,
                             const State& L) {
        State out(A.size());
        for (int e = 0; e < n_elem; ++e) {
            out[e] = DView2("sa_mms_stage", n_basis, kVars);
            const double cd = c * dt[e];
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < kVars; ++v) {
                    out[e](i, v) = a * A[e](i, v) + b * B[e](i, v) + cd * L[e](i, v);
                }
            }
        }
        return out;
    };

    SANegManufacturedSteadyResult out;
    out.cells_per_side = opts.cells_per_side;
    out.order = opts.order;
    out.h = 1.0 / opts.cells_per_side;
    out.n_elements = n_elem;
    out.n_dofs = n_elem * n_basis * kVars;
    out.min_dt = *std::min_element(dt.begin(), dt.end());

    State L = rhs(state);
    const auto initial_residual = l2_norms(*mesh, L);
    const auto normalised = [&](const std::array<double, 5>& norms) {
        double r = 0.0;
        for (int v = 0; v < kVars; ++v) {
            if (initial_residual[v] > 0.0) {
                r = std::max(r, norms[v] / initial_residual[v]);
            }
        }
        return r;
    };
    std::ofstream history;
    if (!opts.history_file.empty()) {
        history.open(opts.history_file);
        history.precision(12);
        history << "step,wall_seconds,normalised_residual,err_rho,err_rho_u,err_rho_v,err_rho_E,"
                   "err_rho_nt,err_nt\n";
    }
    double r = 1.0;
    double r_min = 1.0;
    std::vector<double> r_min_history;
    int step = 0;
    const auto write_history = [&](int row_step, const State& U, double row_r) {
        if (!history.is_open()) {
            return;
        }
        const ErrorNorms errors = l2_errors(*mesh, U, *solution);
        history << row_step << ',' << elapsed() << ',' << row_r;
        for (double e : errors.conserved) {
            history << ',' << e;
        }
        history << ',' << errors.nu_tilde << '\n';
    };
    if (opts.solver == SANegManufacturedSolver::PTC) {
        // Newton-PTC on the forced steady problem (sa_flat_plate's gmres_block_ilu + MDF setting).
        const auto base = setup.base;
        PseudoTransientProblem problem = make_mass_inverted_ptc_problem(
            mesh, setup.op,
            [base](int e, const DView2& u_e, const ElementData& data,
                   const std::shared_ptr<DGSpace>& space, double h_elem) {
                return base->local_stability_rate(e, u_e, data, space, h_elem);
            },
            opts.solution.gamma);
        problem.on_accepted_record = [&](const PseudoTransientStep& row, const State& U) {
            r = normalised(l2_norms(*mesh, rhs(U)));
            write_history(row.step, U, r);
            history.flush();
        };
        PseudoTransientConfig ptc = gmres_block_ilu_ptc_config(opts.residual_tolerance);
        ptc.cfl_initial = opts.ptc_cfl0;
        ptc.max_steps = opts.ptc_max_steps;
        ptc.time_limit_seconds = std::max(1.0, opts.max_wall_seconds - elapsed());
        ptc.verbose = opts.ptc_verbose;
        const PseudoTransientResult result = PseudoTransientNewtonSolver(ptc).solve(problem, state);
        state = result.state;
        r = normalised(l2_norms(*mesh, rhs(state)));
        if (!std::isfinite(r)) {
            throw std::runtime_error("run_sa_neg_manufactured_steady: residual is not finite");
        }
        out.converged = result.converged || r <= opts.residual_tolerance;
        step = result.steps;
    }
    while (opts.solver == SANegManufacturedSolver::EXPLICIT) {
        if (step % opts.check_interval == 0) {
            r = normalised(l2_norms(*mesh, L));
            r_min = std::min(r_min, r);
            r_min_history.push_back(r_min);
            write_history(step, state, r);
            if (!std::isfinite(r)) {
                throw std::runtime_error("run_sa_neg_manufactured_steady: residual is not finite");
            }
            if (r <= opts.residual_tolerance) {
                out.converged = true;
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
        const State u1 = combine(1.0, state, 0.0, state, 1.0, L);
        const State u2 = combine(0.75, state, 0.25, u1, 0.25, rhs(u1));
        state = combine(1.0 / 3.0, state, 2.0 / 3.0, u2, 2.0 / 3.0, rhs(u2));
        L = rhs(state);
        ++step;
    }
    out.normalised_residual = r;
    out.n_steps = step;
    const ErrorNorms errors = l2_errors(*mesh, state, *solution);
    const ErrorNorms projection_errors = l2_errors(*mesh, projected, *solution);
    out.l2_error = errors.conserved;
    out.l2_projection_error = projection_errors.conserved;
    out.l2_error_nu_tilde = errors.nu_tilde;
    out.l2_projection_error_nu_tilde = projection_errors.nu_tilde;
    out.nu_tilde_min = errors.nu_tilde_min;
    out.nu_tilde_max = errors.nu_tilde_max;
    out.negative_fraction = errors.negative_fraction;
    out.wall_seconds = elapsed();
    return out;
}

}  // namespace dgfem
