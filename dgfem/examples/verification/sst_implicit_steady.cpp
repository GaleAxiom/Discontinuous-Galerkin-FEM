/**
 * @file sst_implicit_steady.cpp
 * @brief W5b acceptance driver for the pseudo-transient continuation (PTC) Newton steady solver
 * on the coupled six-state SST discretisation (log-omega path).
 *
 * Usage: sst_implicit_steady <out_dir> <case> [key=value ...]
 *
 * case = channel: body-forced periodic channel strip [0, dx] x [0, 2] (one element in x), both
 *   walls no-slip isothermal (T_w from the reference header), fixed D6 wall omega
 *   (Delta_d1+ = 0.1), geometric wall grading with n_half cells per half channel and first cell
 *   height y1_plus / Re_tau, p = order. The start is the L2 projection of the exact 1D reference
 *   of the same model (tools/sst_channel_1d.py --compressible, CSV given by ref=...). Keys:
 *   ref, re_tau (100), n_half (12), y1_plus (3), order (2), dx (0.1), cfl0 (1), max_steps (200),
 *   rel_tol (1e-10), jac_age (1), linear (klu|gmres), time_limit (500 s),
 *   fixed_dt (0: off; > 0 also runs SSTCoupledSolver::advance_implicit at this dt for
 *   fixed_steps (20) steps from the same start: the pre-W5b fixed-dt backward Euler path).
 *   k_ic_factor (1), omega_ic_factor (1): scale the projected k / omega of the start (to exercise
 *   the local |delta log omega| <= ln 10 trust region from a worse start).
 *   Writes channel_history.csv (PTC), channel_fixed_dt_history.csv, channel_profile.csv,
 *   channel_summary.csv (closure counts of the solve only), channel_kclip.csv (per PTC step: D7
 *   k clips over all evaluations of the step and in one evaluation at the accepted state, and the
 *   closure points with k < 0 and their wall distance) and channel_kneg_points.csv (the k < 0
 *   points at steps 0, 1 and every 5th step).
 *
 * case = mms: implicit-vs-explicit steady agreement on the unit square (n x n, p = order) with
 *   the W7 manufactured SST fields frozen at t = 0 and the STEADY forcing
 *   S = div(F_inv - F_visc) - S_model (no dU/dt term), all sides far field with the exact data.
 *   PTC to rel_tol (1e-12), then explicit SSPRK3 with local time steps
 *   cfl_exp * local_max_stable_dt(cfl = 1) (cfl_exp 0.8) until the same normalised criterion
 *   reaches exp_tol (1e-11) or exp_max_steps (200000) / time_limit. Keys: n (4), order (1),
 *   rel_tol, exp_tol, cfl_exp, exp_max_steps, time_limit (500 s). Writes mms_ptc_history.csv,
 *   mms_explicit_history.csv, mms_summary.csv (state difference per variable).
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/ns_manufactured_solution.hpp>
#include <dgfem/diagnostics/sst_consistency_checks.hpp>
#include <dgfem/diagnostics/sst_manufactured_solution.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/solver/pseudo_transient_newton.hpp>
#include <dgfem/solver/steady_convergence.hpp>
#include <dgfem/time_integration/time_integrator_base.hpp>
#include <dgfem/turbulence/sst_boundary.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <filesystem>

#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace dgfem;

namespace {

using State = std::vector<DView2>;
constexpr int kVars = SSTStateLayout::N_VARIABLES;

struct Args {
    std::map<std::string, std::string> values;
    [[nodiscard]] double num(const std::string& key, double fallback) const {
        const auto it = values.find(key);
        if (it == values.end()) {
            return fallback;
        }
        size_t used = 0;
        const double value = std::stod(it->second, &used);
        if (used != it->second.size()) {
            throw std::invalid_argument("bad number for " + key + ": '" + it->second + "'");
        }
        return value;
    }
    [[nodiscard]] std::string str(const std::string& key, const std::string& fallback) const {
        const auto it = values.find(key);
        return it == values.end() ? fallback : it->second;
    }
};

// ---------------------------------------------------------------------------------------------
// Channel
// ---------------------------------------------------------------------------------------------

struct Reference {
    std::vector<double> y, u, k, omega, rho, T;
    double t_wall = 1.0;

    static Reference read(const std::string& path) {
        std::ifstream in(path);
        if (!in) {
            throw std::runtime_error("cannot open reference " + path);
        }
        Reference r;
        std::string line;
        const std::regex tw(R"(T_w = ([0-9.eE+-]+))");
        while (std::getline(in, line)) {
            if (line.empty()) {
                continue;
            }
            if (line.front() == '#') {
                std::smatch m;
                if (std::regex_search(line, m, tw)) {
                    r.t_wall = std::stod(m[1]);
                }
                continue;
            }
            std::stringstream fields(line);
            std::string token;
            std::vector<double> row;
            try {
                while (std::getline(fields, token, ',')) {
                    row.push_back(std::stod(token));
                }
            } catch (const std::exception&) {
                continue;  // header
            }
            if (row.size() < 14) {
                continue;
            }
            r.y.push_back(row[0]);
            r.u.push_back(row[2]);
            r.k.push_back(row[4]);
            r.omega.push_back(row[6]);
            r.rho.push_back(row[12]);
            r.T.push_back(row[13]);
        }
        if (r.y.size() < 2) {
            throw std::runtime_error("reference has < 2 rows");
        }
        return r;
    }

    static double interp(const std::vector<double>& x, const std::vector<double>& f, double q) {
        q = std::clamp(q, x.front(), x.back());
        const auto it = std::upper_bound(x.begin(), x.end(), q);
        if (it == x.end()) {
            return f.back();
        }
        const size_t i = static_cast<size_t>(std::max<std::ptrdiff_t>(it - x.begin() - 1, 0));
        const double t = (q - x[i]) / (x[i + 1] - x[i]);
        return f[i] + t * (f[i + 1] - f[i]);
    }

    /** {u, k, omega, rho/rho_w, T/T_w} at y in [0, 2] (mirrored; omega interpolated in log). */
    [[nodiscard]] std::array<double, 5> at(double y_full) const {
        const double yh = std::min(y_full, 2.0 - y_full);
        return {interp(y, u, yh), std::max(interp(y, k, yh), 0.0), log_interp(yh),
                interp(y, rho, yh), interp(y, T, yh)};
    }
    [[nodiscard]] double log_interp(double yh) const {
        yh = std::clamp(yh, y.front(), y.back());
        const auto it = std::upper_bound(y.begin(), y.end(), yh);
        if (it == y.end()) {
            return omega.back();
        }
        const size_t i = static_cast<size_t>(std::max<std::ptrdiff_t>(it - y.begin() - 1, 0));
        const double t = (yh - y[i]) / (y[i + 1] - y[i]);
        return std::exp(std::log(omega[i]) + t * (std::log(omega[i + 1]) - std::log(omega[i])));
    }
};

/** 1 x (2 n_half) strip [0, dx] x [0, 2], geometric grading from both walls. */
std::shared_ptr<DGMesh> make_channel_strip(double dx, int n_half, double h1) {
    // Solve h1 (r^n - 1)/(r - 1) = 1 for the growth ratio r.
    double lo = 1.0 + 1e-12;
    double hi = 10.0;
    auto total = [&](double r) { return h1 * (std::pow(r, n_half) - 1.0) / (r - 1.0); };
    if (h1 * n_half >= 1.0) {
        throw std::invalid_argument("first cell too thick for n_half cells");
    }
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        (total(mid) < 1.0 ? lo : hi) = mid;
    }
    const double r = 0.5 * (lo + hi);
    std::vector<double> ys{0.0};
    double h = h1;
    for (int j = 0; j < n_half; ++j) {
        ys.push_back(ys.back() + h);
        h *= r;
    }
    ys.back() = 1.0;
    for (int j = n_half - 1; j >= 0; --j) {
        ys.push_back(2.0 - ys[j]);
    }
    const int ny = 2 * n_half;
    DView2 vertices("vertices", 2 * (ny + 1), 2);
    auto vid = [](int i, int j) { return 2 * j + i; };
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= 1; ++i) {
            set_row2(vertices, vid(i, j), Vec2{i * dx, ys[j]});
        }
    }
    IView2 elements("elements", ny, 4);
    for (int j = 0; j < ny; ++j) {
        const int ids[4] = {vid(0, j), vid(1, j), vid(1, j + 1), vid(0, j + 1)};
        for (int k = 0; k < 4; ++k) {
            elements(j, k) = ids[k];
        }
    }
    std::map<std::string, int> tags = {{"Bottom", 1}, {"Right", 2}, {"Top", 3}, {"Left", 4}};
    std::map<int, std::vector<std::pair<int, int>>> edges;
    edges[1].push_back({vid(0, 0), vid(1, 0)});
    edges[3].push_back({vid(0, ny), vid(1, ny)});
    for (int j = 0; j < ny; ++j) {
        edges[2].push_back({vid(1, j), vid(1, j + 1)});
        edges[4].push_back({vid(0, j), vid(0, j + 1)});
    }
    IView1 element_tags("element_tags", ny);
    return std::make_shared<DGMesh>(vertices, elements, element_tags, tags, edges);
}

State project_channel(const std::shared_ptr<DGMesh>& mesh, const Reference& ref, double gamma,
                      double omega_ref, double k_factor, double omega_factor) {
    State state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 c("channel_state", mesh->get_dg_space()->get_basis()->get_n_basis(), kVars);
        for (int v = 0; v < kVars; ++v) {
            const auto coeffs = sst_project_scalar(*mesh, e, [&](const Vec2& x) {
                const auto q = ref.at(x[1]);
                const double rho = q[3];
                const double p = rho * q[4] * ref.t_wall;
                const std::array<double, kVars> U{rho,
                                                  rho * q[0],
                                                  0.0,
                                                  p / (gamma - 1.0) + 0.5 * rho * q[0] * q[0],
                                                  rho * k_factor * q[1],
                                                  rho * std::log(omega_factor * q[2] / omega_ref)};
                return U[v];
            });
            for (size_t i = 0; i < coeffs.size(); ++i) {
                c(i, v) = coeffs[i];
            }
        }
        state.push_back(c);
    }
    return state;
}

struct Channel {
    Reference ref;
    double re_tau = 0.0;
    int order = 0;
    double gamma = 1.4;
    double omega_ref = 1.0;
    double omega_wall = 0.0;
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<SSTCoupledResidualOperator> op;
    std::unique_ptr<SSTCoupledSolver> solver;
    State u0;
};

/** Channel strip, operator, solver and the projected 1D-reference start (shared by the cases). */
Channel make_channel(const Args& args) {
    const std::string ref_path = args.str("ref", "");
    const Reference ref = Reference::read(ref_path);
    const double re_tau = args.num("re_tau", 100.0);
    const int n_half = static_cast<int>(args.num("n_half", 12));
    const double y1_plus = args.num("y1_plus", 3.0);
    const int order = static_cast<int>(args.num("order", 2));
    const double dx = args.num("dx", 0.1);
    const double gamma = 1.4;
    const double mu = 1.0 / re_tau;
    const double omega_ref = 1.0;
    const double omega_wall = sst_wall_omega(mu, 0.1 * mu);  // D6: Delta_d1+ = 0.1

    auto mesh = make_channel_strip(dx, n_half, y1_plus / re_tau);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), kVars);
    mesh->set_periodic_boundaries("Left", "Right");
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         Vec4{1.0, 0.0, 0.0, ref.t_wall});
    wall->set_isothermal_wall_temperature(ref.t_wall);
    mesh->set_boundary_condition_euler("Bottom", wall);
    mesh->set_boundary_condition_euler("Top", wall);
    SSTBoundaryProvider walls = [omega_wall](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.0; };
        data.omega_value = [omega_wall](const Vec2&) { return omega_wall; };
        return data;
    };
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        gamma, mu, 0.72, 0.9, 5.0, [](const Vec2& x) { return std::min(x[1], 2.0 - x[1]); },
        std::move(walls), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_LOG_OMEGA, omega_ref, /*body_force_x=*/1.0);
    auto solver = std::make_unique<SSTCoupledSolver>(mesh, op);
    const double k_factor = args.num("k_ic_factor", 1.0);
    const double omega_factor = args.num("omega_ic_factor", 1.0);
    const State u0 = project_channel(mesh, ref, gamma, omega_ref, k_factor, omega_factor);
    Channel ch{ref, re_tau, order, gamma, omega_ref, omega_wall, mesh, op, std::move(solver), u0};
    return ch;
}

/** Writes a per-element modal state (text, full precision) with a step counter. */
void write_state(const std::filesystem::path& path, const State& s, long long step) {
    std::ofstream f(path);
    f << std::setprecision(17) << step << " " << s.size() << " " << s[0].extent(0) << " "
      << s[0].extent(1) << "\n";
    for (const auto& e : s) {
        for (int i = 0; i < static_cast<int>(e.extent(0)); ++i) {
            for (int v = 0; v < static_cast<int>(e.extent(1)); ++v) {
                f << e(i, v) << (v + 1 < static_cast<int>(e.extent(1)) ? " " : "\n");
            }
        }
    }
    if (!f) {
        throw std::runtime_error("cannot write state " + path.string());
    }
}

State read_state(const std::filesystem::path& path, long long* step) {
    std::ifstream f(path);
    long long st = 0;
    size_t n_elem = 0;
    int n_basis = 0;
    int n_vars = 0;
    if (!(f >> st >> n_elem >> n_basis >> n_vars)) {
        throw std::runtime_error("cannot read state " + path.string());
    }
    State s;
    for (size_t e = 0; e < n_elem; ++e) {
        DView2 c("restart_state", n_basis, n_vars);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                if (!(f >> c(i, v))) {
                    throw std::runtime_error("truncated state " + path.string());
                }
            }
        }
        s.push_back(c);
    }
    if (step != nullptr) {
        *step = st;
    }
    return s;
}

/** k = rho k / rho at every closure point (volume + face traces): {count<0, points, min k}. */
struct KScan {
    int negative = 0;
    int points = 0;
    double min_k = std::numeric_limits<double>::infinity();
    double y_min_k = 0.0;
};
KScan scan_k(const DGMesh& mesh, const State& s) {
    KScan out;
    const auto& phi_vol = mesh.get_dg_space()->get_volume_basis_values();
    auto point_k = [](const DView2& c, const DView2& phi, int q) {
        double rho = 0.0;
        double rk = 0.0;
        for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
            rho += phi(q, i) * c(i, SSTStateLayout::DENSITY);
            rk += phi(q, i) * c(i, SSTStateLayout::DENSITY_K);
        }
        return rk / rho;
    };
    auto note = [&out](double k, double y) {
        ++out.points;
        out.negative += k < 0.0 ? 1 : 0;
        if (k < out.min_k) {
            out.min_k = k;
            out.y_min_k = y;
        }
    };
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const auto& elem = mesh.get_element_data(e);
        for (int q = 0; q < static_cast<int>(phi_vol.extent(0)); ++q) {
            note(point_k(s[e], phi_vol, q), elem.quad_points_vol(q, 1));
        }
        for (int f = 0; f < 4; ++f) {
            const FaceData& fd = mesh.get_face_data(e, f);
            for (int q = 0; q < static_cast<int>(fd.phi.extent(0)); ++q) {
                note(point_k(s[e], fd.phi, q), fd.quad_points(q, 1));
            }
        }
    }
    return out;
}

int run_channel(const std::filesystem::path& out, const Args& args) {
    Channel ch = make_channel(args);
    const Reference& ref = ch.ref;
    const double re_tau = ch.re_tau;
    const int order = ch.order;
    const double gamma = ch.gamma;
    const double omega_ref = ch.omega_ref;
    const double omega_wall = ch.omega_wall;
    const auto& mesh = ch.mesh;
    const auto& op = ch.op;
    SSTCoupledSolver& solver = *ch.solver;
    const State& u0 = ch.u0;

    PseudoTransientConfig config;
    config.cfl_initial = args.num("cfl0", 1.0);
    config.max_steps = static_cast<int>(args.num("max_steps", 200));
    config.criterion.relative_tol = args.num("rel_tol", 1.0e-10);
    config.jacobian_max_age = static_cast<int>(args.num("jac_age", 1));
    config.linear_solver =
        args.str("linear", "klu") == "gmres" ? PTCLinearSolver::GMRES_ILU : PTCLinearSolver::KLU2;
    config.time_limit_seconds = args.num("time_limit", 500.0);
    config.max_residual_growth = args.num("max_growth", config.max_residual_growth);
    config.verbose = true;
    std::cout << "channel Re_tau=" << re_tau << " elements=" << mesh->get_n_elements()
              << " p=" << order << " dofs=" << mesh->get_n_elements() * u0[0].extent(0) * kVars
              << " T_w=" << ref.t_wall << " omega_wall=" << omega_wall << std::endl;
    solver.reset_step_control_stats();
    // Per-step D7 diagnostics (item 4): k_clipped accumulated by the solver during the step
    // (every residual evaluation: trial states and the finite-difference Jacobian probes), the
    // count of ONE residual evaluation at the accepted state, and a scan of k = rho k / rho at
    // the points where the closure is evaluated (volume quadrature points and each element's
    // face-trace quadrature points), with the y-range of the negative ones.
    std::ofstream kclip(out / "channel_kclip.csv");
    kclip << "step,solver_evaluations,solver_k_clipped,single_eval_evaluations,"
             "single_eval_k_clipped,n_points,n_vol_neg,n_face_neg,min_k,y_min_neg,y_max_neg,"
             "yplus_max_neg,elements_with_neg\n"
          << std::setprecision(10);
    std::ofstream kpoints(out / "channel_kneg_points.csv");
    kpoints << "step,element,kind,y,k\n" << std::setprecision(12);
    const auto& model = op->model();
    SSTModelActivationCounts last = model.activation_counts();
    SSTModelActivationCounts diagnostic{};  // counts of the extra diagnostic evaluations
    PseudoTransientProblem problem = solver.make_pseudo_transient_problem();
    problem.on_accepted_step = [&](int step, const State& s) {
        const SSTModelActivationCounts now = model.activation_counts();
        (void)solver.compute_rhs(s);
        const SSTModelActivationCounts after = model.activation_counts();
        diagnostic.evaluations += after.evaluations - now.evaluations;
        diagnostic.k_clipped += after.k_clipped - now.k_clipped;
        diagnostic.production_limited += after.production_limited - now.production_limited;
        diagnostic.omega_realizability_clipped +=
            after.omega_realizability_clipped - now.omega_realizability_clipped;
        const auto& phi_vol = mesh->get_dg_space()->get_volume_basis_values();
        long long n_points = 0;
        int n_vol_neg = 0;
        int n_face_neg = 0;
        double min_k = std::numeric_limits<double>::infinity();
        double y_lo = std::numeric_limits<double>::quiet_NaN();
        double y_hi = y_lo;
        double yplus_hi = y_lo;
        std::string elements;
        auto point_k = [&](const DView2& c, const DView2& phi, int q) {
            double rho = 0.0;
            double rk = 0.0;
            for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                rho += phi(q, i) * c(i, SSTStateLayout::DENSITY);
                rk += phi(q, i) * c(i, SSTStateLayout::DENSITY_K);
            }
            return rk / rho;
        };
        auto note = [&](int e, const char* kind, double y, double k) {
            min_k = std::min(min_k, k);
            if (k < 0.0) {
                const double wall_y = std::min(y, 2.0 - y);
                y_lo = std::isnan(y_lo) ? wall_y : std::min(y_lo, wall_y);
                y_hi = std::isnan(y_hi) ? wall_y : std::max(y_hi, wall_y);
                yplus_hi = y_hi * re_tau;
                const std::string tag = std::to_string(e);
                if (elements.find(" " + tag + " ") == std::string::npos) {
                    elements += " " + tag + " ";
                }
                const bool dump = step <= 1 || step % 5 == 0;
                if (dump) {
                    kpoints << step << "," << e << "," << kind << "," << y << "," << k << "\n";
                }
            }
        };
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const auto& elem = mesh->get_element_data(e);
            for (int q = 0; q < static_cast<int>(phi_vol.extent(0)); ++q) {
                const double k = point_k(s[e], phi_vol, q);
                ++n_points;
                n_vol_neg += k < 0.0 ? 1 : 0;
                note(e, "vol", elem.quad_points_vol(q, 1), k);
            }
            for (int f = 0; f < 4; ++f) {
                const FaceData& fd = mesh->get_face_data(e, f);
                for (int q = 0; q < static_cast<int>(fd.phi.extent(0)); ++q) {
                    const double k = point_k(s[e], fd.phi, q);
                    ++n_points;
                    n_face_neg += k < 0.0 ? 1 : 0;
                    note(e, "face", fd.quad_points(q, 1), k);
                }
            }
        }
        kclip << step << "," << now.evaluations - last.evaluations << ","
              << now.k_clipped - last.k_clipped << "," << after.evaluations - now.evaluations << ","
              << after.k_clipped - now.k_clipped << "," << n_points << "," << n_vol_neg << ","
              << n_face_neg << "," << min_k << "," << y_lo << "," << y_hi << "," << yplus_hi
              << ",\"" << elements << "\"\n";
        last = after;
    };
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    kclip.flush();
    write_state(out / "channel_ptc_state.txt", r.state, r.steps);
    r.write_csv((out / "channel_history.csv").string());
    // Closure counts of the solve itself (the per-step diagnostic evaluations subtracted).
    SSTModelActivationCounts solve_counts = model.activation_counts();
    solve_counts.evaluations -= diagnostic.evaluations;
    solve_counts.k_clipped -= diagnostic.k_clipped;
    solve_counts.production_limited -= diagnostic.production_limited;
    solve_counts.omega_realizability_clipped -= diagnostic.omega_realizability_clipped;
    SSTStepControlStats stats;
    stats.set_closure_counts(solve_counts);

    // Optional pre-W5b comparison: fixed-dt backward Euler (advance_implicit) from the same start.
    double fixed_orders = 0.0;
    int fixed_steps_done = 0;
    double fixed_seconds = 0.0;
    const double fixed_dt = args.num("fixed_dt", 0.0);
    if (fixed_dt > 0.0) {
        const int fixed_steps = static_cast<int>(args.num("fixed_steps", 20));
        const auto t0 = std::chrono::steady_clock::now();
        SteadyResidualMonitor monitor(config.criterion);
        auto norms = [&](const State& s) {
            return SteadyResidualMonitor::per_equation_l2(solver.compute_rhs(s));
        };
        monitor.record(0, norms(u0));
        State s = u0;
        const std::vector<double> dts(u0.size(), fixed_dt);
        ImplicitEulerNewtonConfig newton;
        newton.max_newton_iters = 12;
        newton.newton_tol_rel = 1.0e-5;
        for (int n = 1; n <= fixed_steps; ++n) {
            try {
                s = solver.advance_implicit(s, dts, newton);
            } catch (const std::exception& e) {
                std::cout << "fixed-dt step " << n << " failed: " << e.what() << std::endl;
                break;
            }
            monitor.record(n, norms(s));
            fixed_steps_done = n;
            std::cout << "FIXED dt=" << fixed_dt << " step " << n
                      << " rel=" << monitor.history().back().max_relative << std::endl;
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >
                config.time_limit_seconds) {
                break;
            }
        }
        fixed_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        fixed_orders = monitor.orders_dropped();
        monitor.write_csv((out / "channel_fixed_dt_history.csv").string());
    }

    // Profile at the volume quadrature points (x-invariant flow).
    {
        std::ofstream prof(out / "channel_profile.csv");
        prof << "y,u,k,omega,T,u_ref,k_ref,omega_ref,T_ref\n" << std::setprecision(12);
        const auto space = mesh->get_dg_space();
        const DView2& phi = space->get_volume_basis_values();
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const auto& elem = mesh->get_element_data(e);
            for (int q = 0; q < static_cast<int>(phi.extent(0)); ++q) {
                std::array<double, kVars> U{};
                for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                    for (int v = 0; v < kVars; ++v) {
                        U[v] += phi(q, i) * r.state[e](i, v);
                    }
                }
                const double y = elem.quad_points_vol(q, 1);
                const double u = U[1] / U[0];
                const double p = (gamma - 1.0) * (U[3] - 0.5 * U[0] * u * u);
                const auto qr = ref.at(y);
                prof << y << "," << u << "," << U[4] / U[0] << ","
                     << omega_ref * std::exp(U[5] / U[0]) << "," << p / U[0] << "," << qr[0] << ","
                     << qr[1] << "," << qr[2] << "," << qr[4] * ref.t_wall << "\n";
            }
        }
    }
    std::ofstream sum(out / "channel_summary.csv");
    sum << "re_tau,elements,order,dofs,converged,stop_reason,steps,rejected,jacobian_refreshes,"
           "residual_evaluations,numeric_factorizations,symbolic_factorizations,wall_s,"
           "orders_dropped,final_max_relative,closure_evaluations,k_clipped,production_limited,"
           "realizability_clipped,"
           "fixed_dt,fixed_steps,fixed_orders,fixed_wall_s\n";
    sum << re_tau << "," << mesh->get_n_elements() << "," << order << ","
        << mesh->get_n_elements() * u0[0].extent(0) * kVars << "," << r.converged << ","
        << r.stop_reason << "," << r.steps << "," << r.rejected_steps << "," << r.jacobian_refreshes
        << "," << r.residual_evaluations << "," << r.numeric_factorizations << ","
        << r.symbolic_factorizations << "," << r.wall_seconds << "," << r.orders_dropped << ","
        << r.history.back().residual.max_relative << "," << stats.closure_evaluations << ","
        << stats.k_clipped << "," << stats.production_limited << ","
        << stats.omega_realizability_clipped << "," << fixed_dt << "," << fixed_steps_done << ","
        << fixed_orders << "," << fixed_seconds << "\n";
    std::cout << "CHANNEL converged=" << r.converged << " (" << r.stop_reason
              << ") steps=" << r.steps << " orders=" << r.orders_dropped
              << " jac=" << r.jacobian_refreshes << " evals=" << r.residual_evaluations
              << " wall=" << r.wall_seconds << "s fixed_dt_orders=" << fixed_orders << " in "
              << fixed_steps_done << " steps" << std::endl;
    return r.converged ? 0 : 3;
}

/** Flat copy (global_dof = (e * n_basis + i) * n_vars + v). */
std::vector<double> flat_of(const State& s) {
    std::vector<double> f;
    for (const auto& e : s) {
        for (int i = 0; i < static_cast<int>(e.extent(0)); ++i) {
            for (int v = 0; v < static_cast<int>(e.extent(1)); ++v) {
                f.push_back(e(i, v));
            }
        }
    }
    return f;
}

/**
 * case = channel_explicit: explicit SSPRK3 with LOCAL time steps (dt_e =
 * local_max_stable_dt(cfl_exp = 0.8), admissibility bound as in SSTCoupledSolver::advance) from the
 * SAME projected 1D-reference start as the channel case, independent of the PTC result, until the
 * same mass-weighted normalised criterion reaches exp_tol (1e-10) or exp_max_steps / time_limit
 * (seconds, default 540). Restart: restart_in=<state file> continues from a written state (its
 * initial residual norms are read from <state file>.r0 so the relative criterion keeps the original
 * reference); the final state is always written to <out>/channel_explicit_state.txt (+ .r0).
 * ptc_state=<file> (channel_ptc_state.txt of a channel run) adds the per-variable difference to
 * channel_explicit_summary.csv. History (every 500 steps) is APPENDED to
 * channel_explicit_history.csv.
 */
int run_channel_explicit(const std::filesystem::path& out, const Args& args) {
    Channel ch = make_channel(args);
    SSTCoupledSolver& solver = *ch.solver;
    const PseudoTransientProblem problem = solver.make_pseudo_transient_problem();
    const double cfl_exp = args.num("cfl_exp", 0.8);
    const double time_limit = args.num("time_limit", 540.0);
    const long long max_steps = static_cast<long long>(args.num("exp_max_steps", 1.0e9));
    SteadyConvergenceCriterion crit;
    crit.relative_tol = args.num("exp_tol", 1.0e-10);
    crit.equation_scales = problem.equation_scales(ch.u0);
    SteadyResidualMonitor monitor(crit);
    auto norms = [&](const State& rhs) {
        return SteadyResidualMonitor::per_equation_mass_l2(flat_of(rhs), kVars,
                                                           problem.mass_matrices);
    };
    State s = ch.u0;
    long long step0 = 0;
    std::vector<double> r0;
    const std::string restart_in = args.str("restart_in", "");
    if (!restart_in.empty()) {
        s = read_state(restart_in, &step0);
        std::ifstream f(restart_in + ".r0");
        double value = 0.0;
        while (f >> value) {
            r0.push_back(value);
        }
        if (static_cast<int>(r0.size()) != kVars) {
            throw std::runtime_error("missing/invalid " + restart_in + ".r0");
        }
    } else {
        r0 = norms(solver.compute_rhs(ch.u0));
    }
    monitor.record(0, r0);
    const bool fresh = restart_in.empty();
    std::ofstream hist(out / "channel_explicit_history.csv",
                       fresh ? std::ios::trunc : std::ios::app);
    hist << std::scientific << std::setprecision(10);
    if (fresh) {
        hist << "step,wall_s,max_relative,scaled_l2";
        for (int v = 0; v < kVars; ++v) {
            hist << ",r_" << v;
        }
        hist << "\n";
    }
    const auto t0 = std::chrono::steady_clock::now();
    long long step = step0;
    const SteadyResidualRecord* rec = nullptr;
    // SSPRK3 with local dt, the stage-0 residual shared with the monitor (3 residual
    // evaluations per step); admissibility as in SSTCoupledSolver::advance.
    SSPRK3TimeIntegrator ssprk3;
    ResidualContext ctx;
    ctx.rhs_func = [&solver](const State& u) { return solver.compute_rhs(u); };
    ctx.max_physical_step = [&solver](const State& u, const State& d) {
        return solver.max_admissible_step(u, d);
    };
    for (;; ++step) {
        ctx.rhs_at_u_n = solver.compute_rhs(s);
        const State& rhs = ctx.rhs_at_u_n;
        rec = &monitor.record(static_cast<int>(step), norms(rhs));
        const double elapsed =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const bool stop = rec->converged || step >= max_steps || elapsed > time_limit ||
                          !std::isfinite(rec->max_relative);
        if (step % 500 == 0 || stop) {
            hist << step << "," << elapsed << "," << rec->max_relative << "," << rec->scaled_l2;
            for (double value : rec->per_equation) {
                hist << "," << value;
            }
            hist << "\n";
            hist.flush();
        }
        if (step % 20000 == 0 || stop) {
            std::cout << "EXPLICIT step " << step << " rel=" << rec->max_relative
                      << " t=" << elapsed << std::endl;
        }
        if (stop) {
            break;
        }
        const std::vector<double> dt = solver.local_max_stable_dt(s, cfl_exp);
        s = ssprk3.step(s, dt, ctx);
    }
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    write_state(out / "channel_explicit_state.txt", s, step);
    {
        std::ofstream f(out / "channel_explicit_state.txt.r0");
        f << std::setprecision(17);
        for (double value : r0) {
            f << value << "\n";
        }
    }
    const KScan k = scan_k(*ch.mesh, s);
    std::ofstream sum(out / "channel_explicit_summary.csv");
    sum << "segment_start,final_step,segment_wall_s,converged,final_max_relative,k_negative_points,"
           "k_points,min_k,y_min_k";
    std::array<double, kVars> maxdiff{};
    std::array<double, kVars> reldiff{};
    std::array<double, kVars> l2rel{};
    const std::string ptc_path = args.str("ptc_state", "");
    if (!ptc_path.empty()) {
        const State p = read_state(ptc_path, nullptr);
        std::array<double, kVars> scale{};
        State d;
        for (size_t e = 0; e < s.size(); ++e) {
            DView2 c("diff", s[e].extent(0), kVars);
            for (int i = 0; i < static_cast<int>(s[e].extent(0)); ++i) {
                for (int v = 0; v < kVars; ++v) {
                    c(i, v) = s[e](i, v) - p[e](i, v);
                    maxdiff[v] = std::max(maxdiff[v], std::abs(c(i, v)));
                    scale[v] = std::max(scale[v], std::abs(p[e](i, v)));
                }
            }
            d.push_back(c);
        }
        const auto dn =
            SteadyResidualMonitor::per_equation_mass_l2(flat_of(d), kVars, problem.mass_matrices);
        const auto pn =
            SteadyResidualMonitor::per_equation_mass_l2(flat_of(p), kVars, problem.mass_matrices);
        for (int v = 0; v < kVars; ++v) {
            reldiff[v] = maxdiff[v] / scale[v];
            // rho v ~ 0: relative to the momentum magnitude (same scales as the residual norm).
            l2rel[v] = dn[v] / crit.equation_scales[v];
            (void)pn;
        }
        for (int v = 0; v < kVars; ++v) {
            sum << ",maxcoef_rel_" << v;
        }
        for (int v = 0; v < kVars; ++v) {
            sum << ",l2_rel_" << v;
        }
    }
    sum << "\n"
        << std::setprecision(10) << step0 << "," << step << "," << seconds << "," << rec->converged
        << "," << rec->max_relative << "," << k.negative << "," << k.points << "," << k.min_k << ","
        << k.y_min_k;
    if (!ptc_path.empty()) {
        for (int v = 0; v < kVars; ++v) {
            sum << "," << reldiff[v];
        }
        for (int v = 0; v < kVars; ++v) {
            sum << "," << l2rel[v];
        }
    }
    sum << "\n";
    std::cout << "CHANNEL_EXPLICIT steps " << step0 << "->" << step << " rel=" << rec->max_relative
              << " converged=" << rec->converged << " wall=" << seconds
              << "s k<0 points=" << k.negative << "/" << k.points << " min_k=" << k.min_k
              << std::endl;
    return rec->converged ? 0 : 3;
}

// ---------------------------------------------------------------------------------------------
// MMS: implicit vs explicit
// ---------------------------------------------------------------------------------------------

/** Base SST residual plus the steady manufactured forcing div(F_inv - F_visc) - S_model. */
class SteadyForcedSSTOperator final : public DGResidualOperator {
public:
    SteadyForcedSSTOperator(std::shared_ptr<SSTCoupledResidualOperator> base,
                            std::shared_ptr<const SSTManufacturedSolution> solution)
        : base_(std::move(base)), solution_(std::move(solution)) {}
    [[nodiscard]] int get_n_vars() const noexcept override { return kVars; }
    void prepare_residual(const std::vector<DView2>& state, const DGMesh& mesh) const override {
        base_->prepare_residual(state, mesh);
    }
    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& state,
                                         const ElementData& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override {
        DView2 R = base_->volume_residual(elem_id, state, elem_data, dg_space);
        const DView1& weights = dg_space->get_volume_quad()->weights;
        const DView2& phi = dg_space->get_volume_basis_values();
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const auto t = solution_->terms(row2(elem_data.quad_points_vol, q), 0.0);
            const double w = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
            for (int i = 0; i < static_cast<int>(R.extent(0)); ++i) {
                for (int v = 0; v < kVars; ++v) {
                    R(i, v) += w * phi(q, i) * (t.flux_divergence[v] - t.model_source[v]);
                }
            }
        }
        return R;
    }
    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const override {
        return base_->interior_face_residual(elem_L, elem_R, state_L, state_R, face_data_L,
                                             face_data_R, std::move(dg_space), permutation);
    }
    [[nodiscard]] DView2
    boundary_face_residual(int elem_id, int face_id, const DView2& state, const FaceData& face_data,
                           std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                           std::shared_ptr<DGSpace> dg_space) const override {
        return base_->boundary_face_residual(elem_id, face_id, state, face_data,
                                             std::move(mean_boundary), std::move(dg_space));
    }

private:
    std::shared_ptr<SSTCoupledResidualOperator> base_;
    std::shared_ptr<const SSTManufacturedSolution> solution_;
};

int run_mms(const std::filesystem::path& out, const Args& args) {
    const int n = static_cast<int>(args.num("n", 4));
    const int order = static_cast<int>(args.num("order", 1));
    SSTManufacturedParameters prm;
    prm.omega_variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    auto solution = std::make_shared<const SSTManufacturedSolution>(prm);
    auto mesh = make_unit_square_quad_mesh(n);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), kVars);
    const auto far_field =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, [solution](const Vec2& x) {
            const auto q = solution->primitive(x, 0.0);
            return DynVec{q[0], q[1], q[2], q[3]};
        });
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, far_field);
    }
    SSTBoundaryProvider boundaries = [solution](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [solution](const Vec2& x) { return solution->primitive(x, 0.0)[4]; };
        data.omega_value = [solution](const Vec2& x) { return solution->primitive(x, 0.0)[5]; };
        return data;
    };
    auto base = std::make_shared<SSTCoupledResidualOperator>(
        prm.gamma, prm.molecular_viscosity, prm.prandtl, prm.turbulent_prandtl, 5.0,
        [solution](const Vec2& x) { return solution->wall_distance(x); }, std::move(boundaries),
        1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, prm.omega_variable,
        prm.omega_ref);
    auto forced = std::make_shared<SteadyForcedSSTOperator>(base, solution);
    SSTCoupledSolver base_solver(mesh, base);
    DGResidualAssembler assembler(mesh, forced);
    const std::vector<DView2> mass_inverse = assembler.assemble_mass_inverse_blocks();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    auto rhs = [&](const State& U) {
        const State R = assembler.assemble(U);
        State outv(R.size());
        for (size_t e = 0; e < R.size(); ++e) {
            outv[e] = DView2("mms_rhs", n_basis, kVars);
            gemm('N', 'N', 1.0, mass_inverse[e], R[e], 0.0, outv[e]);
        }
        return outv;
    };
    State u0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 c("mms_state", n_basis, kVars);
        for (int v = 0; v < kVars; ++v) {
            const auto coeffs = sst_project_scalar(
                *mesh, e, [&](const Vec2& x) { return solution->conserved(x, 0.0)[v]; });
            for (int i = 0; i < n_basis; ++i) {
                c(i, v) = coeffs[i];
            }
        }
        u0.push_back(c);
    }
    // Start away from the steady state (the projection is already close): perturb every
    // coefficient by a smooth relative amount so both solvers have something to converge.
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        for (int v = 0; v < kVars; ++v) {
            u0[e](0, v) *= 1.0 + 0.02 * std::sin(1.7 * e + v);
        }
    }

    PseudoTransientProblem problem = base_solver.make_pseudo_transient_problem();
    problem.rhs = rhs;
    PseudoTransientConfig config;
    config.criterion.relative_tol = args.num("rel_tol", 1.0e-12);
    config.max_steps = 300;
    config.time_limit_seconds = args.num("time_limit", 500.0);
    config.verbose = true;
    const PseudoTransientResult r = PseudoTransientNewtonSolver(config).solve(problem, u0);
    r.write_csv((out / "mms_ptc_history.csv").string());

    // Explicit SSPRK3, local time stepping.
    const double exp_tol = args.num("exp_tol", 1.0e-11);
    const double cfl_exp = args.num("cfl_exp", 0.8);
    const int exp_max_steps = static_cast<int>(args.num("exp_max_steps", 200000));
    SteadyConvergenceCriterion crit;
    crit.relative_tol = exp_tol;
    SteadyResidualMonitor monitor(crit);
    SSPRK3TimeIntegrator ssprk3;
    ResidualContext ctx;
    ctx.rhs_func = rhs;
    ctx.max_physical_step = [&](const State& s, const State& d) {
        return base_solver.max_admissible_step(s, d);
    };
    State s = u0;
    const auto t0 = std::chrono::steady_clock::now();
    int step = 0;
    for (;; ++step) {
        ctx.rhs_at_u_n = rhs(s);
        const auto& rec =
            monitor.record(step, SteadyResidualMonitor::per_equation_l2(ctx.rhs_at_u_n));
        const double elapsed =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (step % 2000 == 0) {
            std::cout << "EXPLICIT step " << step << " rel=" << rec.max_relative << " t=" << elapsed
                      << std::endl;
        }
        if (rec.converged || step >= exp_max_steps || elapsed > config.time_limit_seconds) {
            break;
        }
        std::vector<double> dt = base_solver.local_max_stable_dt(s, 1.0);
        for (double& value : dt) {
            value *= cfl_exp;
        }
        s = ssprk3.step(s, dt, ctx);
    }
    const double exp_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    monitor.write_csv((out / "mms_explicit_history.csv").string());

    // State difference per conserved variable (max over coefficients, and relative to the
    // variable's max |coefficient 0|).
    std::array<double, kVars> diff{};
    std::array<double, kVars> scale{};
    for (size_t e = 0; e < s.size(); ++e) {
        for (int v = 0; v < kVars; ++v) {
            scale[v] = std::max(scale[v], std::abs(r.state[e](0, v)));
            for (int i = 0; i < n_basis; ++i) {
                diff[v] = std::max(diff[v], std::abs(r.state[e](i, v) - s[e](i, v)));
            }
        }
    }
    std::ofstream sum(out / "mms_summary.csv");
    sum << "n,order,ptc_converged,ptc_steps,ptc_jacobian_refreshes,ptc_residual_evals,ptc_wall_s,"
           "ptc_orders,ptc_final_rel,exp_converged,exp_steps,exp_residual_evals,exp_wall_s,"
           "exp_final_rel";
    for (int v = 0; v < kVars; ++v) {
        sum << ",maxdiff_" << v << ",reldiff_" << v;
    }
    sum << "\n" << std::setprecision(10);
    sum << n << "," << order << "," << r.converged << "," << r.steps << "," << r.jacobian_refreshes
        << "," << r.residual_evaluations << "," << r.wall_seconds << "," << r.orders_dropped << ","
        << r.history.back().residual.max_relative << "," << monitor.converged() << "," << step
        << "," << 3 * step + step + 1 << "," << exp_seconds << ","
        << monitor.history().back().max_relative;
    for (int v = 0; v < kVars; ++v) {
        sum << "," << diff[v] << "," << diff[v] / scale[v];
    }
    sum << "\n";
    std::cout << "MMS ptc steps=" << r.steps << " orders=" << r.orders_dropped
              << " evals=" << r.residual_evaluations << " wall=" << r.wall_seconds
              << "s | explicit steps=" << step << " rel=" << monitor.history().back().max_relative
              << " wall=" << exp_seconds << "s | max rel diff:";
    for (int v = 0; v < kVars; ++v) {
        std::cout << " " << diff[v] / scale[v];
    }
    std::cout << std::endl;
    return (r.converged && monitor.converged()) ? 0 : 3;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    if (argc < 3) {
        std::cerr << "usage: sst_implicit_steady <out_dir> channel|channel_explicit|mms [key=value "
                     "...]\n";
        return 2;
    }
    try {
        const std::filesystem::path out(argv[1]);
        std::filesystem::create_directories(out);
        Args args;
        for (int a = 3; a < argc; ++a) {
            const std::string kv = argv[a];
            const auto eq = kv.find('=');
            if (eq == std::string::npos) {
                throw std::invalid_argument("expected key=value, got " + kv);
            }
            args.values[kv.substr(0, eq)] = kv.substr(eq + 1);
        }
        const std::string which = argv[2];
        if (which == "channel") {
            return run_channel(out, args);
        }
        if (which == "channel_explicit") {
            return run_channel_explicit(out, args);
        }
        if (which == "mms") {
            return run_mms(out, args);
        }
        throw std::invalid_argument("unknown case " + which);
    } catch (const std::exception& e) {
        std::cerr << "sst_implicit_steady failed: " << e.what() << std::endl;
        return 1;
    }
}
