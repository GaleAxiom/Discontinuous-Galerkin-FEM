/**
 * @file sst_log_omega_verification.cpp
 * @brief W4 verification cases of the log-omega path: T4 near-wall exact solution, T3
 *        log-omega vs rho*omega equivalence.
 */

#include "dgfem/diagnostics/sst_log_omega_verification.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/diagnostics/ns_manufactured_solution.hpp"
#include "dgfem/diagnostics/sst_consistency_checks.hpp"
#include "dgfem/solver/dg_residual_assembler.hpp"
#include "dgfem/turbulence/sst_boundary.hpp"
#include "dgfem/turbulence/sst_coupled_residual.hpp"
#include "dgfem/utils/vtk_writer.hpp"

#include <cmath>

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>

namespace dgfem {
namespace {

constexpr int kVars = SSTStateLayout::N_VARIABLES;
constexpr double kGamma = 1.4;
constexpr double kPressure = 1.0 / 1.4;

/** Dense LU with partial pivoting; solves A x = b in place (A row-major n x n). */
std::vector<double> dense_solve(std::vector<double> A, std::vector<double> b, int n) {
    for (int c = 0; c < n; ++c) {
        int pivot = c;
        for (int r = c + 1; r < n; ++r) {
            if (std::abs(A[r * n + c]) > std::abs(A[pivot * n + c])) {
                pivot = r;
            }
        }
        if (A[pivot * n + c] == 0.0) {
            throw std::runtime_error("sst near-wall Newton: singular Jacobian");
        }
        if (pivot != c) {
            for (int k = 0; k < n; ++k) {
                std::swap(A[c * n + k], A[pivot * n + k]);
            }
            std::swap(b[c], b[pivot]);
        }
        for (int r = c + 1; r < n; ++r) {
            const double factor = A[r * n + c] / A[c * n + c];
            if (factor == 0.0) {
                continue;
            }
            for (int k = c; k < n; ++k) {
                A[r * n + k] -= factor * A[c * n + k];
            }
            b[r] -= factor * b[c];
        }
    }
    std::vector<double> x(n, 0.0);
    for (int r = n - 1; r >= 0; --r) {
        double value = b[r];
        for (int k = r + 1; k < n; ++k) {
            value -= A[r * n + k] * x[k];
        }
        x[r] = value / A[r * n + r];
    }
    return x;
}

double norm2(const std::vector<double>& v) {
    double sum = 0.0;
    for (double value : v) {
        sum += value * value;
    }
    return std::sqrt(sum);
}

/** Values of all six conserved variables at the element's volume quadrature points. */
std::vector<std::array<double, kVars>> quadrature_states(const DGMesh& mesh, const DView2& c) {
    const DView2& phi = mesh.get_dg_space()->get_volume_basis_values();
    const int n_q = static_cast<int>(phi.extent(0));
    const int n_basis = static_cast<int>(phi.extent(1));
    std::vector<std::array<double, kVars>> values(static_cast<size_t>(n_q));
    for (int q = 0; q < n_q; ++q) {
        values[q].fill(0.0);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < kVars; ++v) {
                values[q][v] += phi(q, i) * c(i, v);
            }
        }
    }
    return values;
}

double decode_log_omega(double column5_specific, SSTOmegaVariable variable, double omega_ref) {
    return variable == SSTOmegaVariable::RHO_LOG_OMEGA ? column5_specific
                                                       : std::log(column5_specific / omega_ref);
}

double column5_specific(double omega, SSTOmegaVariable variable, double omega_ref) {
    return variable == SSTOmegaVariable::RHO_LOG_OMEGA ? std::log(omega / omega_ref) : omega;
}

}  // namespace

std::vector<double> sst_project_quadrature_values(const DGMesh& mesh, int elem_id,
                                                  const std::vector<double>& values) {
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& elem = mesh.get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int n_q = static_cast<int>(weights.extent(0));
    if (static_cast<int>(values.size()) != n_q) {
        throw std::invalid_argument("sst_project_quadrature_values: one value per point");
    }
    std::vector<double> mass(static_cast<size_t>(n_basis * n_basis), 0.0);
    std::vector<double> rhs(static_cast<size_t>(n_basis), 0.0);
    for (int q = 0; q < n_q; ++q) {
        const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            rhs[i] += w * phi(q, i) * values[q];
        }
    }
    return dense_solve(mass, rhs, n_basis);
}

void sst_write_vtk_with_omega(const std::shared_ptr<DGMesh>& mesh,
                              const SSTCoupledSolver::State& state, SSTOmegaVariable variable,
                              double omega_ref, const std::string& filename,
                              int resolution_factor) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    constexpr int n_fields = kVars + 2;
    DView2 flat("sst_vtk_flat", mesh->get_n_elements(), n_basis * n_fields);
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto points = quadrature_states(*mesh, state[e]);
        std::vector<double> omega(points.size());
        std::vector<double> log_omega(points.size());
        for (size_t q = 0; q < points.size(); ++q) {
            const double phi5 =
                points[q][SSTStateLayout::DENSITY_OMEGA] / points[q][SSTStateLayout::DENSITY];
            log_omega[q] = decode_log_omega(phi5, variable, omega_ref);
            omega[q] = omega_ref * std::exp(log_omega[q]);
        }
        const auto omega_c = sst_project_quadrature_values(*mesh, e, omega);
        const auto log_c = sst_project_quadrature_values(*mesh, e, log_omega);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < kVars; ++v) {
                flat(e, i * n_fields + v) = state[e](i, v);
            }
            flat(e, i * n_fields + kVars) = omega_c[i];
            flat(e, i * n_fields + kVars + 1) = log_c[i];
        }
    }
    const std::string column5 =
        variable == SSTOmegaVariable::RHO_LOG_OMEGA ? "rho_log_omega" : "rho_omega";
    VTKWriter::write_flat_matrix_solution(
        mesh, flat, {"rho", "rho_u", "rho_v", "rho_E_mean", "rho_k", column5, "omega", "log_omega"},
        filename, resolution_factor);
}

// ---------------------------------------------------------------------------------------------
// T4
// ---------------------------------------------------------------------------------------------

SSTNearWallResult run_sst_near_wall(const SSTNearWallParameters& prm) {
    if (prm.n_cells < 1 || prm.order < 1 || !(prm.molecular_viscosity > 0.0) ||
        !(prm.delta_d1 > 0.0) || !(prm.omega_ref > 0.0)) {
        throw std::invalid_argument("run_sst_near_wall: invalid parameters");
    }
    const double nu = prm.molecular_viscosity;  // rho = 1
    const double beta =
        prm.force_F1_one ? SSTFrozenMeanModel::beta_inner() : SSTFrozenMeanModel::beta_outer();
    const double omega_wall = sst_wall_omega(nu, prm.delta_d1);
    const double y0 = std::sqrt(6.0 * nu / (beta * omega_wall));
    const auto exact_omega = [nu, beta, y0](double y) {
        return 6.0 * nu / (beta * (y + y0) * (y + y0));
    };
    const SSTOmegaVariable variable = prm.omega_variable;
    const double omega_ref = prm.omega_ref;

    auto mesh = make_unit_square_quad_mesh(1, 0.0, prm.y_stretch, prm.n_cells);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", prm.order), kVars);
    mesh->set_periodic_boundaries("Left", "Right");
    const auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                               DynVec{1.0, 0.0, 0.0, kPressure});
    mesh->set_boundary_condition_euler("Bottom", wall);
    mesh->set_boundary_condition_euler("Top", wall);

    const DGMesh* mesh_ptr = mesh.get();
    const double omega_top = exact_omega(1.0);
    SSTBoundaryProvider boundaries = [mesh_ptr, omega_wall, omega_top](int elem, int face) {
        const auto& fd = mesh_ptr->get_element_face_data(elem, face);
        const bool bottom = row2(fd.quad_points, 0)[1] < 0.5;
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.0; };
        const double omega_b = bottom ? omega_wall : omega_top;
        data.omega_value = [omega_b](const Vec2&) { return omega_b; };
        return data;
    };
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        kGamma, prm.molecular_viscosity, 0.72, 0.9, prm.penalty_prefactor,
        [](const Vec2& x) { return std::max(x[1], 0.0); }, std::move(boundaries), 1.0,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, variable, omega_ref);
    op->set_log_omega_gradient_source(prm.gradient_source);
    SSTFrozenMeanModel model;
    if (prm.force_F1_one) {
        model.set_blending_override_for_testing(1.0);
    }
    op->set_model(model);

    const int n_elem = mesh->get_n_elements();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    SSTCoupledSolver::State state;
    for (int e = 0; e < n_elem; ++e) {
        DView2 c("sst_near_wall_state", n_basis, kVars);
        const auto one = sst_project_scalar(*mesh, e, [](const Vec2&) { return 1.0; });
        const auto phi5 = sst_project_scalar(*mesh, e, [&](const Vec2& x) {
            return column5_specific(exact_omega(x[1]), variable, omega_ref);
        });
        for (int i = 0; i < n_basis; ++i) {
            c(i, SSTStateLayout::DENSITY) = one[i];
            c(i, SSTStateLayout::MEAN_TOTAL_ENERGY) = kPressure / (kGamma - 1.0) * one[i];
            c(i, SSTStateLayout::DENSITY_OMEGA) = phi5[i];  // rho = 1
        }
        state.push_back(c);
    }

    DGResidualAssembler assembler(mesh, op);
    const int n = n_elem * n_basis;
    const auto get_x = [&]() {
        std::vector<double> x(n);
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                x[e * n_basis + i] = state[e](i, SSTStateLayout::DENSITY_OMEGA);
            }
        }
        return x;
    };
    const auto set_x = [&](const std::vector<double>& x) {
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                state[e](i, SSTStateLayout::DENSITY_OMEGA) = x[e * n_basis + i];
            }
        }
    };
    const auto residual = [&](const std::vector<double>& x) {
        set_x(x);
        const auto R = assembler.assemble(state);
        std::vector<double> F(n);
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                F[e * n_basis + i] = R[e](i, SSTStateLayout::DENSITY_OMEGA);
            }
        }
        return F;
    };

    SSTNearWallResult result;
    result.n_cells = prm.n_cells;
    result.order = prm.order;
    result.beta = beta;
    result.omega_wall = omega_wall;
    result.y0 = y0;
    result.h1 = std::expm1(prm.y_stretch / prm.n_cells) / std::expm1(prm.y_stretch);

    std::vector<double> x = get_x();
    std::vector<double> F = residual(x);
    result.initial_residual = norm2(F);
    double f_norm = result.initial_residual;
    const double f_reference = std::max(f_norm, 1.0e-300);
    for (int it = 0; it < prm.max_newton_iterations; ++it) {
        if (f_norm <= prm.newton_relative_tolerance * f_reference ||
            f_norm <= prm.newton_absolute_tolerance) {
            result.converged = true;
            break;
        }
        // Coloured FD Jacobian: element e couples to e-1, e, e+1 only (1 x N strip, x periodic).
        std::vector<double> J(static_cast<size_t>(n) * n, 0.0);
        for (int color = 0; color < 3; ++color) {
            for (int i = 0; i < n_basis; ++i) {
                std::vector<double> xp = x;
                std::vector<double> step(n_elem, 0.0);
                for (int e = color; e < n_elem; e += 3) {
                    step[e] = 1.0e-7 * (1.0 + std::abs(x[e * n_basis + i]));
                    xp[e * n_basis + i] += step[e];
                }
                const std::vector<double> Fp = residual(xp);
                for (int e = color; e < n_elem; e += 3) {
                    for (int neighbor = std::max(e - 1, 0); neighbor <= std::min(e + 1, n_elem - 1);
                         ++neighbor) {
                        for (int r = 0; r < n_basis; ++r) {
                            const int row = neighbor * n_basis + r;
                            J[static_cast<size_t>(row) * n + e * n_basis + i] =
                                (Fp[row] - F[row]) / step[e];
                        }
                    }
                }
            }
        }
        std::vector<double> minus_F(n);
        for (int k = 0; k < n; ++k) {
            minus_F[k] = -F[k];
        }
        const std::vector<double> dx = dense_solve(J, minus_F, n);
        double alpha = 1.0;
        bool accepted = false;
        for (int ls = 0; ls < 20; ++ls) {
            std::vector<double> trial = x;
            for (int k = 0; k < n; ++k) {
                trial[k] += alpha * dx[k];
            }
            try {
                const std::vector<double> F_trial = residual(trial);
                const double trial_norm = norm2(F_trial);
                if (std::isfinite(trial_norm) && trial_norm < f_norm) {
                    x = trial;
                    F = F_trial;
                    f_norm = trial_norm;
                    accepted = true;
                    break;
                }
            } catch (const std::exception&) {
                // Inadmissible trial (e.g. rho*omega <= 0 on the rho*omega path): shorten.
            }
            alpha *= 0.5;
        }
        result.newton_iterations = it + 1;
        if (!accepted) {
            break;  // stagnated at round-off level
        }
    }
    // Converged: relative decrease reached, or stagnation at the FD-Jacobian round-off floor.
    if (f_norm <= prm.newton_relative_tolerance * f_reference ||
        f_norm <= prm.newton_absolute_tolerance) {
        result.converged = true;
    }
    set_x(x);
    result.final_residual = f_norm;

    // Errors at the volume quadrature points.
    const auto& weights = mesh->get_dg_space()->get_volume_quad()->weights;
    double err_lw = 0.0;
    double err_omega = 0.0;
    double norm_omega = 0.0;
    result.F1_min = std::numeric_limits<double>::infinity();
    result.F1_max = -std::numeric_limits<double>::infinity();
    for (int e = 0; e < n_elem; ++e) {
        const auto& elem = mesh->get_element_data(e);
        const auto points = quadrature_states(*mesh, state[e]);
        for (size_t q = 0; q < points.size(); ++q) {
            const Vec2 xq = row2(elem.quad_points_vol, static_cast<int>(q));
            const double w = weights[q] * std::abs(elem.J_det_vol(static_cast<int>(q), 0));
            const double rho = points[q][SSTStateLayout::DENSITY];
            const double lw = decode_log_omega(points[q][SSTStateLayout::DENSITY_OMEGA] / rho,
                                               variable, omega_ref);
            const double omega = omega_ref * std::exp(lw);
            const double omega_e = exact_omega(xq[1]);
            const double lw_e = std::log(omega_e / omega_ref);
            err_lw += w * (lw - lw_e) * (lw - lw_e);
            err_omega += w * (omega - omega_e) * (omega - omega_e);
            norm_omega += w * omega_e * omega_e;
            result.max_error_log_omega = std::max(result.max_error_log_omega, std::abs(lw - lw_e));
            result.profile.push_back({xq[1], lw, lw_e, omega, omega_e});
            if (std::isfinite(omega) && omega > 0.0) {
                SSTFrozenMeanState s;  // k = 0: F1 from the model (or the hook)
                s.density = rho;
                s.turbulent_kinetic_energy = 0.0;
                s.specific_dissipation_rate = omega;
                s.molecular_viscosity = prm.molecular_viscosity;
                s.wall_distance = std::max(xq[1], 1.0e-8);
                const double F1 = model.evaluate(s).coefficients.F1;
                result.F1_min = std::min(result.F1_min, F1);
                result.F1_max = std::max(result.F1_max, F1);
            }
        }
    }
    result.l2_error_log_omega = std::sqrt(err_lw);
    result.l2_error_omega_relative = std::sqrt(err_omega / norm_omega);
    std::sort(result.profile.begin(), result.profile.end(),
              [](const SSTProfileSample& a, const SSTProfileSample& b) { return a.y < b.y; });

    // Wall-trace deficit lw_wall - lw_h(0), averaged over the wall-face quadrature points.
    for (const auto& [elem_id, face_id] : mesh->get_boundary_faces()) {
        const auto& fd = mesh->get_element_face_data(elem_id, face_id);
        if (row2(fd.quad_points, 0)[1] > 0.5) {
            continue;
        }
        double sum = 0.0;
        const int n_fq = static_cast<int>(fd.phi.extent(0));
        for (int q = 0; q < n_fq; ++q) {
            double rho = 0.0;
            double c5 = 0.0;
            for (int i = 0; i < n_basis; ++i) {
                rho += fd.phi(q, i) * state[elem_id](i, SSTStateLayout::DENSITY);
                c5 += fd.phi(q, i) * state[elem_id](i, SSTStateLayout::DENSITY_OMEGA);
            }
            sum += decode_log_omega(c5 / rho, variable, omega_ref);
        }
        result.wall_trace_deficit = std::log(omega_wall / omega_ref) - sum / n_fq;
    }
    result.mesh = mesh;
    result.state = state;
    return result;
}

// ---------------------------------------------------------------------------------------------
// T3
// ---------------------------------------------------------------------------------------------

SSTEquivalenceResult run_sst_equivalence(const SSTEquivalenceParameters& prm) {
    if (prm.n_cells < 1 || prm.order < 1 || !(prm.t_final > 0.0) || !(prm.cfl > 0.0)) {
        throw std::invalid_argument("run_sst_equivalence: invalid parameters");
    }
    const bool full = prm.which == SSTEquivalenceCase::FULL;
    const double mu = full ? 1.0e-3 : 1.0e-8;
    const double pi2 = 2.0 * M_PI;
    const auto omega0 = [full, pi2](const Vec2& x) {
        return (full ? 2.0 : 4.0) * (1.0 + 0.5 * std::sin(pi2 * x[0]) * std::sin(pi2 * x[1]));
    };
    const auto k0 = [full, pi2](const Vec2& x) {
        return full ? 0.02 * (1.0 + 0.5 * std::cos(pi2 * x[0]) * std::sin(pi2 * x[1])) : 0.0;
    };
    const double ux = prm.velocity_x;
    const double uy = prm.velocity_y;

    auto mesh = make_unit_square_quad_mesh(prm.n_cells);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", prm.order), kVars);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");
    const int n_elem = mesh->get_n_elements();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    SSTBoundaryProvider no_boundaries = [](int, int) -> SSTTurbulenceBoundaryData {
        throw std::logic_error("SST equivalence mesh must be fully periodic");
    };

    struct Path {
        SSTOmegaVariable variable;
        std::shared_ptr<SSTCoupledResidualOperator> op;
        std::unique_ptr<SSTCoupledSolver> solver;
        SSTCoupledSolver::State state;
    };
    std::vector<Path> paths;
    for (const SSTOmegaVariable variable :
         {SSTOmegaVariable::RHO_LOG_OMEGA, SSTOmegaVariable::RHO_OMEGA}) {
        Path path;
        path.variable = variable;
        path.op = std::make_shared<SSTCoupledResidualOperator>(
            kGamma, mu, 0.72, 0.9, 5.0, [d = prm.wall_distance](const Vec2&) { return d; },
            no_boundaries, 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, variable,
            prm.omega_ref);
        path.solver = std::make_unique<SSTCoupledSolver>(mesh, path.op);
        for (int e = 0; e < n_elem; ++e) {
            DView2 c("sst_equivalence_state", n_basis, kVars);
            const auto one = sst_project_scalar(*mesh, e, [](const Vec2&) { return 1.0; });
            const auto k = sst_project_scalar(*mesh, e, k0);
            const auto phi5 = sst_project_scalar(*mesh, e, [&](const Vec2& x) {
                return column5_specific(omega0(x), variable, prm.omega_ref);
            });
            for (int i = 0; i < n_basis; ++i) {
                c(i, SSTStateLayout::DENSITY) = one[i];
                c(i, SSTStateLayout::MOMENTUM_X) = ux * one[i];
                c(i, SSTStateLayout::MOMENTUM_Y) = uy * one[i];
                c(i, SSTStateLayout::MEAN_TOTAL_ENERGY) =
                    (kPressure / (kGamma - 1.0) + 0.5 * (ux * ux + uy * uy)) * one[i];
                c(i, SSTStateLayout::DENSITY_K) = k[i];
                c(i, SSTStateLayout::DENSITY_OMEGA) = phi5[i];
            }
            path.state.push_back(c);
        }
        paths.push_back(std::move(path));
    }

    SSTEquivalenceResult result;
    result.n_cells = prm.n_cells;
    result.order = prm.order;
    result.h = 1.0 / prm.n_cells;
    const double speed = std::hypot(ux, uy) + std::sqrt(kGamma * kPressure);
    double dt = prm.cfl * result.h / ((2.0 * prm.order + 1.0) * speed);
    for (const auto& path : paths) {
        dt = std::min(dt, 0.5 * path.solver->max_stable_dt(path.state, 1.0));
    }
    result.n_steps = static_cast<int>(std::ceil(prm.t_final / dt));
    result.dt = prm.t_final / result.n_steps;
    const std::vector<double> dts(static_cast<size_t>(n_elem), result.dt);
    for (auto& path : paths) {
        path.solver->reset_step_control_stats();
        for (int step = 0; step < result.n_steps; ++step) {
            path.state = path.solver->advance(path.state, dts);
        }
    }
    result.realizability_activations =
        paths[0].solver->step_control_stats().omega_realizability_clipped;

    const auto& weights = mesh->get_dg_space()->get_volume_quad()->weights;
    const double beta2 = SSTFrozenMeanModel::beta_outer();
    const double t = prm.t_final;
    double d_omega = 0.0;
    double d_k = 0.0;
    double n_omega = 0.0;
    double n_k = 0.0;
    double e_log = 0.0;
    double e_rw = 0.0;
    for (int e = 0; e < n_elem; ++e) {
        const auto& elem = mesh->get_element_data(e);
        const auto log_points = quadrature_states(*mesh, paths[0].state[e]);
        const auto rw_points = quadrature_states(*mesh, paths[1].state[e]);
        for (size_t q = 0; q < log_points.size(); ++q) {
            const double w = weights[q] * std::abs(elem.J_det_vol(static_cast<int>(q), 0));
            const auto& a = log_points[q];
            const auto& b = rw_points[q];
            const double omega_log = prm.omega_ref * std::exp(a[SSTStateLayout::DENSITY_OMEGA] /
                                                              a[SSTStateLayout::DENSITY]);
            const double omega_rw = b[SSTStateLayout::DENSITY_OMEGA] / b[SSTStateLayout::DENSITY];
            const double k_log = a[SSTStateLayout::DENSITY_K] / a[SSTStateLayout::DENSITY];
            const double k_rw = b[SSTStateLayout::DENSITY_K] / b[SSTStateLayout::DENSITY];
            d_omega += w * (omega_log - omega_rw) * (omega_log - omega_rw);
            d_k += w * (k_log - k_rw) * (k_log - k_rw);
            n_omega += w * omega_rw * omega_rw;
            n_k += w * k_rw * k_rw;
            if (!full) {
                const Vec2 xq = row2(elem.quad_points_vol, static_cast<int>(q));
                const Vec2 foot{xq[0] - ux * t, xq[1] - uy * t};
                const double w0 = omega0(foot);
                const double exact = w0 / (1.0 + beta2 * w0 * t);
                e_log += w * (omega_log - exact) * (omega_log - exact);
                e_rw += w * (omega_rw - exact) * (omega_rw - exact);
            }
        }
    }
    result.omega_difference = std::sqrt(d_omega / n_omega);
    result.k_difference = n_k > 0.0 ? std::sqrt(d_k / n_k) : 0.0;
    if (!full) {
        result.omega_error_log = std::sqrt(e_log / n_omega);
        result.omega_error_rho_omega = std::sqrt(e_rw / n_omega);
    }
    return result;
}

}  // namespace dgfem
