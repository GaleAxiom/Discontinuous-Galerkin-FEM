/**
 * @file sst_lifted_model_gradient_test.cpp
 * @brief W9: the SST model state (strain, vorticity, divergence, realizability, F2/mu_t limiter,
 * production limiter) uses the LIFTED velocity gradient (sst.model_velocity_gradient = lifted,
 * the default) computed in prepare_residual; the SIPG stress/heat flux keep the broken gradient.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/ns_manufactured_solution.hpp>
#include <dgfem/diagnostics/sst_consistency_checks.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/solver/element_adjacency.hpp>
#include <dgfem/time_integration/colored_fd_jacobian.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>

#include <algorithm>
#include <array>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

constexpr double kGamma = 1.4;
constexpr double kPi2 = 2.0 * M_PI;

/** Primitive {rho, u, v, p, k, omega}. */
using PrimitiveField = std::function<std::array<double, 6>(const Vec2&)>;

std::array<double, 6> sheared(const Vec2& x) {
    return {1.0 + 0.1 * std::sin(kPi2 * x[0]) * std::cos(kPi2 * x[1]),
            0.3 + 0.2 * std::sin(kPi2 * x[1] + 0.3),
            -0.1 + 0.1 * std::sin(kPi2 * x[0] + 0.2),
            1.0 / kGamma,
            0.04 * (1.0 + 0.2 * std::sin(kPi2 * x[0] + 0.4)),
            5.0 * (1.0 + 0.2 * std::cos(kPi2 * x[1] - 0.3))};
}

/** Linear velocity, uniform density: rho, rho u, rho v are exactly projected and continuous. */
std::array<double, 6> linear_velocity(const Vec2& x) {
    return {1.0, 0.3 + 0.4 * x[1], -0.1 + 0.2 * x[0] - 0.1 * x[1], 1.0 / kGamma, 0.04, 5.0};
}

std::array<double, 6> conserved(const std::array<double, 6>& w, SSTOmegaVariable variable) {
    const double rho = w[0];
    const double phi5 = variable == SSTOmegaVariable::RHO_LOG_OMEGA ? std::log(w[5]) : w[5];
    return {rho,        rho * w[1],
            rho * w[2], w[3] / (kGamma - 1.0) + 0.5 * rho * (w[1] * w[1] + w[2] * w[2]),
            rho * w[4], rho * phi5};
}

/** Distorted unit square, FAR_FIELD data = the field's (rho, u, v, p) on every side. */
std::shared_ptr<DGMesh> square_mesh(int n, int order, const PrimitiveField& field) {
    auto mesh = make_unit_square_quad_mesh(n, 0.1);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                              SSTStateLayout::N_VARIABLES);
    const auto far_field =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, [field](const Vec2& x) {
            const auto w = field(x);
            return DynVec{w[0], w[1], w[2], w[3]};
        });
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, far_field);
    }
    return mesh;
}

std::vector<DView2> project(const DGMesh& mesh, const PrimitiveField& field,
                            SSTOmegaVariable variable) {
    const int n_basis = mesh.get_dg_space()->get_basis()->get_n_basis();
    std::vector<DView2> state;
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        DView2 coefficients("w9_state", n_basis, SSTStateLayout::N_VARIABLES);
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            const auto projected = sst_project_scalar(
                mesh, e, [&, v](const Vec2& x) { return conserved(field(x), variable)[v]; });
            for (int i = 0; i < n_basis; ++i) {
                coefficients(i, v) = projected[i];
            }
        }
        state.push_back(coefficients);
    }
    return state;
}

std::shared_ptr<SSTCoupledResidualOperator> make_operator(SSTOmegaVariable variable) {
    SSTBoundaryProvider boundaries = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.04; };
        data.omega_value = [](const Vec2&) { return 5.0; };
        return data;
    };
    // Wall distance 0.05 + y: F1 spans both branches, mu_t/mu ~ 8.
    return std::make_shared<SSTCoupledResidualOperator>(
        kGamma, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2& x) { return 0.05 + x[1]; },
        std::move(boundaries), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, variable,
        1.0);
}

double max_abs(const std::vector<DView2>& a) {
    double m = 0.0;
    for (const auto& e : a) {
        for (int i = 0; i < static_cast<int>(e.extent(0)); ++i) {
            for (int v = 0; v < static_cast<int>(e.extent(1)); ++v) {
                m = std::max(m, std::abs(e(i, v)));
            }
        }
    }
    return m;
}

/** max |a - b| over column v (v < 0: all columns). */
double max_difference(const std::vector<DView2>& a, const std::vector<DView2>& b, int v = -1) {
    double m = 0.0;
    for (size_t e = 0; e < a.size(); ++e) {
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int c = 0; c < static_cast<int>(a[e].extent(1)); ++c) {
                if (v < 0 || c == v) {
                    m = std::max(m, std::abs(a[e](i, c) - b[e](i, c)));
                }
            }
        }
    }
    return m;
}

/** Element mass-matrix inverses by Gauss-Jordan elimination with partial pivoting. */
std::vector<std::vector<std::vector<double>>> exact_mass_inverses(const DGMesh& mesh) {
    const auto space = mesh.get_dg_space();
    const int n = space->get_basis()->get_n_basis();
    const DView1& w = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<std::vector<std::vector<double>>> out;
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const auto& elem = mesh.get_element_data(e);
        std::vector<std::vector<double>> a(n, std::vector<double>(2 * n, 0.0));
        for (int i = 0; i < n; ++i) {
            a[i][n + i] = 1.0;
            for (int j = 0; j < n; ++j) {
                for (int q = 0; q < static_cast<int>(w.extent(0)); ++q) {
                    a[i][j] += w[q] * std::abs(elem.J_det_vol(q, 0)) * phi(q, i) * phi(q, j);
                }
            }
        }
        for (int c = 0; c < n; ++c) {
            int pivot = c;
            for (int r = c + 1; r < n; ++r) {
                if (std::abs(a[r][c]) > std::abs(a[pivot][c])) {
                    pivot = r;
                }
            }
            std::swap(a[c], a[pivot]);
            const double d = a[c][c];
            for (double& value : a[c]) {
                value /= d;
            }
            for (int r = 0; r < n; ++r) {
                if (r != c) {
                    const double f = a[r][c];
                    for (int k = 0; k < 2 * n; ++k) {
                        a[r][k] -= f * a[c][k];
                    }
                }
            }
        }
        std::vector<std::vector<double>> inverse(n, std::vector<double>(n));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                inverse[i][j] = a[i][n + j];
            }
        }
        out.push_back(inverse);
    }
    return out;
}

std::string name_of(SSTOmegaVariable variable) {
    return variable == SSTOmegaVariable::RHO_LOG_OMEGA ? "log" : "rho";
}

const SSTOmegaVariable kVariables[] = {SSTOmegaVariable::RHO_OMEGA,
                                       SSTOmegaVariable::RHO_LOG_OMEGA};

}  // namespace

TEST(SSTLiftedModelGradientTest, DefaultIsLiftedAndTheConfigValuesParse) {
    EXPECT_EQ(make_operator(SSTOmegaVariable::RHO_OMEGA)->model_velocity_gradient(),
              SSTModelVelocityGradient::LIFTED);
    EXPECT_EQ(parse_sst_model_velocity_gradient("lifted"), SSTModelVelocityGradient::LIFTED);
    EXPECT_EQ(parse_sst_model_velocity_gradient("broken"), SSTModelVelocityGradient::BROKEN);
    EXPECT_EQ(to_string(SSTModelVelocityGradient::LIFTED), "lifted");
    EXPECT_EQ(to_string(SSTModelVelocityGradient::BROKEN), "broken");
    EXPECT_THROW(static_cast<void>(parse_sst_model_velocity_gradient("br2")),
                 std::invalid_argument);
}

// The lifted gradient needs neighbour traces: every per-element model evaluation (volume
// residual, point-implicit diagonal, stability rate, channel point data) requires
// prepare_residual with the same state; the solver-level wrappers prepare it themselves.
TEST(SSTLiftedModelGradientTest, ElementModelEvaluationsRequirePrepareWithTheSameState) {
    auto mesh = square_mesh(2, 1, sheared);
    const auto space = mesh->get_dg_space();
    const auto& elem = mesh->get_element_data(0);
    auto op = make_operator(SSTOmegaVariable::RHO_OMEGA);
    auto state = project(*mesh, sheared, SSTOmegaVariable::RHO_OMEGA);
    EXPECT_THROW(static_cast<void>(op->volume_residual(0, state[0], elem, space)),
                 std::logic_error);
    EXPECT_THROW(static_cast<void>(op->source_jacobian_diag(0, state[0], elem, space)),
                 std::logic_error);
    EXPECT_THROW(static_cast<void>(op->local_stability_rate(0, state[0], elem, space, 0.5)),
                 std::logic_error);
    EXPECT_THROW(static_cast<void>(op->channel_point_data(0, state[0], elem, space, 0)),
                 std::logic_error);
    op->prepare_residual(state, *mesh);
    EXPECT_NO_THROW(static_cast<void>(op->volume_residual(0, state[0], elem, space)));
    EXPECT_NO_THROW(static_cast<void>(op->source_jacobian_diag(0, state[0], elem, space)));
    EXPECT_NO_THROW(static_cast<void>(op->local_stability_rate(0, state[0], elem, space, 0.5)));
    EXPECT_NO_THROW(static_cast<void>(op->channel_point_data(0, state[0], elem, space, 0)));
    DView2 changed("changed", state[0].extent(0), state[0].extent(1));
    Kokkos::deep_copy(changed, state[0]);
    changed(1, SSTStateLayout::MOMENTUM_X) += 1.0e-3;
    EXPECT_THROW(static_cast<void>(op->volume_residual(0, changed, elem, space)), std::logic_error);

    // BROKEN reproduces the old behaviour and needs no prepared state.
    auto broken = make_operator(SSTOmegaVariable::RHO_OMEGA);
    broken->set_model_velocity_gradient(SSTModelVelocityGradient::BROKEN);
    EXPECT_NO_THROW(static_cast<void>(broken->volume_residual(0, state[0], elem, space)));
    EXPECT_NO_THROW(static_cast<void>(broken->source_jacobian_diag(0, state[0], elem, space)));

    // The solver wrappers prepare the lift themselves.
    SSTCoupledSolver solver(mesh, make_operator(SSTOmegaVariable::RHO_OMEGA));
    EXPECT_NO_THROW(static_cast<void>(solver.local_stability_rates(state)));
}

// rho, rho u, rho v exactly projected and continuous, far-field data exact: every trace jump
// (and boundary jump) vanishes, so the lifting is zero and LIFTED == BROKEN.
TEST(SSTLiftedModelGradientTest, LiftedEqualsBrokenWithoutVelocityTraceJumps) {
    for (const auto variable : kVariables) {
        auto mesh = square_mesh(3, 2, linear_velocity);
        auto lifted = make_operator(variable);
        auto broken = make_operator(variable);
        broken->set_model_velocity_gradient(SSTModelVelocityGradient::BROKEN);
        const auto state = project(*mesh, linear_velocity, variable);
        const auto a = DGResidualAssembler(mesh, lifted).assemble(state);
        const auto b = DGResidualAssembler(mesh, broken).assemble(state);
        EXPECT_LE(max_difference(a, b), 1.0e-12 * max_abs(a)) << name_of(variable);
        SSTCoupledSolver sa(mesh, lifted);
        SSTCoupledSolver sb(mesh, broken);
        const auto ra = sa.local_stability_rates(state);
        const auto rb = sb.local_stability_rates(state);
        for (size_t e = 0; e < ra.size(); ++e) {
            EXPECT_NEAR(ra[e], rb[e], 1.0e-12 * rb[e]);
        }
    }
}

// With a sheared (non-polynomial) velocity the lift is active: the k / phi5 rows change (through
// P_k = mu_t S^2 etc.) while the continuity row (no model dependence) is unchanged.
TEST(SSTLiftedModelGradientTest, LiftedGradientReachesTheModelButNotTheContinuityRow) {
    for (const auto variable : kVariables) {
        auto mesh = square_mesh(3, 2, sheared);
        auto lifted = make_operator(variable);
        auto broken = make_operator(variable);
        broken->set_model_velocity_gradient(SSTModelVelocityGradient::BROKEN);
        const auto state = project(*mesh, sheared, variable);
        const auto a = DGResidualAssembler(mesh, lifted).assemble(state);
        const auto b = DGResidualAssembler(mesh, broken).assemble(state);
        const double dk = max_difference(a, b, SSTStateLayout::DENSITY_K);
        std::printf("%s: max |R_lifted - R_broken| rho %.3e, rho k %.3e, rho phi5 %.3e, rho u "
                    "%.3e\n",
                    name_of(variable).c_str(), max_difference(a, b, 0), dk,
                    max_difference(a, b, SSTStateLayout::DENSITY_OMEGA),
                    max_difference(a, b, SSTStateLayout::MOMENTUM_X));
        EXPECT_EQ(max_difference(a, b, SSTStateLayout::DENSITY), 0.0);
        EXPECT_GT(dk, 1.0e-8);
        // The diagnostic override takes precedence over the production lift.
        auto overridden = make_operator(variable);
        SSTCoupledResidualOperator::DiagnosticVelocityGradientTable table;
        const auto space = mesh->get_dg_space();
        const int n_q = static_cast<int>(space->get_volume_basis_values().extent(0));
        const int n_basis = space->get_basis()->get_n_basis();
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const auto& elem = mesh->get_element_data(e);
            std::vector<std::array<Vec2, 2>> row(n_q);
            for (int q = 0; q < n_q; ++q) {
                // The broken gradient of u, v at the point (reproduces BROKEN exactly).
                double rho = 0.0;
                double mx = 0.0;
                double my = 0.0;
                Vec2 g_rho{0.0, 0.0};
                Vec2 g_mx{0.0, 0.0};
                Vec2 g_my{0.0, 0.0};
                for (int i = 0; i < n_basis; ++i) {
                    const double phi = space->get_volume_basis_values()(q, i);
                    const Vec2 dphi = row2(elem.dphi_dx_vol, q * n_basis + i);
                    rho += phi * state[e](i, 0);
                    mx += phi * state[e](i, 1);
                    my += phi * state[e](i, 2);
                    g_rho += state[e](i, 0) * dphi;
                    g_mx += state[e](i, 1) * dphi;
                    g_my += state[e](i, 2) * dphi;
                }
                row[q][0] = (1.0 / rho) * (g_mx - (mx / rho) * g_rho);
                row[q][1] = (1.0 / rho) * (g_my - (my / rho) * g_rho);
            }
            table.push_back(row);
        }
        overridden->set_diagnostic_model_velocity_gradient(table);
        const auto c = DGResidualAssembler(mesh, overridden).assemble(state);
        EXPECT_LE(max_difference(c, b), 1.0e-12 * max_abs(b)) << name_of(variable);
    }
}

// Independent construction of the lifted gradient (as in the W7c diagnostic): r_c solves
// M r_c = -sum_f int_f (U_c - U_hat_c) phi n, U_hat = trace average (interior) / far-field datum
// (boundary), for c = rho, rho u, rho v; grad u = (G(rho u) - u G(rho)) / rho with
// G = grad_h + r. Fed through the diagnostic override it must give the production residual.
// The element mass matrix is inverted here by pivoted Gauss elimination: invert_dense
// (kokkos_math.hpp, used by DGResidualAssembler::assemble_mass_inverse_blocks) calls
// KokkosBatched::SerialInverseLU on an unfactored matrix and is NOT the inverse of a non-diagonal
// (distorted-element) mass matrix (|M M^-1 - I| ~ 6e-2 on this mesh).
TEST(SSTLiftedModelGradientTest, ProductionLiftMatchesAnIndependentLifting) {
    for (const auto variable : kVariables) {
        auto mesh = square_mesh(3, 2, sheared);
        const auto space = mesh->get_dg_space();
        const int n_elem = mesh->get_n_elements();
        const int n_basis = space->get_basis()->get_n_basis();
        const DView2& phi = space->get_volume_basis_values();
        const int n_q = static_cast<int>(phi.extent(0));
        const auto state = project(*mesh, sheared, variable);
        auto lifted = make_operator(variable);
        DGResidualAssembler assembler(mesh, lifted);
        const auto mass_inverse = exact_mass_inverses(*mesh);
        std::vector<std::vector<double>> rhs(n_elem, std::vector<double>(n_basis * 6, 0.0));
        const DView1& fw = space->get_face_quad()->weights;
        const auto trace = [&](int e, const FaceData& fd, int q) {
            std::array<double, 3> t{};
            for (int i = 0; i < n_basis; ++i) {
                for (int c = 0; c < 3; ++c) {
                    t[c] += fd.phi(q, i) * state[e](i, c);
                }
            }
            return t;
        };
        const auto add = [&](int e, const FaceData& fd, int q, const std::array<double, 3>& jump,
                             double w) {
            const Vec2 n = to_vec2(fd.normal);
            for (int i = 0; i < n_basis; ++i) {
                for (int c = 0; c < 3; ++c) {
                    for (int d = 0; d < 2; ++d) {
                        rhs[e][i * 6 + 2 * c + d] -= w * jump[c] * fd.phi(q, i) * n[d];
                    }
                }
            }
        };
        for (const auto& face : mesh->get_interior_faces()) {
            const FaceData& fL = mesh->get_element_face_data(face.elem_L, face.face_L);
            const FaceData& fR = mesh->get_element_face_data(face.elem_R, face.face_R);
            for (int q = 0; q < static_cast<int>(fw.extent(0)); ++q) {
                const int qR = face.permutation.extent(0) > 0 ? face.permutation(q) : q;
                const auto a = trace(face.elem_L, fL, q);
                const auto b = trace(face.elem_R, fR, qR);
                const double w = fw[q] * scalar_of(fL.length) * 0.5;
                add(face.elem_L, fL, q,
                    {0.5 * (a[0] - b[0]), 0.5 * (a[1] - b[1]), 0.5 * (a[2] - b[2])}, w);
                add(face.elem_R, fR, qR,
                    {0.5 * (b[0] - a[0]), 0.5 * (b[1] - a[1]), 0.5 * (b[2] - a[2])}, w);
            }
        }
        for (const auto& [e, f] : mesh->get_boundary_faces()) {
            const FaceData& fd = mesh->get_element_face_data(e, f);
            for (int q = 0; q < static_cast<int>(fw.extent(0)); ++q) {
                const auto t = trace(e, fd, q);
                const auto exact = conserved(sheared(row2(fd.quad_points, q)), variable);
                add(e, fd, q, {t[0] - exact[0], t[1] - exact[1], t[2] - exact[2]},
                    fw[q] * scalar_of(fd.length) * 0.5);
            }
        }
        SSTCoupledResidualOperator::DiagnosticVelocityGradientTable table(n_elem);
        for (int e = 0; e < n_elem; ++e) {
            const auto& elem = mesh->get_element_data(e);
            for (int q = 0; q < n_q; ++q) {
                std::array<double, 3> value{};
                std::array<Vec2, 3> grad{};
                for (int i = 0; i < n_basis; ++i) {
                    const Vec2 dphi = row2(elem.dphi_dx_vol, q * n_basis + i);
                    for (int c = 0; c < 3; ++c) {
                        value[c] += phi(q, i) * state[e](i, c);
                        for (int d = 0; d < 2; ++d) {
                            double r = 0.0;
                            for (int j = 0; j < n_basis; ++j) {
                                r += mass_inverse[e][i][j] * rhs[e][j * 6 + 2 * c + d];
                            }
                            grad[c][d] += state[e](i, c) * dphi[d] + phi(q, i) * r;
                        }
                    }
                }
                const double rho = value[0];
                table[e].push_back({(1.0 / rho) * (grad[1] - (value[1] / rho) * grad[0]),
                                    (1.0 / rho) * (grad[2] - (value[2] / rho) * grad[0])});
            }
        }
        auto overridden = make_operator(variable);
        overridden->set_model_velocity_gradient(SSTModelVelocityGradient::BROKEN);
        overridden->set_diagnostic_model_velocity_gradient(table);
        const auto a = assembler.assemble(state);
        const auto b = DGResidualAssembler(mesh, overridden).assemble(state);
        std::printf("%s: max |R_production - R_independent_lift| %.3e (max |R| %.3e)\n",
                    name_of(variable).c_str(), max_difference(a, b), max_abs(a));
        EXPECT_LE(max_difference(a, b), 1.0e-12 * max_abs(a)) << name_of(variable);
    }
}

// The lift couples an element only to its face neighbours (the face-flux stencil), so the
// distance-2 coloured FD Jacobian equals the uncoloured one (every element its own colour).
// The lifted and broken Jacobians differ in the off-diagonal k blocks, so the lift is in it.
TEST(SSTLiftedModelGradientTest, ColoredFDJacobianMatchesUncoloredWithTheLiftedGradient) {
    for (const auto variable : kVariables) {
        auto mesh = square_mesh(4, 1, sheared);
        const int n_elem = mesh->get_n_elements();
        const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
        constexpr int n_vars = SSTStateLayout::N_VARIABLES;
        const auto adjacency = build_face_adjacency(*mesh);
        const auto state = project(*mesh, sheared, variable);
        const auto u = newton_detail::flatten(state, n_basis, n_vars);

        const auto jacobian = [&](SSTModelVelocityGradient mode, bool colored) {
            auto op = make_operator(variable);
            op->set_model_velocity_gradient(mode);
            DGResidualAssembler assembler(mesh, op);
            const FlatResidualFunction F = [&](const std::vector<double>& x) {
                return newton_detail::flatten(
                    assembler.assemble(newton_detail::unflatten(x, n_elem, n_basis, n_vars)),
                    n_basis, n_vars);
            };
            ElementColoring coloring;
            if (colored) {
                coloring = make_distance2_coloring(adjacency);
            } else {
                for (int e = 0; e < n_elem; ++e) {
                    coloring.color.push_back(e);
                    coloring.groups.push_back({e});
                }
            }
            newton_detail::StateVector pert;
            newton_detail::StateVector delta;
            int last = -1;
            newton_detail::NewtonScratch scratch{pert, delta, last};
            ElementBlockJacobian J(adjacency, n_basis, n_vars);
            const auto stats = assemble_colored_fd_jacobian(u, state, F(u), F, coloring, adjacency,
                                                            {}, FDJacobianOptions{}, scratch, J);
            EXPECT_EQ(stats.central_corrections, 0);
            return J;
        };
        const ElementBlockJacobian colored = jacobian(SSTModelVelocityGradient::LIFTED, true);
        const ElementBlockJacobian uncolored = jacobian(SSTModelVelocityGradient::LIFTED, false);
        const ElementBlockJacobian broken = jacobian(SSTModelVelocityGradient::BROKEN, true);
        const int n_local = colored.n_local();
        double j_max = 0.0;
        double color_diff = 0.0;
        double lift_effect = 0.0;  // off-diagonal blocks, k rows
        for (int e = 0; e < n_elem; ++e) {
            const auto& columns = colored.column_elements(e);
            for (int s = 0; s < static_cast<int>(columns.size()); ++s) {
                for (int r = 0; r < n_local; ++r) {
                    for (int k = 0; k < n_local; ++k) {
                        const double a = colored.at(e, s, r, k);
                        j_max = std::max(j_max, std::abs(a));
                        color_diff = std::max(color_diff, std::abs(a - uncolored.at(e, s, r, k)));
                        if (s > 0 && r % n_vars == SSTStateLayout::DENSITY_K) {
                            lift_effect =
                                std::max(lift_effect, std::abs(a - broken.at(e, s, r, k)));
                        }
                    }
                }
            }
        }
        std::printf("%s: max |J| %.3e, max |J_colored - J_uncolored| %.3e, max off-diagonal k-row "
                    "|J_lifted - J_broken| %.3e\n",
                    name_of(variable).c_str(), j_max, color_diff, lift_effect);
        EXPECT_LE(color_diff, 1.0e-6 * j_max) << name_of(variable);
        EXPECT_GT(lift_effect, std::max(1.0e-4 * j_max, 1.0e3 * color_diff)) << name_of(variable);
    }
}
