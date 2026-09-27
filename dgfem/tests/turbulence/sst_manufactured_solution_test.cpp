/**
 * @file sst_manufactured_solution_test.cpp
 * @brief Trimmed W7 MMS gates: scalar gates, all-state MMS, conservation and mu_t -> 0.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/ns_manufactured_solution.hpp>
#include <dgfem/diagnostics/sst_consistency_checks.hpp>
#include <dgfem/diagnostics/sst_manufactured_solution.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

#include <algorithm>
#include <array>
#include <functional>
#include <memory>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

SSTManufacturedOptions scalar_mms_options(SSTManufacturedCase which,
                                          SSTOmegaVariable omega_variable) {
    SSTManufacturedOptions options;
    options.solution.which = which;
    options.solution.omega_variable = omega_variable;
    options.cells_per_side = 2;
    // Two levels at p=1 were pre-asymptotic for this nonlinear coupled closure; p=2
    // resolves the expected DG convergence regime used by this gate.
    options.order = 2;
    options.distortion = 0.08;
    options.t_final = 0.02;
    // Keep temporal error well below the spatial error so this gate measures h-convergence.
    options.max_dt = 0.00025;
    options.cfl = 0.2;
    return options;
}

SSTCoupledSolver::State
project_state(const std::shared_ptr<DGMesh>& mesh,
              const std::function<std::array<double, 6>(const Vec2&)>& exact) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    SSTCoupledSolver::State state;
    state.reserve(mesh->get_n_elements());
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 coefficients("w7_state", n_basis, SSTStateLayout::N_VARIABLES);
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            const auto projected =
                sst_project_scalar(*mesh, e, [&, v](const Vec2& x) { return exact(x)[v]; });
            for (int i = 0; i < n_basis; ++i) {
                coefficients(i, v) = projected[i];
            }
        }
        state.push_back(coefficients);
    }
    return state;
}

std::shared_ptr<SSTCoupledResidualOperator> make_periodic_operator(SSTOmegaVariable omega_variable,
                                                                   double wall_distance = 10.0) {
    SSTBoundaryProvider no_boundaries = [](int, int) -> SSTTurbulenceBoundaryData { return {}; };
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [wall_distance](const Vec2&) { return wall_distance; },
        std::move(no_boundaries), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        omega_variable, 1.0);
}

}  // namespace

TEST(SSTManufacturedSolutionTest, Gate3KOnlyMmsHasSpatialConvergence) {
    auto coarse_options =
        scalar_mms_options(SSTManufacturedCase::K_ONLY, SSTOmegaVariable::RHO_LOG_OMEGA);
    auto fine_options = coarse_options;
    fine_options.cells_per_side = 4;

    const auto coarse = run_sst_manufactured(coarse_options);
    const auto fine = run_sst_manufactured(fine_options);

    ASSERT_GT(coarse.l2_error_k, 0.0);
    ASSERT_GT(fine.l2_error_k, 0.0);
    const double rate = std::log(coarse.l2_error_k / fine.l2_error_k) / std::log(2.0);
    EXPECT_GT(rate, 1.2) << "coarse=" << coarse.l2_error_k << " fine=" << fine.l2_error_k
                         << " projection=" << fine.l2_projection_error[4]
                         << " steps=" << coarse.n_steps << "/" << fine.n_steps;
    EXPECT_LT(fine.l2_error_k, 0.2);
    EXPECT_GT(coarse.F1_max, coarse.F1_min);
}

TEST(SSTManufacturedSolutionTest, Gate3LogOmegaOnlyMmsHasSpatialConvergence) {
    auto coarse_options =
        scalar_mms_options(SSTManufacturedCase::OMEGA_ONLY, SSTOmegaVariable::RHO_LOG_OMEGA);
    auto fine_options = coarse_options;
    fine_options.cells_per_side = 4;

    const auto coarse = run_sst_manufactured(coarse_options);
    const auto fine = run_sst_manufactured(fine_options);

    ASSERT_GT(coarse.l2_error_phi5, 0.0);
    ASSERT_GT(fine.l2_error_phi5, 0.0);
    const double rate = std::log(coarse.l2_error_phi5 / fine.l2_error_phi5) / std::log(2.0);
    EXPECT_GT(rate, 1.2) << "coarse=" << coarse.l2_error_phi5 << " fine=" << fine.l2_error_phi5
                         << " projection=" << fine.l2_projection_error[5]
                         << " steps=" << coarse.n_steps << "/" << fine.n_steps;
    EXPECT_LT(fine.l2_error_phi5, 0.2);
    EXPECT_GT(fine.realizability_ratio_min, 1.0);
}

TEST(SSTManufacturedSolutionTest, Gate5AllSixVariablesMmsUsesTheLogOmegaState) {
    auto options = scalar_mms_options(SSTManufacturedCase::ALL, SSTOmegaVariable::RHO_LOG_OMEGA);
    options.cells_per_side = 3;
    options.order = 2;
    options.t_final = 0.01;
    options.max_dt = 0.0005;

    const auto result = run_sst_manufactured(options);

    EXPECT_EQ(result.order, 2);
    EXPECT_GT(result.n_steps, 1);
    EXPECT_LT(result.l2_error[0], 0.2);
    EXPECT_LT(result.l2_error[1], 0.2);
    EXPECT_LT(result.l2_error[2], 0.2);
    EXPECT_LT(result.l2_error[3], 0.2);
    EXPECT_LT(result.l2_error[4], 0.2);
    EXPECT_LT(result.l2_error[5], 0.2);
    EXPECT_GT(result.evaluations, 0);
    EXPECT_EQ(result.realizability_clipped, 0);
}

// W7b item 5: global conservation with a NON-constant smooth state on a fully periodic, distorted
// mesh (the old version used a constant state, for which every flux vanishes identically).
// (a) Testing the assembled residual with v = 1 (coefficients of the projection of 1):
//     sum_e (R_e - V_e) . 1 = sum of all face contributions = 0 to round-off for all six
//     equations (V_e: volume residual; its v = 1 part is the source integral, since grad 1 = 0),
//     and the mean-flow volume parts vanish too (no sources, no body force).
// (b) Three SSPRK3 steps: the domain totals int U_h of rho, rho u, rho v, rho E change by
//     round-off only, and those of rho k, rho phi5 change by exactly dt (S(U)/6 + S(U1)/6 +
//     2 S(U2)/3), S = the volume source integrals of the stages.
namespace {

std::array<double, 6> periodic_state(const Vec2& x, SSTOmegaVariable variable) {
    const double pi2 = 2.0 * M_PI;
    const double rho = 1.0 + 0.1 * std::sin(pi2 * x[0]) * std::cos(pi2 * x[1]);
    const double u = 0.3 + 0.1 * std::cos(pi2 * x[1] + 0.3);
    const double v = -0.1 + 0.05 * std::sin(pi2 * x[0] + 0.2);
    const double p = (1.0 / 1.4) * (1.0 + 0.1 * std::cos(pi2 * (x[0] + x[1])));
    const double k = 0.04 * (1.0 + 0.2 * std::sin(pi2 * x[0] + 0.4) * std::cos(pi2 * x[1]));
    const double omega = 5.0 * (1.0 + 0.2 * std::cos(pi2 * x[1] - 0.3) * std::sin(pi2 * x[0]));
    const double phi5 = variable == SSTOmegaVariable::RHO_LOG_OMEGA ? std::log(omega) : omega;
    return {rho, rho * u, rho * v, p / 0.4 + 0.5 * rho * (u * u + v * v), rho * k, rho * phi5};
}

std::shared_ptr<DGMesh> periodic_distorted_mesh(int n, int order) {
    auto mesh = make_unit_square_quad_mesh(n, 0.1);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), 6);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");
    return mesh;
}

/** Coefficients of the L2 projection of 1 on every element (sum_i a_i phi_i = 1 exactly). */
std::vector<std::vector<double>> unit_coefficients(const DGMesh& mesh) {
    std::vector<std::vector<double>> a;
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        a.push_back(sst_project_scalar(mesh, e, [](const Vec2&) { return 1.0; }));
    }
    return a;
}

std::array<double, 6> tested_with_one(const std::vector<double>& a, const DView2& R) {
    std::array<double, 6> out{};
    for (int i = 0; i < static_cast<int>(a.size()); ++i) {
        for (int v = 0; v < 6; ++v) {
            out[v] += a[i] * R(i, v);
        }
    }
    return out;
}

std::array<double, 6> domain_totals(const DGMesh& mesh, const std::vector<DView2>& state) {
    const auto space = mesh.get_dg_space();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::array<double, 6> totals{};
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const auto& elem = mesh.get_element_data(e);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
            for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
                for (int v = 0; v < 6; ++v) {
                    totals[v] += w * phi(q, i) * state[e](i, v);
                }
            }
        }
    }
    return totals;
}

/** Volume-residual integrals (tested with 1) = source integrals, after prepare_residual. */
std::array<double, 6> source_integrals(const std::shared_ptr<DGMesh>& mesh,
                                       const SSTCoupledResidualOperator& op,
                                       const std::vector<DView2>& state,
                                       const std::vector<std::vector<double>>& a) {
    op.prepare_residual(state, *mesh);
    std::array<double, 6> out{};
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto t = tested_with_one(
            a[e], op.volume_residual(e, state[e], mesh->get_element_data(e), mesh->get_dg_space()));
        for (int v = 0; v < 6; ++v) {
            out[v] += t[v];
        }
    }
    return out;
}

}  // namespace

TEST(SSTManufacturedSolutionTest, Gate5PeriodicNonConstantStateFaceFluxesCancelGlobally) {
    for (const auto variable : {SSTOmegaVariable::RHO_LOG_OMEGA, SSTOmegaVariable::RHO_OMEGA}) {
        auto mesh = periodic_distorted_mesh(4, 2);
        ASSERT_TRUE(mesh->get_boundary_face_data().empty());
        const auto state =
            project_state(mesh, [variable](const Vec2& x) { return periodic_state(x, variable); });
        auto op = make_periodic_operator(variable, 0.5);
        DGResidualAssembler assembler(mesh, op);
        const auto residual = assembler.assemble(state);
        const auto a = unit_coefficients(*mesh);

        std::array<double, 6> face_sum{}, face_scale{}, volume_sum{}, volume_scale{};
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const DView2 volume =
                op->volume_residual(e, state[e], mesh->get_element_data(e), mesh->get_dg_space());
            const auto total = tested_with_one(a[e], residual[e]);
            const auto vol = tested_with_one(a[e], volume);
            for (int v = 0; v < 6; ++v) {
                face_sum[v] += total[v] - vol[v];
                face_scale[v] += std::abs(total[v] - vol[v]);
                volume_sum[v] += vol[v];
                volume_scale[v] += std::abs(volume(0, v)) + std::abs(volume(1, v));
            }
        }
        for (int v = 0; v < 6; ++v) {
            std::printf("periodic faces (%s) column %d: |sum| / sum|.| = %.2e (scale %.2e)\n",
                        variable == SSTOmegaVariable::RHO_LOG_OMEGA ? "log" : "rho", v,
                        std::abs(face_sum[v]) / face_scale[v], face_scale[v]);
            EXPECT_GT(face_scale[v], 1.0e-4) << "column " << v << " has no face flux to cancel";
            EXPECT_LT(std::abs(face_sum[v]), 1.0e-13 * face_scale[v])
                << "column " << v << ": face contributions do not cancel";
        }
        for (int v = 0; v < 4; ++v) {
            EXPECT_LT(std::abs(volume_sum[v]), 1.0e-13 * volume_scale[v]) << "column " << v;
        }
        // The turbulence columns do have sources (accounted for, not assumed zero).
        EXPECT_GT(std::abs(volume_sum[4]), 1.0e-4);
        EXPECT_GT(std::abs(volume_sum[5]), 1.0e-4);
    }
}

TEST(SSTManufacturedSolutionTest, Gate5PeriodicSsprk3StepsConserveDomainTotals) {
    for (const auto variable : {SSTOmegaVariable::RHO_LOG_OMEGA, SSTOmegaVariable::RHO_OMEGA}) {
        auto mesh = periodic_distorted_mesh(4, 2);
        auto state =
            project_state(mesh, [variable](const Vec2& x) { return periodic_state(x, variable); });
        auto op = make_periodic_operator(variable, 0.5);
        SSTCoupledSolver solver(mesh, op);
        const double dt = solver.max_stable_dt(state);
        const auto a = unit_coefficients(*mesh);
        const auto axpy = [](const std::vector<DView2>& x, double alpha,
                             const std::vector<DView2>& y, double beta,
                             const std::vector<DView2>& L, double c) {
            std::vector<DView2> out;
            for (std::size_t e = 0; e < x.size(); ++e) {
                DView2 o("w7b_stage", x[e].extent(0), x[e].extent(1));
                for (int i = 0; i < static_cast<int>(x[e].extent(0)); ++i) {
                    for (int v = 0; v < 6; ++v) {
                        o(i, v) = alpha * x[e](i, v) + beta * y[e](i, v) + c * L[e](i, v);
                    }
                }
                out.push_back(o);
            }
            return out;
        };
        const auto initial = domain_totals(*mesh, state);
        std::array<double, 6> predicted = initial;
        for (int step = 0; step < 3; ++step) {
            const auto S0 = source_integrals(mesh, *op, state, a);
            const auto u1 = axpy(state, 1.0, state, 0.0, solver.compute_rhs(state), dt);
            const auto S1 = source_integrals(mesh, *op, u1, a);
            const auto u2 = axpy(state, 0.75, u1, 0.25, solver.compute_rhs(u1), 0.25 * dt);
            const auto S2 = source_integrals(mesh, *op, u2, a);
            state = axpy(state, 1.0 / 3.0, u2, 2.0 / 3.0, solver.compute_rhs(u2), 2.0 / 3.0 * dt);
            for (int v = 0; v < 6; ++v) {
                predicted[v] += dt * (S0[v] / 6.0 + S1[v] / 6.0 + 2.0 / 3.0 * S2[v]);
            }
        }
        const auto final_totals = domain_totals(*mesh, state);
        for (int v = 0; v < 6; ++v) {
            const double scale = std::abs(initial[v]) + 1.0;
            std::printf("SSPRK3 totals (%s) column %d: initial %.15e change %.3e "
                        "|final - predicted| %.2e\n",
                        variable == SSTOmegaVariable::RHO_LOG_OMEGA ? "log" : "rho", v, initial[v],
                        final_totals[v] - initial[v], std::abs(final_totals[v] - predicted[v]));
            EXPECT_LT(std::abs(final_totals[v] - predicted[v]), 1.0e-13 * scale)
                << "column " << v << " total " << final_totals[v] << " predicted " << predicted[v]
                << " initial " << initial[v];
            if (v < 4) {
                EXPECT_LT(std::abs(final_totals[v] - initial[v]), 1.0e-13 * scale);
            } else {
                EXPECT_GT(std::abs(final_totals[v] - initial[v]), 1.0e-8);
            }
        }
    }
}

// W7b item 6: mu_t -> 0 limit of the FULL assembled residual (volume + interior faces + boundary
// faces, via DGResidualAssembler) on a distorted 3 x 3 P2 mesh with far-field sides, an
// isothermal no-slip wall (bottom) and a moving adiabatic no-slip wall (top). rho k = 0 exactly
// gives mu_t = rho a1 k / max(a1 omega, Omega F2) = 0 exactly, so the mean-flow columns must equal
// the laminar four-state residual (Euler + laminar SIPG) assembled term by term, to rounding.
// (The old test compared volume residuals only, at k0 = 1e-10, with the broken gradient.)
TEST(SSTManufacturedSolutionTest, Gate5MuTZeroFullResidualEqualsLaminarWithWallsAndFarFields) {
    const double gamma = 1.4;
    const double mu = 0.01;
    const double prandtl = 0.72;
    const double sigma0 = 5.0;
    const double omega0 = 50.0;
    for (const auto variable : {SSTOmegaVariable::RHO_LOG_OMEGA, SSTOmegaVariable::RHO_OMEGA}) {
        auto mesh = make_unit_square_quad_mesh(3, 0.15);
        mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 6);
        const auto space = mesh->get_dg_space();
        auto ns =
            std::make_shared<NSManufacturedSolution>(NSManufacturedFamily::Box, gamma, mu, prandtl);
        auto far_field = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::FAR_FIELD, [ns](const Vec2& x) -> DynVec {
                const Vec4 w = ns->primitive(x);
                return DynVec{w[0], w[1], w[2], w[3]};
            });
        for (const auto& [name, unused] : mesh->get_boundary_tags()) {
            (void)unused;
            mesh->set_boundary_condition_euler(name, far_field);
        }
        auto isothermal = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                   DynVec{1.0, 0.0, 0.0, 1.0});
        isothermal->set_isothermal_wall_temperature(0.8);
        mesh->set_boundary_condition_euler("Bottom", isothermal);
        auto moving_adiabatic = std::make_shared<BoundaryConditionEuler>(
            BCTypeEuler::NO_SLIP_WALL, DynVec{1.0, 0.3, 0.0, 1.0});
        mesh->set_boundary_condition_euler("Top", moving_adiabatic);

        const double phi5 = variable == SSTOmegaVariable::RHO_LOG_OMEGA ? std::log(omega0) : omega0;
        const auto state = project_state(mesh, [&](const Vec2& x) {
            const Vec4 U = ns->conserved(x);
            return std::array<double, 6>{U[0], U[1], U[2], U[3], 0.0, phi5 * U[0]};
        });
        SSTBoundaryProvider provider = [omega0](int, int) {
            SSTTurbulenceBoundaryData data;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [omega0](const Vec2&) { return omega0; };
            return data;
        };
        auto sst = std::make_shared<SSTCoupledResidualOperator>(
            gamma, mu, prandtl, 0.9, sigma0,
            [](const Vec2& x) { return std::min(x[1], 1.0 - x[1]); }, provider, 1.0,
            SSTCoupledResidualOperator::kDefaultWallDistanceFloor, variable, 1.0);
        const auto full = DGResidualAssembler(mesh, sst).assemble(state);

        // Laminar four-state residual, assembled term by term.
        const NavierStokesWeakFormulation laminar(gamma, mu, prandtl, sigma0);
        const auto four = [&](int e) {
            DView2 m("w7b_four", state[e].extent(0), 4);
            for (int i = 0; i < static_cast<int>(state[e].extent(0)); ++i) {
                for (int v = 0; v < 4; ++v) {
                    m(i, v) = state[e](i, v);
                }
            }
            return m;
        };
        std::vector<DView2> expected;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            DView2 r("w7b_expected", state[e].extent(0), 4);
            const auto& elem = mesh->get_element_data(e);
            const auto vol = laminar.volume_residual(e, four(e), elem, space);
            const auto visc = laminar.viscous_volume_residual(e, four(e), elem, space);
            for (int i = 0; i < static_cast<int>(r.extent(0)); ++i) {
                for (int v = 0; v < 4; ++v) {
                    r(i, v) = vol(i, v) + visc(i, v);
                }
            }
            expected.push_back(r);
        }
        const auto add = [](DView2& target, const DView2& c) {
            for (int i = 0; i < static_cast<int>(target.extent(0)); ++i) {
                for (int v = 0; v < 4; ++v) {
                    target(i, v) += c(i, v);
                }
            }
        };
        for (const auto& face : mesh->get_interior_faces()) {
            const auto& fL = mesh->get_element_face_data(face.elem_L, face.face_L);
            const auto& fR = mesh->get_element_face_data(face.elem_R, face.face_R);
            const auto inv =
                laminar.interior_face_residual(face.elem_L, face.elem_R, four(face.elem_L),
                                               four(face.elem_R), fL, fR, space, face.permutation);
            const auto vis = laminar.viscous_interior_face_residual(
                face.elem_L, face.elem_R, four(face.elem_L), four(face.elem_R), fL, fR, space,
                face.permutation);
            add(expected[face.elem_L], std::get<0>(inv));
            add(expected[face.elem_L], std::get<0>(vis));
            add(expected[face.elem_R], std::get<1>(inv));
            add(expected[face.elem_R], std::get<1>(vis));
        }
        int wall_faces = 0;
        for (const auto& face : mesh->get_boundary_face_data()) {
            wall_faces += (face.bc_tag == "Bottom" || face.bc_tag == "Top") ? 1 : 0;
            const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
            add(expected[face.elem_L],
                laminar.boundary_face_residual(face.elem_L, four(face.elem_L), fd, face.bc_euler,
                                               space));
            add(expected[face.elem_L],
                laminar.viscous_boundary_face_residual(face.elem_L, four(face.elem_L), fd,
                                                       face.bc_euler, space));
        }
        ASSERT_EQ(wall_faces, 6);

        double difference = 0.0;
        double entry = 0.0;
        int identical = 0;
        int entries = 0;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            for (int i = 0; i < static_cast<int>(expected[e].extent(0)); ++i) {
                for (int v = 0; v < 4; ++v) {
                    difference = std::max(difference, std::abs(full[e](i, v) - expected[e](i, v)));
                    entry = std::max(entry, std::abs(expected[e](i, v)));
                    identical += full[e](i, v) == expected[e](i, v) ? 1 : 0;
                    ++entries;
                }
            }
        }
        std::printf("mu_t = 0 (%s): max |SST - laminar| / max |laminar| = %.3e, bit-identical "
                    "entries %d / %d\n",
                    variable == SSTOmegaVariable::RHO_LOG_OMEGA ? "log" : "rho", difference / entry,
                    identical, entries);
        ASSERT_GT(entry, 1.0e-3);
        EXPECT_LE(difference / entry, 1.0e-14);
    }
}

// W7b item 2: the steady MMS has dU/dt = 0 identically, and the explicit pseudo-time march reaches
// the discrete steady state, whose error does not depend on the pseudo-time step (no temporal
// error), unlike the time-accurate W7 runs above.
TEST(SSTManufacturedSolutionTest, SteadyMmsHasNoTimeDerivative) {
    SSTManufacturedParameters parameters;
    parameters.steady = true;
    const SSTManufacturedSolution solution(parameters);
    const auto terms = solution.terms(Vec2{0.3, 0.6}, 0.7);
    for (int c = 0; c < 6; ++c) {
        EXPECT_EQ(terms.time_derivative[c], 0.0);
    }
    const auto u0 = solution.conserved(Vec2{0.3, 0.6}, 0.0);
    const auto u1 = solution.conserved(Vec2{0.3, 0.6}, 0.7);
    for (int c = 0; c < 6; ++c) {
        EXPECT_EQ(u0[c], u1[c]);
    }
}

TEST(SSTManufacturedSolutionTest, SteadyMarchConvergesAndItsErrorIsIndependentOfPseudoTimeStep) {
    SSTManufacturedSteadyOptions options;
    options.solution.which = SSTManufacturedCase::K_ONLY;
    options.solution.wall_offset = 0.3;
    options.cells_per_side = 4;
    options.order = 1;
    options.distortion = 0.08;
    const auto a = run_sst_manufactured_steady(options);
    options.cfl = 0.4;
    const auto b = run_sst_manufactured_steady(options);

    EXPECT_TRUE(a.converged);
    EXPECT_TRUE(b.converged);
    EXPECT_LE(a.normalised_residual, 1.0e-10);
    EXPECT_GT(b.errors.n_steps, a.errors.n_steps);
    // Same discrete steady state whatever the pseudo-time step.
    EXPECT_NEAR(a.errors.l2_error_k, b.errors.l2_error_k, 1.0e-8 * a.errors.l2_error_k);
    // It is not the projection: the discrete solution error exceeds the best approximation.
    EXPECT_GT(a.errors.l2_error[4], a.errors.l2_projection_error[4]);
    // Frozen columns stay at the projection (up to the round-off of the SSPRK3 convex combination).
    EXPECT_NEAR(a.errors.l2_error[0], a.errors.l2_projection_error[0], 1.0e-14);
    EXPECT_NEAR(a.errors.l2_error[5], a.errors.l2_projection_error[5], 1.0e-14);
}
