/**
 * @file sst_localized_residual_test.cpp
 * @brief W55 performance paths must be bitwise the reference ones on a small SST mesh:
 *        DGResidualAssembler::assemble_localized (via SSTCoupledSolver::compute_rhs_localized)
 *        vs the full evaluation, the base invalidation on setting / boundary changes, and the
 *        coloured FD Jacobian with the DSATUR colouring vs the index-order greedy colouring.
 */

#include <cmath>
#include <cstring>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/element_adjacency.hpp>
#include <dgfem/time_integration/colored_fd_jacobian.hpp>
#include <dgfem/time_integration/newton_integrator_detail.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <algorithm>
#include <memory>
#include <string>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

struct Case {
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<SSTCoupledResidualOperator> op;
    std::unique_ptr<SSTCoupledSolver> solver;
    SSTCoupledSolver::State state;
};

/** 5 x 5 p = 1 box, far field everywhere; k/omega Dirichlet except Neumann on the right side;
 *  log-omega path with every lifted option (lifted velocity gradient, BR2 log-omega gradient,
 *  lifted_consistent CD_kw incl. the Neumann correction), so the localized pre-pass is used. */
Case make_case(int order = 1, bool mixed_bcs = false) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    Case c;
    c.mesh = MeshCreator::create_rectangular_mesh(0.2, false, 0.0, 1.0, 0.0, 1.0);
    c.mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), 6);
    const Vec4 primitive{1.0, 0.3, 0.0, 1.0};
    const auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive);
    if (mixed_bcs) {
        SubsonicInflowTotalData inflow;
        inflow.total_pressure = 1.0 * std::pow(1.0 + 0.2 * (0.3 * 0.3 / 1.4), 3.5);
        inflow.total_temperature = 1.0 * (1.0 + 0.2 * (0.3 * 0.3 / 1.4));
        inflow.direction = Vec2{1.0, 0.0};
        const auto bc_inflow = std::make_shared<BoundaryConditionEuler>(inflow);
        const auto bc_riemann =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD_RIEMANN, primitive);
        const auto bc_wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                      Vec4{1.0, 0.0, 0.0, 1.0});
        const auto bc_outflow =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, primitive);
        c.mesh->set_boundary_condition_euler("Left", bc_inflow);
        c.mesh->set_boundary_condition_euler("Top", bc_riemann);
        c.mesh->set_boundary_condition_euler("Bottom", bc_wall);
        c.mesh->set_boundary_condition_euler("Right", bc_outflow);
    } else {
        for (const auto& [name, unused] : c.mesh->get_boundary_tags()) {
            (void)unused;
            c.mesh->set_boundary_condition_euler(name, bc);
        }
    }
    const auto mesh = c.mesh;
    SSTBoundaryProvider turbulence_boundaries = [mesh](int e, int f) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.01; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        if (mesh->get_face_boundary_tag(e, f) == "Right") {
            data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [](const Vec2&) { return 0.0; };
            data.k_advective_inflow = [](const Vec2&) { return 0.01; };
            data.omega_advective_inflow = [](const Vec2&) { return 2.0; };
        }
        return data;
    };
    c.op = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-2, 0.72, 0.9, 5.0, [](const Vec2& x) { return 0.05 + x[1]; },
        std::move(turbulence_boundaries), 1.0,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA);
    c.op->set_model_velocity_gradient(SSTModelVelocityGradient::LIFTED);
    c.op->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED_CONSISTENT);
    c.solver = std::make_unique<SSTCoupledSolver>(c.mesh, c.op);
    const int n_basis = c.mesh->get_dg_space()->get_basis()->get_n_basis();
    for (int e = 0; e < c.mesh->get_n_elements(); ++e) {
        DView2 u("sst_localized_state", n_basis, SSTStateLayout::N_VARIABLES);
        const double s = 0.01 * static_cast<double>((e * 7) % 11);
        u(0, SSTStateLayout::DENSITY) = 1.0 + s;
        u(0, SSTStateLayout::MOMENTUM_X) = 0.3 * (1.0 - s);
        u(0, SSTStateLayout::MOMENTUM_Y) = 0.02 * s;
        u(0, SSTStateLayout::MEAN_TOTAL_ENERGY) = 1.0 / 0.4 + 0.5 * 0.09;
        u(0, SSTStateLayout::DENSITY_K) = 0.01 * (1.0 + s);
        u(0, SSTStateLayout::DENSITY_LOG_OMEGA) = std::log(2.0) + 3.0 * s;
        for (int i = 1; i < n_basis; ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                u(i, v) = 1.0e-3 * std::sin(0.7 * (e + 1) + 1.3 * i + 0.4 * v) *
                          (v == SSTStateLayout::DENSITY_K ? 0.01 : 1.0);
            }
        }
        c.state.push_back(u);
    }
    return c;
}

SSTCoupledSolver::State copy_state(const SSTCoupledSolver::State& state) {
    SSTCoupledSolver::State out;
    for (const DView2& u : state) {
        DView2 v("sst_localized_copy", u.extent(0), u.extent(1));
        Kokkos::deep_copy(v, u);
        out.push_back(v);
    }
    return out;
}

/** Number of entries whose bits differ. */
long long bit_differences(const SSTCoupledSolver::State& a, const SSTCoupledSolver::State& b) {
    long long n = 0;
    for (size_t e = 0; e < a.size(); ++e) {
        for (size_t i = 0; i < a[e].extent(0); ++i) {
            for (size_t v = 0; v < a[e].extent(1); ++v) {
                const double x = a[e](i, v);
                const double y = b[e](i, v);
                n += std::memcmp(&x, &y, sizeof(double)) != 0 ? 1 : 0;
            }
        }
    }
    return n;
}

}  // namespace

TEST(SSTLocalizedResidualTest, LocalizedEvaluationIsBitwiseTheFullEvaluation) {
    Case c = make_case();
    const auto base = c.solver->compute_rhs_localized(c.state);  // no base yet: full
    const long long full0 = c.solver->assembler().full_evaluations();
    const int n_elem = c.mesh->get_n_elements();
    // Perturbation patterns: one interior element, one corner (boundary) element, a scattered
    // group, and a pair of face neighbours.
    const std::vector<std::vector<int>> patterns = {
        {12}, {0}, {1, 8, 15, 22}, {6, 7}, {n_elem - 1, 3}};
    for (const auto& pattern : patterns) {
        SSTCoupledSolver::State perturbed = copy_state(c.state);
        for (int e : pattern) {
            perturbed[e](0, SSTStateLayout::DENSITY_K) *= 1.0 + 1.0e-6;
            perturbed[e](1, SSTStateLayout::MOMENTUM_X) += 1.0e-7;
            perturbed[e](2, SSTStateLayout::DENSITY_LOG_OMEGA) -= 1.0e-6;
        }
        const long long local_before = c.solver->assembler().localized_evaluations();
        const auto localized = c.solver->compute_rhs_localized(perturbed);
        EXPECT_EQ(c.solver->assembler().localized_evaluations(), local_before + 1);
        const auto full = c.solver->compute_rhs(perturbed);  // full (becomes the base)
        EXPECT_EQ(bit_differences(localized, full), 0);
        // Restore the base at the reference state (full evaluation).
        EXPECT_EQ(bit_differences(c.solver->compute_rhs(c.state), base), 0);
    }
    EXPECT_GT(c.solver->assembler().full_evaluations(), full0);
}

TEST(SSTLocalizedResidualTest, TurbulenceOnlyPerturbationSkipsLaminarAssemblyBitwise) {
    Case c = make_case();
    (void)c.solver->compute_rhs_localized(c.state);  // primes laminar + turbulent caches
    SSTCoupledSolver::State perturbed = copy_state(c.state);
    perturbed[12](0, SSTStateLayout::DENSITY_K) *= 1.0 + 1.0e-6;
    perturbed[12](1, SSTStateLayout::DENSITY_LOG_OMEGA) -= 1.0e-6;
    const long long lam_local_before = c.solver->assembler().localized_evaluations();
    const long long lam_full_before = c.solver->assembler().full_evaluations();
    const auto localized = c.solver->compute_rhs_localized(perturbed);
    // Mean-flow variables (0..3) were unchanged, so laminar_assembler must not run at all.
    EXPECT_EQ(c.solver->assembler().localized_evaluations(), lam_local_before);
    EXPECT_EQ(c.solver->assembler().full_evaluations(), lam_full_before);
    const auto full = c.solver->compute_rhs(perturbed);
    EXPECT_EQ(bit_differences(localized, full), 0);
}

TEST(SSTLocalizedResidualTest, SettingAndBoundaryChangesDiscardTheBase) {
    Case c = make_case();
    (void)c.solver->compute_rhs_localized(c.state);  // base at the reference state
    // An operator setting changes the residual: the unchanged state must not get the stale base.
    c.op->set_k_clip_smoothing(1.0e-3);
    const auto after_setting = c.solver->compute_rhs_localized(c.state);
    const auto full_setting = c.solver->compute_rhs(c.state);
    EXPECT_EQ(bit_differences(after_setting, full_setting), 0);
    // A boundary-condition change on the mesh likewise.
    const auto bc =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, Vec4{1.0, 0.25, 0.0, 1.0});
    c.mesh->set_boundary_condition_euler("Left", bc);
    const auto after_bc = c.solver->compute_rhs_localized(c.state);
    const auto full_bc = c.solver->compute_rhs(c.state);
    EXPECT_EQ(bit_differences(after_bc, full_bc), 0);
    EXPECT_GT(bit_differences(after_bc, after_setting), 0);  // the BC change is visible
}

TEST(SSTLocalizedResidualTest, DsaturColouringIsValidAndGivesTheGreedyJacobianBitwise) {
    Case c = make_case();
    const PseudoTransientProblem problem = c.solver->make_pseudo_transient_problem();
    const int n_elem = c.mesh->get_n_elements();
    const int n_basis = c.mesh->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = SSTStateLayout::N_VARIABLES;

    // Reference: the index-order greedy distance-2 colouring.
    ElementColoring greedy;
    greedy.color = newton_detail::compute_greedy_coloring(problem.adjacency, 2);
    int n_greedy = 0;
    for (int col : greedy.color) {
        n_greedy = std::max(n_greedy, col + 1);
    }
    greedy.groups.resize(n_greedy);
    for (int e = 0; e < n_elem; ++e) {
        greedy.groups[greedy.color[e]].push_back(e);
    }
    // A different valid grouping: greedy in reverse element order.
    ElementColoring reverse;
    reverse.color.assign(static_cast<size_t>(n_elem), -1);
    for (int e = n_elem - 1; e >= 0; --e) {
        std::vector<char> used(static_cast<size_t>(n_elem), 0);
        for (int a : problem.adjacency[e]) {
            if (reverse.color[a] >= 0) {
                used[reverse.color[a]] = 1;
            }
            for (int b : problem.adjacency[a]) {
                if (reverse.color[b] >= 0) {
                    used[reverse.color[b]] = 1;
                }
            }
        }
        int col = 0;
        while (used[col] != 0) {
            ++col;
        }
        reverse.color[e] = col;
    }
    int n_reverse = 0;
    for (int col : reverse.color) {
        n_reverse = std::max(n_reverse, col + 1);
    }
    reverse.groups.resize(n_reverse);
    for (int e = 0; e < n_elem; ++e) {
        reverse.groups[reverse.color[e]].push_back(e);
    }
    const ElementColoring chosen = make_distance2_coloring(problem.adjacency);
    EXPECT_LE(chosen.n_colors(), n_greedy);
    // Valid distance-2 colouring (make_distance2_coloring also checks this itself).
    for (int e = 0; e < n_elem; ++e) {
        for (int a : problem.adjacency[e]) {
            EXPECT_NE(chosen.color[a], chosen.color[e]);
            for (int b : problem.adjacency[a]) {
                if (b != e) {
                    EXPECT_NE(chosen.color[b], chosen.color[e]);
                }
            }
        }
    }

    using namespace newton_detail;
    const std::vector<double> u = flatten(c.state, n_basis, n_vars);
    SSTCoupledSolver::State pert;
    SSTCoupledSolver::State delta;
    int last = -1;
    NewtonScratch scratch{pert, delta, last};
    const FlatResidualFunction F = [&](const std::vector<double>& flat) {
        unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
        return flatten(problem.rhs(scratch.pert_state), n_basis, n_vars);
    };
    FDJacobianOptions options{1.0e-7};
    options.element_step_fraction = problem.fd_element_feasibility;
    const auto assemble = [&](const ElementColoring& coloring, ElementBlockJacobian& jacobian) {
        const std::vector<double> F0 = F(u);
        return assemble_colored_fd_jacobian(u, c.state, F0, F, coloring, problem.adjacency,
                                            problem.fd_feasibility, options, scratch, jacobian);
    };
    ElementBlockJacobian j_greedy(problem.adjacency, n_basis, n_vars);
    ElementBlockJacobian j_chosen(problem.adjacency, n_basis, n_vars);
    const FDJacobianStats s_greedy = assemble(greedy, j_greedy);
    const FDJacobianStats s_chosen = assemble(chosen, j_chosen);
    ElementBlockJacobian j_reverse(problem.adjacency, n_basis, n_vars);
    (void)assemble(reverse, j_reverse);
    EXPECT_EQ(s_greedy.residual_evaluations, n_basis * n_vars * n_greedy);
    EXPECT_EQ(s_chosen.residual_evaluations, n_basis * n_vars * chosen.n_colors());
    long long differ = 0;
    for (int e = 0; e < n_elem; ++e) {
        for (size_t s = 0; s < j_greedy.column_elements(e).size(); ++s) {
            for (int r = 0; r < j_greedy.n_local(); ++r) {
                for (int k = 0; k < j_greedy.n_local(); ++k) {
                    const double a = j_greedy.at(e, static_cast<int>(s), r, k);
                    const double b = j_chosen.at(e, static_cast<int>(s), r, k);
                    const double d = j_reverse.at(e, static_cast<int>(s), r, k);
                    differ += std::memcmp(&a, &b, sizeof(double)) != 0 ? 1 : 0;
                    differ += std::memcmp(&a, &d, sizeof(double)) != 0 ? 1 : 0;
                }
            }
        }
    }
    EXPECT_EQ(differ, 0);
}

TEST(SSTLocalizedResidualTest, LocalizedFlatRhsMatchesFullRhsBitwise) {
    Case c = make_case();
    const int n_basis = c.mesh->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = SSTStateLayout::N_VARIABLES;
    // Prime base with full evaluation via localized flat path.
    const std::vector<double> base_flat = c.solver->compute_rhs_localized_flat(c.state);
    const std::vector<double> base_full =
        newton_detail::flatten(c.solver->compute_rhs(c.state), n_basis, n_vars);
    ASSERT_EQ(base_flat.size(), base_full.size());
    for (size_t i = 0; i < base_flat.size(); ++i) {
        EXPECT_EQ(std::memcmp(&base_flat[i], &base_full[i], sizeof(double)), 0) << "base dof=" << i;
    }
    // Check both mean-flow (v=1) and turbulence-only (v=4) localized perturbations.
    for (int var : {1, 4}) {
        auto perturbed = copy_state(c.state);
        perturbed[0](0, var) += 1.0e-6 * (1.0 + std::abs(perturbed[0](0, var)));
        const std::vector<double> loc_flat = c.solver->compute_rhs_localized_flat(perturbed);
        const std::vector<double> ref_full =
            newton_detail::flatten(c.solver->compute_rhs(perturbed), n_basis, n_vars);
        // Re-prime base at c.state after compute_rhs(perturbed) moved the base.
        (void)c.solver->compute_rhs(c.state);
        ASSERT_EQ(loc_flat.size(), ref_full.size());
        for (size_t i = 0; i < loc_flat.size(); ++i) {
            EXPECT_EQ(std::memcmp(&loc_flat[i], &ref_full[i], sizeof(double)), 0)
                << "var=" << var << " dof=" << i;
        }
    }
}

TEST(SSTLocalizedResidualTest, LocalizedRhsReturnValueDoesNotAliasBaseCache) {
    Case c = make_case();
    // Prime base at c.state.
    (void)c.solver->compute_rhs_localized(c.state);
    auto perturbed = copy_state(c.state);
    perturbed[0](0, 4) += 1.0e-6 * (1.0 + std::abs(perturbed[0](0, 4)));

    // 1. Mutating the returned State (both affected and unaffected elements) must NOT corrupt
    //    base_rhs_ or subsequent compute_rhs_localized() calls.
    auto first = c.solver->compute_rhs_localized(perturbed);
    const auto snapshot_first = copy_state(first);
    for (auto& blk : first) {
        for (size_t i = 0; i < blk.extent(0); ++i) {
            for (size_t v = 0; v < blk.extent(1); ++v) {
                blk(i, v) = -99999.0;
            }
        }
    }
    const auto second = c.solver->compute_rhs_localized(perturbed);
    EXPECT_EQ(bit_differences(second, snapshot_first), 0);

    // 2. A later full compute_rhs() on a different state must NOT overwrite a previously
    //    returned localized State held by the caller.
    auto other = copy_state(c.state);
    for (auto& blk : other) {
        blk(0, 0) *= 1.05;
    }
    (void)c.solver->compute_rhs(other);
    EXPECT_EQ(bit_differences(second, snapshot_first), 0);
}

TEST(SSTLocalizedResidualTest, VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars) {
    // Mixed BCs include SUBSONIC_INFLOW_TOTAL (Left), FAR_FIELD_RIEMANN (Top), NO_SLIP_WALL
    // (Bottom), OUTFLOW+Neumann CD (Right) so every boundary coupling path is exercised!
    for (int order : {1, 2}) {
        SCOPED_TRACE(order);
        Case c = make_case(order, /*mixed_bcs=*/true);
        Case ref_c = make_case(order, /*mixed_bcs=*/true);
        const auto space = c.mesh->get_dg_space();
        const auto adj = build_face_adjacency(*c.mesh);
        // Prime full base lift once.
        c.op->prepare_residual(c.state, *c.mesh);

        // Perturb both an inflow/wall boundary element (0) and an interior element (12),
        // sequentially across all 6 variables WITHOUT re-priming base lift in between.
        for (int e_pert : {0, 12}) {
            std::vector<int> affected{e_pert};
            for (int nb : adj[static_cast<size_t>(e_pert)]) {
                affected.push_back(nb);
            }
            std::sort(affected.begin(), affected.end());
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                auto pert = copy_state(c.state);
                pert[static_cast<size_t>(e_pert)](0, v) +=
                    1.0e-5 * (1.0 + std::abs(pert[static_cast<size_t>(e_pert)](0, v)));
                ASSERT_TRUE(c.op->prepare_residual_local_selective(
                    pert, *c.mesh, affected, static_cast<std::uint8_t>(1u << v)));
                std::vector<DView2> vol_sel;
                for (int e : affected) {
                    vol_sel.push_back(
                        c.op->volume_residual(e, pert[e], c.mesh->get_element_data(e), space));
                }
                ref_c.op->prepare_residual(pert, *ref_c.mesh);
                std::vector<DView2> vol_ref;
                for (int e : affected) {
                    vol_ref.push_back(ref_c.op->volume_residual(
                        e, pert[e], ref_c.mesh->get_element_data(e), ref_c.mesh->get_dg_space()));
                }
                EXPECT_EQ(bit_differences(vol_sel, vol_ref), 0)
                    << "order=" << order << " e_pert=" << e_pert << " var=" << v;
            }
        }
    }
}

TEST(SSTLocalizedResidualTest, FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2) {
    for (int order : {1, 2}) {
        SCOPED_TRACE(order);
        Case c = make_case(order, /*mixed_bcs=*/true);
        const PseudoTransientProblem problem = c.solver->make_pseudo_transient_problem();
        ASSERT_TRUE(static_cast<bool>(problem.color_probe_jacobian));
        const int n_elem = c.mesh->get_n_elements();
        const int n_basis = c.mesh->get_dg_space()->get_basis()->get_n_basis();
        constexpr int n_vars = SSTStateLayout::N_VARIABLES;
        const ElementColoring coloring = make_distance2_coloring(problem.adjacency);

        using namespace newton_detail;
        const std::vector<double> u = flatten(c.state, n_basis, n_vars);
        SSTCoupledSolver::State pert;
        SSTCoupledSolver::State delta;
        int last = -1;
        NewtonScratch scratch{pert, delta, last};
        const FlatResidualFunction F = [&](const std::vector<double>& flat) {
            unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
            return problem.rhs_flat(scratch.pert_state);
        };
        const std::vector<double> F0 = F(u);

        FDJacobianOptions ref_opts{1.0e-7};
        ref_opts.element_step_fraction = problem.fd_element_feasibility;
        ElementBlockJacobian j_ref(problem.adjacency, n_basis, n_vars);
        const FDJacobianStats s_ref =
            assemble_colored_fd_jacobian(u, c.state, F0, F, coloring, problem.adjacency,
                                         problem.fd_feasibility, ref_opts, scratch, j_ref);

        FDJacobianOptions fused_opts = ref_opts;
        fused_opts.color_probe_jacobian = problem.color_probe_jacobian;
        ElementBlockJacobian j_fused(problem.adjacency, n_basis, n_vars);
        const FDJacobianStats s_fused =
            assemble_colored_fd_jacobian(u, c.state, F0, F, coloring, problem.adjacency,
                                         problem.fd_feasibility, fused_opts, scratch, j_fused);

        EXPECT_EQ(s_fused.residual_evaluations, s_ref.residual_evaluations);
        long long bit_diffs = 0;
        double max_abs_diff = 0.0;
        double max_rel_diff = 0.0;
        int first_e = -1, first_s = -1, first_r = -1, first_k = -1;
        double first_a = 0.0, first_b = 0.0;
        for (int e = 0; e < n_elem; ++e) {
            for (size_t s = 0; s < j_ref.column_elements(e).size(); ++s) {
                for (int r = 0; r < j_ref.n_local(); ++r) {
                    for (int k = 0; k < j_ref.n_local(); ++k) {
                        const double a = j_ref.at(e, static_cast<int>(s), r, k);
                        const double b = j_fused.at(e, static_cast<int>(s), r, k);
                        const double d = std::abs(a - b);
                        max_abs_diff = std::max(max_abs_diff, d);
                        max_rel_diff =
                            std::max(max_rel_diff, d / std::max({1.0, std::abs(a), std::abs(b)}));
                        if (std::memcmp(&a, &b, sizeof(double)) != 0) {
                            if (first_e < 0) {
                                first_e = e;
                                first_s = static_cast<int>(s);
                                first_r = r;
                                first_k = k;
                                first_a = a;
                                first_b = b;
                            }
                            ++bit_diffs;
                        }
                    }
                }
            }
        }
        EXPECT_EQ(bit_diffs, 0) << "order=" << order << " max_abs_diff=" << max_abs_diff
                                << " max_rel_diff=" << max_rel_diff << " first=(" << first_e << ","
                                << first_s << "," << first_r << "," << first_k << ") a=" << first_a
                                << " b=" << first_b;
    }
}

TEST(GradUDynTest, ResizePreservesValuesAndZeroInitsAcrossInlineHeapBoundary) {
    GradUDyn g(4);
    for (std::size_t i = 0; i < 4; ++i) {
        g[i] = Vec2{static_cast<double>(i + 1), -static_cast<double>(i + 1)};
    }
    // Grow inline (4) -> heap (10): preserve 0..3, zero-init 4..9.
    g.resize(10);
    ASSERT_EQ(g.size(), 10u);
    for (std::size_t i = 0; i < 4; ++i) {
        EXPECT_DOUBLE_EQ(g[i][0], static_cast<double>(i + 1));
        EXPECT_DOUBLE_EQ(g[i][1], -static_cast<double>(i + 1));
    }
    for (std::size_t i = 4; i < 10; ++i) {
        EXPECT_DOUBLE_EQ(g[i][0], 0.0);
        EXPECT_DOUBLE_EQ(g[i][1], 0.0);
    }
    // Mutate heap entries and shrink heap (10) -> inline (4): preserve heap 0..3.
    for (std::size_t i = 0; i < 10; ++i) {
        g[i] = Vec2{100.0 + static_cast<double>(i), 200.0 + static_cast<double>(i)};
    }
    g.resize(4);
    ASSERT_EQ(g.size(), 4u);
    for (std::size_t i = 0; i < 4; ++i) {
        EXPECT_DOUBLE_EQ(g[i][0], 100.0 + static_cast<double>(i));
        EXPECT_DOUBLE_EQ(g[i][1], 200.0 + static_cast<double>(i));
    }
    // Dirty inline slots 2..5, shrink to 2, then grow inline (2) -> (6): preserve 0..1, zero 2..5.
    g.resize(6);
    for (std::size_t i = 0; i < 6; ++i) {
        g[i] = Vec2{50.0 + static_cast<double>(i), -50.0 - static_cast<double>(i)};
    }
    g.resize(2);
    g.resize(6);
    ASSERT_EQ(g.size(), 6u);
    for (std::size_t i = 0; i < 2; ++i) {
        EXPECT_DOUBLE_EQ(g[i][0], 50.0 + static_cast<double>(i));
        EXPECT_DOUBLE_EQ(g[i][1], -50.0 - static_cast<double>(i));
    }
    for (std::size_t i = 2; i < 6; ++i) {
        EXPECT_DOUBLE_EQ(g[i][0], 0.0);
        EXPECT_DOUBLE_EQ(g[i][1], 0.0);
    }
}

TEST(SSTLocalizedResidualTest, NonDiagnosticClosureMatchesBitwiseWithoutTouchingCounters) {
    SSTFrozenMeanModel model(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::ON);
    model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, 1.0e-7);
    model.reset_activation_counts();

    SSTLogOmegaState s;
    s.density = 1.02;
    s.turbulent_kinetic_energy = -3.0e-8;
    s.log_omega = 4.2;
    s.omega_ref = 1.0;
    s.molecular_viscosity = 1.0e-5;
    s.wall_distance = 2.0e-4;
    s.strain_xx = 1.5;
    s.strain_yy = -0.8;
    s.strain_xy = 12.0;
    s.vorticity = 25.0;
    s.grad_turbulent_kinetic_energy = {1.0e-4, -2.0e-4};
    s.grad_log_omega = {0.3, -1.7};

    const SSTLogOmegaEvaluation fast = model.evaluate_log_omega(s, /*record_diagnostics=*/false);
    const SSTModelActivationCounts after_fast = model.activation_counts();
    EXPECT_EQ(after_fast.evaluations, 0);
    EXPECT_EQ(after_fast.k_clipped, 0);
    EXPECT_EQ(after_fast.production_limited, 0);
    EXPECT_EQ(after_fast.omega_realizability_clipped, 0);

    const SSTLogOmegaEvaluation full = model.evaluate_log_omega(s, /*record_diagnostics=*/true);
    const SSTModelActivationCounts after_full = model.activation_counts();
    EXPECT_EQ(after_full.evaluations, 1);
    EXPECT_EQ(after_full.k_clipped, 1);

    auto eq_bits = [](double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; };
    EXPECT_TRUE(eq_bits(fast.omega_r, full.omega_r));
    EXPECT_TRUE(eq_bits(fast.closure.coefficients.turbulent_viscosity,
                        full.closure.coefficients.turbulent_viscosity));
    EXPECT_TRUE(
        eq_bits(fast.closure.coefficients.diffusion_k, full.closure.coefficients.diffusion_k));
    EXPECT_TRUE(eq_bits(fast.closure.coefficients.diffusion_omega,
                        full.closure.coefficients.diffusion_omega));
    EXPECT_TRUE(eq_bits(fast.closure.sources.production_k, full.closure.sources.production_k));
    EXPECT_TRUE(eq_bits(fast.closure.sources.destruction_k, full.closure.sources.destruction_k));
    EXPECT_TRUE(eq_bits(fast.sources.production, full.sources.production));
    EXPECT_TRUE(eq_bits(fast.sources.destruction, full.sources.destruction));
    EXPECT_TRUE(eq_bits(fast.sources.cross_diffusion, full.sources.cross_diffusion));
    EXPECT_TRUE(eq_bits(fast.sources.gradient, full.sources.gradient));
}

TEST(SSTLocalizedResidualTest, FdElementAdmissibleStepFastPathMatchesAdmissibilityForMeanVars) {
    Case c = make_case(2, /*mixed_bcs=*/true);
    const int n_basis = c.mesh->get_dg_space()->get_basis()->get_n_basis();
    const DView2& s0 = c.state[0];
    SSTAdmissibilityOptions opts;
    opts.gamma = c.op->gamma();
    opts.omega_variable = c.op->omega_variable();
    opts.omega_ref = c.op->omega_ref();

    for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
        for (double scale : {1.0e-6, -0.75}) {
            DView2 delta("delta_e", n_basis, SSTStateLayout::N_VARIABLES);
            Kokkos::deep_copy(delta, 0.0);
            delta(0, v) = scale * std::max(std::abs(s0(0, v)), 1.0);
            const double fast_alpha = c.solver->fd_element_admissible_step(s0, delta);
            const double ref_alpha = std::min(1.0, SSTAdmissibility::max_admissible_step_element(
                                                       s0, delta, *c.mesh->get_dg_space(), opts));
            EXPECT_DOUBLE_EQ(fast_alpha, ref_alpha) << "v=" << v << " scale=" << scale;
        }
    }

    // Also verify Rank #1 v == 3 AND v == 4 turb_vol_group_only pruning on BROKEN cross-diffusion
    // matches non-fused FD Jacobian bitwise.
    c.op->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::BROKEN);
    const int n_elem = c.mesh->get_n_elements();
    constexpr int n_vars = SSTStateLayout::N_VARIABLES;
    const auto adj = build_face_adjacency(*c.mesh);
    const ElementColoring coloring = make_distance2_coloring(adj);
    using namespace newton_detail;
    const std::vector<double> u = flatten(c.state, n_basis, n_vars);
    auto pert = copy_state(c.state);
    auto delta = copy_state(c.state);
    int last = -1;
    NewtonScratch scratch{pert, delta, last};
    const FlatResidualFunction F = [&](const std::vector<double>& flat) {
        unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
        return c.solver->compute_rhs_localized_flat(scratch.pert_state);
    };
    const std::vector<double> F0 = F(u);
    FDJacobianOptions ref_opts{1.0e-7};
    ElementBlockJacobian j_ref(adj, n_basis, n_vars);
    (void)assemble_colored_fd_jacobian(u, c.state, F0, F, coloring, adj, {}, ref_opts, scratch,
                                       j_ref);
    FDJacobianOptions fused_opts = ref_opts;
    fused_opts.color_probe_jacobian =
        [&solver = *c.solver](const ColorProbeTopology& topo, int basis_idx, int var_idx,
                              const std::vector<DView2>& u_state, bool verify_base,
                              const std::vector<double>& eps_of_elem,
                              const std::vector<double>& F0_in, ElementBlockJacobian& jac) {
            return solver.probe_color_jacobian(topo, basis_idx, var_idx, u_state, verify_base,
                                               eps_of_elem, F0_in, jac);
        };
    ElementBlockJacobian j_fused(adj, n_basis, n_vars);
    (void)assemble_colored_fd_jacobian(u, c.state, F0, F, coloring, adj, {}, fused_opts, scratch,
                                       j_fused);
    long long bit_diffs = 0;
    for (int e = 0; e < n_elem; ++e) {
        for (size_t s = 0; s < j_ref.column_elements(e).size(); ++s) {
            for (int r = 0; r < j_ref.n_local(); ++r) {
                for (int k = 0; k < j_ref.n_local(); ++k) {
                    const double a = j_ref.at(e, static_cast<int>(s), r, k);
                    const double b = j_fused.at(e, static_cast<int>(s), r, k);
                    if (std::memcmp(&a, &b, sizeof(double)) != 0) {
                        ++bit_diffs;
                    }
                }
            }
        }
    }
    EXPECT_EQ(bit_diffs, 0);
}
