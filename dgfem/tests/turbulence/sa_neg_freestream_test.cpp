#include <cmath>
#include <cstring>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/solver/element_adjacency.hpp>
#include <dgfem/time_integration/colored_fd_jacobian.hpp>
#include <dgfem/time_integration/newton_integrator_detail.hpp>
#include <dgfem/turbulence/sa_neg_coupled_residual.hpp>
#include <dgfem/turbulence/sa_neg_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>

#include <algorithm>
#include <atomic>
#include <memory>
#include <stdexcept>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

std::shared_ptr<DGMesh> make_quad_mesh(int order) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(0.5, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                              SANegStateLayout::N_VARIABLES);
    return mesh;
}

}  // namespace

// W33 review: free-stream preservation of the coupled SA-neg residual. Uniform free stream
// (rho = 1, u = 0.2, p = 1/gamma, nu_tilde = 3 nu), far field on every side (no walls; wall
// distance 1e8 so the SA source is ~1e-21): the assembled residual must vanish to round-off.
TEST(SANegFreestreamTest, UniformFreeStreamGivesZeroAssembledResidual) {
    constexpr double gamma = 1.4;
    constexpr double mu = 1.0e-3;
    constexpr double rho = 1.0;
    constexpr double u = 0.2;
    constexpr double p = 1.0 / gamma;
    const double nu_tilde_inf = sa_neg_farfield_nu_tilde(mu / rho);
    for (int order : {1, 2}) {
        SCOPED_TRACE(order);
        auto mesh = make_quad_mesh(order);
        const Vec4 primitive{rho, u, 0.0, p};
        const auto far_field =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive);
        for (const auto& [name, unused] : mesh->get_boundary_tags()) {
            (void)unused;
            mesh->set_boundary_condition_euler(name, far_field);
        }
        SANegBoundaryProvider turbulence = [nu_tilde_inf](int, int) {
            return SANegTurbulenceBoundaryData::farfield(nu_tilde_inf);
        };
        auto op = std::make_shared<SANegCoupledResidualOperator>(
            gamma, mu, 0.72, 0.9, 5.0, [](const Vec2&) { return 1.0e8; }, std::move(turbulence));

        // Constant state: only the constant mode (index 0) is non-zero, scaled by its value.
        const double phi0 = mesh->get_dg_space()->get_volume_basis_values()(0, 0);
        ASSERT_GT(std::abs(phi0), 0.0);
        const Vec4 conserved = primitive_to_conserved(primitive, gamma);
        const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
        DView2 block("sa_freestream", n_basis, SANegStateLayout::N_VARIABLES);
        for (int v = 0; v < 4; ++v) {
            block(0, v) = conserved[v] / phi0;
        }
        block(0, SANegStateLayout::DENSITY_NU_TILDE) = rho * nu_tilde_inf / phi0;
        std::vector<DView2> state;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            DView2 copy("sa_freestream_e", n_basis, SANegStateLayout::N_VARIABLES);
            Kokkos::deep_copy(copy, block);
            state.push_back(copy);
        }

        DGResidualAssembler assembler(mesh, op);
        const auto residual = assembler.assemble(state);
        ASSERT_EQ(residual.size(), state.size());
        double scale = 1.0;
        for (int v = 0; v < 4; ++v) {
            scale = std::max(scale, std::abs(conserved[v]));
        }
        double max_residual = 0.0;
        for (const auto& r : residual) {
            for (int i = 0; i < static_cast<int>(r.extent(0)); ++i) {
                for (int v = 0; v < static_cast<int>(r.extent(1)); ++v) {
                    ASSERT_TRUE(std::isfinite(r(i, v)));
                    max_residual = std::max(max_residual, std::abs(r(i, v)));
                }
            }
        }
        EXPECT_LT(max_residual, 1.0e-12 * scale);
    }
}

// W35: constant streamwise body force (SANegCoupledResidualOperator::set_body_force_x). For the
// same uniform free stream, residual(f) - residual(0) must equal int phi_i f (x-momentum) and
// int phi_i f u (energy) per element, and vanish in the continuity, y-momentum and SA rows.
TEST(SANegFreestreamTest, BodyForceAddsWeightedForceAndWorkToResidual) {
    constexpr double gamma = 1.4;
    constexpr double mu = 1.0e-3;
    constexpr double rho = 1.0;
    constexpr double u = 0.2;
    constexpr double p = 1.0 / gamma;
    constexpr double force = 0.75;
    const double nu_tilde_inf = sa_neg_farfield_nu_tilde(mu / rho);
    for (int order : {1, 2}) {
        SCOPED_TRACE(order);
        auto mesh = make_quad_mesh(order);
        const Vec4 primitive{rho, u, 0.0, p};
        const auto far_field =
            std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, primitive);
        for (const auto& [name, unused] : mesh->get_boundary_tags()) {
            (void)unused;
            mesh->set_boundary_condition_euler(name, far_field);
        }
        const auto make_op = [&]() {
            SANegBoundaryProvider turbulence = [nu_tilde_inf](int, int) {
                return SANegTurbulenceBoundaryData::farfield(nu_tilde_inf);
            };
            return std::make_shared<SANegCoupledResidualOperator>(
                gamma, mu, 0.72, 0.9, 5.0, [](const Vec2&) { return 1.0e8; },
                std::move(turbulence));
        };
        auto op_zero = make_op();
        auto op_force = make_op();
        op_force->set_body_force_x(force);
        EXPECT_DOUBLE_EQ(op_force->body_force_x(), force);
        EXPECT_THROW(op_force->set_body_force_x(std::nan("")), std::invalid_argument);

        const auto space = mesh->get_dg_space();
        const double phi0 = space->get_volume_basis_values()(0, 0);
        const Vec4 conserved = primitive_to_conserved(primitive, gamma);
        const int n_basis = space->get_basis()->get_n_basis();
        std::vector<DView2> state;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            DView2 block("sa_force_e", n_basis, SANegStateLayout::N_VARIABLES);
            for (int v = 0; v < 4; ++v) {
                block(0, v) = conserved[v] / phi0;
            }
            block(0, SANegStateLayout::DENSITY_NU_TILDE) = rho * nu_tilde_inf / phi0;
            state.push_back(block);
        }
        const auto r0 = DGResidualAssembler(mesh, op_zero).assemble(state);
        const auto r1 = DGResidualAssembler(mesh, op_force).assemble(state);
        ASSERT_EQ(r0.size(), state.size());
        ASSERT_EQ(r1.size(), state.size());

        const DView1& weights = space->get_volume_quad()->weights;
        const DView2& phi = space->get_volume_basis_values();
        const int n_quad = static_cast<int>(weights.extent(0));
        double max_err = 0.0, max_expected = 0.0;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const auto& elem = mesh->get_element_data(e);
            for (int i = 0; i < n_basis; ++i) {
                double integral = 0.0;
                for (int q = 0; q < n_quad; ++q) {
                    integral += weights[q] * std::abs(elem.J_det_vol(q, 0)) * phi(q, i);
                }
                const double expected[SANegStateLayout::N_VARIABLES] = {0.0, force * integral, 0.0,
                                                                        force * u * integral, 0.0};
                for (int v = 0; v < SANegStateLayout::N_VARIABLES; ++v) {
                    const double diff = r1[e](i, v) - r0[e](i, v);
                    max_err = std::max(max_err, std::abs(diff - expected[v]));
                    max_expected = std::max(max_expected, std::abs(expected[v]));
                }
            }
        }
        EXPECT_GT(max_expected, 1.0e-3);
        EXPECT_LT(max_err, 1.0e-12);
    }
}

namespace {

std::vector<DView2> copy_sa_state(const std::vector<DView2>& src) {
    std::vector<DView2> dst(src.size());
    for (size_t e = 0; e < src.size(); ++e) {
        dst[e] = DView2("sa_copy", src[e].extent(0), src[e].extent(1));
        Kokkos::deep_copy(dst[e], src[e]);
    }
    return dst;
}

std::vector<DView2> make_nontrivial_sa_state(const DGMesh& mesh, double gamma, double mu) {
    const int n_elem = mesh.get_n_elements();
    const int n_basis = mesh.get_dg_space()->get_basis()->get_n_basis();
    const double phi0 = mesh.get_dg_space()->get_volume_basis_values()(0, 0);
    const Vec4 prim{1.0, 0.2, 0.0, 1.0 / gamma};
    const Vec4 cons = primitive_to_conserved(prim, gamma);
    const double nu_inf = sa_neg_farfield_nu_tilde(mu);
    std::vector<DView2> state(static_cast<size_t>(n_elem));
    for (int e = 0; e < n_elem; ++e) {
        DView2 block("sa_loc_state", n_basis, SANegStateLayout::N_VARIABLES);
        for (int v = 0; v < 4; ++v) {
            block(0, v) = cons[v] / phi0;
        }
        block(0, SANegStateLayout::DENSITY_NU_TILDE) = nu_inf / phi0;
        for (int i = 0; i < n_basis; ++i) {
            const double bump = 1.0e-3 * std::sin(0.37 * (e + 1) + 0.53 * (i + 1));
            block(i, 0) += 0.2 * bump;
            block(i, 1) += 0.5 * bump;
            block(i, 2) += 0.1 * bump;
            block(i, 3) += 0.3 * bump;
            block(i, SANegStateLayout::DENSITY_NU_TILDE) += 0.2 * nu_inf * bump;
        }
        state[static_cast<size_t>(e)] = block;
    }
    return state;
}

}  // namespace

TEST(SANegLocalizedResidualTest, LocalizedFlatRhsMatchesFullRhsBitwise) {
    constexpr double gamma = 1.4;
    constexpr double mu = 1.0e-3;
    const double nu_inf = sa_neg_farfield_nu_tilde(mu);
    // 4x4 quad mesh (16 elements) so single-element perturbations are well under the 50% threshold.
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(0.25, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), SANegStateLayout::N_VARIABLES);
    const Vec4 prim{1.0, 0.2, 0.0, 1.0 / gamma};
    const auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, prim);
    const auto wall_bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                  Vec4{1.0, 0.0, 0.0, 1.0});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, name == "Bottom" ? wall_bc : far_field);
    }
    SANegBoundaryProvider turbulence = [mesh, nu_inf](int elem_id, int face_id) {
        if (mesh->get_face_boundary_tag(elem_id, face_id) == "Bottom") {
            return SANegTurbulenceBoundaryData::wall();
        }
        return SANegTurbulenceBoundaryData::farfield(nu_inf);
    };
    auto wd_calls = std::make_shared<std::atomic<long>>(0);
    auto op = std::make_shared<SANegCoupledResidualOperator>(
        gamma, mu, 0.72, 0.9, 5.0,
        [wd_calls](const Vec2& x) {
            wd_calls->fetch_add(1, std::memory_order_relaxed);
            return std::max(x[1], 0.0);
        },
        turbulence);

    SANegCoupledSolver solver(mesh, op);
    const auto state = make_nontrivial_sa_state(*mesh, gamma, mu);
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    constexpr int n_vars = SANegStateLayout::N_VARIABLES;

    struct Mode {
        bool lifted;
        double av_scale;
    };
    for (const Mode mode : {Mode{true, 0.0}, Mode{true, 0.5}, Mode{false, 0.0}}) {
        op->set_use_lifted_gradients(mode.lifted);
        SANegArtificialViscosity av;
        av.scale = mode.av_scale;
        op->set_artificial_viscosity(av);

        const std::vector<double> base_flat = solver.compute_rhs_localized_flat(state);
        const long wd_after_base = wd_calls->load();
        const std::vector<double> base_full =
            newton_detail::flatten(solver.compute_rhs(state), n_basis, n_vars);
        EXPECT_EQ(wd_calls->load(), wd_after_base);  // cached O(1) wall distances
        ASSERT_EQ(base_flat.size(), base_full.size());
        for (size_t i = 0; i < base_flat.size(); ++i) {
            EXPECT_EQ(std::memcmp(&base_flat[i], &base_full[i], sizeof(double)), 0)
                << "base dof=" << i;
        }

        // Sequential probes on distinct elements & variables (mean flow + SA variable).
        const long long loc_before = solver.localized_evaluations();
        for (int elem : {0, 5}) {
            for (int var : {1, 4}) {
                auto perturbed = copy_sa_state(state);
                perturbed[static_cast<size_t>(elem)](0, var) +=
                    1.0e-6 * (1.0 + std::abs(perturbed[static_cast<size_t>(elem)](0, var)));
                const std::vector<double> loc_flat = solver.compute_rhs_localized_flat(perturbed);
                const auto loc_state = solver.compute_rhs_localized(perturbed);
                const std::vector<double> loc_state_flat =
                    newton_detail::flatten(loc_state, n_basis, n_vars);
                const std::vector<double> ref_full =
                    newton_detail::flatten(solver.compute_rhs(perturbed), n_basis, n_vars);
                // Re-prime base at `state` for next probe.
                (void)solver.compute_rhs(state);
                ASSERT_EQ(loc_flat.size(), ref_full.size());
                for (size_t i = 0; i < loc_flat.size(); ++i) {
                    EXPECT_EQ(std::memcmp(&loc_flat[i], &ref_full[i], sizeof(double)), 0)
                        << "elem=" << elem << " var=" << var << " dof=" << i;
                    EXPECT_EQ(std::memcmp(&loc_state_flat[i], &ref_full[i], sizeof(double)), 0)
                        << "state elem=" << elem << " var=" << var << " dof=" << i;
                }
            }
        }
        EXPECT_GT(solver.localized_evaluations(), loc_before);
        EXPECT_EQ(wd_calls->load(), wd_after_base);
    }

    // Settings change must invalidate the localized base automatically.
    op->set_use_lifted_gradients(true);
    (void)solver.compute_rhs_localized_flat(state);
    op->set_body_force_x(0.5);
    const std::vector<double> after_force_loc = solver.compute_rhs_localized_flat(state);
    const std::vector<double> after_force_full =
        newton_detail::flatten(solver.compute_rhs(state), n_basis, n_vars);
    for (size_t i = 0; i < after_force_loc.size(); ++i) {
        EXPECT_EQ(std::memcmp(&after_force_loc[i], &after_force_full[i], sizeof(double)), 0);
    }
}

TEST(SANegLocalizedResidualTest, LocalizedRhsReturnValueDoesNotAliasBaseCache) {
    constexpr double gamma = 1.4;
    constexpr double mu = 1.0e-3;
    const double nu_inf = sa_neg_farfield_nu_tilde(mu);
    auto mesh = make_quad_mesh(1);
    const Vec4 prim{1.0, 0.2, 0.0, 1.0 / gamma};
    const auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, prim);
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, far_field);
    }
    auto op = std::make_shared<SANegCoupledResidualOperator>(
        gamma, mu, 0.72, 0.9, 5.0, [](const Vec2&) { return 1.0; },
        [nu_inf](int, int) { return SANegTurbulenceBoundaryData::farfield(nu_inf); });
    SANegCoupledSolver solver(mesh, op);
    const auto state = make_nontrivial_sa_state(*mesh, gamma, mu);

    (void)solver.compute_rhs(state);  // prime base
    auto pert = copy_sa_state(state);
    pert[0](0, 1) += 1.0e-5;
    auto loc1 = solver.compute_rhs_localized(pert);
    const double saved_unaff = loc1[3](0, 0);
    // Mutate an unaffected element in the returned State.
    loc1[3](0, 0) = -9999.0;
    const auto loc2 = solver.compute_rhs_localized(pert);
    EXPECT_DOUBLE_EQ(loc2[3](0, 0), saved_unaff);

    // Subsequent compute_rhs on another state must not mutate loc2.
    auto other = copy_sa_state(state);
    for (auto& blk : other) {
        blk(0, 1) += 0.05;
    }
    (void)solver.compute_rhs(other);
    EXPECT_DOUBLE_EQ(loc2[3](0, 0), saved_unaff);
}

namespace {

struct SANegMixedCase {
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<SANegCoupledResidualOperator> op;
    std::unique_ptr<SANegCoupledSolver> solver;
    SANegCoupledSolver::State state;
};

SANegMixedCase make_mixed_sa_case(int order) {
    constexpr double gamma = 1.4;
    constexpr double mu = 1.0e-3;
    const double nu_inf = sa_neg_farfield_nu_tilde(mu);
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    SANegMixedCase c;
    c.mesh = MeshCreator::create_rectangular_mesh(0.2, false, 0.0, 1.0, 0.0, 1.0);
    c.mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                                SANegStateLayout::N_VARIABLES);
    const Vec4 prim{1.0, 0.25, 0.0, 1.0 / gamma};
    SubsonicInflowTotalData inflow;
    const double M = 0.25;
    inflow.total_pressure = (1.0 / gamma) * std::pow(1.0 + 0.2 * M * M, 3.5);
    inflow.total_temperature = (1.0 / gamma) * (1.0 + 0.2 * M * M);
    inflow.direction = Vec2{1.0, 0.0};
    const auto bc_inflow = std::make_shared<BoundaryConditionEuler>(inflow);
    const auto bc_riemann =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD_RIEMANN, prim);
    const auto bc_wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                  Vec4{1.0, 0.0, 0.0, 1.0});
    const auto bc_outflow = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::OUTFLOW, prim);
    for (const auto& [name, unused] : c.mesh->get_boundary_tags()) {
        (void)unused;
        if (name == "Left") {
            c.mesh->set_boundary_condition_euler(name, bc_inflow);
        } else if (name == "Top") {
            c.mesh->set_boundary_condition_euler(name, bc_riemann);
        } else if (name == "Bottom") {
            c.mesh->set_boundary_condition_euler(name, bc_wall);
        } else {
            c.mesh->set_boundary_condition_euler(name, bc_outflow);
        }
    }
    auto mesh = c.mesh;
    SANegBoundaryProvider turb = [mesh, nu_inf](int elem_id, int face_id) {
        const std::string tag = mesh->get_face_boundary_tag(elem_id, face_id);
        if (tag == "Bottom") {
            return SANegTurbulenceBoundaryData::wall();
        }
        if (tag == "Right") {
            return SANegTurbulenceBoundaryData::zero_flux(nu_inf);
        }
        return SANegTurbulenceBoundaryData::farfield(nu_inf);
    };
    c.op = std::make_shared<SANegCoupledResidualOperator>(
        gamma, mu, 0.72, 0.9, 5.0, [](const Vec2& x) { return std::max(x[1], 0.0); }, turb);
    c.solver = std::make_unique<SANegCoupledSolver>(c.mesh, c.op);
    c.state = make_nontrivial_sa_state(*c.mesh, gamma, mu);
    return c;
}

long long sa_bit_diffs(const std::vector<DView2>& a, const std::vector<DView2>& b) {
    long long diffs = 0;
    for (size_t e = 0; e < a.size(); ++e) {
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int v = 0; v < static_cast<int>(a[e].extent(1)); ++v) {
                const double av = a[e](i, v);
                const double bv = b[e](i, v);
                if (std::memcmp(&av, &bv, sizeof(double)) != 0) {
                    ++diffs;
                }
            }
        }
    }
    return diffs;
}

}  // namespace

TEST(SANegLocalizedResidualTest, VariableSelectiveBr2LiftMatchesFullPrepareBitwiseForAllVars) {
    for (int order : {1, 2}) {
        SCOPED_TRACE(order);
        SANegMixedCase c = make_mixed_sa_case(order);
        SANegMixedCase ref_c = make_mixed_sa_case(order);
        const auto space = c.mesh->get_dg_space();
        const auto adj = build_face_adjacency(*c.mesh);
        c.op->prepare_residual(c.state, *c.mesh);

        // Perturb both boundary corner element (0) and interior element (12) across all 5 vars
        // sequentially without re-priming base lift in between.
        for (int e_pert : {0, 12}) {
            std::vector<int> affected{e_pert};
            for (int nb : adj[static_cast<size_t>(e_pert)]) {
                affected.push_back(nb);
            }
            std::sort(affected.begin(), affected.end());
            for (int v = 0; v < SANegStateLayout::N_VARIABLES; ++v) {
                auto pert = copy_sa_state(c.state);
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
                EXPECT_EQ(sa_bit_diffs(vol_sel, vol_ref), 0)
                    << "order=" << order << " e_pert=" << e_pert << " var=" << v;
            }
        }
    }
}

TEST(SANegLocalizedResidualTest, FusedColorProbeJacobianMatchesNonFusedBitwiseP1AndP2) {
    for (int order : {1, 2}) {
        SCOPED_TRACE(order);
        SANegMixedCase c = make_mixed_sa_case(order);
        const int n_elem = c.mesh->get_n_elements();
        const int n_basis = c.mesh->get_dg_space()->get_basis()->get_n_basis();
        constexpr int n_vars = SANegStateLayout::N_VARIABLES;
        const auto adj = c.solver->adjacency();
        const ElementColoring coloring = make_distance2_coloring(adj);

        using namespace newton_detail;
        const std::vector<double> u = flatten(c.state, n_basis, n_vars);
        std::vector<DView2> pert = copy_sa_state(c.state);
        std::vector<DView2> delta = copy_sa_state(c.state);
        int last = -1;
        NewtonScratch scratch{pert, delta, last};
        const FlatResidualFunction F = [&](const std::vector<double>& flat) {
            unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
            return c.solver->compute_rhs_localized_flat(scratch.pert_state);
        };
        const std::vector<double> F0 = F(u);

        FDJacobianOptions ref_opts{1.0e-7};
        ElementBlockJacobian j_ref(adj, n_basis, n_vars);
        const FDJacobianStats s_ref = assemble_colored_fd_jacobian(u, c.state, F0, F, coloring, adj,
                                                                   {}, ref_opts, scratch, j_ref);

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
        const FDJacobianStats s_fused = assemble_colored_fd_jacobian(
            u, c.state, F0, F, coloring, adj, {}, fused_opts, scratch, j_fused);

        EXPECT_EQ(s_fused.residual_evaluations, s_ref.residual_evaluations);
        long long bit_diffs = 0;
        double max_abs_diff = 0.0;
        for (int e = 0; e < n_elem; ++e) {
            for (size_t s = 0; s < j_ref.column_elements(e).size(); ++s) {
                for (int r = 0; r < j_ref.n_local(); ++r) {
                    for (int k = 0; k < j_ref.n_local(); ++k) {
                        const double a = j_ref.at(e, static_cast<int>(s), r, k);
                        const double b = j_fused.at(e, static_cast<int>(s), r, k);
                        max_abs_diff = std::max(max_abs_diff, std::abs(a - b));
                        if (std::memcmp(&a, &b, sizeof(double)) != 0) {
                            ++bit_diffs;
                        }
                    }
                }
            }
        }
        EXPECT_EQ(bit_diffs, 0) << "order=" << order << " max_abs_diff=" << max_abs_diff;
    }
}

TEST(SANegModelTest, FaceCoefficientsMatchFullModelEvaluateBitwise) {
    SANegModel model;
    for (double nt : {-2.5e-4, -1.0e-7, 0.0, 1.0e-6, 3.5e-3, 1.2e-1}) {
        SANegPointInput in{};
        in.rho = 1.08;
        in.nu_tilde = nt;
        in.mu = 1.5e-5;
        in.vorticity = 42.0;
        in.wall_distance = 0.013;
        in.grad_nu_tilde = {0.1, -0.2};
        in.grad_rho = {-0.03, 0.04};
        const SANegPointOutput full = model.evaluate(in);
        const SANegFaceCoefficients fc =
            model.evaluate_face_coefficients(in.rho, in.nu_tilde, in.mu);
        EXPECT_EQ(std::memcmp(&fc.chi, &full.chi, sizeof(double)), 0) << "nt=" << nt;
        EXPECT_EQ(std::memcmp(&fc.mu_t, &full.mu_t, sizeof(double)), 0) << "nt=" << nt;
        EXPECT_EQ(
            std::memcmp(&fc.diffusion_coefficient, &full.diffusion_coefficient, sizeof(double)), 0)
            << "nt=" << nt;
    }
}
