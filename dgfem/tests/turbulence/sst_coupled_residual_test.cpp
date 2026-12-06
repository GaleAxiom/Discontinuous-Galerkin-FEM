#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/ns_manufactured_solution.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

#include <algorithm>
#include <array>
#include <functional>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

// W4: the default column-5 variable is rho*log(omega/omega_ref). These tests exercise the retained
// rho*omega path (their states store rho*omega), so every operator pins RHO_OMEGA; the log path
// has its own suites (sst_log_omega_test.cpp, sst_log_omega_verification_test.cpp).

namespace {

std::shared_ptr<DGMesh> make_mesh(double cell_size = 1.0) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(cell_size, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    return mesh;
}

Vec4 mean_state(double rho = 1.0, double pressure = 1.2) {
    return primitive_to_conserved(Vec4{rho, 0.0, 0.0, pressure});
}

DView2 constant_state(const std::shared_ptr<DGMesh>& mesh, double rho = 1.0, double k = 0.04,
                      double omega = 2.0) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const Vec4 mean = mean_state(rho);
    DView2 state("sst_coupled_constant_state", n_basis, SSTStateLayout::N_VARIABLES);
    for (int v = 0; v < 4; ++v) {
        state(0, v) = mean[v];
    }
    state(0, SSTStateLayout::DENSITY_K) = rho * k;
    state(0, SSTStateLayout::DENSITY_OMEGA) = rho * omega;
    return state;
}

void set_far_field_boundaries(const std::shared_ptr<DGMesh>& mesh) {
    const auto bc =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, Vec4{1.0, 0.0, 0.0, 1.2});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, bc);
    }
}

SSTBoundaryProvider matching_turbulence_boundary() {
    return [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.04; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        return data;
    };
}

/**
 * W9: with the default lifted model velocity gradient, per-element model evaluations
 * (volume_residual, source_jacobian_diag, local_stability_rate) need prepare_residual with the
 * same state. These tests evaluate one element; every element of the mesh gets that state.
 */
void prepare_uniform(const SSTCoupledResidualOperator& op, const std::shared_ptr<DGMesh>& mesh,
                     const DView2& state) {
    op.prepare_residual(std::vector<DView2>(mesh->get_n_elements(), state), *mesh);
}

std::shared_ptr<SSTCoupledResidualOperator> make_operator(double body_force_x = 0.0) {
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        matching_turbulence_boundary(), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_OMEGA, 1.0, body_force_x);
}

}  // namespace

TEST(SSTCoupledResidualTest, KeepsTheMeanResidualOnTheExistingFourStatePath) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    auto op = make_operator();
    prepare_uniform(*op, mesh, state);
    const DView2 coupled =
        op->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space());

    NavierStokesWeakFormulation mean_form(1.4, 1.0e-3, 0.72, 5.0);
    DView2 mean("mean_state", state.extent(0), 4);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    const DView2 expected_volume =
        mean_form.volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    const DView2 expected_viscous =
        mean_form.viscous_volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            EXPECT_NEAR(coupled(i, v), expected_volume(i, v) + expected_viscous(i, v), 1e-13);
        }
    }
}

TEST(SSTCoupledResidualTest, BodyForceAddsMomentumAndItsWorkToTheMeanEquationsOnly) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    const double rho = state(0, SSTStateLayout::DENSITY);
    const double velocity_x = 0.3;
    const double pressure = 1.2;
    state(0, SSTStateLayout::MOMENTUM_X) = rho * velocity_x;
    state(0, SSTStateLayout::MEAN_TOTAL_ENERGY) =
        pressure / (1.4 - 1.0) + 0.5 * rho * velocity_x * velocity_x;

    constexpr double force_x = 2.5;
    const auto plain = make_operator();
    const auto forced = make_operator(force_x);
    prepare_uniform(*plain, mesh, state);
    prepare_uniform(*forced, mesh, state);
    const auto without_force =
        plain->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space());
    const auto with_force =
        forced->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space());
    const auto& weights = mesh->get_dg_space()->get_volume_quad()->weights;
    const auto& phi = mesh->get_dg_space()->get_volume_basis_values();
    const auto& element = mesh->get_element_data(0);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        double mass_i = 0.0;
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            mass_i += weights[q] * std::abs(element.J_det_vol(q, 0)) * phi(q, i);
        }
        EXPECT_NEAR(with_force(i, SSTStateLayout::MOMENTUM_X) -
                        without_force(i, SSTStateLayout::MOMENTUM_X),
                    force_x * mass_i, 1e-12);
        EXPECT_NEAR(with_force(i, SSTStateLayout::MEAN_TOTAL_ENERGY) -
                        without_force(i, SSTStateLayout::MEAN_TOTAL_ENERGY),
                    force_x * velocity_x * mass_i, 1e-12);
        EXPECT_NEAR(with_force(i, SSTStateLayout::DENSITY) -
                        without_force(i, SSTStateLayout::DENSITY),
                    0.0, 1e-12);
        EXPECT_NEAR(with_force(i, SSTStateLayout::DENSITY_K) -
                        without_force(i, SSTStateLayout::DENSITY_K),
                    0.0, 1e-12);
        EXPECT_NEAR(with_force(i, SSTStateLayout::DENSITY_OMEGA) -
                        without_force(i, SSTStateLayout::DENSITY_OMEGA),
                    0.0, 1e-12);
    }
}

TEST(SSTCoupledResidualTest, NonuniformMeanFlowActivatesTurbulentStressAndHeatFlux) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    // Legendre order-1 quad modes are [P0(x)P0(y), P1(x)P0(y), P0(x)P1(y), ...].
    // A small wall-normal momentum mode gives a positive, spatially varying shear state while
    // leaving density, mean energy, k, and omega positive at every quadrature point.
    state(2, SSTStateLayout::MOMENTUM_X) = 0.2;
    auto op = make_operator();
    prepare_uniform(*op, mesh, state);
    const DView2 coupled =
        op->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space());

    DView2 mean("mean_state", state.extent(0), 4);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    NavierStokesWeakFormulation mean_form(1.4, 1.0e-3, 0.72, 5.0);
    const DView2 laminar_volume =
        mean_form.volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    const DView2 laminar_viscous =
        mean_form.viscous_volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());

    double largest_turbulent_difference = 0.0;
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 1; v < 4; ++v) {
            largest_turbulent_difference =
                std::max(largest_turbulent_difference,
                         std::abs(coupled(i, v) - laminar_volume(i, v) - laminar_viscous(i, v)));
        }
    }
    EXPECT_GT(largest_turbulent_difference, 1e-10);
}

TEST(SSTCoupledResidualTest, ZeroTurbulentFluxScaleRecoversTheLaminarMeanResidual) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    state(2, SSTStateLayout::MOMENTUM_X) = 0.2;
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        matching_turbulence_boundary(), 0.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_OMEGA);
    prepare_uniform(*op, mesh, state);
    const DView2 coupled =
        op->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space());

    DView2 mean("mean_state", state.extent(0), 4);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            mean(i, v) = state(i, v);
        }
    }
    NavierStokesWeakFormulation mean_form(1.4, 1.0e-3, 0.72, 5.0);
    const DView2 laminar_volume =
        mean_form.volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    const DView2 laminar_viscous =
        mean_form.viscous_volume_residual(0, mean, mesh->get_element_data(0), mesh->get_dg_space());
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            EXPECT_NEAR(coupled(i, v), laminar_volume(i, v) + laminar_viscous(i, v), 1e-13);
        }
    }
}

TEST(SSTCoupledResidualTest, ConservesInteriorTurbulenceFluxForAConstantState) {
    auto mesh = make_mesh(0.5);
    ASSERT_FALSE(mesh->get_interior_faces().empty());
    auto op = make_operator();
    const auto& face = mesh->get_interior_faces().front();
    const DView2 state_L = constant_state(mesh);
    const DView2 state_R = constant_state(mesh);
    const auto residual =
        op->interior_face_residual(face.elem_L, face.elem_R, state_L, state_R,
                                   mesh->get_element_face_data(face.elem_L, face.face_L),
                                   mesh->get_element_face_data(face.elem_R, face.face_R),
                                   mesh->get_dg_space(), face.permutation);

    EXPECT_NEAR(std::get<0>(residual)(0, SSTStateLayout::DENSITY_K) +
                    std::get<1>(residual)(0, SSTStateLayout::DENSITY_K),
                0.0, 1e-12);
    EXPECT_NEAR(std::get<0>(residual)(0, SSTStateLayout::DENSITY_OMEGA) +
                    std::get<1>(residual)(0, SSTStateLayout::DENSITY_OMEGA),
                0.0, 1e-12);
}

TEST(SSTCoupledResidualTest, MatchingBoundaryDataHasNoBoundaryResidualForAConstantState) {
    auto mesh = make_mesh();
    set_far_field_boundaries(mesh);
    auto op = make_operator();
    const auto [elem_id, face_id] = mesh->get_boundary_faces().front();
    const DView2 state = constant_state(mesh);
    const DView2 residual = op->boundary_face_residual(
        elem_id, face_id, state, mesh->get_element_face_data(elem_id, face_id),
        mesh->get_boundary_condition_euler(elem_id, face_id), mesh->get_dg_space());

    for (int i = 0; i < static_cast<int>(residual.extent(0)); ++i) {
        EXPECT_NEAR(residual(i, SSTStateLayout::DENSITY_K), 0.0, 1e-12);
        EXPECT_NEAR(residual(i, SSTStateLayout::DENSITY_OMEGA), 0.0, 1e-12);
    }
}

TEST(SSTCoupledResidualTest, SourceUsesTheEvaluatorConservativeUnitsWithoutAnExtraDensity) {
    auto mesh = make_mesh();
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        matching_turbulence_boundary(), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_OMEGA);
    const DView2 state = constant_state(mesh, 2.0);
    prepare_uniform(*op, mesh, state);
    const DView2 residual =
        op->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space());

    SSTFrozenMeanState model_state;
    model_state.density = 2.0;
    model_state.turbulent_kinetic_energy = 0.04;
    model_state.specific_dissipation_rate = 2.0;
    model_state.molecular_viscosity = 1.0e-3;
    model_state.wall_distance = 0.1;
    const double expected_source = SSTFrozenMeanModel{}.evaluate(model_state).sources.source_k();
    double element_measure = 0.0;
    const auto& element = mesh->get_element_data(0);
    const auto& weights = mesh->get_dg_space()->get_volume_quad()->weights;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        element_measure += weights[q] * std::abs(element.J_det_vol(q, 0));
    }
    EXPECT_NEAR(residual(0, SSTStateLayout::DENSITY_K), expected_source * element_measure, 1e-12);
}

TEST(SSTCoupledResidualTest, GenericAssemblerAllocatesSixStateResidualsAndOrdinaryMassBlocks) {
    auto mesh = make_mesh();
    set_far_field_boundaries(mesh);
    auto op = make_operator();
    DGResidualAssembler assembler(mesh, op);
    std::vector<DView2> state{constant_state(mesh)};
    const auto residual = assembler.assemble(state);
    const auto mass_inverse = assembler.assemble_mass_inverse_blocks();

    ASSERT_EQ(residual.size(), 1U);
    ASSERT_EQ(mass_inverse.size(), 1U);
    EXPECT_EQ(residual[0].extent(1), static_cast<std::size_t>(SSTStateLayout::N_VARIABLES));
    EXPECT_EQ(mass_inverse[0].extent(0), mesh->get_dg_space()->get_basis()->get_n_basis());
    EXPECT_EQ(mass_inverse[0].extent(1), mesh->get_dg_space()->get_basis()->get_n_basis());
    EXPECT_NEAR(residual[0](0, SSTStateLayout::DENSITY_K),
                op->volume_residual(0, state[0], mesh->get_element_data(0),
                                    mesh->get_dg_space())(0, SSTStateLayout::DENSITY_K),
                1e-12);
}

TEST(SSTCoupledResidualTest, RejectsAnInadmissibleReconstructedState) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    state(0, SSTStateLayout::DENSITY_OMEGA) = -1.0;
    auto op = make_operator();
    prepare_uniform(*op, mesh, state);
    EXPECT_THROW(static_cast<void>(op->volume_residual(0, state, mesh->get_element_data(0),
                                                       mesh->get_dg_space())),
                 std::invalid_argument);
}

// D7 (Bassi, spec L5/L7): a slightly negative reconstructed k is not rejected by the coupled
// residual. The closure uses k_bar = max(k, 0) (counted), and the volume, interior-face and
// boundary-face residuals are finite.
TEST(SSTCoupledResidualTest, D7SlightlyNegativeKGivesAFiniteResidual) {
    auto mesh = make_mesh(0.5);
    set_far_field_boundaries(mesh);
    auto op = make_operator();
    op->model().reset_activation_counts();
    DView2 state = constant_state(mesh, 1.0, -1.0e-6, 2.0);
    state(2, SSTStateLayout::MOMENTUM_X) = 0.05;  // some shear, so production terms are exercised
    const auto space = mesh->get_dg_space();
    prepare_uniform(*op, mesh, state);
    const auto expect_finite = [](const DView2& residual) {
        for (int i = 0; i < static_cast<int>(residual.extent(0)); ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                EXPECT_TRUE(std::isfinite(residual(i, v))) << i << ' ' << v;
            }
        }
    };
    DView2 volume;
    ASSERT_NO_THROW(volume = op->volume_residual(0, state, mesh->get_element_data(0), space));
    expect_finite(volume);
    const auto& face = mesh->get_interior_faces().front();
    std::tuple<DView2, DView2> interior;
    ASSERT_NO_THROW(
        interior = op->interior_face_residual(face.elem_L, face.elem_R, state, state,
                                              mesh->get_element_face_data(face.elem_L, face.face_L),
                                              mesh->get_element_face_data(face.elem_R, face.face_R),
                                              space, face.permutation));
    expect_finite(std::get<0>(interior));
    expect_finite(std::get<1>(interior));
    const auto [elem_id, face_id] = mesh->get_boundary_faces().front();
    DView2 boundary;
    ASSERT_NO_THROW(boundary = op->boundary_face_residual(
                        elem_id, face_id, state, mesh->get_element_face_data(elem_id, face_id),
                        mesh->get_boundary_condition_euler(elem_id, face_id), space));
    expect_finite(boundary);
    EXPECT_GT(op->model().activation_counts().k_clipped, 0);
    const DynVec diag = op->source_jacobian_diag(0, state, mesh->get_element_data(0), space);
    for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
        EXPECT_TRUE(std::isfinite(diag[v]));
    }
}

// K1: the point-implicit diagonal represents ONLY the pointwise destruction derivatives
//   d(-beta* rho k omega)/d(rho k)   = -beta* omega        (rho, rho*omega held fixed)
//   d(-beta rho omega^2)/d(rho omega) = -2 beta omega      (rho, rho*k and F1 held fixed)
// with the SST blending coefficients frozen; production and cross-diffusion stay explicit.
// The state is chosen with F1 saturated at 1 (500 nu/(d^2 omega) = 25 -> tanh(25^4) = 1) so that a
// finite difference through the full evaluator also freezes the blended beta, and beta_inner
// (0.075) differs from beta* (0.09), so using the blended beta for k is detectable.
TEST(SSTCoupledResidualTest, PointImplicitDiagonalMatchesFiniteDifferenceDestructionDerivative) {
    auto mesh = make_mesh();
    const double rho = 1.0;
    const double k = 0.04;
    const double omega = 2.0;
    const double d = 0.1;
    const DView2 state = constant_state(mesh, rho, k, omega);
    auto op = make_operator();
    prepare_uniform(*op, mesh, state);
    const DynVec diag =
        op->source_jacobian_diag(0, state, mesh->get_element_data(0), mesh->get_dg_space());

    const auto destruction = [&](double rho_k, double rho_omega) {
        SSTFrozenMeanState s;
        s.density = rho;
        s.turbulent_kinetic_energy = rho_k / rho;
        s.specific_dissipation_rate = rho_omega / rho;
        s.molecular_viscosity = 1.0e-3;
        s.wall_distance = d;
        const auto evaluation = SSTFrozenMeanModel{}.evaluate(s);
        EXPECT_NEAR(evaluation.coefficients.F1, 1.0, 1e-14);
        return std::pair<double, double>{evaluation.sources.destruction_k,
                                         evaluation.sources.destruction_omega};
    };
    const double h = 1.0e-6;
    const double fd_k = -(destruction(rho * k + h, rho * omega).first -
                          destruction(rho * k - h, rho * omega).first) /
                        (2.0 * h);
    const double fd_omega = -(destruction(rho * k, rho * omega + h).second -
                              destruction(rho * k, rho * omega - h).second) /
                            (2.0 * h);

    EXPECT_NEAR(fd_k, -SSTFrozenMeanModel::beta_star() * omega, 1e-8);
    EXPECT_NEAR(diag[SSTStateLayout::DENSITY_K], fd_k, 1e-8);
    EXPECT_NEAR(diag[SSTStateLayout::DENSITY_OMEGA], fd_omega, 1e-8);
    for (int v = 0; v < 4; ++v) {
        EXPECT_EQ(diag[v], 0.0);
    }
}

// K3: a missing wall-distance field used to silently become d = 1 everywhere.
TEST(SSTCoupledResidualTest, RequiresAnExplicitWallDistanceField) {
    EXPECT_THROW(
        static_cast<void>(SSTCoupledResidualOperator(
            1.4, 1.0e-3, 0.72, 0.9, 5.0, {}, matching_turbulence_boundary(), 1.0,
            SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_OMEGA)),
        std::invalid_argument);
    EXPECT_THROW(static_cast<void>(SSTCoupledResidualOperator(
                     1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
                     matching_turbulence_boundary(), 1.0, 0.0, SSTOmegaVariable::RHO_OMEGA)),
                 std::invalid_argument);
}

// K3: the geometric distance is exactly zero at wall-face quadrature points. The residual must
// evaluate there (using the documented floor) instead of throwing, and must report the floor.
TEST(SSTCoupledResidualTest, WallFaceWithZeroDistanceEvaluatesWithTheDocumentedFloor) {
    auto mesh = make_mesh();
    set_far_field_boundaries(mesh);
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2& x) { return x[1]; },
        matching_turbulence_boundary(), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_OMEGA);
    EXPECT_DOUBLE_EQ(op->wall_distance_floor(),
                     SSTCoupledResidualOperator::kDefaultWallDistanceFloor);
    EXPECT_EQ(op->wall_distance_floor_activations(), 0);
    const DView2 state = constant_state(mesh);
    bool found_wall_face = false;
    for (const auto& [elem_id, face_id] : mesh->get_boundary_faces()) {
        const auto& face_data = mesh->get_element_face_data(elem_id, face_id);
        if (std::abs(row2(face_data.quad_points, 0)[1]) > 1e-14) {
            continue;
        }
        found_wall_face = true;
        DView2 residual;
        ASSERT_NO_THROW(residual = op->boundary_face_residual(
                            elem_id, face_id, state, face_data,
                            mesh->get_boundary_condition_euler(elem_id, face_id),
                            mesh->get_dg_space()));
        for (int i = 0; i < static_cast<int>(residual.extent(0)); ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                EXPECT_TRUE(std::isfinite(residual(i, v)));
            }
        }
    }
    EXPECT_TRUE(found_wall_face);
    EXPECT_GT(op->wall_distance_floor_activations(), 0);

    auto negative = std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return -1.0; },
        matching_turbulence_boundary(), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_OMEGA);
    prepare_uniform(*negative, mesh, state);
    EXPECT_THROW(static_cast<void>(negative->volume_residual(0, state, mesh->get_element_data(0),
                                                             mesh->get_dg_space())),
                 std::invalid_argument);
}

// W3a/D1: the coupled residual passes div(u) to the closure, so the default (SST) production
// includes -2/3 mu_t div^2 - 2/3 rho k div, and set_model(SST-Vm) switches to mu_t Omega^2.
// A purely dilatational velocity (rho u linear in one basis mode, v = 0) has Omega = 0, so the
// SST-Vm k production vanishes and the SST one equals 2 mu_t S_ij S_ij - 2/3 mu_t div^2
// - 2/3 rho k div at every quadrature point.
TEST(SSTCoupledResidualTest, ProductionFormSwitchAndDilatationReachTheResidual) {
    auto mesh = make_mesh();
    DView2 state = constant_state(mesh);
    state(1, SSTStateLayout::MOMENTUM_X) = 0.3;
    auto op = make_operator();
    EXPECT_STREQ(op->model().variant_name(), "SST");
    const auto& element = mesh->get_element_data(0);
    const auto space = mesh->get_dg_space();
    prepare_uniform(*op, mesh, state);
    const DView2 residual_sst = op->volume_residual(0, state, element, space);
    op->set_model(SSTFrozenMeanModel(SSTProductionForm::VORTICITY));
    EXPECT_STREQ(op->model().variant_name(), "SST-Vm");
    const DView2 residual_vm = op->volume_residual(0, state, element, space);

    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int n_basis = static_cast<int>(phi.extent(1));
    double expected = 0.0;
    double max_divergence = 0.0;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        Vec2 grad_rhou{0.0, 0.0};
        for (int i = 0; i < n_basis; ++i) {
            grad_rhou +=
                state(i, SSTStateLayout::MOMENTUM_X) * row2(element.dphi_dx_vol, q * n_basis + i);
        }
        const Vec2 grad_u = grad_rhou;  // rho = 1 uniform
        SSTFrozenMeanState s;
        s.density = 1.0;
        s.turbulent_kinetic_energy = 0.04;
        s.specific_dissipation_rate = 2.0;
        s.molecular_viscosity = 1.0e-3;
        s.wall_distance = 0.1;
        s.strain_rate = std::sqrt(grad_u[0] * grad_u[0] + 0.5 * grad_u[1] * grad_u[1]);
        s.vorticity = std::abs(grad_u[1]);
        s.velocity_divergence = grad_u[0];
        max_divergence = std::max(max_divergence, std::abs(grad_u[0]));
        const auto sst = SSTFrozenMeanModel{}.evaluate(s);
        const auto vm = SSTFrozenMeanModel(SSTProductionForm::VORTICITY).evaluate(s);
        expected += weights[q] * std::abs(element.J_det_vol(q, 0)) * phi(q, 0) *
                    (sst.sources.source_k() - vm.sources.source_k());
    }
    ASSERT_GT(max_divergence, 0.1);
    ASSERT_GT(std::abs(expected), 1e-6);
    EXPECT_NEAR(residual_sst(0, SSTStateLayout::DENSITY_K) -
                    residual_vm(0, SSTStateLayout::DENSITY_K),
                expected, 1e-12);
}

namespace {

std::shared_ptr<SSTCoupledResidualOperator> make_scaled_operator(double flux_scale) {
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; },
        matching_turbulence_boundary(), flux_scale,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_OMEGA);
}

/** Six-state L2 projection of f(x) = {mean conserved (4), rho k, rho omega}. */
std::vector<DView2> project_six(const std::shared_ptr<DGMesh>& mesh,
                                const std::function<std::array<double, 6>(const Vec2&)>& f) {
    auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<DView2> coeffs(mesh->get_n_elements());
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        std::vector<double> M(n_basis * n_basis, 0.0);
        std::vector<double> b(n_basis * 6, 0.0);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
            const auto U = f(row2(elem.quad_points_vol, q));
            for (int i = 0; i < n_basis; ++i) {
                for (int j = 0; j < n_basis; ++j) {
                    M[i * n_basis + j] += w * phi(q, i) * phi(q, j);
                }
                for (int v = 0; v < 6; ++v) {
                    b[i * 6 + v] += w * phi(q, i) * U[v];
                }
            }
        }
        for (int c = 0; c < n_basis; ++c) {
            for (int r = c + 1; r < n_basis; ++r) {
                const double factor = M[r * n_basis + c] / M[c * n_basis + c];
                for (int k = c; k < n_basis; ++k) {
                    M[r * n_basis + k] -= factor * M[c * n_basis + k];
                }
                for (int v = 0; v < 6; ++v) {
                    b[r * 6 + v] -= factor * b[c * 6 + v];
                }
            }
        }
        coeffs[e] = DView2("c", n_basis, 6);
        for (int r = n_basis - 1; r >= 0; --r) {
            for (int v = 0; v < 6; ++v) {
                double sum = b[r * 6 + v];
                for (int k = r + 1; k < n_basis; ++k) {
                    sum -= M[r * n_basis + k] * coeffs[e](k, v);
                }
                coeffs[e](r, v) = sum / M[r * n_basis + r];
            }
        }
    }
    return coeffs;
}

std::shared_ptr<DGMesh> make_bottom_wall_mesh(const std::shared_ptr<BoundaryConditionEuler>& wall) {
    auto mesh = make_unit_square_quad_mesh(2, 0.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 6);
    auto far_field =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, Vec4{1.0, 0.3, 0.0, 1.0});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, far_field);
    }
    mesh->set_boundary_condition_euler("Bottom", wall);
    return mesh;
}

/** Turbulent part (flux scale 1 minus flux scale 0) of the boundary residual on one face. */
DView2 turbulent_boundary_part(const std::shared_ptr<DGMesh>& mesh,
                               const DGMesh::FaceConnectivity& face, const DView2& state) {
    const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
    const DView2 full = make_scaled_operator(1.0)->boundary_face_residual(
        face.elem_L, face.face_L, state, fd, face.bc_euler, mesh->get_dg_space());
    const DView2 laminar = make_scaled_operator(0.0)->boundary_face_residual(
        face.elem_L, face.face_L, state, fd, face.bc_euler, mesh->get_dg_space());
    DView2 difference("turbulent_part", full.extent(0), full.extent(1));
    for (int i = 0; i < static_cast<int>(full.extent(0)); ++i) {
        for (int v = 0; v < static_cast<int>(full.extent(1)); ++v) {
            difference(i, v) = full(i, v) - laminar(i, v);
        }
    }
    return difference;
}

}  // namespace

// SIPG for the turbulent mean-flow fluxes (Wave 2). At a fluid at rest with uniform k, omega
// (mu_t = rho k / omega, unaffected by small momentum perturbations since a1 omega > Omega F2),
// the linearised turbulent stress + heat flux operator on momentum and energy is a
// constant-coefficient Lame + conduction operator (G_kl^T = G_lk), so its SIPG bilinear form is
// symmetric. It is isolated as J(flux scale 1) - J(flux scale 0): the k/omega rows and the
// laminar and inviscid parts are identical in both. Without the adjoint term (IIPG) it is not.
TEST(SSTCoupledResidualTest, TurbulentMeanFlowOperatorIsSymmetricAtRest) {
    auto mesh = make_unit_square_quad_mesh(3, 0.15);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 6);
    set_far_field_boundaries(mesh);
    const double k = 1.0;
    const double omega = 10.0;  // mu_t = 0.1 >> mu = 1e-3
    const Vec4 mean = mean_state();
    const auto base = project_six(mesh, [&](const Vec2&) {
        return std::array<double, 6>{mean[0], mean[1], mean[2], mean[3], k, omega};
    });
    DGResidualAssembler with_turbulence(mesh, make_scaled_operator(1.0));
    DGResidualAssembler without_turbulence(mesh, make_scaled_operator(0.0));
    const int n_elem = mesh->get_n_elements();
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    struct Dof {
        int e, i, v;
    };
    std::vector<Dof> dofs;
    for (int e = 0; e < n_elem; ++e) {
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 1; v < 4; ++v) {
                dofs.push_back({e, i, v});
            }
        }
    }
    const int n = static_cast<int>(dofs.size());
    std::vector<double> J(static_cast<size_t>(n) * n, 0.0);
    const double eps = 1.0e-5;
    auto turbulent_residual = [&](const std::vector<DView2>& state) {
        auto full = with_turbulence.assemble(state);
        const auto laminar = without_turbulence.assemble(state);
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 6; ++v) {
                    full[e](i, v) -= laminar[e](i, v);
                }
            }
        }
        return full;
    };
    for (int col = 0; col < n; ++col) {
        std::vector<DView2> plus(n_elem), minus(n_elem);
        for (int e = 0; e < n_elem; ++e) {
            plus[e] = DView2("p", n_basis, 6);
            minus[e] = DView2("m", n_basis, 6);
            Kokkos::deep_copy(plus[e], base[e]);
            Kokkos::deep_copy(minus[e], base[e]);
        }
        plus[dofs[col].e](dofs[col].i, dofs[col].v) += eps;
        minus[dofs[col].e](dofs[col].i, dofs[col].v) -= eps;
        const auto Rp = turbulent_residual(plus);
        const auto Rm = turbulent_residual(minus);
        for (int row = 0; row < n; ++row) {
            const Dof& d = dofs[row];
            J[static_cast<size_t>(row) * n + col] =
                (Rp[d.e](d.i, d.v) - Rm[d.e](d.i, d.v)) / (2.0 * eps);
        }
    }
    double max_entry = 0.0;
    double max_asymmetry = 0.0;
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            max_entry = std::max(max_entry, std::abs(J[static_cast<size_t>(r) * n + c]));
            max_asymmetry = std::max(max_asymmetry, std::abs(J[static_cast<size_t>(r) * n + c] -
                                                             J[static_cast<size_t>(c) * n + r]));
        }
    }
    ASSERT_GT(max_entry, 0.0);
    EXPECT_LT(max_asymmetry / max_entry, 1.0e-6)
        << "max |J - J^T| / max |J| = " << max_asymmetry / max_entry;
}

// S3 for the turbulent fluxes: a stationary adiabatic no-slip wall carries no turbulent energy
// flux (u_wall . tau_t = 0, q_t . n = 0), even with mu_t > 0, a nonzero discrete wall velocity
// and a wall-normal temperature gradient in the interior trace.
TEST(SSTCoupledResidualTest, AdiabaticWallCarriesNoTurbulentEnergyFlux) {
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         Vec4{1.0, 0.0, 0.0, 1.0});
    auto mesh = make_bottom_wall_mesh(wall);
    const auto state = project_six(mesh, [](const Vec2& x) {
        const double rho = 1.0 + 0.1 * x[0];
        const double T = 1.0 + 0.5 * x[1] + 0.2 * x[0];
        const Vec4 U = primitive_to_conserved(Vec4{rho, 0.3 + 0.2 * x[1], 0.1 * x[0], rho * T});
        return std::array<double, 6>{U[0], U[1], U[2], U[3], rho * 1.0, rho * 10.0};
    });
    int wall_faces = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Bottom") {
            continue;
        }
        ++wall_faces;
        const DView2 turbulent = turbulent_boundary_part(mesh, face, state[face.elem_L]);
        double momentum = 0.0;
        for (int i = 0; i < static_cast<int>(turbulent.extent(0)); ++i) {
            EXPECT_NEAR(turbulent(i, SSTStateLayout::MEAN_TOTAL_ENERGY), 0.0, 1.0e-14);
            momentum = std::max(momentum, std::abs(turbulent(i, SSTStateLayout::MOMENTUM_X)));
        }
        EXPECT_GT(momentum, 1.0e-3) << "the turbulent wall shear must be active";
    }
    EXPECT_EQ(wall_faces, 2);
}

// Isothermal no-slip wall on the SST path: the turbulent energy penalty targets the wall
// temperature (energy rho c_v T_wall at the wall velocity). For a uniform interior at rest
// every consistency and adjoint contribution vanishes on the constant test mode (grad phi_0 =
// 0, grad U = 0), leaving sigma0 (p+1)^2 s_E / h (E_wall - E_L) |face| with the energy penalty
// scale s_E = gamma mu_t / (Pr_t rho).
TEST(SSTCoupledResidualTest, IsothermalWallTurbulentEnergyPenaltyTargetsWallTemperature) {
    const double T_wall = 2.0;
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         Vec4{1.0, 0.0, 0.0, 1.0});
    wall->set_isothermal_wall_temperature(T_wall);
    auto mesh = make_bottom_wall_mesh(wall);
    const double rho = 1.0, p = 1.2, k = 1.0, omega = 10.0;
    const Vec4 mean = mean_state(rho, p);
    const auto state = project_six(mesh, [&](const Vec2&) {
        return std::array<double, 6>{mean[0], mean[1], mean[2], mean[3], rho * k, rho * omega};
    });
    const double mu_t = rho * k / omega;
    const double gamma = 1.4;
    const double s_E = gamma * mu_t / (0.9 * rho);
    const double E_wall = rho * T_wall / (gamma - 1.0);
    const int order = 2;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Bottom") {
            continue;
        }
        const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
        const DView2 turbulent = turbulent_boundary_part(mesh, face, state[face.elem_L]);
        const double h = fd.h_perp(0, 0);
        const double length = fd.length(0, 0);
        const double expected =
            5.0 * (order + 1) * (order + 1) * s_E / h * (E_wall - mean[3]) * length;
        ASSERT_GT(expected, 0.0);
        EXPECT_NEAR(turbulent(0, SSTStateLayout::MEAN_TOTAL_ENERGY), expected, 1e-10 * expected);
    }
}

namespace {

/** Four-state conserved part of a six-state coefficient view. */
DView2 first_four_columns(const DView2& six) {
    DView2 four("four", six.extent(0), 4);
    for (int i = 0; i < static_cast<int>(six.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            four(i, v) = six(i, v);
        }
    }
    return four;
}

DView2 add_views(const DView2& a, const DView2& b) {
    DView2 sum("sum", a.extent(0), a.extent(1));
    for (int i = 0; i < static_cast<int>(a.extent(0)); ++i) {
        for (int v = 0; v < static_cast<int>(a.extent(1)); ++v) {
            sum(i, v) = a(i, v) + b(i, v);
        }
    }
    return sum;
}

/** max |sst(:, 0..3) - laminar| and max |laminar| over the entries. */
void accumulate_difference(const DView2& sst, const DView2& laminar, double& max_difference,
                           double& max_entry) {
    for (int i = 0; i < static_cast<int>(laminar.extent(0)); ++i) {
        for (int v = 0; v < 4; ++v) {
            max_difference = std::max(max_difference, std::abs(sst(i, v) - laminar(i, v)));
            max_entry = std::max(max_entry, std::abs(laminar(i, v)));
        }
    }
}

}  // namespace

// W3b / Hartmann--Houston (JCP 2008): the turbulent mean-flow interior penalty must be the
// flux-Jacobian-weighted sigma0 (p+1)^2/h {G_t(U)} [U] (x) n . n, like the laminar one. A jump
// purely along the entropy/density direction (U_R = (1 + eps) U_L: same velocity and
// temperature on both sides) is in the null space of G_t, carries no turbulent stress or heat
// flux, and must not be penalised. The former per-equation diagonal scalar penalty
// (4/3 mu_t/rho on [rho u], kappa_t (gamma-1)/rho on [rho E]) acted on it whenever u != 0.
TEST(SSTCoupledResidualTest, TurbulentFaceTermsIgnoreEntropyDirectionJump) {
    auto mesh = make_unit_square_quad_mesh(2, 0.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 6);
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const Vec4 mean_L = primitive_to_conserved(Vec4{1.0, 0.4, -0.2, 0.8});
    const double k = 1.0;
    const double omega = 10.0;  // mu_t = 0.1 >> mu
    const double scale = 1.05;
    DView2 c_L("cL", n_basis, 6);
    DView2 c_R("cR", n_basis, 6);
    for (int v = 0; v < 4; ++v) {
        c_L(0, v) = mean_L[v];
        c_R(0, v) = scale * mean_L[v];
    }
    c_L(0, SSTStateLayout::DENSITY_K) = mean_L[0] * k;
    c_L(0, SSTStateLayout::DENSITY_OMEGA) = mean_L[0] * omega;
    c_R(0, SSTStateLayout::DENSITY_K) = scale * mean_L[0] * k;
    c_R(0, SSTStateLayout::DENSITY_OMEGA) = scale * mean_L[0] * omega;
    const auto& face = mesh->get_interior_faces().front();
    const auto& fd_L = mesh->get_element_face_data(face.elem_L, face.face_L);
    const auto& fd_R = mesh->get_element_face_data(face.elem_R, face.face_R);
    auto turbulent_part = [&](const DView2& left, const DView2& right) {
        const auto full = make_scaled_operator(1.0)->interior_face_residual(
            face.elem_L, face.elem_R, left, right, fd_L, fd_R, space, face.permutation);
        const auto laminar = make_scaled_operator(0.0)->interior_face_residual(
            face.elem_L, face.elem_R, left, right, fd_L, fd_R, space, face.permutation);
        double largest = 0.0;
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 1; v < 4; ++v) {
                largest = std::max(
                    {largest, std::abs(std::get<0>(full)(i, v) - std::get<0>(laminar)(i, v)),
                     std::abs(std::get<1>(full)(i, v) - std::get<1>(laminar)(i, v))});
            }
        }
        return largest;
    };
    EXPECT_LT(turbulent_part(c_L, c_R), 1.0e-12)
        << "the turbulent face terms act on an entropy-direction jump";

    // A velocity jump is penalised by the turbulent terms.
    const Vec4 mean_R2 = primitive_to_conserved(Vec4{1.0, 0.5, -0.2, 0.8});
    DView2 c_R2("cR2", n_basis, 6);
    Kokkos::deep_copy(c_R2, c_L);
    for (int v = 0; v < 4; ++v) {
        c_R2(0, v) = mean_R2[v];
    }
    EXPECT_GT(turbulent_part(c_L, c_R2), 1.0e-3);
}

// W3b / Gate 5 "multi-element zero/frozen mu_t limit": with a frozen, spatially uniform eddy
// viscosity (rho k = mu_t0 omega0 and omega = omega0 everywhere, so mu_t = rho a1 k/(a1 omega) =
// mu_t0 exactly, F2 ~ 0 through a large wall distance) and turbulent_flux_scale = 1, the SST
// mean-flow residual (Euler + laminar mu + turbulent mu_t) must equal the laminar
// Navier--Stokes residual with mu_eff = mu + mu_t0 and the matching conductivity
// kappa_eff = kappa + kappa_t, i.e. Pr_eff = mu_eff / (mu/Pr + mu_t0/Pr_t). Checked term by
// term (volume, interior faces, boundary faces) on a distorted 3 x 3 mesh at p = 2 with the
// box manufactured state, far-field sides, an isothermal no-slip wall (bottom) and a moving
// adiabatic no-slip wall (top). Every SIPG ingredient -- consistency flux, adjoint term and
// penalty -- is linear in (mu, kappa), so the equality is exact to rounding only if the
// turbulent penalty has the same G-weighted form as the laminar one.
TEST(SSTCoupledResidualTest, FrozenUniformEddyViscosityMatchesLaminarWithEffectiveViscosity) {
    const double gamma = 1.4;
    const double mu = 0.01;
    const double prandtl = 0.72;
    const double turbulent_prandtl = 0.9;
    const double sigma0 = 5.0;
    const double mu_t0 = 0.2;
    const double omega0 = 50.0;
    const double mu_eff = mu + mu_t0;
    const double prandtl_eff = mu_eff / (mu / prandtl + mu_t0 / turbulent_prandtl);

    auto mesh = make_unit_square_quad_mesh(3, 0.15);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 6);
    const auto space = mesh->get_dg_space();
    auto solution =
        std::make_shared<NSManufacturedSolution>(NSManufacturedFamily::Box, gamma, mu, prandtl);
    auto far_field = std::make_shared<BoundaryConditionEuler>(
        BCTypeEuler::FAR_FIELD, [solution](const Vec2& x) -> DynVec {
            const Vec4 w = solution->primitive(x);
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
    auto moving_adiabatic = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                                     DynVec{1.0, 0.3, 0.0, 1.0});
    mesh->set_boundary_condition_euler("Top", moving_adiabatic);

    const auto state = project_six(mesh, [&](const Vec2& x) {
        const Vec4 U = solution->conserved(x);
        return std::array<double, 6>{U[0], U[1], U[2], U[3], mu_t0 * omega0, omega0 * U[0]};
    });
    SSTBoundaryProvider provider = [&](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.1; };
        data.omega_value = [omega0](const Vec2&) { return omega0; };
        return data;
    };
    const SSTCoupledResidualOperator sst(
        gamma, mu, prandtl, turbulent_prandtl, sigma0, [](const Vec2&) { return 1.0e3; }, provider,
        1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_OMEGA);
    const NavierStokesWeakFormulation laminar(gamma, mu_eff, prandtl_eff, sigma0);
    sst.prepare_residual(state, *mesh);  // lifted model velocity gradient (mu_t frozen here)

    double volume_difference = 0.0, volume_entry = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        const DView2 four = first_four_columns(state[e]);
        const DView2 expected = add_views(laminar.volume_residual(e, four, elem, space),
                                          laminar.viscous_volume_residual(e, four, elem, space));
        accumulate_difference(sst.volume_residual(e, state[e], elem, space), expected,
                              volume_difference, volume_entry);
    }
    double face_difference = 0.0, face_entry = 0.0;
    for (const auto& face : mesh->get_interior_faces()) {
        const auto& fd_L = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& fd_R = mesh->get_element_face_data(face.elem_R, face.face_R);
        const DView2 four_L = first_four_columns(state[face.elem_L]);
        const DView2 four_R = first_four_columns(state[face.elem_R]);
        const auto inviscid = laminar.interior_face_residual(
            face.elem_L, face.elem_R, four_L, four_R, fd_L, fd_R, space, face.permutation);
        const DView2 inv_L = first_four_columns(std::get<0>(inviscid));
        const DView2 inv_R = first_four_columns(std::get<1>(inviscid));
        const auto viscous = laminar.viscous_interior_face_residual(
            face.elem_L, face.elem_R, four_L, four_R, fd_L, fd_R, space, face.permutation);
        const DView2 expected_L = add_views(inv_L, std::get<0>(viscous));
        const DView2 expected_R = add_views(inv_R, std::get<1>(viscous));
        const auto coupled =
            sst.interior_face_residual(face.elem_L, face.elem_R, state[face.elem_L],
                                       state[face.elem_R], fd_L, fd_R, space, face.permutation);
        accumulate_difference(std::get<0>(coupled), expected_L, face_difference, face_entry);
        accumulate_difference(std::get<1>(coupled), expected_R, face_difference, face_entry);
    }
    double boundary_difference = 0.0, boundary_entry = 0.0;
    int wall_faces = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        wall_faces += (face.bc_tag == "Bottom" || face.bc_tag == "Top") ? 1 : 0;
        const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
        const DView2 four = first_four_columns(state[face.elem_L]);
        const DView2 inviscid = first_four_columns(
            laminar.boundary_face_residual(face.elem_L, four, fd, face.bc_euler, space));
        const DView2 expected =
            add_views(inviscid, laminar.viscous_boundary_face_residual(face.elem_L, four, fd,
                                                                       face.bc_euler, space));
        accumulate_difference(sst.boundary_face_residual(face.elem_L, face.face_L,
                                                         state[face.elem_L], fd, face.bc_euler,
                                                         space),
                              expected, boundary_difference, boundary_entry);
    }
    ASSERT_EQ(wall_faces, 6);
    ASSERT_GT(volume_entry, 1.0e-3);
    ASSERT_GT(face_entry, 1.0e-3);
    ASSERT_GT(boundary_entry, 1.0e-3);
    EXPECT_LT(volume_difference / volume_entry, 1.0e-12) << "volume terms";
    EXPECT_LT(face_difference / face_entry, 1.0e-12) << "interior-face terms";
    EXPECT_LT(boundary_difference / boundary_entry, 1.0e-12) << "boundary-face terms";
}

// W3b: same as NavierStokesSIPGTest.MovingAdiabaticWallPenaltyDoesWorkAtTheWallVelocity for the
// turbulent fluxes: at a moving adiabatic wall the turbulent penalty is the full
// sigma0 (p+1)^2/h G_t,ad(U_b)(U_h - U_b) (x) n . n (no turbulent heat flux), whose energy row is
// the work of the momentum penalty at the wall velocity; it used to be zeroed.
TEST(SSTCoupledResidualTest, MovingAdiabaticWallTurbulentPenaltyDoesWorkAtTheWallVelocity) {
    const double wall_speed = 0.3;
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         Vec4{1.0, wall_speed, 0.0, 1.0});
    auto mesh = make_bottom_wall_mesh(wall);
    const Vec4 mean = primitive_to_conserved(Vec4{1.0, -0.1, 0.05, 0.8});
    const auto state = project_six(mesh, [&](const Vec2&) {
        return std::array<double, 6>{mean[0], mean[1], mean[2], mean[3], 1.0, 10.0};
    });
    int wall_faces = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Bottom") {
            continue;
        }
        ++wall_faces;
        const DView2 turbulent = turbulent_boundary_part(mesh, face, state[face.elem_L]);
        const double momentum = turbulent(0, SSTStateLayout::MOMENTUM_X);
        ASSERT_GT(std::abs(momentum), 1.0e-3);
        EXPECT_NEAR(turbulent(0, SSTStateLayout::MEAN_TOTAL_ENERGY), wall_speed * momentum,
                    1.0e-10 * std::abs(momentum));
    }
    EXPECT_EQ(wall_faces, 2);
}

// W3b / Gate 5 at the level of a steady solve: the box manufactured solution solved with the SST
// mean-flow residual at a frozen uniform eddy viscosity (mu = 0.01, mu_t0 = 0.2; see
// NSManufacturedOptions::frozen_turbulent_viscosity) on a wall-graded mesh with bottom-row
// aspect ratio >= 100 converges to the same discrete solution as the laminar solve with
// mu_eff = 0.21 and Pr_eff = mu_eff/(mu/Pr + mu_t0/Pr_t) (identical discrete operators, so the
// errors agree to the Newton tolerance).
TEST(SSTCoupledResidualTest, FrozenEddyViscositySteadySolveMatchesLaminarOnGradedMesh) {
    NSManufacturedOptions opts;
    opts.family = NSManufacturedFamily::Box;
    opts.order = 1;
    opts.cells_per_side = 4;
    opts.y_stretch = 5.0;
    opts.y_cells_factor = 4;
    opts.mu = 0.01;
    opts.frozen_turbulent_viscosity = 0.2;
    const NSManufacturedResult sst = run_ns_manufactured_solution(opts);
    NSManufacturedOptions laminar_opts = opts;
    laminar_opts.frozen_turbulent_viscosity = 0.0;
    laminar_opts.mu = 0.21;
    laminar_opts.prandtl = 0.21 / (0.01 / opts.prandtl + 0.2 / opts.turbulent_prandtl);
    const NSManufacturedResult laminar = run_ns_manufactured_solution(laminar_opts);
    ASSERT_TRUE(sst.converged) << sst.failure;
    ASSERT_TRUE(laminar.converged) << laminar.failure;
    EXPECT_GE(sst.max_aspect_ratio, 100.0);
    EXPECT_NEAR(sst.l2_error_velocity, laminar.l2_error_velocity,
                1.0e-6 * laminar.l2_error_velocity);
    EXPECT_NEAR(sst.l2_error_temperature, laminar.l2_error_temperature,
                1.0e-6 * laminar.l2_error_temperature);
    EXPECT_NEAR(sst.l2_error_total, laminar.l2_error_total, 1.0e-6 * laminar.l2_error_total);
}

// W9 item 6: channel_point_data's total shear is the residual's shear stress
// (mu + mu_t)(du/dy + dv/dx); the laminar part used to omit mu dv/dx (zero in a 1D channel).
TEST(SSTCoupledResidualTest, ChannelPointDataShearIncludesTheLaminarCrossDerivative) {
    auto op = make_operator();
    const double rho = 1.0;
    const Vec4 mean = mean_state(rho);
    const DynVec state{mean[0], mean[1], mean[2], mean[3], rho * 0.04, rho * 2.0};
    GradUDyn gradient(SSTStateLayout::N_VARIABLES, Vec2{0.0, 0.0});
    gradient[SSTStateLayout::MOMENTUM_X] = Vec2{0.0, 0.3};  // du/dy = 0.3 (u = 0 at the point)
    gradient[SSTStateLayout::MOMENTUM_Y] = Vec2{0.2, 0.0};  // dv/dx = 0.2
    const auto point = op->channel_point_data(state, gradient, Vec2{0.5, 0.5});
    EXPECT_DOUBLE_EQ(point.du_dy, 0.3);
    EXPECT_NEAR(point.total_shear_xy, (1.0e-3 + point.turbulent_viscosity) * (0.3 + 0.2), 1e-15);
}

// ---------------------------------------------------------------------------------------------
// sst.omega_wall_treatment (projected analytic near-wall omega, Schoenawa & Hartmann 2014)
// ---------------------------------------------------------------------------------------------

namespace {

constexpr double kWallTestNu = 1.0e-3;
constexpr double kWallTestOmegaWall = 1.0e4;

std::shared_ptr<DGMesh> make_wall_mesh() {
    auto mesh = make_mesh(0.25);
    const auto far =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, Vec4{1.0, 0.0, 0.0, 1.2});
    const auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                               Vec4{1.0, 0.0, 0.0, 1.2});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, name == "Bottom" ? wall : far);
    }
    return mesh;
}

std::shared_ptr<SSTCoupledResidualOperator> make_log_wall_operator() {
    SSTBoundaryProvider provider = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.04; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        return data;
    };
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, kWallTestNu, 0.72, 0.9, 5.0, [](const Vec2& x) { return x[1]; }, provider, 1.0,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_LOG_OMEGA, 1.0,
        0.0);
}

SSTCoupledResidualOperator::NearWallOmegaProfile wall_test_profile() {
    return [](const Vec2&, double d) {
        return sst_near_wall_omega(kWallTestNu, kWallTestOmegaWall, d);
    };
}

/** Uniform mean flow and k; column 5 = rho ln 2, or rho Pi w_an in the wall elements of `op`. */
std::vector<DView2> wall_test_state(const std::shared_ptr<DGMesh>& mesh,
                                    const SSTCoupledResidualOperator* projected) {
    const double rho = 1.0;
    std::vector<DView2> state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 s = constant_state(mesh, rho, 0.04, 1.0);
        s(0, SSTStateLayout::DENSITY_OMEGA) = rho * std::log(2.0);
        if (projected != nullptr && projected->is_omega_wall_element(e)) {
            const std::vector<double>& c = projected->omega_wall_projection(e);
            for (int i = 0; i < static_cast<int>(c.size()); ++i) {
                s(i, SSTStateLayout::DENSITY_OMEGA) = rho * c[static_cast<size_t>(i)];
            }
        }
        state.push_back(s);
    }
    return state;
}

}  // namespace

TEST(SSTOmegaWallTreatmentTest, ParsesTheConfigKeyAndTheNearWallProfileMatchesD6) {
    EXPECT_EQ(parse_sst_omega_wall_treatment("dirichlet"), SSTOmegaWallTreatment::DIRICHLET);
    EXPECT_EQ(parse_sst_omega_wall_treatment("projected"), SSTOmegaWallTreatment::PROJECTED);
    EXPECT_EQ(parse_sst_omega_wall_treatment("projected_weak"),
              SSTOmegaWallTreatment::PROJECTED_WEAK);
    EXPECT_THROW(static_cast<void>(parse_sst_omega_wall_treatment("strong")),
                 std::invalid_argument);
    EXPECT_EQ(to_string(SSTOmegaWallTreatment::PROJECTED_WEAK), "projected_weak");
    // omega_an(0) = omega_wall; y0 = Delta_d1/sqrt(10) for omega_wall = sst_wall_omega(nu, d1).
    const double d1 = 2.0e-4;
    const double omega_wall = sst_wall_omega(kWallTestNu, d1);
    EXPECT_NEAR(sst_near_wall_omega(kWallTestNu, omega_wall, 0.0) / omega_wall, 1.0, 1e-13);
    const double y = 0.01;
    const double y0 = d1 / std::sqrt(10.0);
    EXPECT_NEAR(sst_near_wall_omega(kWallTestNu, omega_wall, y) /
                    (6.0 * kWallTestNu / (0.075 * (y + y0) * (y + y0))),
                1.0, 1e-12);
}

TEST(SSTOmegaWallTreatmentTest, DefaultDirichletIsBitIdentical) {
    auto mesh = make_wall_mesh();
    const auto plain = make_log_wall_operator();
    const auto explicit_dirichlet = make_log_wall_operator();
    explicit_dirichlet->set_omega_wall_treatment(SSTOmegaWallTreatment::DIRICHLET, *mesh,
                                                 wall_test_profile());
    EXPECT_EQ(plain->omega_wall_treatment(), SSTOmegaWallTreatment::DIRICHLET);
    EXPECT_FALSE(explicit_dirichlet->is_omega_wall_element(0));
    const auto state = wall_test_state(mesh, nullptr);
    const auto a = DGResidualAssembler(mesh, plain).assemble(state);
    const auto b = DGResidualAssembler(mesh, explicit_dirichlet).assemble(state);
    for (size_t e = 0; e < a.size(); ++e) {
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                EXPECT_EQ(a[e](i, v), b[e](i, v)) << e << ' ' << i << ' ' << v;
            }
        }
    }
}

TEST(SSTOmegaWallTreatmentTest, ProjectedStateHasZeroWallOmegaResidualAndLeavesOthersUnchanged) {
    auto mesh = make_wall_mesh();
    const auto dirichlet = make_log_wall_operator();
    const auto projected = make_log_wall_operator();
    projected->set_omega_wall_treatment(SSTOmegaWallTreatment::PROJECTED, *mesh,
                                        wall_test_profile());
    int n_wall = 0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        n_wall += projected->is_omega_wall_element(e) ? 1 : 0;
    }
    ASSERT_GT(n_wall, 0);
    ASSERT_LT(n_wall, mesh->get_n_elements());

    const auto state = wall_test_state(mesh, projected.get());
    const auto r_projected = DGResidualAssembler(mesh, projected).assemble(state);
    const auto r_dirichlet = DGResidualAssembler(mesh, dirichlet).assemble(state);
    // Scale of a wall element's projection rows: the residual of a unit shift of rho w.
    auto shifted = state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        shifted[static_cast<size_t>(e)] = DView2("shifted", state[e].extent(0), state[e].extent(1));
        Kokkos::deep_copy(shifted[static_cast<size_t>(e)], state[static_cast<size_t>(e)]);
        shifted[static_cast<size_t>(e)](0, SSTStateLayout::DENSITY_OMEGA) += 1.0;
    }
    const auto r_shifted = DGResidualAssembler(mesh, projected).assemble(shifted);

    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& rp = r_projected[static_cast<size_t>(e)];
        const auto& rd = r_dirichlet[static_cast<size_t>(e)];
        if (projected->is_omega_wall_element(e)) {
            double scale = 0.0;
            for (int i = 0; i < static_cast<int>(rp.extent(0)); ++i) {
                scale = std::max(scale, std::abs(r_shifted[static_cast<size_t>(e)](
                                            i, SSTStateLayout::DENSITY_OMEGA)));
            }
            ASSERT_GT(scale, 0.0);
            for (int i = 0; i < static_cast<int>(rp.extent(0)); ++i) {
                EXPECT_LE(std::abs(rp(i, SSTStateLayout::DENSITY_OMEGA)), 1.0e-11 * scale)
                    << "wall element " << e << " row " << i;
            }
            continue;
        }
        for (int i = 0; i < static_cast<int>(rp.extent(0)); ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                EXPECT_NEAR(rp(i, v), rd(i, v), 1.0e-12 * (1.0 + std::abs(rd(i, v))))
                    << "element " << e << ' ' << i << ' ' << v;
            }
        }
    }
}
