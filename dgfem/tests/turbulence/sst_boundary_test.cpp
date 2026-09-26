/**
 * @file sst_boundary_test.cpp
 * @brief SST turbulence boundary contract: diffusive data vs advective inflow/outflow ghosts.
 */

#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_boundary.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

// W4: these tests exercise the retained rho*omega path (their states store rho*omega), so the
// operator pins SSTOmegaVariable::RHO_OMEGA (the default is now the log path).

namespace {

constexpr double kRho = 1.0;
constexpr double kU = 0.5;
constexpr double kPressure = 1.0;
constexpr double kK = 0.04;
constexpr double kOmega = 2.0;

std::shared_ptr<DGMesh> make_mesh(double dx, double xmax) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(dx, false, 0.0, xmax, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    return mesh;
}

DView2 uniform_state(const std::shared_ptr<DGMesh>& mesh) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const Vec4 mean = primitive_to_conserved(Vec4{kRho, kU, 0.0, kPressure});
    DView2 state("sst_boundary_state", n_basis, SSTStateLayout::N_VARIABLES);
    for (int v = 0; v < 4; ++v) {
        state(0, v) = mean[v];
    }
    state(0, SSTStateLayout::DENSITY_K) = kRho * kK;
    state(0, SSTStateLayout::DENSITY_OMEGA) = kRho * kOmega;
    return state;
}

std::shared_ptr<BoundaryConditionEuler> far_field(double u) {
    return std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                    Vec4{kRho, u, 0.0, kPressure});
}

SSTTurbulenceBoundaryData zero_gradient() {
    SSTTurbulenceBoundaryData data;
    data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
    data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
    data.k_value = [](const Vec2&) { return 0.0; };
    data.omega_value = [](const Vec2&) { return 0.0; };
    return data;
}

SSTTurbulenceBoundaryData dirichlet(double k, double omega) {
    SSTTurbulenceBoundaryData data;
    data.k_value = [k](const Vec2&) { return k; };
    data.omega_value = [omega](const Vec2&) { return omega; };
    return data;
}

std::shared_ptr<SSTCoupledResidualOperator> make_operator(SSTBoundaryProvider provider) {
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; }, std::move(provider), 1.0,
        SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_OMEGA);
}

// Boundary face of element 0 whose outward normal is closest to `direction`.
std::pair<int, int> face_with_normal(const std::shared_ptr<DGMesh>& mesh, const Vec2& direction) {
    for (const auto& [elem_id, face_id] : mesh->get_boundary_faces()) {
        const Vec2 n = to_vec2(mesh->get_element_face_data(elem_id, face_id).normal);
        if (dot(n, direction) > 0.99) {
            return {elem_id, face_id};
        }
    }
    throw std::runtime_error("no boundary face with the requested normal");
}

// Expected boundary contribution -int_face phi_0 F for the local Rusanov scalar flux with
// interior trace q_L, ghost q_R, and normal velocities un_L/un_R.
double expected_mode0(const std::shared_ptr<DGMesh>& mesh, int elem_id, int face_id, double q_L,
                      double q_R, double un_L, double un_R) {
    const auto& face = mesh->get_element_face_data(elem_id, face_id);
    const auto& weights = mesh->get_dg_space()->get_face_quad()->weights;
    const double wave_speed = std::max(std::abs(un_L), std::abs(un_R));
    const double flux = 0.5 * (q_L * un_L + q_R * un_R) - 0.5 * wave_speed * (q_R - q_L);
    double result = 0.0;
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        result -= weights[q] * scalar_of(face.length) * 0.5 * face.phi(q, 0) * flux;
    }
    return result;
}

}  // namespace

TEST(SSTBoundaryTest, NeumannAndRobinDataAreFluxesAndMayBeZero) {
    const SSTTurbulenceBoundaryData data = zero_gradient();
    EXPECT_DOUBLE_EQ(data.evaluate_k_diffusion_data(Vec2{0.0, 0.0}), 0.0);
    EXPECT_DOUBLE_EQ(data.evaluate_omega_diffusion_data(Vec2{0.0, 0.0}), 0.0);

    SSTTurbulenceBoundaryData robin = zero_gradient();
    robin.omega_diffusion_type = ScalarDiffusionBoundaryType::ROBIN;
    robin.omega_robin_alpha = 1.0;
    robin.omega_value = [](const Vec2&) { return -0.5; };
    EXPECT_DOUBLE_EQ(robin.evaluate_omega_diffusion_data(Vec2{0.0, 0.0}), -0.5);

    SSTTurbulenceBoundaryData bad_flux = zero_gradient();
    bad_flux.k_value = [](const Vec2&) { return std::numeric_limits<double>::quiet_NaN(); };
    EXPECT_THROW(static_cast<void>(bad_flux.evaluate_k_diffusion_data(Vec2{0.0, 0.0})),
                 std::invalid_argument);

    // Dirichlet data are states: omega must stay positive, k non-negative.
    const SSTTurbulenceBoundaryData zero_omega = dirichlet(0.0, 0.0);
    EXPECT_DOUBLE_EQ(zero_omega.evaluate_k_diffusion_data(Vec2{0.0, 0.0}), 0.0);
    EXPECT_THROW(static_cast<void>(zero_omega.evaluate_omega_diffusion_data(Vec2{0.0, 0.0})),
                 std::invalid_argument);
}

TEST(SSTBoundaryTest, InflowDataAreSeparateFromDiffusiveData) {
    SSTTurbulenceBoundaryData data = zero_gradient();
    EXPECT_THROW(static_cast<void>(data.evaluate_k_inflow(Vec2{0.0, 0.0})), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(data.evaluate_omega_inflow(Vec2{0.0, 0.0})),
                 std::invalid_argument);
    data.k_advective_inflow = [](const Vec2&) { return 0.07; };
    data.omega_advective_inflow = [](const Vec2&) { return 3.0; };
    EXPECT_DOUBLE_EQ(data.evaluate_k_inflow(Vec2{0.0, 0.0}), 0.07);
    EXPECT_DOUBLE_EQ(data.evaluate_omega_inflow(Vec2{0.0, 0.0}), 3.0);
    data.omega_advective_inflow = [](const Vec2&) { return 0.0; };
    EXPECT_THROW(static_cast<void>(data.evaluate_omega_inflow(Vec2{0.0, 0.0})),
                 std::invalid_argument);

    // Dirichlet values double as inflow values when no separate inflow callback is given.
    const SSTTurbulenceBoundaryData fixed = dirichlet(0.05, 4.0);
    EXPECT_DOUBLE_EQ(fixed.evaluate_k_inflow(Vec2{0.0, 0.0}), 0.05);
    EXPECT_DOUBLE_EQ(fixed.evaluate_omega_inflow(Vec2{0.0, 0.0}), 4.0);
}

// Outflow face (beta.n > 0) whose mean ghost is slower than the interior (far field u = 0.3,
// interior u = 0.5). A zero-gradient k boundary must use the interior k as the upwind ghost;
// using the Neumann flux datum 0 as a ghost k removes extra k (the Rusanov jump term).
TEST(SSTBoundaryTest, ZeroGradientOutflowUsesTheInteriorTraceAsGhost) {
    auto mesh = make_mesh(1.0, 1.0);
    const auto bc = far_field(0.3);
    const auto [elem_id, face_id] = face_with_normal(mesh, Vec2{1.0, 0.0});
    const DView2 state = uniform_state(mesh);
    const auto& face_data = mesh->get_element_face_data(elem_id, face_id);

    // k zero-gradient, omega Dirichlet (isolates the k ghost).
    SSTTurbulenceBoundaryData k_only = zero_gradient();
    k_only.omega_diffusion_type = ScalarDiffusionBoundaryType::DIRICHLET;
    k_only.omega_value = [](const Vec2&) { return kOmega; };
    auto op = make_operator([k_only](int, int) { return k_only; });
    const DView2 residual =
        op->boundary_face_residual(elem_id, face_id, state, face_data, bc, mesh->get_dg_space());
    EXPECT_NEAR(residual(0, SSTStateLayout::DENSITY_K),
                expected_mode0(mesh, elem_id, face_id, kRho * kK, kRho * kK, kU, 0.3), 1e-13);

    // Fully zero-gradient k and omega must evaluate (zero omega flux datum is legal).
    auto op_zero = make_operator([](int, int) { return zero_gradient(); });
    DView2 residual_zero;
    ASSERT_NO_THROW(residual_zero = op_zero->boundary_face_residual(
                        elem_id, face_id, state, face_data, bc, mesh->get_dg_space()));
    EXPECT_NEAR(residual_zero(0, SSTStateLayout::DENSITY_K),
                expected_mode0(mesh, elem_id, face_id, kRho * kK, kRho * kK, kU, 0.3), 1e-13);
    EXPECT_NEAR(residual_zero(0, SSTStateLayout::DENSITY_OMEGA),
                expected_mode0(mesh, elem_id, face_id, kRho * kOmega, kRho * kOmega, kU, 0.3),
                1e-13);
}

// Inflow face (beta.n < 0): the upwind ghost is the advective inflow datum, not the flux datum.
TEST(SSTBoundaryTest, InflowFaceUsesTheAdvectiveInflowData) {
    auto mesh = make_mesh(1.0, 1.0);
    const auto bc = far_field(0.3);
    const auto [elem_id, face_id] = face_with_normal(mesh, Vec2{-1.0, 0.0});
    const DView2 state = uniform_state(mesh);
    const auto& face_data = mesh->get_element_face_data(elem_id, face_id);

    SSTTurbulenceBoundaryData data = zero_gradient();
    data.k_advective_inflow = [](const Vec2&) { return 0.07; };
    data.omega_advective_inflow = [](const Vec2&) { return 3.0; };
    auto op = make_operator([data](int, int) { return data; });
    const DView2 residual =
        op->boundary_face_residual(elem_id, face_id, state, face_data, bc, mesh->get_dg_space());
    EXPECT_NEAR(residual(0, SSTStateLayout::DENSITY_K),
                expected_mode0(mesh, elem_id, face_id, kRho * kK, kRho * 0.07, -kU, -0.3), 1e-13);
    EXPECT_NEAR(residual(0, SSTStateLayout::DENSITY_OMEGA),
                expected_mode0(mesh, elem_id, face_id, kRho * kOmega, kRho * 3.0, -kU, -0.3),
                1e-13);

    // Neumann data without inflow data at an inflow face is missing data, not zero turbulence.
    auto op_missing = make_operator([](int, int) { return zero_gradient(); });
    EXPECT_THROW(static_cast<void>(op_missing->boundary_face_residual(
                     elem_id, face_id, state, face_data, bc, mesh->get_dg_space())),
                 std::invalid_argument);
}

// Slip wall with flow through the DG trace (v = 0.1 toward the top wall): the reflected ghost
// makes the mean normal velocity vanish (to rounding), so the zero-gradient ghost is the interior
// trace and the k/omega advective flux through the wall is zero -- no inflow data are needed and
// no k is drained (a ghost k = 0 would remove rho*k*v through the wall).
TEST(SSTBoundaryTest, ZeroGradientSlipWallHasNoAdvectiveTurbulenceFlux) {
    auto mesh = make_mesh(1.0, 1.0);
    const auto slip = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL,
                                                               Vec4{kRho, kU, 0.0, kPressure});
    const auto [elem_id, face_id] = face_with_normal(mesh, Vec2{0.0, 1.0});
    DView2 state = uniform_state(mesh);
    const Vec4 mean = primitive_to_conserved(Vec4{kRho, kU, 0.1, kPressure});
    for (int v = 0; v < 4; ++v) {
        state(0, v) = mean[v];
    }
    auto op = make_operator([](int, int) { return zero_gradient(); });
    DView2 residual;
    ASSERT_NO_THROW(residual = op->boundary_face_residual(
                        elem_id, face_id, state, mesh->get_element_face_data(elem_id, face_id),
                        slip, mesh->get_dg_space()));
    EXPECT_NEAR(residual(0, SSTStateLayout::DENSITY_K), 0.0, 1e-14);
    EXPECT_NEAR(residual(0, SSTStateLayout::DENSITY_OMEGA), 0.0, 1e-14);
}

// Uniform channel flow with Dirichlet inflow (Left), zero-gradient outflow (Right) and
// zero-gradient slip walls (Top/Bottom): transport must vanish, so d(rho k)/dt equals the local
// SST source in every element and k is neither drained nor injected at any boundary.
TEST(SSTBoundaryTest, ZeroGradientOutflowPreservesUniformK) {
    auto mesh = make_mesh(0.5, 2.0);
    const auto slip = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL,
                                                               Vec4{kRho, kU, 0.0, kPressure});
    mesh->set_boundary_condition_euler("Left", far_field(kU));
    mesh->set_boundary_condition_euler("Right", far_field(kU));
    mesh->set_boundary_condition_euler("Top", slip);
    mesh->set_boundary_condition_euler("Bottom", slip);
    SSTBoundaryProvider provider = [mesh](int elem_id, int face_id) {
        return mesh->get_face_boundary_tag(elem_id, face_id) == "Left" ? dirichlet(kK, kOmega)
                                                                       : zero_gradient();
    };
    SSTCoupledSolver solver(mesh, make_operator(std::move(provider)));
    SSTCoupledSolver::State state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        state.push_back(uniform_state(mesh));
    }
    SSTCoupledSolver::State rhs;
    ASSERT_NO_THROW(rhs = solver.compute_rhs(state));

    SSTFrozenMeanState model_state;
    model_state.density = kRho;
    model_state.turbulent_kinetic_energy = kK;
    model_state.specific_dissipation_rate = kOmega;
    model_state.molecular_viscosity = 1.0e-3;
    model_state.wall_distance = 0.1;
    const auto sources = SSTFrozenMeanModel{}.evaluate(model_state).sources;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        EXPECT_NEAR(rhs[e](0, SSTStateLayout::DENSITY_K), sources.source_k(), 1e-12) << e;
        EXPECT_NEAR(rhs[e](0, SSTStateLayout::DENSITY_OMEGA), sources.source_omega(), 1e-12) << e;
        for (int i = 1; i < static_cast<int>(rhs[e].extent(0)); ++i) {
            EXPECT_NEAR(rhs[e](i, SSTStateLayout::DENSITY_K), 0.0, 1e-12) << e << "," << i;
        }
    }
}

// D6 (decided 2026-09-26): omega_wall = 10 * 6 nu/(beta1 Delta_d1^2) with a FIXED physical first
// distance Delta_d1 = 0.1 nu/u_tau (Delta_d1+ = 0.1), never the mesh size. In wall units
// (nu = u_tau = 1) omega_wall+ = 60/(0.075 * 0.01) = 8e4, the value of tools/sst_channel_1d.py.
TEST(SSTBoundaryTest, D6WallOmegaHelperUsesAFixedFirstDistance) {
    EXPECT_DOUBLE_EQ(sst_wall_first_distance(1.0, 1.0), 0.1);
    EXPECT_NEAR(sst_wall_omega(1.0, sst_wall_first_distance(1.0, 1.0)), 8.0e4, 1e-9);
    // Channel Re_tau = 550 (delta = u_tau = 1, nu = 1/550): Delta_d1 = 0.1/550.
    const double nu = 1.0 / 550.0;
    const double d1 = sst_wall_first_distance(nu, 1.0, 0.1);
    EXPECT_NEAR(d1, 0.1 / 550.0, 1e-18);
    EXPECT_NEAR(sst_wall_omega(nu, d1), 60.0 * nu / (0.075 * d1 * d1), 1e-6);
    // Exact near-wall profile omega = 6 nu/(beta1 (y + y0)^2) through omega_wall: y0 = d1/sqrt(10).
    const double y0 =
        std::sqrt(6.0 * nu / (SSTFrozenMeanModel::beta_inner() * sst_wall_omega(nu, d1)));
    EXPECT_NEAR(y0, d1 / std::sqrt(10.0), 1e-15);
    EXPECT_THROW(static_cast<void>(sst_wall_omega(0.0, 0.1)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(sst_wall_omega(1.0, -0.1)), std::invalid_argument);
    EXPECT_THROW(static_cast<void>(sst_wall_first_distance(1.0, 0.0)), std::invalid_argument);
}
