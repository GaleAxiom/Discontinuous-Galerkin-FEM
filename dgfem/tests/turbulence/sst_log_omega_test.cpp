/**
 * @file sst_log_omega_test.cpp
 * @brief W4 log-omega checks of spec L9: T2 (evaluator identity), T5 (F1 blending through a shear
 *        layer), T6 (zero-mu_t limit), T8 (realizability) and the L8 point-implicit Jacobian.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

#include <algorithm>
#include <array>
#include <limits>
#include <memory>
#include <random>
#include <tuple>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

/** rho*omega evaluator input equivalent to a log-omega input (omega = omega_ref e^{log_omega}). */
SSTFrozenMeanState equivalent_rho_omega_state(const SSTLogOmegaState& s) {
    SSTFrozenMeanState r;
    r.density = s.density;
    r.turbulent_kinetic_energy = s.turbulent_kinetic_energy;
    r.specific_dissipation_rate = s.omega_ref * std::exp(s.log_omega);
    r.molecular_viscosity = s.molecular_viscosity;
    r.wall_distance = s.wall_distance;
    r.strain_rate = std::sqrt(std::max(0.0, s.strain_xx * s.strain_xx + s.strain_yy * s.strain_yy +
                                                2.0 * s.strain_xy * s.strain_xy));
    r.vorticity = s.vorticity;
    r.velocity_divergence = s.strain_xx + s.strain_yy;
    r.grad_turbulent_kinetic_energy = s.grad_turbulent_kinetic_energy;
    r.grad_specific_dissipation_rate = r.specific_dissipation_rate * s.grad_log_omega;
    return r;
}

double rel_diff(double a, double b, double scale = 0.0) {
    const double denominator = std::max({std::abs(a), std::abs(b), scale, 1.0e-300});
    return std::abs(a - b) / denominator;
}

std::shared_ptr<DGMesh> make_mesh(double cell_size, int order) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    auto mesh = MeshCreator::create_rectangular_mesh(cell_size, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                              SSTStateLayout::N_VARIABLES);
    return mesh;
}

std::shared_ptr<SSTCoupledResidualOperator> make_log_operator(double wall_distance = 0.1,
                                                              double omega_ref = 1.0) {
    SSTBoundaryProvider boundaries = [](int, int) {
        SSTTurbulenceBoundaryData data;
        data.k_value = [](const Vec2&) { return 0.04; };
        data.omega_value = [](const Vec2&) { return 2.0; };
        return data;
    };
    return std::make_shared<SSTCoupledResidualOperator>(
        1.4, 1.0e-3, 0.72, 0.9, 5.0, [wall_distance](const Vec2&) { return wall_distance; },
        std::move(boundaries), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_LOG_OMEGA, omega_ref);
}

/** Constant log-path state (mode 0 of the Legendre quad basis is the constant 1). */
DView2 constant_log_state(const std::shared_ptr<DGMesh>& mesh, double rho, double k, double omega,
                          double omega_ref = 1.0) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const Vec4 mean = primitive_to_conserved(Vec4{rho, 0.0, 0.0, 1.2});
    DView2 state("sst_log_state", n_basis, SSTStateLayout::N_VARIABLES);
    for (int v = 0; v < 4; ++v) {
        state(0, v) = mean[v];
    }
    state(0, SSTStateLayout::DENSITY_K) = rho * k;
    state(0, SSTStateLayout::DENSITY_LOG_OMEGA) = rho * std::log(omega / omega_ref);
    return state;
}

}  // namespace

// T2: with the realizability limiter OFF, the log-omega evaluator is the rho*omega closure:
// mu_t, F1, F2, C_Dkw, P_k, D_k identical and omega (P - D + C) = P_omega - D_omega + D_omegak,
// relative 1e-13, at random admissible points (both production forms, k of either sign).
TEST(SSTLogOmegaTest, T2EvaluatorIdentityWithTheRhoOmegaClosure) {
    std::mt19937_64 rng(20260926);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const auto uniform = [&](double a, double b) { return a + (b - a) * unit(rng); };
    double worst_coefficient = 0.0;
    int worst_index = -1;
    double worst_identity = 0.0;
    for (const SSTProductionForm form : {SSTProductionForm::STRESS, SSTProductionForm::VORTICITY}) {
        const SSTFrozenMeanModel model(form, SSTRealizabilityLimiter::OFF);
        for (int n = 0; n < 2000; ++n) {
            SSTLogOmegaState s;
            s.density = uniform(0.2, 3.0);
            s.turbulent_kinetic_energy = uniform(-0.01, 1.0);
            s.omega_ref = std::exp(uniform(-3.0, 3.0));
            s.log_omega = uniform(-4.0, 8.0);
            s.molecular_viscosity = std::exp(uniform(-12.0, -2.0));
            s.wall_distance = std::exp(uniform(-8.0, 1.0));
            s.strain_xx = uniform(-5.0, 5.0);
            s.strain_yy = uniform(-5.0, 5.0);
            s.strain_xy = uniform(-5.0, 5.0);
            s.vorticity = uniform(0.0, 10.0);
            s.grad_turbulent_kinetic_energy = Vec2{uniform(-3.0, 3.0), uniform(-3.0, 3.0)};
            s.grad_log_omega = Vec2{uniform(-30.0, 30.0), uniform(-30.0, 30.0)};
            const SSTLogOmegaEvaluation log_eval = model.evaluate_log_omega(s);
            const SSTFrozenMeanEvaluation ref = model.evaluate(equivalent_rho_omega_state(s));
            ASSERT_FALSE(log_eval.realizability_clipped);
            const auto& a = log_eval.closure;
            // P = 2 mu_t S^2 - 2/3 mu_t div^2 - 2/3 rho k div cancels; compare it on the scale of
            // its terms (each term individually agrees to round-off).
            const double div = s.strain_xx + s.strain_yy;
            const double mu_t = ref.coefficients.turbulent_viscosity;
            const double production_scale =
                2.0 * mu_t * equivalent_rho_omega_state(s).strain_rate *
                    equivalent_rho_omega_state(s).strain_rate +
                2.0 / 3.0 * mu_t * div * div +
                2.0 / 3.0 * s.density * std::max(s.turbulent_kinetic_energy, 0.0) * std::abs(div) +
                std::abs(ref.sources.production_k);
            const std::array<std::pair<double, double>, 7> pairs{{
                {rel_diff(a.coefficients.turbulent_viscosity, ref.coefficients.turbulent_viscosity),
                 0},
                // F1, F2 in [0, 1] are compared on the scale 1, and C_Dkw on the scale of the
                // terms of grad k . grad log_omega: the rho*omega input grad omega = omega grad
                // log_omega is itself rounded, which a cancelling dot product amplifies.
                {rel_diff(a.coefficients.F1, ref.coefficients.F1, 1.0), 1},
                {rel_diff(a.coefficients.F2, ref.coefficients.F2, 1.0), 2},
                {rel_diff(a.coefficients.diffusion_omega, ref.coefficients.diffusion_omega), 3},
                {rel_diff(a.cross_diffusion_kw, ref.cross_diffusion_kw,
                          2.0 * s.density * SSTFrozenMeanModel::sigma_omega2() *
                              (std::abs(s.grad_turbulent_kinetic_energy[0] * s.grad_log_omega[0]) +
                               std::abs(s.grad_turbulent_kinetic_energy[1] * s.grad_log_omega[1]))),
                 4},
                {rel_diff(a.sources.production_k, ref.sources.production_k, production_scale), 5},
                {rel_diff(a.sources.destruction_k, ref.sources.destruction_k), 6},
            }};
            for (const auto& [difference, index] : pairs) {
                if (difference > worst_coefficient) {
                    worst_coefficient = difference;
                    worst_index = static_cast<int>(index);
                }
            }
            const double omega = log_eval.omega_r;
            const double lhs = omega * (log_eval.sources.production - log_eval.sources.destruction +
                                        log_eval.sources.cross_diffusion);
            const double rhs = ref.sources.source_omega();
            const double scale = std::abs(ref.sources.production_omega) +
                                 std::abs(ref.sources.destruction_omega) +
                                 std::abs(ref.sources.cross_diffusion_omega);
            worst_identity = std::max(worst_identity, rel_diff(lhs, rhs, scale));
            // The gradient source is the exact image of the omega diffusion: Gamma |grad lw|^2.
            EXPECT_NEAR(log_eval.sources.gradient,
                        ref.coefficients.diffusion_omega * dot(s.grad_log_omega, s.grad_log_omega),
                        1e-13 * std::abs(log_eval.sources.gradient) + 1e-300);
        }
    }
    const char* names[] = {"mu_t", "F1", "F2", "Gamma_omega", "C_Dkw", "P_k", "D_k"};
    std::printf("[T2] worst relative difference: coefficients %.3e (%s), source identity %.3e\n",
                worst_coefficient, worst_index >= 0 ? names[worst_index] : "-", worst_identity);
    EXPECT_LT(worst_coefficient, 1.0e-13);
    EXPECT_LT(worst_identity, 1.0e-13);
}

// T5: F1 on the log path through a shear layer (d = y in [1e-3, 1]): k drops from 0.01 to 1e-6
// and omega from 90 to 10 across t = tanh((y - 0.3)/0.05), so grad k . grad omega > 0 in the
// layer (the C_Dkw term of arg1 is active there) and C_Dkw hits its 1e-20 floor outside it. F1
// must go from 1 to 0 (monotone to 1e-6: where F1 < 1e-5 the C_Dkw branch wiggles at 5e-7), and
// the log-path values must equal the rho*omega evaluator pointwise, floor activations included.
TEST(SSTLogOmegaTest, T5BlendingThroughAShearLayerMatchesTheRhoOmegaEvaluator) {
    const double nu = 1.0e-5;
    const SSTFrozenMeanModel model(SSTProductionForm::STRESS, SSTRealizabilityLimiter::OFF);
    const int n = 400;
    double previous_F1 = 2.0;
    int floor_activations_log = 0;
    int floor_activations_ref = 0;
    int cd_branch_points = 0;
    double F1_first = -1.0;
    double F1_last = -1.0;
    double worst = 0.0;
    for (int i = 0; i < n; ++i) {
        const double y = 1.0e-3 + (1.0 - 1.0e-3) * i / (n - 1);
        const double t = std::tanh((y - 0.3) / 0.05);
        const double dt = (1.0 - t * t) / 0.05;
        const double k = 0.005 * (1.0 - t) + 1.0e-6;
        const double dk = -0.005 * dt;
        const double omega = 50.0 - 40.0 * t;
        const double domega = -40.0 * dt;
        SSTLogOmegaState s;
        s.density = 1.0;
        s.turbulent_kinetic_energy = k;
        s.omega_ref = 1.0;
        s.log_omega = std::log(omega);
        s.molecular_viscosity = nu;
        s.wall_distance = y;
        const double dudy = 2.0 * (1.0 - t * t);  // shear concentrated in the layer
        s.strain_xy = 0.5 * dudy;
        s.vorticity = dudy;
        s.grad_turbulent_kinetic_energy = Vec2{0.0, dk};
        s.grad_log_omega = Vec2{0.0, domega / omega};
        const auto log_eval = model.evaluate_log_omega(s);
        const auto ref = model.evaluate(equivalent_rho_omega_state(s));
        const double F1 = log_eval.closure.coefficients.F1;
        EXPECT_LE(F1, previous_F1 + 1e-6) << "F1 not monotone at y = " << y;
        previous_F1 = F1;
        worst = std::max({worst, rel_diff(F1, ref.coefficients.F1, 1e-300),
                          rel_diff(log_eval.closure.coefficients.F2, ref.coefficients.F2),
                          rel_diff(log_eval.closure.cross_diffusion_kw, ref.cross_diffusion_kw),
                          rel_diff(log_eval.closure.coefficients.turbulent_viscosity,
                                   ref.coefficients.turbulent_viscosity)});
        floor_activations_log += log_eval.closure.cross_diffusion_kw == 1.0e-20 ? 1 : 0;
        floor_activations_ref += ref.cross_diffusion_kw == 1.0e-20 ? 1 : 0;
        const double arg_a =
            std::max(std::sqrt(k) / (0.09 * omega * y), 500.0 * nu / (y * y * omega));
        const double arg_cd = 4.0 * 0.856 * k / (log_eval.closure.cross_diffusion_kw * y * y);
        cd_branch_points += arg_cd < arg_a ? 1 : 0;
        if (i == 0) {
            F1_first = F1;
        }
        F1_last = F1;
    }
    std::printf("[T5] F1 from %.12f (y = 1e-3) to %.3e (y = 1); C_Dkw floor active at %d/%d "
                "points (rho*omega evaluator: %d); C_Dkw branch of arg1 active at %d points; worst "
                "relative difference to the rho*omega evaluator %.3e\n",
                F1_first, F1_last, floor_activations_log, n, floor_activations_ref,
                cd_branch_points, worst);
    EXPECT_NEAR(F1_first, 1.0, 1e-10);
    EXPECT_LT(F1_last, 1e-10);
    EXPECT_LT(worst, 1e-13);
    EXPECT_EQ(floor_activations_log, floor_activations_ref);
    EXPECT_GT(floor_activations_log, 0);
    EXPECT_GT(cd_branch_points, 0);
}

// T8: a shear state with omega < 3 lambda_max activates the realizability limiter: the counter
// increments, omega_r = 3 lambda_max, and the model Reynolds stress R = 2/3 rho k - 2 mu_t S*
// (3x3, 2D mean flow) is positive semi-definite with omega_r while it is not with omega.
TEST(SSTLogOmegaTest, T8RealizabilityLimiterKeepsTheModelStressPositive) {
    const SSTFrozenMeanModel model;  // ON by default (decision O4)
    ASSERT_EQ(model.realizability(), SSTRealizabilityLimiter::ON);
    SSTLogOmegaState s;
    s.density = 1.0;
    s.turbulent_kinetic_energy = 0.1;
    s.omega_ref = 1.0;
    s.molecular_viscosity = 1.0e-5;
    s.wall_distance = 10.0;  // F2 ~ 0: mu_t = rho k/omega_r
    s.strain_xx = 0.3;
    s.strain_yy = -0.1;
    s.strain_xy = 2.0;
    s.vorticity = 1.0;
    const double lambda = SSTFrozenMeanModel::strain_lambda_max(0.3, -0.1, 2.0);
    s.log_omega = std::log(0.5 * lambda);  // omega = 1.5 lambda_max < 3 lambda_max
    const auto before = model.activation_counts().omega_realizability_clipped;
    const auto eval = model.evaluate_log_omega(s);
    EXPECT_TRUE(eval.realizability_clipped);
    EXPECT_EQ(model.activation_counts().omega_realizability_clipped, before + 1);
    EXPECT_NEAR(eval.omega_r, 3.0 * lambda, 1e-14 * lambda);

    const auto min_eigenvalue = [&](double mu_t) {
        const double div = s.strain_xx + s.strain_yy;
        const double iso = 2.0 / 3.0 * s.density * s.turbulent_kinetic_energy;
        const double rxx = iso - 2.0 * mu_t * (s.strain_xx - div / 3.0);
        const double ryy = iso - 2.0 * mu_t * (s.strain_yy - div / 3.0);
        const double rxy = -2.0 * mu_t * s.strain_xy;
        const double rzz = iso - 2.0 * mu_t * (-div / 3.0);
        const double mean = 0.5 * (rxx + ryy);
        const double radius = std::sqrt(0.25 * (rxx - ryy) * (rxx - ryy) + rxy * rxy);
        return std::min(mean - radius, rzz);
    };
    const double mu_t_r = eval.closure.coefficients.turbulent_viscosity;
    EXPECT_GE(min_eigenvalue(mu_t_r), -1e-14);
    // Without the limiter the same state gives a non-realizable stress.
    const SSTFrozenMeanModel off(SSTProductionForm::STRESS, SSTRealizabilityLimiter::OFF);
    const auto unlimited = off.evaluate_log_omega(s);
    EXPECT_FALSE(unlimited.realizability_clipped);
    EXPECT_LT(min_eigenvalue(unlimited.closure.coefficients.turbulent_viscosity), -1e-3);

    // Residual level: the counter increments on a sheared element, and the conserved state the
    // residual was given is untouched (the limiter acts inside the closure only).
    auto mesh = make_mesh(1.0, 1);
    auto op = make_log_operator(10.0);
    op->model().reset_activation_counts();
    DView2 state = constant_log_state(mesh, 1.0, 0.1, 1.0e-3);
    state(2, SSTStateLayout::MOMENTUM_X) = 0.2;
    DView2 copy("copy", state.extent(0), state.extent(1));
    Kokkos::deep_copy(copy, state);
    op->prepare_residual({state}, *mesh);  // BR2 lifted gradient of Gamma |grad lw|^2 (O1)
    static_cast<void>(
        op->volume_residual(0, state, mesh->get_element_data(0), mesh->get_dg_space()));
    EXPECT_GT(op->model().activation_counts().omega_realizability_clipped, 0);
    for (int i = 0; i < static_cast<int>(state.extent(0)); ++i) {
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            EXPECT_EQ(state(i, v), copy(i, v));
        }
    }
}

// T6: zero-mu_t limit on the log path, k = 0 everywhere: mu_t = 0, Gamma_k = Gamma_omega = mu, and
// the mean-flow residual is bit-identical to the laminar four-state residual (volume, interior and
// boundary faces, nonuniform mean flow, far field).
TEST(SSTLogOmegaTest, T6ZeroEddyViscosityMeanResidualIsBitIdenticalToLaminar) {
    SSTLogOmegaState s;
    s.density = 1.3;
    s.turbulent_kinetic_energy = 0.0;
    s.log_omega = 1.2;
    s.molecular_viscosity = 1.0e-3;
    s.wall_distance = 0.2;
    s.strain_xy = 0.7;
    s.vorticity = 1.4;
    s.grad_log_omega = Vec2{0.3, -2.0};
    const auto eval = SSTFrozenMeanModel{}.evaluate_log_omega(s);
    EXPECT_EQ(eval.closure.coefficients.turbulent_viscosity, 0.0);
    EXPECT_EQ(eval.closure.coefficients.diffusion_k, 1.0e-3);
    EXPECT_EQ(eval.closure.coefficients.diffusion_omega, 1.0e-3);
    EXPECT_EQ(eval.sources.cross_diffusion, 0.0);  // grad k = 0

    auto mesh = make_mesh(0.5, 2);
    const auto bc =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, Vec4{1.0, 0.2, 0.0, 1.2});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, bc);
    }
    auto op = make_log_operator(0.2);
    NavierStokesWeakFormulation laminar(1.4, 1.0e-3, 0.72, 5.0);
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> six;
    std::vector<DView2> four;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 state = constant_log_state(mesh, 1.0, 0.0, 3.0);
        state(1, SSTStateLayout::MOMENTUM_X) = 0.05 * (e + 1);
        state(2, SSTStateLayout::MOMENTUM_X) = 0.2;
        state(1, SSTStateLayout::DENSITY) = 0.03;
        state(3, SSTStateLayout::MOMENTUM_Y) = -0.04;
        state(4, SSTStateLayout::DENSITY_LOG_OMEGA) = 0.3;
        DView2 mean("mean", n_basis, 4);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                mean(i, v) = state(i, v);
            }
        }
        six.push_back(state);
        four.push_back(mean);
    }
    op->prepare_residual(six, *mesh);  // BR2 lifted gradient of Gamma |grad lw|^2 (O1)
    const auto expect_equal_mean = [](const DView2& sst, const DView2& a, const DView2& b) {
        for (int i = 0; i < static_cast<int>(sst.extent(0)); ++i) {
            for (int v = 0; v < 4; ++v) {
                EXPECT_EQ(sst(i, v), a(i, v) + b(i, v)) << i << ' ' << v;
            }
        }
    };
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        const DView2 inviscid = laminar.volume_residual(e, four[e], elem, space);
        DView2 inviscid_copy("inv", inviscid.extent(0), 4);
        Kokkos::deep_copy(inviscid_copy, inviscid);
        expect_equal_mean(op->volume_residual(e, six[e], elem, space), inviscid_copy,
                          laminar.viscous_volume_residual(e, four[e], elem, space));
    }
    for (const auto& face : mesh->get_interior_faces()) {
        const auto& fL = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& fR = mesh->get_element_face_data(face.elem_R, face.face_R);
        const auto sst =
            op->interior_face_residual(face.elem_L, face.elem_R, six[face.elem_L], six[face.elem_R],
                                       fL, fR, space, face.permutation);
        const auto [iL, iR] =
            laminar.interior_face_residual(face.elem_L, face.elem_R, four[face.elem_L],
                                           four[face.elem_R], fL, fR, space, face.permutation);
        const DView2 iL_copy("iL", iL.extent(0), 4);
        const DView2 iR_copy("iR", iR.extent(0), 4);
        Kokkos::deep_copy(iL_copy, iL);
        Kokkos::deep_copy(iR_copy, iR);
        const auto [vL, vR] = laminar.viscous_interior_face_residual(
            face.elem_L, face.elem_R, four[face.elem_L], four[face.elem_R], fL, fR, space,
            face.permutation);
        expect_equal_mean(std::get<0>(sst), iL_copy, vL);
        expect_equal_mean(std::get<1>(sst), iR_copy, vR);
    }
    for (const auto& [elem_id, face_id] : mesh->get_boundary_faces()) {
        const auto& fd = mesh->get_element_face_data(elem_id, face_id);
        const auto bc_e = mesh->get_boundary_condition_euler(elem_id, face_id);
        const DView2 sst =
            op->boundary_face_residual(elem_id, face_id, six[elem_id], fd, bc_e, space);
        const DView2 inviscid =
            laminar.boundary_face_residual(elem_id, four[elem_id], fd, bc_e, space);
        DView2 inviscid_copy("inv", inviscid.extent(0), 4);
        Kokkos::deep_copy(inviscid_copy, inviscid);
        expect_equal_mean(
            sst, inviscid_copy,
            laminar.viscous_boundary_face_residual(elem_id, four[elem_id], fd, bc_e, space));
    }
}

// L8 finite-difference test (replaces the rho*omega K1 test on the log path). Constant state
// rho = 1, k = 0.04, omega = 2, d = 0.1 (F1 = 1 to 1e-14): the diagonal equals the central
// difference of the destruction terms w.r.t. rho*log_omega and rho*k, the destruction derivative
// of rho*log_omega is -beta1 omega (half the rho*omega value), and the complete volume source of a
// uniform state has the same derivative including the F1(omega) dependence.
TEST(SSTLogOmegaTest, PointImplicitDiagonalMatchesFiniteDifferenceOfTheLogOmegaSources) {
    auto mesh = make_mesh(1.0, 1);
    const double rho = 1.0;
    const double k = 0.04;
    const double omega = 2.0;
    const double d = 0.1;
    auto op = make_log_operator(d);
    const DView2 state = constant_log_state(mesh, rho, k, omega);
    op->prepare_residual({state}, *mesh);  // lifted gradients (W9: model velocity gradient)
    const DynVec diag =
        op->source_jacobian_diag(0, state, mesh->get_element_data(0), mesh->get_dg_space());

    const auto evaluate = [&](double rho_k, double rho_lw) {
        SSTLogOmegaState s;
        s.density = rho;
        s.turbulent_kinetic_energy = rho_k / rho;
        s.log_omega = rho_lw / rho;
        s.molecular_viscosity = 1.0e-3;
        s.wall_distance = d;
        const auto evaluation = SSTFrozenMeanModel{}.evaluate_log_omega(s);
        EXPECT_NEAR(evaluation.closure.coefficients.F1, 1.0, 1e-14);
        return evaluation;
    };
    const double h = 1.0e-6;
    const double rk = rho * k;
    const double rw = rho * std::log(omega);
    const double fd_k = -(evaluate(rk + h, rw).closure.sources.destruction_k -
                          evaluate(rk - h, rw).closure.sources.destruction_k) /
                        (2.0 * h);
    const double fd_w =
        -(evaluate(rk, rw + h).sources.destruction - evaluate(rk, rw - h).sources.destruction) /
        (2.0 * h);
    const double fd_total =
        (evaluate(rk, rw + h).sources.total() - evaluate(rk, rw - h).sources.total()) / (2.0 * h);
    EXPECT_NEAR(fd_k, -SSTFrozenMeanModel::beta_star() * omega, 1e-8);
    EXPECT_NEAR(fd_w, -SSTFrozenMeanModel::beta_inner() * omega, 1e-8);
    EXPECT_NEAR(fd_total, -SSTFrozenMeanModel::beta_inner() * omega, 1e-8);
    EXPECT_NEAR(diag[SSTStateLayout::DENSITY_K], fd_k, 1e-8);
    EXPECT_NEAR(diag[SSTStateLayout::DENSITY_LOG_OMEGA], fd_w, 1e-8);
    for (int v = 0; v < 4; ++v) {
        EXPECT_EQ(diag[v], 0.0);
    }

    // Outer blending (d large, F1 = 0 to round-off): the full source derivative is -beta2 omega.
    const auto evaluate_outer = [&](double rho_lw) {
        SSTLogOmegaState s;
        s.density = rho;
        s.turbulent_kinetic_energy = k;
        s.log_omega = rho_lw / rho;
        s.molecular_viscosity = 1.0e-3;
        s.wall_distance = 1.0e3;
        return SSTFrozenMeanModel{}.evaluate_log_omega(s).sources.total();
    };
    EXPECT_NEAR((evaluate_outer(rw + h) - evaluate_outer(rw - h)) / (2.0 * h),
                -SSTFrozenMeanModel::beta_outer() * omega, 1e-8);

    // Clip active (sheared element, omega = 1e-3 << 3 lambda_max): diag[5] = 0, and the FD
    // derivative of the clipped destruction is 0 as well.
    DView2 sheared = constant_log_state(mesh, rho, k, 1.0e-3);
    sheared(2, SSTStateLayout::MOMENTUM_X) = 0.2;
    op->prepare_residual({sheared}, *mesh);
    const DynVec diag_clipped =
        op->source_jacobian_diag(0, sheared, mesh->get_element_data(0), mesh->get_dg_space());
    EXPECT_EQ(diag_clipped[SSTStateLayout::DENSITY_LOG_OMEGA], 0.0);
    EXPECT_LT(diag_clipped[SSTStateLayout::DENSITY_K], 0.0);
    SSTLogOmegaState s;
    s.density = rho;
    s.turbulent_kinetic_energy = k;
    s.molecular_viscosity = 1.0e-3;
    s.wall_distance = d;
    s.strain_xy = 0.5;
    s.vorticity = 1.0;
    const auto clipped_destruction = [&](double lw) {
        s.log_omega = lw;
        const auto evaluation = SSTFrozenMeanModel{}.evaluate_log_omega(s);
        EXPECT_TRUE(evaluation.realizability_clipped);
        return evaluation.sources.destruction;
    };
    const double lw0 = std::log(1.0e-3);
    EXPECT_EQ(clipped_destruction(lw0 + h) - clipped_destruction(lw0 - h), 0.0);
    // Negative k: the exact k derivative of -beta* rho k_bar omega_r is 0.
    const DView2 negative = constant_log_state(mesh, rho, -1.0e-6, omega);
    op->prepare_residual({negative}, *mesh);
    EXPECT_EQ(op->source_jacobian_diag(0, negative, mesh->get_element_data(0),
                                       mesh->get_dg_space())[SSTStateLayout::DENSITY_K],
              0.0);
}

// O1/BR2 plumbing: the lifted gradient needs neighbour traces, so volume_residual on the log path
// requires prepare_residual with the same state (DGResidualAssembler calls it) and throws
// otherwise; for a field without trace jumps the lifting vanishes and the BR2 residual equals the
// broken-gradient one.
TEST(SSTLogOmegaTest, BR2LiftedGradientRequiresPrepareAndVanishesWithoutJumps) {
    auto mesh = make_mesh(0.5, 2);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");
    auto lifted = make_log_operator(0.1);
    auto broken = make_log_operator(0.1);
    broken->set_log_omega_gradient_source(SSTLogOmegaGradientSource::BROKEN);
    ASSERT_EQ(lifted->log_omega_gradient_source(), SSTLogOmegaGradientSource::BR2_LIFTED);
    std::vector<DView2> state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        state.push_back(constant_log_state(mesh, 1.0, 0.04, 2.0));
    }
    const auto space = mesh->get_dg_space();
    EXPECT_THROW(
        static_cast<void>(lifted->volume_residual(0, state[0], mesh->get_element_data(0), space)),
        std::logic_error);
    lifted->prepare_residual(state, *mesh);
    broken->prepare_residual(state, *mesh);  // W9: the model velocity gradient is lifted too
    const DView2 a = lifted->volume_residual(0, state[0], mesh->get_element_data(0), space);
    const DView2 b = broken->volume_residual(0, state[0], mesh->get_element_data(0), space);
    for (int i = 0; i < static_cast<int>(a.extent(0)); ++i) {
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            EXPECT_NEAR(a(i, v), b(i, v), 1e-14);
        }
    }
    DView2 changed("changed", state[0].extent(0), state[0].extent(1));
    Kokkos::deep_copy(changed, state[0]);
    changed(1, SSTStateLayout::DENSITY_LOG_OMEGA) = 0.1;
    EXPECT_THROW(
        static_cast<void>(lifted->volume_residual(0, changed, mesh->get_element_data(0), space)),
        std::logic_error);
}

// W21 log-k chain rule: with k uniform and k_ref = k (k~ = 0), the k~ residual is the rho k
// residual minus its advective part (k x continuity residual), divided by k; every other column
// is identical. Periodic mesh, sheared velocity (non-zero production).
TEST(SSTLogKTest, LogKResidualIsTheChainRuleImageOfTheRhoKResidual) {
    auto mesh = make_mesh(0.5, 2);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");
    const double k = 0.04;
    auto rho_k = make_log_operator(0.1);
    auto log_k = make_log_operator(0.1);
    log_k->set_k_variable(SSTKVariable::RHO_LOG_K, k);
    std::vector<DView2> state_k;
    std::vector<DView2> state_log;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 s = constant_log_state(mesh, 1.0, k, 2.0);
        s(1, SSTStateLayout::MOMENTUM_X) = 0.2;
        s(2, SSTStateLayout::MOMENTUM_Y) = -0.1;
        state_k.push_back(s);
        DView2 l("log", s.extent(0), s.extent(1));
        Kokkos::deep_copy(l, s);
        for (int i = 0; i < static_cast<int>(s.extent(0)); ++i) {
            l(i, SSTStateLayout::DENSITY_K) = 0.0;  // rho ln(k/k_ref) = 0
        }
        state_log.push_back(l);
    }
    rho_k->prepare_residual(state_k, *mesh);
    log_k->prepare_residual(state_log, *mesh);
    const auto space = mesh->get_dg_space();
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& ed = mesh->get_element_data(e);
        const DView2 a = rho_k->volume_residual(e, state_k[e], ed, space);
        const DView2 b = log_k->volume_residual(e, state_log[e], ed, space);
        for (int i = 0; i < static_cast<int>(a.extent(0)); ++i) {
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                if (v == SSTStateLayout::DENSITY_K) {
                    // volume advection of rho k = k x (volume continuity term rho u . grad v)
                    EXPECT_NEAR(b(i, v), (a(i, v) - k * a(i, SSTStateLayout::DENSITY)) / k,
                                1e-12 * (1.0 + std::abs(a(i, v) / k)));
                } else {
                    EXPECT_NEAR(a(i, v), b(i, v), 1e-13 * (1.0 + std::abs(a(i, v))));
                }
            }
        }
    }
    for (const auto& face : mesh->get_interior_faces()) {
        const auto& fL = mesh->get_element_face_data(face.elem_L, face.face_L);
        const auto& fR = mesh->get_element_face_data(face.elem_R, face.face_R);
        auto [aL, aR] =
            rho_k->interior_face_residual(face.elem_L, face.elem_R, state_k[face.elem_L],
                                          state_k[face.elem_R], fL, fR, space, face.permutation);
        auto [bL, bR] =
            log_k->interior_face_residual(face.elem_L, face.elem_R, state_log[face.elem_L],
                                          state_log[face.elem_R], fL, fR, space, face.permutation);
        for (int i = 0; i < static_cast<int>(aL.extent(0)); ++i) {
            EXPECT_NEAR(bL(i, 4), (aL(i, 4) - k * aL(i, 0)) / k, 1e-12);
            EXPECT_NEAR(bR(i, 4), (aR(i, 4) - k * aR(i, 0)) / k, 1e-12);
            EXPECT_NEAR(bL(i, 5), aL(i, 5), 1e-13);
        }
    }
}

// W21: each log-k wall option assembles a finite residual on a no-slip wall mesh.
TEST(SSTLogKTest, EachWallOptionGivesAFiniteWallResidual) {
    auto mesh = make_mesh(0.5, 1);
    const auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                               Vec4{1.0, 0.0, 0.0, 1.2});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, wall);
    }
    const auto space = mesh->get_dg_space();
    for (SSTLogKWall mode :
         {SSTLogKWall::SMALL_VALUE, SSTLogKWall::ASYMPTOTIC, SSTLogKWall::FLUX}) {
        auto op = make_log_operator(0.1);
        op->set_k_variable(SSTKVariable::RHO_LOG_K, 1.0, mode, 1.0e-8, 1.0e-4);
        std::vector<DView2> state;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            DView2 s = constant_log_state(mesh, 1.0, 1.0, 2.0);
            s(0, SSTStateLayout::DENSITY_K) = std::log(0.01);
            s(1, SSTStateLayout::DENSITY_K) = 0.3;
            state.push_back(s);
        }
        op->prepare_residual(state, *mesh);
        double wall_k_term = 0.0;
        for (const auto& [e, f] : mesh->get_boundary_faces()) {
            const DView2 r =
                op->boundary_face_residual(e, f, state[e], mesh->get_element_face_data(e, f),
                                           mesh->get_boundary_condition_euler(e, f), space);
            for (int i = 0; i < static_cast<int>(r.extent(0)); ++i) {
                for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                    ASSERT_TRUE(std::isfinite(r(i, v)));
                }
                wall_k_term += std::abs(r(i, SSTStateLayout::DENSITY_K));
            }
        }
        // u = 0 at the wall: no advection, so FLUX gives exactly zero k~ wall terms.
        if (mode == SSTLogKWall::FLUX) {
            EXPECT_EQ(wall_k_term, 0.0);
        } else {
            EXPECT_GT(wall_k_term, 0.0);
        }
    }
}

namespace {

/** Element mass inverse times b (Gauss-Jordan on the small SPD mass matrix). */
std::vector<double> solve_mass(const std::shared_ptr<DGMesh>& mesh, int e, std::vector<double> b,
                               int n_cols) {
    const auto space = mesh->get_dg_space();
    const int nb = space->get_basis()->get_n_basis();
    const auto& ed = mesh->get_element_data(e);
    const DView1& w = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> a(nb * nb, 0.0);
    for (int q = 0; q < static_cast<int>(w.extent(0)); ++q) {
        for (int i = 0; i < nb; ++i) {
            for (int j = 0; j < nb; ++j) {
                a[i * nb + j] += w[q] * std::abs(ed.J_det_vol(q, 0)) * phi(q, i) * phi(q, j);
            }
        }
    }
    for (int c = 0; c < nb; ++c) {
        const double piv = a[c * nb + c];
        for (int k = 0; k < nb; ++k)
            a[c * nb + k] /= piv;
        for (int v = 0; v < n_cols; ++v)
            b[c * n_cols + v] /= piv;
        for (int r = 0; r < nb; ++r) {
            if (r == c)
                continue;
            const double f = a[r * nb + c];
            for (int k = 0; k < nb; ++k)
                a[r * nb + k] -= f * a[c * nb + k];
            for (int v = 0; v < n_cols; ++v)
                b[r * n_cols + v] -= f * b[c * n_cols + v];
        }
    }
    return b;
}

struct SmoothFields {
    double rho, u, v, p, k, omega;
};

int g_fields_mode = 0;  // 0 full; 1 no flow (u = v = 0, rho = 1)

SmoothFields smooth_fields(const Vec2& x) {
    const double tp = 2.0 * M_PI;
    const double flow = g_fields_mode == 1 ? 0.0 : 1.0;
    return {1.0 + flow * 0.1 * std::sin(tp * x[0]),
            flow * (0.3 + 0.1 * std::sin(tp * x[1])),
            flow * 0.05 * std::cos(tp * x[0]),
            1.2,
            0.04 * (1.0 + 0.5 * std::sin(tp * x[0]) * std::cos(tp * x[1])),
            2.0 * (1.0 + 0.3 * std::cos(tp * (x[0] + x[1])))};
}

/** max over volume points of |d4_log - [(d4_k - k d0)/k + k~ d0]| / max|d4_log| with d = M^-1 R
 *  (the strong chain rule d_t(rho k~) = (d_t(rho k) - k d_t rho)/k + k~ d_t rho); also the max
 *  relative mismatch of the other columns. */
std::array<double, 2> log_k_chain_rule_mismatch(double h, bool include_faces,
                                                bool omega_path = false) {
    auto mesh = make_mesh(h, 2);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");
    const auto space = mesh->get_dg_space();
    const int nb = space->get_basis()->get_n_basis();
    const int nv = SSTStateLayout::N_VARIABLES;
    const DView1& w = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    const int nq = static_cast<int>(w.extent(0));
    // omega_path: RHO_OMEGA (op_k) vs RHO_LOG_OMEGA (op_l) on column 5 instead of column 4.
    const int col = omega_path ? 5 : 4;
    auto op_k = make_log_operator(0.1);
    auto op_l = make_log_operator(0.1);
    if (omega_path) {
        SSTBoundaryProvider boundaries = [](int, int) { return SSTTurbulenceBoundaryData{}; };
        op_k = std::make_shared<SSTCoupledResidualOperator>(
            1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.1; }, std::move(boundaries),
            1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, SSTOmegaVariable::RHO_OMEGA,
            1.0);
    } else {
        op_l->set_k_variable(SSTKVariable::RHO_LOG_K, 1.0);
    }
    std::vector<DView2> sk, sl;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& ed = mesh->get_element_data(e);
        std::vector<double> bk(nb * nv, 0.0), bl(nb * nv, 0.0);
        for (int q = 0; q < nq; ++q) {
            const SmoothFields f = smooth_fields(row2(ed.quad_points_vol, q));
            const Vec4 m = primitive_to_conserved(Vec4{f.rho, f.u, f.v, f.p});
            const double ck[6] = {
                m[0], m[1],        m[2],
                m[3], f.rho * f.k, omega_path ? f.rho * f.omega : f.rho * std::log(f.omega)};
            const double wq = w[q] * std::abs(ed.J_det_vol(q, 0));
            for (int i = 0; i < nb; ++i) {
                for (int v = 0; v < nv; ++v) {
                    const double val = v != col     ? ck[v]
                                       : omega_path ? f.rho * std::log(f.omega)
                                                    : f.rho * std::log(f.k);
                    bk[i * nv + v] += wq * phi(q, i) * ck[v];
                    bl[i * nv + v] += wq * phi(q, i) * val;
                }
            }
        }
        bk = solve_mass(mesh, e, bk, nv);
        bl = solve_mass(mesh, e, bl, nv);
        DView2 a("k", nb, nv), b("l", nb, nv);
        for (int i = 0; i < nb; ++i)
            for (int v = 0; v < nv; ++v) {
                a(i, v) = bk[i * nv + v];
                b(i, v) = bl[i * nv + v];
            }
        sk.push_back(a);
        sl.push_back(b);
    }
    op_k->prepare_residual(sk, *mesh);
    op_l->prepare_residual(sl, *mesh);
    std::vector<std::vector<double>> rk(mesh->get_n_elements(), std::vector<double>(nb * nv, 0.0));
    auto rl = rk;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& ed = mesh->get_element_data(e);
        const DView2 a = op_k->volume_residual(e, sk[e], ed, space);
        const DView2 b = op_l->volume_residual(e, sl[e], ed, space);
        for (int i = 0; i < nb; ++i)
            for (int v = 0; v < nv; ++v) {
                rk[e][i * nv + v] += a(i, v);
                rl[e][i * nv + v] += b(i, v);
            }
    }
    if (include_faces) {
        for (const auto& face : mesh->get_interior_faces()) {
            const auto& fL = mesh->get_element_face_data(face.elem_L, face.face_L);
            const auto& fR = mesh->get_element_face_data(face.elem_R, face.face_R);
            auto [aL, aR] =
                op_k->interior_face_residual(face.elem_L, face.elem_R, sk[face.elem_L],
                                             sk[face.elem_R], fL, fR, space, face.permutation);
            auto [bL, bR] =
                op_l->interior_face_residual(face.elem_L, face.elem_R, sl[face.elem_L],
                                             sl[face.elem_R], fL, fR, space, face.permutation);
            for (int i = 0; i < nb; ++i)
                for (int v = 0; v < nv; ++v) {
                    rk[face.elem_L][i * nv + v] += aL(i, v);
                    rk[face.elem_R][i * nv + v] += aR(i, v);
                    rl[face.elem_L][i * nv + v] += bL(i, v);
                    rl[face.elem_R][i * nv + v] += bR(i, v);
                }
        }
    }
    // Weak chain rule: with c(f) the L2-projection coefficients of f and a smooth weight psi,
    //   R_log . c(psi) = R_k . c(psi/s) - R_0 . c(psi) + R_0 . c(psi ln s)    (s = k or omega)
    // (the weak image of d_t(rho s~) = (d_t(rho s) - s d_t rho)/s + s~ d_t rho). Pointwise
    // M^-1 R is not used: SIPG face terms make it non-convergent in the max norm on both log
    // paths (W21 round 3). Other columns: R_log . c(psi) = R_k . c(psi).
    const auto psi = [](const Vec2& x) {
        return 1.0 + 0.5 * std::sin(2.0 * M_PI * x[0]) * std::cos(4.0 * M_PI * x[1]);
    };
    double lhs = 0.0, rhs = 0.0, scale = 0.0, err_other = 0.0, scale_other = 0.0;
    std::array<double, 6> other_l{}, other_k{};
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& ed = mesh->get_element_data(e);
        std::vector<double> b(nb * 4, 0.0);
        for (int q = 0; q < nq; ++q) {
            const Vec2 x = row2(ed.quad_points_vol, q);
            const SmoothFields f = smooth_fields(x);
            const double fs = omega_path ? f.omega : f.k;
            const double wq = w[q] * std::abs(ed.J_det_vol(q, 0));
            const double vals[4] = {psi(x), psi(x) / fs, psi(x) * std::log(fs), 0.0};
            for (int i = 0; i < nb; ++i)
                for (int c = 0; c < 4; ++c)
                    b[i * 4 + c] += wq * phi(q, i) * vals[c];
        }
        const auto cf = solve_mass(mesh, e, b, 4);
        for (int i = 0; i < nb; ++i) {
            const double c_psi = cf[i * 4], c_psi_s = cf[i * 4 + 1], c_psi_ln = cf[i * 4 + 2];
            lhs += rl[e][i * nv + col] * c_psi;
            rhs += rk[e][i * nv + col] * c_psi_s - rk[e][i * nv + 0] * c_psi +
                   rk[e][i * nv + 0] * c_psi_ln;
            scale += std::abs(rl[e][i * nv + col] * c_psi);
            for (int v = 0; v < nv; ++v) {
                if (v == col)
                    continue;
                other_l[v] += rl[e][i * nv + v] * c_psi;
                other_k[v] += rk[e][i * nv + v] * c_psi;
                scale_other += std::abs(rk[e][i * nv + v] * c_psi);
            }
        }
    }
    for (int v = 0; v < nv; ++v)
        err_other = std::max(err_other, std::abs(other_l[v] - other_k[v]));
    const double err4 = std::abs(lhs - rhs);
    const double scale4 = scale;
    return {err4 / scale4, err_other / scale_other};
}

}  // namespace

// W21 round 2 (DISABLED: fails, col 4 face mismatch ~0.2-0.4 relative, not h-convergent; open).
// Full chain rule with non-uniform smooth k, omega, rho, u on a periodic p=2 mesh. The discrete
// residuals are not pointwise chain-rule images (different test-function weighting, projected ln k
// vs ln of projected k), so the mismatch must vanish under h-refinement.
TEST(SSTLogKTest, ChainRuleMismatchVanishesUnderRefinementForNonUniformK) {
    for (int mode : {0, 1}) {
        g_fields_mode = mode;
        for (bool faces : {false, true}) {
            const auto coarse = log_k_chain_rule_mismatch(0.125, faces);
            const auto fine = log_k_chain_rule_mismatch(0.0625, faces);
            std::printf(
                "log-k chain rule faces=%d: col4 %.3e -> %.3e (rate %.2f), other %.3e -> %.3e\n",
                faces, coarse[0], fine[0], std::log2(coarse[0] / fine[0]), coarse[1], fine[1]);
            EXPECT_LT(fine[0], 0.5 * coarse[0]);
            EXPECT_LT(fine[1], 0.5 * coarse[1] + 1e-12);
        }
    }
    g_fields_mode = 0;
}

// W21 round 3: the same refinement check on the validated omega~ path (column 5).
TEST(SSTLogKTest, DiagnosticChainRuleOnTheLogOmegaPath) {
    for (int mode : {0, 1}) {
        g_fields_mode = mode;
        for (double h : {0.25, 0.125, 0.0625}) {
            const auto m = log_k_chain_rule_mismatch(h, true, true);
            const auto k = log_k_chain_rule_mismatch(h, true, false);
            std::printf("mode=%d h=%.4f col5(omega~) %.3e other %.3e | col4(k~) %.3e other %.3e\n",
                        mode, h, m[0], m[1], k[0], k[1]);
        }
    }
    g_fields_mode = 0;
}

// W21: point-implicit diagonal of column 4 on the log-k path is the exact frozen derivative 0
// of (P_k - D_k)/k; central FD of the volume source (sheared state, a1 omega > Omega F2, uniform
// k~ so Gamma_k |grad k~|^2 = 0) must vanish to FD accuracy relative to the source itself.
TEST(SSTLogKTest, PointImplicitDiagonalMatchesFiniteDifferenceOfTheLogKSource) {
    auto mesh = make_mesh(0.5, 1);
    mesh->set_periodic_boundaries("Left", "Right");
    mesh->set_periodic_boundaries("Bottom", "Top");
    auto op = make_log_operator(0.1);
    op->set_k_variable(SSTKVariable::RHO_LOG_K, 1.0);
    const auto space = mesh->get_dg_space();
    std::vector<DView2> state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 s = constant_log_state(mesh, 1.0, 0.04, 20.0);
        s(0, SSTStateLayout::DENSITY_K) = std::log(0.04);
        s(1, SSTStateLayout::MOMENTUM_X) = 0.05;
        s(2, SSTStateLayout::MOMENTUM_X) = 0.08;
        state.push_back(s);
    }
    op->prepare_residual(state, *mesh);
    const auto& ed = mesh->get_element_data(0);
    const DynVec diag = op->source_jacobian_diag(0, state[0], ed, space);
    EXPECT_EQ(diag[SSTStateLayout::DENSITY_K], 0.0);
    EXPECT_LT(diag[SSTStateLayout::DENSITY_LOG_OMEGA], 0.0);
    const DView2 base = op->volume_residual(0, state[0], ed, space);
    const double h = 1.0e-6;
    std::array<DView2, 2> r;
    for (int sgn = 0; sgn < 2; ++sgn) {
        std::vector<DView2> pert = state;
        DView2 c("c", state[0].extent(0), state[0].extent(1));
        Kokkos::deep_copy(c, state[0]);
        c(0, SSTStateLayout::DENSITY_K) += sgn == 0 ? h : -h;
        pert[0] = c;
        op->prepare_residual(pert, *mesh);
        r[sgn] = op->volume_residual(0, c, ed, space);
    }
    // Mode-0 test, column 4: R = int (rho k~ u . grad v + S v); the advective part is linear in
    // rho k~ with zero mode-0 test gradient, so dR_0/d(rho k~)_0 = int dS/d(rho k~) v0^2 ~ 0.
    const double fd = (r[0](0, 4) - r[1](0, 4)) / (2.0 * h);
    EXPECT_LT(std::abs(fd), 1.0e-6 * std::abs(base(0, 4)) / h * h + 1.0e-8)
        << "fd=" << fd << " source=" << base(0, 4);
    EXPECT_NE(base(0, 4), 0.0);
}
