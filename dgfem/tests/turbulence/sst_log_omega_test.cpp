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
    const auto expect_equal_mean = [](const DView2& sst, const DView2& fused_lam, const DView2& a,
                                      const DView2& b) {
        for (int i = 0; i < static_cast<int>(sst.extent(0)); ++i) {
            for (int v = 0; v < 4; ++v) {
                EXPECT_EQ(sst(i, v), fused_lam(i, v)) << i << ' ' << v;
                const double ref = a(i, v) + b(i, v);
                EXPECT_NEAR(fused_lam(i, v), ref, 1e-13 * (1.0 + std::abs(ref))) << i << ' ' << v;
            }
        }
    };
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        const DView2 inviscid = laminar.volume_residual(e, four[e], elem, space);
        DView2 inviscid_copy("inv", inviscid.extent(0), 4);
        Kokkos::deep_copy(inviscid_copy, inviscid);
        DView2 fused("fused_vol", n_basis, 4);
        Kokkos::deep_copy(fused, 0.0);
        laminar.add_laminar_volume_residual_into(e, four[e], elem, space, fused);
        expect_equal_mean(op->volume_residual(e, six[e], elem, space), fused, inviscid_copy,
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
        DView2 fused_L("fused_iL", n_basis, 4);
        DView2 fused_R("fused_iR", n_basis, 4);
        Kokkos::deep_copy(fused_L, 0.0);
        Kokkos::deep_copy(fused_R, 0.0);
        laminar.add_laminar_interior_face_residual_into(face.elem_L, face.elem_R, four[face.elem_L],
                                                        four[face.elem_R], fL, fR, space,
                                                        face.permutation, fused_L, fused_R);
        expect_equal_mean(std::get<0>(sst), fused_L, iL_copy, vL);
        expect_equal_mean(std::get<1>(sst), fused_R, iR_copy, vR);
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
        DView2 fused_b("fused_b", n_basis, 4);
        Kokkos::deep_copy(fused_b, 0.0);
        laminar.add_laminar_boundary_face_residual_into(elem_id, four[elem_id], fd, bc_e, space,
                                                        fused_b);
        expect_equal_mean(
            sst, fused_b, inviscid_copy,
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

// W52 sa_neg_style: the point-implicit diagonal for rho k is -beta* omega_r for EVERY k (the
// destruction beta* rho omega_r k is linear in the raw k), including k < 0, 0 < k < k_delta and
// k > k_delta; it equals the central finite difference of -destruction_k of the closure in rho k.
// The default clip keeps the exact derivative of beta* rho k_bar omega_r (0 for k <= 0).
TEST(SSTLogOmegaTest, SaNegStylePointImplicitDiagonalMatchesFiniteDifferenceForAllK) {
    auto mesh = make_mesh(1.0, 1);
    const double rho = 1.0;
    const double omega = 2.0;
    const double delta = 1.0e-3;
    auto op = make_log_operator(0.1);
    SSTFrozenMeanModel model = op->model();
    model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, delta);
    op->set_model(model);
    auto clip_op = make_log_operator(0.1);
    const double h = 1.0e-8;
    for (const double k : {-5.0e-4, -1.0e-9, 2.0e-4, 5.0e-4, 9.0e-4, 3.0e-3, 0.04}) {
        const DView2 state = constant_log_state(mesh, rho, k, omega);
        op->prepare_residual({state}, *mesh);
        clip_op->prepare_residual({state}, *mesh);
        const DynVec diag =
            op->source_jacobian_diag(0, state, mesh->get_element_data(0), mesh->get_dg_space());
        const DynVec clip_diag = clip_op->source_jacobian_diag(0, state, mesh->get_element_data(0),
                                                               mesh->get_dg_space());
        const auto destruction = [&](double rho_k) {
            SSTLogOmegaState s;
            s.density = rho;
            s.turbulent_kinetic_energy = rho_k / rho;
            s.log_omega = std::log(omega);
            s.molecular_viscosity = 1.0e-3;
            s.wall_distance = 0.1;
            return model.evaluate_log_omega(s).closure.sources.destruction_k;
        };
        const double fd = -(destruction(rho * k + h) - destruction(rho * k - h)) / (2.0 * h);
        EXPECT_NEAR(diag[SSTStateLayout::DENSITY_K], fd, 1e-8) << "k=" << k;
        EXPECT_NEAR(diag[SSTStateLayout::DENSITY_K], -SSTFrozenMeanModel::beta_star() * omega,
                    1e-12)
            << "k=" << k;
        EXPECT_EQ(clip_diag[SSTStateLayout::DENSITY_K],
                  k > 0.0 ? -SSTFrozenMeanModel::beta_star() * omega : 0.0)
            << "k=" << k;
        if (k >= delta) {  // the models coincide (F1, beta identical) for k >= k_delta
            EXPECT_EQ(diag[SSTStateLayout::DENSITY_LOG_OMEGA],
                      clip_diag[SSTStateLayout::DENSITY_LOG_OMEGA]);
        }
    }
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

namespace {

/** Sheared log-omega state (F2 ~ 0 far from the wall) used by the W40 limited-state tests. */
SSTLogOmegaState limited_state_shear(double omega_over_lambda) {
    SSTLogOmegaState s;
    s.density = 1.0;
    s.turbulent_kinetic_energy = 0.1;
    s.omega_ref = 2.0;
    s.molecular_viscosity = 1.0e-5;
    s.wall_distance = 10.0;
    s.strain_xx = 0.3;
    s.strain_yy = -0.1;
    s.strain_xy = 2.0;
    s.vorticity = 1.0;
    s.grad_turbulent_kinetic_energy = Vec2{0.2, -0.1};
    s.grad_log_omega = Vec2{0.3, 0.5};
    const double lambda = SSTFrozenMeanModel::strain_lambda_max(0.3, -0.1, 2.0);
    s.log_omega = std::log(omega_over_lambda * lambda / s.omega_ref);
    return s;
}

/** Smallest eigenvalue of R = 2/3 rho k_bar I - 2 mu_t S* (3x3, 2D mean flow). */
double reynolds_stress_min_eigenvalue(const SSTLogOmegaState& s, double k_bar, double mu_t) {
    const double div = s.strain_xx + s.strain_yy;
    const double iso = 2.0 / 3.0 * s.density * k_bar;
    const double rxx = iso - 2.0 * mu_t * (s.strain_xx - div / 3.0);
    const double ryy = iso - 2.0 * mu_t * (s.strain_yy - div / 3.0);
    const double rxy = -2.0 * mu_t * s.strain_xy;
    const double rzz = iso - 2.0 * mu_t * (-div / 3.0);
    const double mean = 0.5 * (rxx + ryy);
    const double radius = std::sqrt(0.25 * (rxx - ryy) * (rxx - ryy) + rxy * rxy);
    return std::min(mean - radius, rzz);
}

}  // namespace

// W40: limited_state_smoothing = 0 (default) is the hard limiter, bit for bit, and a positive
// width never touches a state without a realizability bound (lambda_max <= 0).
TEST(SSTLogOmegaTest, LimitedStateOffLeavesTheClosureUnchanged) {
    const SSTFrozenMeanModel reference;
    SSTFrozenMeanModel explicit_zero;
    explicit_zero.set_limited_state_smoothing(0.0);
    for (double ratio : {0.5, 2.9, 3.0, 3.1, 50.0}) {
        const auto s = limited_state_shear(ratio);
        const auto a = reference.evaluate_log_omega(s);
        const auto b = explicit_zero.evaluate_log_omega(s);
        EXPECT_EQ(a.omega_r, b.omega_r);
        EXPECT_EQ(a.log_omega_r, b.log_omega_r);
        EXPECT_EQ(a.sources.total(), b.sources.total());
        EXPECT_EQ(a.closure.coefficients.turbulent_viscosity,
                  b.closure.coefficients.turbulent_viscosity);
        EXPECT_EQ(a.d_log_omega_r_d_log_omega, a.realizability_clipped ? 0.0 : 1.0);
    }
    // Limiter OFF: the smoothing width is ignored.
    SSTFrozenMeanModel off(SSTProductionForm::STRESS, SSTRealizabilityLimiter::OFF);
    const SSTFrozenMeanModel off_ref(SSTProductionForm::STRESS, SSTRealizabilityLimiter::OFF);
    off.set_limited_state_smoothing(0.2);
    const auto s = limited_state_shear(0.5);
    EXPECT_EQ(off.evaluate_log_omega(s).sources.total(),
              off_ref.evaluate_log_omega(s).sources.total());
    // No bound (pure expansion-free state with S* = 0): smoothing has no effect.
    SSTFrozenMeanModel smooth;
    smooth.set_limited_state_smoothing(0.2);
    auto still = limited_state_shear(1.0);
    still.strain_xx = 0.0;
    still.strain_yy = 0.0;
    still.strain_xy = 0.0;
    EXPECT_EQ(smooth.evaluate_log_omega(still).omega_r,
              reference.evaluate_log_omega(still).omega_r);
    EXPECT_THROW(smooth.set_limited_state_smoothing(-1.0), std::invalid_argument);
}

// W40: with the smoothed limited state, a state with omega below 3 lambda_max gets omega_r >=
// 3 lambda_max (smax >= max) and the model normal stresses are non-negative in every frame.
TEST(SSTLogOmegaTest, LimitedStateOnMakesTheNormalStressesNonNegative) {
    SSTFrozenMeanModel model;
    model.set_limited_state_smoothing(0.1);
    const SSTFrozenMeanModel off(SSTProductionForm::STRESS, SSTRealizabilityLimiter::OFF);
    for (double ratio : {0.01, 0.5, 1.5, 2.99}) {
        const auto s = limited_state_shear(ratio);
        const auto eval = model.evaluate_log_omega(s);
        EXPECT_TRUE(eval.realizability_clipped);
        EXPECT_GE(eval.omega_r, 3.0 * eval.lambda_max * (1.0 - 1e-14));
        EXPECT_GE(reynolds_stress_min_eigenvalue(s, eval.closure.k_closure,
                                                 eval.closure.coefficients.turbulent_viscosity),
                  -1e-14);
        const auto unlimited = off.evaluate_log_omega(s);
        EXPECT_LT(
            reynolds_stress_min_eigenvalue(s, unlimited.closure.k_closure,
                                           unlimited.closure.coefficients.turbulent_viscosity),
            0.0);
    }
}

// W40: the smooth max is C^1 across the bound (omega_r and its derivative continuous, the
// reported derivative matches a central difference) and tends to the exact max away from it.
TEST(SSTLogOmegaTest, LimitedStateSmoothMaxIsContinuouslyDifferentiable) {
    SSTFrozenMeanModel model;
    const double delta = 0.1;
    model.set_limited_state_smoothing(delta);
    const auto base = limited_state_shear(3.0);
    const double b = model.evaluate_log_omega(base).log_omega_r0;
    double previous_value = 0.0;
    double previous_slope = 0.0;
    const double step = 1.0e-3;
    for (int i = -400; i <= 400; ++i) {
        auto s = base;
        s.log_omega = b + step * i;
        const auto eval = model.evaluate_log_omega(s);
        EXPECT_GE(eval.log_omega_r, std::max(s.log_omega, b));
        EXPECT_LE(eval.log_omega_r, std::max(s.log_omega, b) + 0.5 * delta + 1e-14);
        if (i > -400) {
            EXPECT_LT(std::abs(eval.log_omega_r - previous_value), 1.01 * step);
            EXPECT_LT(std::abs(eval.d_log_omega_r_d_log_omega - previous_slope), 0.01);
        }
        previous_value = eval.log_omega_r;
        previous_slope = eval.d_log_omega_r_d_log_omega;
        const double h = 1.0e-6;
        auto plus = s;
        auto minus = s;
        plus.log_omega += h;
        minus.log_omega -= h;
        const double fd = (model.evaluate_log_omega(plus).log_omega_r -
                           model.evaluate_log_omega(minus).log_omega_r) /
                          (2.0 * h);
        EXPECT_NEAR(eval.d_log_omega_r_d_log_omega, fd, 1e-7);
    }
    // Far from the bound the smooth max equals the exact max to O(delta^2/|a - b|).
    auto far = base;
    far.log_omega = b + 5.0;
    EXPECT_NEAR(model.evaluate_log_omega(far).log_omega_r, far.log_omega, delta * delta / 10.0);
    far.log_omega = b - 5.0;
    EXPECT_NEAR(model.evaluate_log_omega(far).log_omega_r, b, delta * delta / 10.0);
}

TEST(SSTLogOmegaTest, OmegaFloorZeroIsBitIdenticalToDefault) {
    const SSTFrozenMeanModel ref(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::OFF);
    SSTFrozenMeanModel floored(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::OFF);
    floored.set_omega_floor(0.0, 0.5);

    SSTLogOmegaState s;
    s.density = 1.05;
    s.turbulent_kinetic_energy = 1.2e-5;
    s.omega_ref = 1.0;
    s.log_omega = -10.0;
    s.molecular_viscosity = 1.5e-7;
    s.wall_distance = 0.08;
    s.strain_xx = 0.2;
    s.strain_yy = -0.2;
    s.strain_xy = 0.5;
    s.vorticity = 1.1;
    s.grad_turbulent_kinetic_energy = {-1.0e-5, 2.0e-5};
    s.grad_log_omega = {0.3, -1.5};

    const auto a = ref.evaluate_log_omega(s);
    const auto b = floored.evaluate_log_omega(s);
    EXPECT_EQ(a.omega_r, b.omega_r);
    EXPECT_EQ(a.log_omega_r, b.log_omega_r);
    EXPECT_EQ(a.d_log_omega_r_d_log_omega, b.d_log_omega_r_d_log_omega);
    EXPECT_EQ(a.sources.cross_diffusion, b.sources.cross_diffusion);
    EXPECT_FALSE(b.omega_floor_clipped);
    EXPECT_EQ(floored.activation_counts().omega_floor_clipped, 0);
}

TEST(SSTLogOmegaTest, OmegaFloorSmoothBlendIsC1ExactAboveThresholdAndMatchesFaceClosure) {
    SSTFrozenMeanModel model(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::OFF);
    const double omega_min = 0.005;
    const double delta = 0.5;
    model.set_omega_floor(omega_min, delta);

    SSTLogOmegaState base;
    base.density = 1.0;
    base.turbulent_kinetic_energy = 5.0e-8;
    base.omega_ref = 1.0;
    base.molecular_viscosity = 1.5e-7;
    base.wall_distance = 5.0;
    base.strain_xx = 0.1;
    base.strain_yy = -0.1;
    base.strain_xy = 0.3;
    base.vorticity = 0.8;
    base.grad_turbulent_kinetic_energy = {0.0, -1.0e-4};
    base.grad_log_omega = {0.0, 2.0};

    const double lw_min = std::log(omega_min / base.omega_ref);
    // Above lw_min + delta: bitwise exact to unfloored model and zero floor activations.
    const SSTFrozenMeanModel exact(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::OFF);
    for (double lw : {lw_min + delta, lw_min + delta + 1.0e-6, -2.0, 0.0, 4.0}) {
        auto s = base;
        s.log_omega = lw;
        const auto ev = model.evaluate_log_omega(s);
        const auto ex = exact.evaluate_log_omega(s);
        EXPECT_FALSE(ev.omega_floor_clipped);
        EXPECT_EQ(ev.log_omega_r, ex.log_omega_r);
        EXPECT_EQ(ev.omega_r, ex.omega_r);
        EXPECT_EQ(ev.sources.cross_diffusion, ex.sources.cross_diffusion);
        EXPECT_EQ(ev.d_log_omega_r_d_log_omega, 1.0);
    }
    EXPECT_EQ(model.activation_counts().omega_floor_clipped, 0);

    // Below lw_min - delta: exact floor omega_r == omega_min, zero derivative, negative S_CD gated
    // to 0 while positive S_CD stays unscaled.
    for (double lw : {lw_min - delta, lw_min - 2.0, -12.0}) {
        auto s = base;
        s.log_omega = lw;
        const auto ev = model.evaluate_log_omega(s);
        EXPECT_TRUE(ev.omega_floor_clipped);
        EXPECT_DOUBLE_EQ(ev.log_omega_r, lw_min);
        EXPECT_NEAR(ev.omega_r, omega_min, 1.0e-15);
        EXPECT_DOUBLE_EQ(ev.d_log_omega_r_d_log_omega, 0.0);
        // base has grad_k . grad_lw < 0 (negative cross-diffusion) and F1 < 1, so gated to 0.
        EXPECT_LT(ev.closure.coefficients.F1, 0.9);
        EXPECT_DOUBLE_EQ(ev.sources.cross_diffusion, 0.0);
        EXPECT_DOUBLE_EQ(ev.closure.sources.cross_diffusion_omega, 0.0);

        // Positive cross-diffusion stays unscaled and stabilizing even below the floor.
        auto sp = s;
        sp.grad_log_omega = {0.0, -2.0};
        const auto evp = model.evaluate_log_omega(sp);
        EXPECT_LT(evp.closure.coefficients.F1, 0.9);
        EXPECT_GT(evp.sources.cross_diffusion, 0.0);
        EXPECT_NEAR(evp.sources.cross_diffusion * evp.omega_r,
                    evp.closure.sources.cross_diffusion_omega, 1.0e-15);
    }

    // Across the blend band: C^1 continuity and face-closure consistency.
    const double step = 0.02;
    for (int i = -60; i <= 60; ++i) {
        auto s = base;
        s.log_omega = lw_min + step * i;
        const auto ev = model.evaluate_log_omega(s);
        EXPECT_GE(ev.log_omega_r, std::max(s.log_omega, lw_min) - 1.0e-15);
        EXPECT_GE(ev.d_log_omega_r_d_log_omega, 0.0);
        EXPECT_LE(ev.d_log_omega_r_d_log_omega, 1.0);
        const double h = 1.0e-6;
        auto sp = s;
        auto sm = s;
        sp.log_omega += h;
        sm.log_omega -= h;
        const double fd =
            (model.evaluate_log_omega(sp).log_omega_r - model.evaluate_log_omega(sm).log_omega_r) /
            (2.0 * h);
        EXPECT_NEAR(ev.d_log_omega_r_d_log_omega, fd, 1.0e-6);

        const auto face = model.evaluate_face_coefficients_log_omega(
            s.density, s.turbulent_kinetic_energy, s.log_omega, s.omega_ref, s.molecular_viscosity,
            s.wall_distance, s.strain_xx, s.strain_yy, s.strain_xy, s.vorticity,
            s.grad_turbulent_kinetic_energy, s.grad_log_omega);
        EXPECT_EQ(face.omega_r, ev.omega_r);
        EXPECT_EQ(face.turbulent_viscosity, ev.closure.coefficients.turbulent_viscosity);
        EXPECT_EQ(face.diffusion_k, ev.closure.coefficients.diffusion_k);
        EXPECT_EQ(face.diffusion_omega, ev.closure.coefficients.diffusion_omega);
    }
}

TEST(SSTLogOmegaTest, OmegaFloorComposesWithRealizabilityLimiter) {
    SSTFrozenMeanModel model(SSTProductionForm::VORTICITY, SSTRealizabilityLimiter::ON);
    model.set_limited_state_smoothing(0.1);
    model.set_omega_floor(0.05, 0.5);
    auto s = limited_state_shear(0.5);
    s.log_omega = -10.0;  // far below both floor (0.05) and realizability bound
    const auto ev = model.evaluate_log_omega(s);
    EXPECT_TRUE(ev.omega_floor_clipped);
    EXPECT_GE(ev.omega_r, std::max(0.05, 3.0 * ev.lambda_max) * (1.0 - 1.0e-12));
    EXPECT_DOUBLE_EQ(ev.d_log_omega_r_d_log_omega, 0.0);
    EXPECT_THROW(model.set_omega_floor(-0.01, 0.5), std::invalid_argument);
    EXPECT_THROW(model.set_omega_floor(std::numeric_limits<double>::quiet_NaN(), 0.5),
                 std::invalid_argument);
    EXPECT_THROW(model.set_omega_floor(0.01, -0.1), std::invalid_argument);
}
