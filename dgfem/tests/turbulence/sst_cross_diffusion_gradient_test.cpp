/**
 * @file sst_cross_diffusion_gradient_test.cpp
 * @brief W47: sst.cross_diffusion_gradient = broken (default) | lifted. LIFTED evaluates
 * CD_kw = 2 rho sigma_w2 grad k . grad ln(omega) (in F1/arg1 and in the (1 - F1) source) with the
 * corrected (lifted) gradients of k and ln omega (Bassi, Crivellini, Rebay & Savini 2005,
 * Comput. Fluids 34). On a smooth state the trace jumps are O(h^{p+1}), so the lifting -- and the
 * change of CD_kw -- is O(h^p); BROKEN is the previous behaviour.
 */

#include <cmath>
#include <cstdio>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/ns_manufactured_solution.hpp>
#include <dgfem/diagnostics/sst_consistency_checks.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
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

/** Primitive {rho, u, v, p, k, omega}: smooth, non-polynomial, grad k . grad omega > 0. */
std::array<double, 6> smooth_field(const Vec2& x) {
    return {1.0 + 0.1 * std::sin(kPi2 * x[0]) * std::cos(kPi2 * x[1]),
            0.3 + 0.2 * std::sin(kPi2 * x[1] + 0.3),
            -0.1 + 0.1 * std::sin(kPi2 * x[0] + 0.2),
            1.0 / kGamma,
            1.0 * std::exp(1.5 * x[0] + 1.0 * x[1]),
            5.0 * std::exp(1.5 * x[0] + 1.2 * x[1] + 0.1 * std::sin(kPi2 * x[1]))};
}

std::array<double, 6> conserved(const std::array<double, 6>& w, SSTOmegaVariable variable) {
    const double rho = w[0];
    const double phi5 = variable == SSTOmegaVariable::RHO_LOG_OMEGA ? std::log(w[5]) : w[5];
    return {rho,        rho * w[1],
            rho * w[2], w[3] / (kGamma - 1.0) + 0.5 * rho * (w[1] * w[1] + w[2] * w[2]),
            rho * w[4], rho * phi5};
}

std::shared_ptr<DGMesh> square_mesh(int n, int order) {
    auto mesh = make_unit_square_quad_mesh(n, 0.1);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                              SSTStateLayout::N_VARIABLES);
    const auto far_field =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, [](const Vec2& x) {
            const auto w = smooth_field(x);
            return DynVec{w[0], w[1], w[2], w[3]};
        });
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, far_field);
    }
    return mesh;
}

std::vector<DView2> project(const DGMesh& mesh, SSTOmegaVariable variable) {
    const int n_basis = mesh.get_dg_space()->get_basis()->get_n_basis();
    std::vector<DView2> state;
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        DView2 coefficients("w47_state", n_basis, SSTStateLayout::N_VARIABLES);
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            const auto projected = sst_project_scalar(
                mesh, e, [&, v](const Vec2& x) { return conserved(smooth_field(x), variable)[v]; });
            for (int i = 0; i < n_basis; ++i) {
                coefficients(i, v) = projected[i];
            }
        }
        state.push_back(coefficients);
    }
    return state;
}

/** Boundary data: the exact field (Dirichlet) or zero-flux Neumann on every boundary face. */
std::shared_ptr<SSTCoupledResidualOperator> make_operator(SSTOmegaVariable variable,
                                                          bool neumann = false) {
    SSTBoundaryProvider boundaries = [neumann](int, int) {
        SSTTurbulenceBoundaryData data;
        if (neumann) {
            data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [](const Vec2&) { return 0.0; };
            data.k_advective_inflow = [](const Vec2& x) { return smooth_field(x)[4]; };
            data.omega_advective_inflow = [](const Vec2& x) { return smooth_field(x)[5]; };
        } else {
            data.k_value = [](const Vec2& x) { return smooth_field(x)[4]; };
            data.omega_value = [](const Vec2& x) { return smooth_field(x)[5]; };
        }
        return data;
    };
    // Wall distance 0.5 + y: arg1's CD branch 4 rho sigma_w2 k/(CD_kw d^2) is the active one
    // (F1 transitional) over the upper part of the domain, so F1 depends on CD_kw there.
    return std::make_shared<SSTCoupledResidualOperator>(
        kGamma, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2& x) { return 0.5 + x[1]; },
        std::move(boundaries), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, variable,
        1.0);
}

double max_difference(const std::vector<DView2>& a, const std::vector<DView2>& b) {
    double m = 0.0;
    for (size_t e = 0; e < a.size(); ++e) {
        for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
            for (int c = 0; c < static_cast<int>(a[e].extent(1)); ++c) {
                m = std::max(m, std::abs(a[e](i, c) - b[e](i, c)));
            }
        }
    }
    return m;
}

struct CDDifference {
    double cd = 0.0;  ///< max |CD_lifted - CD_broken| / max |CD_broken|
    double f1 = 0.0;  ///< max |F1_lifted - F1_broken|
};

/** Max relative change of CD_kw and absolute change of F1 over all volume points. */
CDDifference cd_difference(int n, int order, SSTOmegaVariable variable, bool neumann) {
    auto mesh = square_mesh(n, order);
    auto lifted = make_operator(variable, neumann);
    lifted->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED);
    auto broken = make_operator(variable, neumann);
    const auto state = project(*mesh, variable);
    lifted->prepare_residual(state, *mesh);
    broken->prepare_residual(state, *mesh);
    const auto space = mesh->get_dg_space();
    const int n_q = static_cast<int>(space->get_volume_basis_values().extent(0));
    double max_cd = 0.0;
    double max_dcd = 0.0;
    double max_df1 = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        for (int q = 0; q < n_q; ++q) {
            const auto a = lifted->channel_point_data(e, state[e], elem, space, q);
            const auto b = broken->channel_point_data(e, state[e], elem, space, q);
            max_cd = std::max(max_cd, std::abs(b.cross_diffusion_kw));
            max_dcd = std::max(max_dcd, std::abs(a.cross_diffusion_kw - b.cross_diffusion_kw));
            max_df1 = std::max(max_df1, std::abs(a.F1 - b.F1));
        }
    }
    return {max_dcd / max_cd, max_df1};
}

const SSTOmegaVariable kVariables[] = {SSTOmegaVariable::RHO_OMEGA,
                                       SSTOmegaVariable::RHO_LOG_OMEGA};

std::string name_of(SSTOmegaVariable variable) {
    return variable == SSTOmegaVariable::RHO_LOG_OMEGA ? "log" : "rho";
}

}  // namespace

TEST(SSTCrossDiffusionGradientTest, DefaultIsBrokenAndTheConfigValuesParse) {
    EXPECT_EQ(make_operator(SSTOmegaVariable::RHO_LOG_OMEGA)->cross_diffusion_gradient(),
              SSTCrossDiffusionGradient::BROKEN);
    EXPECT_EQ(parse_sst_cross_diffusion_gradient("broken"), SSTCrossDiffusionGradient::BROKEN);
    EXPECT_EQ(parse_sst_cross_diffusion_gradient("lifted"), SSTCrossDiffusionGradient::LIFTED);
    EXPECT_EQ(to_string(SSTCrossDiffusionGradient::BROKEN), "broken");
    EXPECT_EQ(to_string(SSTCrossDiffusionGradient::LIFTED), "lifted");
    EXPECT_THROW(static_cast<void>(parse_sst_cross_diffusion_gradient("br2")),
                 std::invalid_argument);
}

// Explicit BROKEN reproduces the default exactly (bit-identical residual and rates), on both
// omega paths and with the other liftings on or off.
TEST(SSTCrossDiffusionGradientTest, ExplicitBrokenIsBitIdenticalToTheDefault) {
    for (const auto variable : kVariables) {
        for (const auto velocity :
             {SSTModelVelocityGradient::LIFTED, SSTModelVelocityGradient::BROKEN}) {
            auto mesh = square_mesh(3, 2);
            auto reference = make_operator(variable);
            auto broken = make_operator(variable);
            reference->set_model_velocity_gradient(velocity);
            broken->set_model_velocity_gradient(velocity);
            broken->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED);
            broken->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::BROKEN);
            const auto state = project(*mesh, variable);
            const auto a = DGResidualAssembler(mesh, reference).assemble(state);
            const auto b = DGResidualAssembler(mesh, broken).assemble(state);
            EXPECT_EQ(max_difference(a, b), 0.0) << name_of(variable);
            const auto ra = SSTCoupledSolver(mesh, reference).local_stability_rates(state);
            const auto rb = SSTCoupledSolver(mesh, broken).local_stability_rates(state);
            for (size_t e = 0; e < ra.size(); ++e) {
                EXPECT_EQ(ra[e], rb[e]);
            }
        }
    }
}

// LIFTED needs neighbour traces even with the other liftings off.
TEST(SSTCrossDiffusionGradientTest, LiftedRequiresPrepareResidual) {
    auto mesh = square_mesh(2, 1);
    const auto space = mesh->get_dg_space();
    const auto& elem = mesh->get_element_data(0);
    auto op = make_operator(SSTOmegaVariable::RHO_LOG_OMEGA);
    op->set_model_velocity_gradient(SSTModelVelocityGradient::BROKEN);
    op->set_log_omega_gradient_source(SSTLogOmegaGradientSource::BROKEN);
    op->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED);
    const auto state = project(*mesh, SSTOmegaVariable::RHO_LOG_OMEGA);
    EXPECT_THROW(static_cast<void>(op->volume_residual(0, state[0], elem, space)),
                 std::logic_error);
    op->prepare_residual(state, *mesh);
    EXPECT_NO_THROW(static_cast<void>(op->volume_residual(0, state[0], elem, space)));
    EXPECT_NO_THROW(static_cast<void>(op->source_jacobian_diag(0, state[0], elem, space)));
}

// The lifted CD_kw reaches the k-omega closure (F1, the source) but the residual stays finite
// and the continuity row is unchanged; faces keep the broken closure.
TEST(SSTCrossDiffusionGradientTest, LiftedChangesOnlyTheModelRows) {
    for (const auto variable : kVariables) {
        auto mesh = square_mesh(3, 2);
        auto lifted = make_operator(variable);
        lifted->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED);
        auto broken = make_operator(variable);
        const auto state = project(*mesh, variable);
        const auto a = DGResidualAssembler(mesh, lifted).assemble(state);
        const auto b = DGResidualAssembler(mesh, broken).assemble(state);
        double d_rho = 0.0;
        double d_phi5 = 0.0;
        for (size_t e = 0; e < a.size(); ++e) {
            for (int i = 0; i < static_cast<int>(a[e].extent(0)); ++i) {
                d_rho = std::max(d_rho, std::abs(a[e](i, 0) - b[e](i, 0)));
                d_phi5 = std::max(d_phi5, std::abs(a[e](i, SSTStateLayout::DENSITY_OMEGA) -
                                                   b[e](i, SSTStateLayout::DENSITY_OMEGA)));
                for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                    EXPECT_TRUE(std::isfinite(a[e](i, v)));
                }
            }
        }
        std::printf("%s: max |R_lifted - R_broken| rho %.3e, rho phi5 %.3e\n",
                    name_of(variable).c_str(), d_rho, d_phi5);
        EXPECT_EQ(d_rho, 0.0);
        EXPECT_GT(d_phi5, 0.0);
    }
}

// Smooth state: |CD_lifted - CD_broken| = O(h^p) (the lifting of O(h^{p+1}) trace jumps), with
// the exact boundary data (Dirichlet) and with zero-flux Neumann faces (no boundary lifting).
TEST(SSTCrossDiffusionGradientTest, LiftedCrossDiffusionDiffersOnlyAtOrderHp) {
    for (const auto variable : kVariables) {
        for (const bool neumann : {false, true}) {
            for (const int order : {1, 2}) {
                const CDDifference coarse = cd_difference(8, order, variable, neumann);
                const CDDifference fine = cd_difference(16, order, variable, neumann);
                const CDDifference finer = cd_difference(32, order, variable, neumann);
                const double rate1 = std::log2(coarse.cd / fine.cd);
                const double rate2 = std::log2(fine.cd / finer.cd);
                std::printf("%s %s p=%d: rel |dCD| %.3e %.3e %.3e (rates %.2f %.2f), max |dF1| "
                            "%.3e %.3e %.3e\n",
                            name_of(variable).c_str(), neumann ? "neumann" : "dirichlet", order,
                            coarse.cd, fine.cd, finer.cd, rate1, rate2, coarse.f1, fine.f1,
                            finer.f1);
                EXPECT_GT(coarse.cd, 0.0);
                EXPECT_GT(coarse.f1, 0.0);  // the CD branch of arg1 is exercised
                EXPECT_LT(finer.cd, coarse.cd);
                EXPECT_LT(finer.f1, coarse.f1);
                // Asymptotic rate p on 16 -> 32 (8 -> 16 is pre-asymptotic at p = 2).
                EXPECT_GT(rate2, order - 0.35)
                    << name_of(variable) << " p=" << order << (neumann ? " neumann" : "");
            }
        }
    }
}
