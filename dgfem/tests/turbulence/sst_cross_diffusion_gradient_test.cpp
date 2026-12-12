/**
 * @file sst_cross_diffusion_gradient_test.cpp
 * @brief W47: sst.cross_diffusion_gradient = broken (default) | lifted. LIFTED evaluates
 * CD_kw = 2 rho sigma_w2 grad k . grad ln(omega) (in F1/arg1 and in the (1 - F1) source) with the
 * corrected (lifted) gradients of k and ln omega (Bassi, Crivellini, Rebay & Savini 2005,
 * Comput. Fluids 34). On a smooth state the trace jumps are O(h^{p+1}), so the lifting -- and the
 * change of CD_kw -- is O(h^p); BROKEN is the previous behaviour.
 * W48: LIFTED_CONSISTENT adds grad k_bar (D7 clip) and the weak zero-normal-gradient correction
 * of Neumann faces; it is consistent (O(h^p) error against the exact CD_kw of a smooth field
 * whose normal derivatives vanish on the Neumann boundary).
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
    EXPECT_EQ(parse_sst_cross_diffusion_gradient("lifted_consistent"),
              SSTCrossDiffusionGradient::LIFTED_CONSISTENT);
    EXPECT_EQ(to_string(SSTCrossDiffusionGradient::LIFTED_CONSISTENT), "lifted_consistent");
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
            broken->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED_CONSISTENT);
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

namespace {

/** Primitive {rho, u, v, p, k, omega} with dk/dn = domega/dn = 0 on all four sides of the unit
 *  square (cosine modes), grad k . grad omega of both signs. */
std::array<double, 6> neumann_field(const Vec2& x) {
    const double cx = std::cos(M_PI * x[0]);
    const double cy = std::cos(M_PI * x[1]);
    return {1.0 + 0.1 * cx * cy,
            0.3,
            0.05,
            1.0 / kGamma,
            1.0 + 0.5 * cx * cy + 0.2 * std::cos(2.0 * M_PI * x[0]),
            5.0 * std::exp(0.4 * cx * cy + 0.3 * std::cos(2.0 * M_PI * x[1]))};
}

/** Exact CD_kw = 2 rho sigma_w2 grad k . grad ln(omega) of neumann_field (floored as the model). */
double exact_cd(const Vec2& x) {
    const double sx = std::sin(M_PI * x[0]);
    const double sy = std::sin(M_PI * x[1]);
    const double cx = std::cos(M_PI * x[0]);
    const double cy = std::cos(M_PI * x[1]);
    const Vec2 grad_k{-0.5 * M_PI * sx * cy - 0.4 * M_PI * std::sin(2.0 * M_PI * x[0]),
                      -0.5 * M_PI * cx * sy};
    const Vec2 grad_lw{-0.4 * M_PI * sx * cy,
                       -0.4 * M_PI * cx * sy - 0.6 * M_PI * std::sin(2.0 * M_PI * x[1])};
    const double rho = neumann_field(x)[0];
    return std::max(2.0 * rho * SSTFrozenMeanModel::sigma_omega2() * dot(grad_k, grad_lw), 1.0e-20);
}

/** Volume-point CD_kw of `mode` on the all-Neumann (zero datum) square with neumann_field. */
std::vector<double> neumann_cd(int n, int order, SSTOmegaVariable variable,
                               SSTCrossDiffusionGradient mode, std::vector<double>* exact) {
    auto mesh = make_unit_square_quad_mesh(n, 0.1);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order),
                              SSTStateLayout::N_VARIABLES);
    const auto slip = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL,
                                                               DynVec{1.0, 0.0, 0.0, 1.0 / kGamma});
    for (const auto& [name, unused] : mesh->get_boundary_tags()) {
        (void)unused;
        mesh->set_boundary_condition_euler(name, slip);
    }
    auto op = make_operator(variable, true);
    op->set_cross_diffusion_gradient(mode);
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    std::vector<DView2> state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 coefficients("w48_state", n_basis, SSTStateLayout::N_VARIABLES);
        for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
            const auto projected = sst_project_scalar(*mesh, e, [&, v](const Vec2& x) {
                return conserved(neumann_field(x), variable)[v];
            });
            for (int i = 0; i < n_basis; ++i) {
                coefficients(i, v) = projected[i];
            }
        }
        state.push_back(coefficients);
    }
    op->prepare_residual(state, *mesh);
    const auto space = mesh->get_dg_space();
    const int n_q = static_cast<int>(space->get_volume_basis_values().extent(0));
    std::vector<double> cd;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        for (int q = 0; q < n_q; ++q) {
            const Vec2 x{elem.quad_points_vol(q, 0), elem.quad_points_vol(q, 1)};
            cd.push_back(op->channel_point_data(e, state[e], elem, space, q).cross_diffusion_kw);
            if (exact != nullptr) {
                exact->push_back(exact_cd(x));
            }
        }
    }
    return cd;
}

/** max |a - b| / max |reference|. */
double relative_max_difference(const std::vector<double>& a, const std::vector<double>& b,
                               const std::vector<double>& reference) {
    double m = 0.0;
    double r = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        m = std::max(m, std::abs(a[i] - b[i]));
        r = std::max(r, std::abs(reference[i]));
    }
    return m / r;
}

/** max |CD_h - CD_exact| / max |CD_exact| over volume points, all-Neumann (zero datum) square. */
double neumann_cd_error(int n, int order, SSTOmegaVariable variable,
                        SSTCrossDiffusionGradient mode) {
    std::vector<double> exact;
    const std::vector<double> cd = neumann_cd(n, order, variable, mode, &exact);
    return relative_max_difference(cd, exact, exact);
}

}  // namespace

// LIFTED_CONSISTENT on a smooth field with zero normal derivatives on the (all-Neumann,
// symmetry-type) boundary: CD_kw converges to the exact CD_kw at rate p, like LIFTED.
TEST(SSTCrossDiffusionGradientTest, ConsistentCrossDiffusionConvergesAtOrderHp) {
    for (const auto variable : kVariables) {
        for (const int order : {1, 2}) {
            double errors[3];
            const int sizes[3] = {8, 16, 32};
            for (int i = 0; i < 3; ++i) {
                errors[i] = neumann_cd_error(sizes[i], order, variable,
                                             SSTCrossDiffusionGradient::LIFTED_CONSISTENT);
            }
            const double lifted_fine =
                neumann_cd_error(32, order, variable, SSTCrossDiffusionGradient::LIFTED);
            const double rate = std::log2(errors[1] / errors[2]);
            std::printf("%s p=%d consistent rel |CD - CD_exact| %.3e %.3e %.3e (rate %.2f); "
                        "lifted (no Neumann correction) n=32 %.3e\n",
                        name_of(variable).c_str(), order, errors[0], errors[1], errors[2], rate,
                        lifted_fine);
            EXPECT_LT(errors[2], errors[0]);
            EXPECT_GT(rate, order - 0.35) << name_of(variable) << " p=" << order;
            // The Neumann correction is active and itself O(h^p).
            double shift[2];
            for (int i = 0; i < 2; ++i) {
                std::vector<double> exact;
                const auto a = neumann_cd(sizes[i + 1], order, variable,
                                          SSTCrossDiffusionGradient::LIFTED_CONSISTENT, &exact);
                const auto b = neumann_cd(sizes[i + 1], order, variable,
                                          SSTCrossDiffusionGradient::LIFTED, nullptr);
                shift[i] = relative_max_difference(a, b, exact);
            }
            std::printf("  |CD_consistent - CD_lifted| rel %.3e %.3e (rate %.2f)\n", shift[0],
                        shift[1], std::log2(shift[0] / shift[1]));
            EXPECT_GT(shift[1], 0.0);
            EXPECT_GT(std::log2(shift[0] / shift[1]), order - 0.35);
        }
    }
}

// D7: with k < 0 everywhere (fully clipped, k_clip_smoothing 0) grad k_bar = 0, so CD_kw is at
// its floor under LIFTED_CONSISTENT while LIFTED still sees grad k.
TEST(SSTCrossDiffusionGradientTest, ConsistentUsesTheGradientOfTheClippedK) {
    auto mesh = square_mesh(4, 1);
    const auto variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    auto state = project(*mesh, variable);
    for (auto& block : state) {  // rho k -> rho (k - 100): negative everywhere, same gradient
        for (int i = 0; i < static_cast<int>(block.extent(0)); ++i) {
            block(i, SSTStateLayout::DENSITY_K) -= 100.0 * block(i, SSTStateLayout::DENSITY);
        }
    }
    auto consistent = make_operator(variable);
    consistent->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED_CONSISTENT);
    auto lifted = make_operator(variable);
    lifted->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED);
    consistent->prepare_residual(state, *mesh);
    lifted->prepare_residual(state, *mesh);
    const auto space = mesh->get_dg_space();
    double max_lifted = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        const auto a = consistent->channel_point_data(e, state[e], elem, space, 0);
        const auto b = lifted->channel_point_data(e, state[e], elem, space, 0);
        EXPECT_EQ(a.cross_diffusion_kw, 1.0e-20);
        max_lifted = std::max(max_lifted, b.cross_diffusion_kw);
    }
    EXPECT_GT(max_lifted, 1.0e-20);
}

// W52 sa_neg_style + LIFTED_CONSISTENT: CD_kw in arg1 uses the un-zeroed lifted grad k (matching
// the floored k_cd = smooth_k_cd(k, k_delta) so F1 stays smooth across k = 0 without a t^-12
// cliff that flips F1 from 0 to 1 at the boundary-layer edge). In the omega cross-diffusion
// source, positive cross-diffusion stays un-scaled across k = 0 while negative cross-diffusion
// is gated by the monotone C^1 smoothstep s(k / k_delta) = 3t^2 - 2t^3 in [0, 1].
TEST(SSTCrossDiffusionGradientTest, SaNegStyleConsistentUsesTheGradientOfKPlus) {
    const auto variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    const double delta = 3.0;
    auto mesh = square_mesh(4, 2);
    auto state = project(*mesh, variable);
    for (auto& block : state) {
        for (int i = 0; i < static_cast<int>(block.extent(0)); ++i) {
            block(i, SSTStateLayout::DENSITY_K) -= 3.0 * block(i, SSTStateLayout::DENSITY);
        }
    }
    auto consistent = make_operator(variable);
    consistent->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED_CONSISTENT);
    SSTFrozenMeanModel model = consistent->model();
    model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, delta);
    consistent->set_model(model);
    auto lifted = make_operator(variable);
    lifted->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED);
    lifted->set_model(model);
    consistent->prepare_residual(state, *mesh);
    lifted->prepare_residual(state, *mesh);
    const auto space = mesh->get_dg_space();
    const int n_q = static_cast<int>(space->get_volume_basis_values().extent(0));
    int n_negative = 0;
    int n_blend = 0;
    int n_above = 0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        for (int q = 0; q < n_q; ++q) {
            const auto a = consistent->channel_point_data(e, state[e], elem, space, q);
            const auto b = lifted->channel_point_data(e, state[e], elem, space, q);
            const double k = a.turbulent_kinetic_energy;
            const double factor = SSTFrozenMeanModel::smooth_k_plus_derivative(k, delta);
            // CD_kw (and therefore F1) matches the un-zeroed lifted gradient everywhere so
            // arg1 = 4 rho sigma_w2 k_cd / (CD_kw d^2) stays smooth across k = 0.
            EXPECT_NEAR(a.cross_diffusion_kw, b.cross_diffusion_kw, 1e-12 * b.cross_diffusion_kw)
                << "k=" << k;
            EXPECT_NEAR(a.F1, b.F1, 1e-12) << "k=" << k;
            // The factor is d k_plus/dk of the closure (central finite difference).
            const auto k_closure = [&](double kk) {
                SSTLogOmegaState s;
                s.density = a.density;
                s.turbulent_kinetic_energy = kk;
                s.log_omega = std::log(a.omega);
                s.omega_ref = 1.0;
                s.molecular_viscosity = 1.0e-3;
                s.wall_distance = 0.5;
                return model.evaluate_log_omega(s).closure.k_closure;
            };
            const double hk = 1.0e-6;
            EXPECT_NEAR(factor, (k_closure(k + hk) - k_closure(k - hk)) / (2.0 * hk), 1e-6)
                << "k=" << k;
            if (k < 0.0) {
                ++n_negative;
                EXPECT_EQ(factor, 0.0);
            } else if (k < delta) {
                ++n_blend;
                EXPECT_GT(factor, 0.0);  // 2 q q' on the blend is NOT <= 1 (max ~1.9)
                EXPECT_LE(factor, 2.0);
            } else {
                ++n_above;
                EXPECT_EQ(factor, 1.0);
            }
        }
    }
    EXPECT_GT(n_negative, 0);
    EXPECT_GT(n_blend, 0);
    EXPECT_GT(n_above, 0);

    // Check that the omega-equation residual actually differs where k < delta and grad k . grad
    // ln(omega) < 0 (because negative cross-diffusion is gated by smoothstep s(k / k_delta)) and
    // agrees where k >= delta everywhere in an element.
    double max_omega_diff = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        const DView2 rc = consistent->volume_residual(e, state[e], elem, space);
        const DView2 rl = lifted->volume_residual(e, state[e], elem, space);
        for (int i = 0; i < static_cast<int>(rc.extent(0)); ++i) {
            max_omega_diff =
                std::max(max_omega_diff, std::abs(rc(i, SSTStateLayout::DENSITY_OMEGA) -
                                                  rl(i, SSTStateLayout::DENSITY_OMEGA)));
        }
    }
    EXPECT_GT(max_omega_diff, 1e-6);
}

// Verify directly on a constant-gradient field with k <= 0 everywhere:
//   - grad k . grad ln(omega) > 0: LIFTED_CONSISTENT equals LIFTED (un-scaled positive source,
//     no O(1/k_delta) cliff across k = 0);
//   - grad k . grad ln(omega) < 0: LIFTED_CONSISTENT zeroes the negative source (so k <= 0
//     undershoot pockets cannot drive omega -> 0), whereas LIFTED keeps it.
TEST(SSTCrossDiffusionGradientTest, SaNegStylePositiveSourceUnscaledAndNegativeSourceGated) {
    const auto variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    const double delta = 0.2;
    auto mesh = square_mesh(4, 1);  // 4x4: interior elements have no boundary faces
    const auto space = mesh->get_dg_space();
    std::vector<bool> is_boundary_elem(static_cast<size_t>(mesh->get_n_elements()), false);
    for (const auto& [e, f] : mesh->get_boundary_faces()) {
        (void)f;
        is_boundary_elem[static_cast<size_t>(e)] = true;
    }
    const auto make_linear_state = [&](double k_base, double k_slope_y) {
        // rho = 1, u = 0.2, v = 0, p = 1/gamma, k = k_base + k_slope_y * y,
        // log_omega = 1.0 - 2.0 * y (d(log_omega)/dy = -2 < 0).
        const int n_basis = space->get_basis()->get_n_basis();
        const DView1& weights = space->get_volume_quad()->weights;
        const DView2& phi = space->get_volume_basis_values();
        std::vector<DView2> state(static_cast<size_t>(mesh->get_n_elements()));
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            const auto& elem = mesh->get_element_data(e);
            std::vector<double> m(static_cast<size_t>(n_basis * n_basis), 0.0);
            std::vector<double> b(static_cast<size_t>(n_basis * 6), 0.0);
            for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
                const Vec2 x = row2(elem.quad_points_vol, q);
                const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
                const double k_val = k_base + k_slope_y * x[1];
                const double lw_val = 1.0 - 2.0 * x[1];
                const std::array<double, 6> u = {
                    1.0, 0.2, 0.0, 1.0 / (kGamma * (kGamma - 1.0)) + 0.02, k_val, lw_val};
                for (int i = 0; i < n_basis; ++i) {
                    for (int j = 0; j < n_basis; ++j) {
                        m[i * n_basis + j] += w * phi(q, i) * phi(q, j);
                    }
                    for (int v = 0; v < 6; ++v) {
                        b[i * 6 + v] += w * phi(q, i) * u[v];
                    }
                }
            }
            // Solve M c = b via Gauss-Jordan (small 4x4 system).
            for (int c = 0; c < n_basis; ++c) {
                const double piv = m[c * n_basis + c];
                for (int j = 0; j < n_basis; ++j) {
                    m[c * n_basis + j] /= piv;
                }
                for (int v = 0; v < 6; ++v) {
                    b[c * 6 + v] /= piv;
                }
                for (int r = 0; r < n_basis; ++r) {
                    if (r == c)
                        continue;
                    const double f = m[r * n_basis + c];
                    for (int j = 0; j < n_basis; ++j) {
                        m[r * n_basis + j] -= f * m[c * n_basis + j];
                    }
                    for (int v = 0; v < 6; ++v) {
                        b[r * 6 + v] -= f * b[c * 6 + v];
                    }
                }
            }
            DView2 coeffs("linear_state", n_basis, 6);
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 6; ++v) {
                    coeffs(i, v) = b[i * 6 + v];
                }
            }
            state[e] = coeffs;
        }
        return state;
    };

    auto make_op_pair = [&]() {
        SSTBoundaryProvider boundaries = [](int, int) {
            SSTTurbulenceBoundaryData data;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [](const Vec2& x) { return std::exp(1.0 - 2.0 * x[1]); };
            return data;
        };
        auto consistent = std::make_shared<SSTCoupledResidualOperator>(
            kGamma, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2& x) { return 0.5 + x[1]; }, boundaries,
            1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor, variable, 1.0);
        consistent->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED_CONSISTENT);
        SSTFrozenMeanModel model = consistent->model();
        model.set_negative_k(SSTNegativeK::SA_NEG_STYLE, delta);
        model.set_blending_override_for_testing(
            0.0);  // F1 = 0 so 1 - F1 = 1 (pure outer cross-diffusion)
        consistent->set_model(model);
        auto lifted = std::make_shared<SSTCoupledResidualOperator>(
            kGamma, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2& x) { return 0.5 + x[1]; },
            std::move(boundaries), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
            variable, 1.0);
        lifted->set_cross_diffusion_gradient(SSTCrossDiffusionGradient::LIFTED);
        lifted->set_model(model);
        return std::make_pair(consistent, lifted);
    };

    // Case 1: k < 0, k_slope_y = -0.2, d(lw)/dy = -2.0 -> grad k . grad lw = +0.4 > 0 (positive
    // source stays unscaled across k <= 0).
    {
        auto [consistent, lifted] = make_op_pair();
        const auto state = make_linear_state(-0.5, -0.2);
        consistent->prepare_residual(state, *mesh);
        lifted->prepare_residual(state, *mesh);
        double max_diff = 0.0;
        int n_interior = 0;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            if (is_boundary_elem[static_cast<size_t>(e)])
                continue;
            ++n_interior;
            const auto& elem = mesh->get_element_data(e);
            const DView2 rc = consistent->volume_residual(e, state[e], elem, space);
            const DView2 rl = lifted->volume_residual(e, state[e], elem, space);
            for (int i = 0; i < static_cast<int>(rc.extent(0)); ++i) {
                max_diff = std::max(max_diff, std::abs(rc(i, SSTStateLayout::DENSITY_OMEGA) -
                                                       rl(i, SSTStateLayout::DENSITY_OMEGA)));
            }
        }
        EXPECT_GT(n_interior, 0);
        EXPECT_LT(max_diff, 1e-12);
    }

    // Case 2: k < 0, k_slope_y = +0.2, d(lw)/dy = -2.0 -> grad k . grad lw = -0.4 < 0 (negative
    // source is gated to 0 for k <= 0).
    {
        auto [consistent, lifted] = make_op_pair();
        const auto state = make_linear_state(-0.5, +0.2);
        consistent->prepare_residual(state, *mesh);
        lifted->prepare_residual(state, *mesh);
        double max_diff = 0.0;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            if (is_boundary_elem[static_cast<size_t>(e)])
                continue;
            const auto& elem = mesh->get_element_data(e);
            const DView2 rc = consistent->volume_residual(e, state[e], elem, space);
            const DView2 rl = lifted->volume_residual(e, state[e], elem, space);
            for (int i = 0; i < static_cast<int>(rc.extent(0)); ++i) {
                max_diff = std::max(max_diff, std::abs(rc(i, SSTStateLayout::DENSITY_OMEGA) -
                                                       rl(i, SSTStateLayout::DENSITY_OMEGA)));
            }
        }
        EXPECT_GT(max_diff, 1e-3);
    }

    // Case 3: intermediate 0 < k < delta (k in [0.04, 0.06], delta = 0.1) — positive source stays
    // unscaled while negative source is partially gated by smoothstep_unit(k, delta) in (0, 1).
    {
        auto [consistent_pos, lifted_pos] = make_op_pair();
        const auto state_pos = make_linear_state(0.06, -0.02);
        consistent_pos->prepare_residual(state_pos, *mesh);
        lifted_pos->prepare_residual(state_pos, *mesh);
        double max_diff_pos = 0.0;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            if (is_boundary_elem[static_cast<size_t>(e)])
                continue;
            const auto& elem = mesh->get_element_data(e);
            const DView2 rc = consistent_pos->volume_residual(e, state_pos[e], elem, space);
            const DView2 rl = lifted_pos->volume_residual(e, state_pos[e], elem, space);
            for (int i = 0; i < static_cast<int>(rc.extent(0)); ++i) {
                max_diff_pos =
                    std::max(max_diff_pos, std::abs(rc(i, SSTStateLayout::DENSITY_OMEGA) -
                                                    rl(i, SSTStateLayout::DENSITY_OMEGA)));
            }
        }
        EXPECT_LT(max_diff_pos, 1e-12);

        auto [consistent_neg, lifted_neg] = make_op_pair();
        const auto state_neg = make_linear_state(0.04, +0.02);
        consistent_neg->prepare_residual(state_neg, *mesh);
        lifted_neg->prepare_residual(state_neg, *mesh);
        double max_diff_neg = 0.0;
        for (int e = 0; e < mesh->get_n_elements(); ++e) {
            if (is_boundary_elem[static_cast<size_t>(e)])
                continue;
            const auto& elem = mesh->get_element_data(e);
            const DView2 rc = consistent_neg->volume_residual(e, state_neg[e], elem, space);
            const DView2 rl = lifted_neg->volume_residual(e, state_neg[e], elem, space);
            for (int i = 0; i < static_cast<int>(rc.extent(0)); ++i) {
                max_diff_neg =
                    std::max(max_diff_neg, std::abs(rc(i, SSTStateLayout::DENSITY_OMEGA) -
                                                    rl(i, SSTStateLayout::DENSITY_OMEGA)));
            }
        }
        EXPECT_GT(max_diff_neg, 1e-4);
    }
}
