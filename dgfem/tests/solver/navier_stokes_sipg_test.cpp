/**
 * @file navier_stokes_sipg_test.cpp
 * @brief SIPG (Hartmann--Houston adjoint term), wall-boundary and manufactured-solution tests
 * for the laminar compressible Navier--Stokes viscous discretisation.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/ns_manufactured_solution.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>
#include <dgfem/weak_forms/sipg_adjoint.hpp>

#include <algorithm>
#include <functional>
#include <memory>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

namespace {

using StateVector = std::vector<DView2>;

/** Viscous-only residual (volume + interior faces + boundary faces), no inviscid part. */
StateVector viscous_residual(const std::shared_ptr<DGMesh>& mesh,
                             const NavierStokesWeakFormulation& form, const StateVector& coeffs) {
    auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    StateVector R(coeffs.size());
    for (size_t e = 0; e < coeffs.size(); ++e) {
        R[e] = DView2("R", n_basis, 4);
        const DView2 vol = form.viscous_volume_residual(static_cast<int>(e), coeffs[e],
                                                        mesh->get_element_data(e), space);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                R[e](i, v) += vol(i, v);
            }
        }
    }
    for (const auto& face : mesh->get_interior_faces()) {
        auto [RL, RR] = form.viscous_interior_face_residual(
            face.elem_L, face.elem_R, coeffs[face.elem_L], coeffs[face.elem_R],
            mesh->get_element_face_data(face.elem_L, face.face_L),
            mesh->get_element_face_data(face.elem_R, face.face_R), space, face.permutation);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                R[face.elem_L](i, v) += RL(i, v);
                R[face.elem_R](i, v) += RR(i, v);
            }
        }
    }
    for (const auto& face : mesh->get_boundary_face_data()) {
        const DView2 Rb = form.viscous_boundary_face_residual(
            face.elem_L, coeffs[face.elem_L], mesh->get_element_face_data(face.elem_L, face.face_L),
            face.bc_euler, space);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                R[face.elem_L](i, v) += Rb(i, v);
            }
        }
    }
    return R;
}

StateVector uniform_coefficients(const std::shared_ptr<DGMesh>& mesh, const Vec4& conserved) {
    auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    // Mode 0 of the quad Legendre basis is the constant 1 (checked below).
    StateVector coeffs(mesh->get_n_elements());
    for (auto& c : coeffs) {
        c = DView2("c", n_basis, 4);
        for (int v = 0; v < 4; ++v) {
            c(0, v) = conserved[v];
        }
    }
    return coeffs;
}

/** Per-element L2 projection of a conserved-state function. */
StateVector project(const std::shared_ptr<DGMesh>& mesh,
                    const std::function<Vec4(const Vec2&)>& f) {
    auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    StateVector coeffs(mesh->get_n_elements());
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& elem = mesh->get_element_data(e);
        std::vector<double> M(n_basis * n_basis, 0.0);
        std::vector<double> b(n_basis * 4, 0.0);
        for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
            const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
            const Vec4 U = f(row2(elem.quad_points_vol, q));
            for (int i = 0; i < n_basis; ++i) {
                for (int j = 0; j < n_basis; ++j) {
                    M[i * n_basis + j] += w * phi(q, i) * phi(q, j);
                }
                for (int v = 0; v < 4; ++v) {
                    b[i * 4 + v] += w * phi(q, i) * U[v];
                }
            }
        }
        for (int c = 0; c < n_basis; ++c) {
            for (int r = c + 1; r < n_basis; ++r) {
                const double factor = M[r * n_basis + c] / M[c * n_basis + c];
                for (int k = c; k < n_basis; ++k) {
                    M[r * n_basis + k] -= factor * M[c * n_basis + k];
                }
                for (int v = 0; v < 4; ++v) {
                    b[r * 4 + v] -= factor * b[c * 4 + v];
                }
            }
        }
        coeffs[e] = DView2("c", n_basis, 4);
        for (int r = n_basis - 1; r >= 0; --r) {
            for (int v = 0; v < 4; ++v) {
                double sum = b[r * 4 + v];
                for (int k = r + 1; k < n_basis; ++k) {
                    sum -= M[r * n_basis + k] * coeffs[e](k, v);
                }
                coeffs[e](r, v) = sum / M[r * n_basis + r];
            }
        }
    }
    return coeffs;
}

/** Observed L2 rate of the total conserved-state error between meshes n_coarse and n_fine. */
double observed_rate(NSManufacturedFamily family, int order, int n_coarse, int n_fine,
                     double mu = NSManufacturedOptions{}.mu) {
    NSManufacturedOptions opts;
    opts.family = family;
    opts.order = order;
    opts.mu = mu;
    opts.cells_per_side = n_coarse;
    const NSManufacturedResult coarse = run_ns_manufactured_solution(opts);
    opts.cells_per_side = n_fine;
    const NSManufacturedResult fine = run_ns_manufactured_solution(opts);
    EXPECT_TRUE(coarse.converged) << coarse.failure;
    EXPECT_TRUE(fine.converged) << fine.failure;
    return std::log(coarse.l2_error_total / fine.l2_error_total) / std::log(coarse.h / fine.h);
}

}  // namespace

// Adjoint consistency (Hartmann--Houston SIPG). At a uniform fluid at rest (rho = 1, u = 0) the
// linearisation of the viscous operator restricted to momentum and total energy is a
// constant-coefficient Lame (momentum) plus heat-conduction (energy) operator, for which
// G_kl^T = G_lk. Its SIPG bilinear form -- volume term, consistency term, the adjoint term
// -<{G^T grad v} : [u]> and the penalty -- is then symmetric. Without the adjoint term (the
// incomplete IPG) the consistency term has no transposed partner and the Jacobian is not
// symmetric. Density columns are excluded: the heat flux couples energy to grad(rho) through
// T = p/rho, while density has no viscous flux at all.
TEST(NavierStokesSIPGTest, LinearizedViscousOperatorIsSymmetricAtRest) {
    const double gamma = 1.4;
    auto mesh = make_unit_square_quad_mesh(3, 0.15);
    auto space = std::make_shared<DGSpace>("quad", 2);
    mesh->initialize_dg_space(space, 4);
    const Vec4 rest_primitive{1.0, 0.0, 0.0, 1.0};
    auto bc = std::make_shared<BoundaryConditionEuler>(
        BCTypeEuler::FAR_FIELD,
        DynVec{rest_primitive[0], rest_primitive[1], rest_primitive[2], rest_primitive[3]});
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, bc);
    }
    const NavierStokesWeakFormulation form(gamma, 0.1, 0.72, 5.0);
    const Vec4 U0 = primitive_to_conserved(rest_primitive, gamma);
    const StateVector base = uniform_coefficients(mesh, U0);
    ASSERT_NEAR(space->get_volume_basis_values()(0, 0), 1.0, 1e-14);

    const int n_elem = mesh->get_n_elements();
    const int n_basis = space->get_basis()->get_n_basis();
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
    for (int col = 0; col < n; ++col) {
        StateVector plus = base;
        StateVector minus = base;
        for (int e = 0; e < n_elem; ++e) {
            plus[e] = DView2("p", n_basis, 4);
            minus[e] = DView2("m", n_basis, 4);
            Kokkos::deep_copy(plus[e], base[e]);
            Kokkos::deep_copy(minus[e], base[e]);
        }
        plus[dofs[col].e](dofs[col].i, dofs[col].v) += eps;
        minus[dofs[col].e](dofs[col].i, dofs[col].v) -= eps;
        const StateVector Rp = viscous_residual(mesh, form, plus);
        const StateVector Rm = viscous_residual(mesh, form, minus);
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
    EXPECT_LT(max_asymmetry / max_entry, 1.0e-7)
        << "max |J - J^T| / max |J| = " << max_asymmetry / max_entry;
}

// S3: at a stationary adiabatic no-slip wall the viscous energy flux is u_wall . tau - q . n = 0
// (zero velocity, zero heat flux). Hartmann & Houston evaluate the wall flux at the boundary
// state, F_v(U_wall, grad U_h) with the heat flux removed. Using the interior trace instead
// (u_h . tau(U_h) - q(U_h) . n) leaks energy through an adiabatic wall whenever the discrete
// wall velocity or the discrete normal temperature gradient is nonzero.
TEST(NavierStokesSIPGTest, AdiabaticNoSlipWallCarriesNoEnergyFlux) {
    const double gamma = 1.4;
    auto mesh = make_unit_square_quad_mesh(2, 0.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 4);
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                              DynVec{1.0, 0.3, 0.0, 1.0});
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, far_field);
    }
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         DynVec{1.0, 0.0, 0.0, 1.0});
    mesh->set_boundary_condition_euler("Bottom", wall);
    const NavierStokesWeakFormulation form(gamma, 0.05, 0.72, 5.0);
    // Nonzero wall-trace velocity and a wall-normal temperature gradient.
    const StateVector coeffs = project(mesh, [gamma](const Vec2& x) {
        const double rho = 1.0 + 0.1 * x[0];
        const double T = 1.0 + 0.5 * x[1] + 0.2 * x[0];
        return primitive_to_conserved(Vec4{rho, 0.3 + 0.2 * x[1], 0.1 * x[0], rho * T}, gamma);
    });
    auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    int wall_faces = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Bottom") {
            continue;
        }
        ++wall_faces;
        const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
        // The interior-trace energy flux is genuinely nonzero here.
        double interior_energy_flux = 0.0;
        for (int q = 0; q < static_cast<int>(fd.weights.extent(0)); ++q) {
            DynVec U(4);
            GradUDyn grad(4, Vec2{0.0, 0.0});
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 4; ++v) {
                    U[v] += fd.phi(q, i) * coeffs[face.elem_L](i, v);
                    grad[v] += coeffs[face.elem_L](i, v) * row2(fd.dphi_dx_face, q * n_basis + i);
                }
            }
            const auto [F, G] = form.viscous_flux(U, grad);
            interior_energy_flux = std::max(
                interior_energy_flux, std::abs(F[3] * fd.normal(0, 0) + G[3] * fd.normal(0, 1)));
        }
        ASSERT_GT(interior_energy_flux, 1.0e-3);

        const DView2 R = form.viscous_boundary_face_residual(face.elem_L, coeffs[face.elem_L], fd,
                                                             face.bc_euler, space);
        for (int i = 0; i < n_basis; ++i) {
            EXPECT_NEAR(R(i, 3), 0.0, 1.0e-14) << "energy residual, basis " << i;
        }
    }
    EXPECT_EQ(wall_faces, 2);
}

// S3 at the level of the solution: manufactured solution with an adiabatic no-slip wall at
// y = 0 (u = v = 0, dT/dy = 0 there). With the interior-trace wall flux the density error
// stagnated at ~1.3e-2 for p = 1 (observed rate 0.1-0.2 on n = 4..12) and at ~1e-3 for p = 3.
TEST(NavierStokesSIPGTest, AdiabaticWallManufacturedSolutionConverges) {
    const double rate_p1 = observed_rate(NSManufacturedFamily::AdiabaticWall, 1, 4, 8);
    const double rate_p3 = observed_rate(NSManufacturedFamily::AdiabaticWall, 3, 4, 6);
    EXPECT_GT(rate_p1, 1.8);
    EXPECT_GT(rate_p3, 3.4);
}

// Heat-conduction MMS (fluid at rest, all four sides FAR_FIELD per the family's definition).
// The harness used to attach the adiabatic no-slip wall of the wall families to the bottom side
// of every non-Box family, imposing dT/dy = 0 on a field whose exact dT/dy(x, 0) is nonzero:
// the density error then plateaued at ~7.2e-3 for every h and p (observed rate ~ 0).
TEST(NavierStokesSIPGTest, HeatConductionManufacturedSolutionConverges) {
    const double rate_p1 = observed_rate(NSManufacturedFamily::HeatConduction, 1, 4, 8);
    const double rate_p2 = observed_rate(NSManufacturedFamily::HeatConduction, 2, 4, 6);
    EXPECT_GT(rate_p1, 1.7);
    EXPECT_GT(rate_p2, 2.5);
}

// Interior penalty in the Hartmann--Houston form C_IP (p+1)^2/h {G(U)} [U] (x) n . n rather than a
// scalar sigma [U] on every conserved component. A jump purely along the entropy/density
// direction delta U ~ U (same velocity and temperature on both sides, different density) lies in
// the null space of the viscous flux Jacobian G: it carries no viscous flux, so the viscous face
// terms must not act on it (it is controlled by the upwind inviscid flux). The scalar penalty
// acted on it with strength sigma0 mu (p+1)^2/h, which for mu = O(1) turned the density
// equation into a continuous-Galerkin-like convection problem (checkerboard density error,
// p = 2 velocity rate ~1.9 in the box MMS at mu = 1).
TEST(NavierStokesSIPGTest, ViscousFaceTermsIgnoreEntropyDirectionJump) {
    const double gamma = 1.4;
    auto mesh = make_unit_square_quad_mesh(2, 0.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 4);
    auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const NavierStokesWeakFormulation form(gamma, 1.0, 0.72, 5.0);
    const Vec4 U_L = primitive_to_conserved(Vec4{1.0, 0.4, -0.2, 0.8}, gamma);
    const Vec4 U_R = 1.05 * U_L;  // rho scaled by 1.05, same u, v and T
    const auto& face = mesh->get_interior_faces().front();
    DView2 c_L("cL", n_basis, 4);
    DView2 c_R("cR", n_basis, 4);
    for (int v = 0; v < 4; ++v) {
        c_L(0, v) = U_L[v];
        c_R(0, v) = U_R[v];
    }
    auto [R_L, R_R] = form.viscous_interior_face_residual(
        face.elem_L, face.elem_R, c_L, c_R, mesh->get_element_face_data(face.elem_L, face.face_L),
        mesh->get_element_face_data(face.elem_R, face.face_R), space, face.permutation);
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < 4; ++v) {
            EXPECT_NEAR(R_L(i, v), 0.0, 1.0e-12) << "L basis " << i << " var " << v;
            EXPECT_NEAR(R_R(i, v), 0.0, 1.0e-12) << "R basis " << i << " var " << v;
        }
    }
    // A velocity jump is penalised (the penalty acts on the viscous directions).
    DView2 c_R2("cR2", n_basis, 4);
    const Vec4 U_R2 = primitive_to_conserved(Vec4{1.0, 0.5, -0.2, 0.8}, gamma);
    for (int v = 0; v < 4; ++v) {
        c_R2(0, v) = U_R2[v];
    }
    auto [R_L2, R_R2] = form.viscous_interior_face_residual(
        face.elem_L, face.elem_R, c_L, c_R2, mesh->get_element_face_data(face.elem_L, face.face_L),
        mesh->get_element_face_data(face.elem_R, face.face_R), space, face.permutation);
    EXPECT_GT(std::abs(R_L2(0, 1)), 1.0e-3);
}

// Diffusion-dominated box MMS (mu = 1, Re ~ 0.5): SIPG must give the optimal p + 1 for the
// viscous variables at even p. The velocity error excludes the inviscidly transported
// entropy/density mode (see NSManufacturedResult::l2_error_velocity). With the scalar
// conserved-jump penalty the p = 2 velocity rate was ~1.9 on n = 6..12.
TEST(NavierStokesSIPGTest, DiffusionDominatedBoxVelocityRateIsOptimalAtP2) {
    NSManufacturedOptions opts;
    opts.family = NSManufacturedFamily::Box;
    opts.order = 2;
    opts.mu = 1.0;
    opts.cells_per_side = 6;
    const NSManufacturedResult coarse = run_ns_manufactured_solution(opts);
    opts.cells_per_side = 12;
    const NSManufacturedResult fine = run_ns_manufactured_solution(opts);
    EXPECT_TRUE(coarse.converged) << coarse.failure;
    EXPECT_TRUE(fine.converged) << fine.failure;
    const double rate_velocity =
        std::log(coarse.l2_error_velocity / fine.l2_error_velocity) / std::log(2.0);
    const double rate_temperature =
        std::log(coarse.l2_error_temperature / fine.l2_error_temperature) / std::log(2.0);
    EXPECT_GT(rate_velocity, 2.75);
    EXPECT_GT(rate_temperature, 2.75);
}

// Solve-tolerance semantics of the MMS harness: a residual target below the FD-Jacobian Newton's
// round-off floor (here 1e-13 absolute) is unreachable, but once the residual is below
// residual_accept_rel x the initial residual the algebraic error is negligible next to the
// discretisation error and the run counts as converged (previously converged = false, and at
// p = 3, mu = 1, n = 8 a stalled extra pseudo-step threw and discarded the solution).
TEST(NavierStokesSIPGTest, ManufacturedSolveAcceptsResidualBelowAcceptTolerance) {
    NSManufacturedOptions opts;
    opts.family = NSManufacturedFamily::Box;
    opts.order = 1;
    opts.mu = 1.0;
    opts.cells_per_side = 6;
    opts.residual_tol_rel = 1.0e-15;
    const NSManufacturedResult r = run_ns_manufactured_solution(opts);
    EXPECT_TRUE(r.failure.empty()) << r.failure;
    EXPECT_LE(r.final_residual, 1.0e-5 * r.initial_residual);  // default residual_accept_rel
    EXPECT_TRUE(r.converged);
    EXPECT_TRUE(std::isfinite(r.l2_error_total));
}

// Same diffusion-dominated box at odd p = 3 (n = 4 -> 6): optimal p + 1 for velocity and T
// (observed 3.90 / 3.91).
TEST(NavierStokesSIPGTest, DiffusionDominatedBoxVelocityRateIsOptimalAtP3) {
    NSManufacturedOptions opts;
    opts.family = NSManufacturedFamily::Box;
    opts.order = 3;
    opts.mu = 1.0;
    opts.cells_per_side = 4;
    const NSManufacturedResult coarse = run_ns_manufactured_solution(opts);
    opts.cells_per_side = 6;
    const NSManufacturedResult fine = run_ns_manufactured_solution(opts);
    EXPECT_TRUE(coarse.converged) << coarse.failure;
    EXPECT_TRUE(fine.converged) << fine.failure;
    const double ratio = std::log(1.5);
    EXPECT_GT(std::log(coarse.l2_error_velocity / fine.l2_error_velocity) / ratio, 3.7);
    EXPECT_GT(std::log(coarse.l2_error_temperature / fine.l2_error_temperature) / ratio, 3.7);
}

// W3b / Hartmann--Houston (JCP 2008): on every Dirichlet boundary the viscous consistency flux
// is F_v(U_b(U_h), grad U_h), the flux at the boundary state, as already done on no-slip walls.
// On a FAR_FIELD side it used the interior trace U_h, so the boundary flux was not the
// transpose partner of the adjoint term G^T(U_b) grad v : (U_h - U_b) (x) n. For the constant
// test mode (grad phi_0 = 0) the boundary residual is exactly
//   int phi_0 [F_v(U_b, grad U_h) . n - sigma0 (p+1)^2/h_perp G(U_b)(U_h - U_b) (x) n . n].
TEST(NavierStokesSIPGTest, FarFieldViscousFluxIsEvaluatedAtTheBoundaryState) {
    const double gamma = 1.4;
    const double mu = 0.05;
    const double sigma0 = 5.0;
    const int order = 2;
    auto mesh = make_unit_square_quad_mesh(2, 0.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order), 4);
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                              DynVec{1.1, 0.2, -0.1, 0.9});
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, far_field);
    }
    const NavierStokesWeakFormulation form(gamma, mu, 0.72, sigma0);
    const StateVector coeffs = project(mesh, [gamma](const Vec2& x) {
        const double rho = 1.0 + 0.1 * x[0];
        const double T = 1.0 + 0.5 * x[1] + 0.2 * x[0];
        return primitive_to_conserved(
            Vec4{rho, 0.3 + 0.4 * x[1] * x[1], 0.1 * x[0] - 0.2 * x[1], rho * T}, gamma);
    });
    auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    ASSERT_NEAR(space->get_volume_basis_values()(0, 0), 1.0, 1e-14);
    double max_difference = 0.0;
    double max_entry = 0.0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
        const Vec2 n{fd.normal(0, 0), fd.normal(0, 1)};
        const double sigma = sigma0 * (order + 1) * (order + 1) /
                             NavierStokesWeakFormulation::penalty_length_scale(fd);
        Vec4 expected{};
        for (int q = 0; q < static_cast<int>(fd.weights.extent(0)); ++q) {
            DynVec U(4);
            GradUDyn grad(4, Vec2{0.0, 0.0});
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < 4; ++v) {
                    U[v] += fd.phi(q, i) * coeffs[face.elem_L](i, v);
                    grad[v] += coeffs[face.elem_L](i, v) * row2(fd.dphi_dx_face, q * n_basis + i);
                }
            }
            const auto boundary =
                form.viscous_boundary_state(U, row2(fd.quad_points, q), face.bc_euler);
            const auto [F, G] = form.viscous_flux(boundary.state, grad);
            const auto [GJ_x, GJ_y] =
                form.viscous_flux(boundary.state, jump_gradient(U - boundary.state, n));
            const double w = fd.weights(q, 0) * fd.length(0, 0) * 0.5 * fd.phi(q, 0);
            for (int v = 0; v < 4; ++v) {
                expected[v] +=
                    w * (F[v] * n[0] + G[v] * n[1] - sigma * (GJ_x[v] * n[0] + GJ_y[v] * n[1]));
            }
        }
        const DView2 R = form.viscous_boundary_face_residual(face.elem_L, coeffs[face.elem_L], fd,
                                                             face.bc_euler, space);
        for (int v = 1; v < 4; ++v) {
            max_difference = std::max(max_difference, std::abs(R(0, v) - expected[v]));
            max_entry = std::max(max_entry, std::abs(expected[v]));
        }
    }
    ASSERT_GT(max_entry, 1.0e-3);
    EXPECT_LT(max_difference / max_entry, 1.0e-12)
        << "max |R_0 - expected| / max |expected| = " << max_difference / max_entry;
}

// W3b: at an adiabatic no-slip wall Hartmann & Houston use the full penalty vector
// sigma0 (p+1)^2/h G_ad(U_b)(U_h - U_b) (x) n . n with G_ad the flux Jacobian WITHOUT the heat
// flux; its energy row is then the work u_wall . (momentum penalty) of the penalty traction. The
// energy row used to be zeroed, which is harmless on a stationary wall (u_wall = 0) but on a
// moving wall breaks the symmetry with the adjoint term G_ad^T(U_b) grad v : (U_h - U_b) (x) n,
// whose energy row is kept. For a uniform interior state the constant test mode sees the
// penalty only (grad U_h = 0, grad phi_0 = 0).
TEST(NavierStokesSIPGTest, MovingAdiabaticWallPenaltyDoesWorkAtTheWallVelocity) {
    const double gamma = 1.4;
    const double wall_speed = 0.3;
    auto mesh = make_unit_square_quad_mesh(2, 0.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2), 4);
    auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                         DynVec{1.0, wall_speed, 0.0, 1.0});
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, wall);
    }
    const NavierStokesWeakFormulation form(gamma, 0.05, 0.72, 5.0);
    const StateVector coeffs =
        uniform_coefficients(mesh, primitive_to_conserved(Vec4{1.0, -0.1, 0.05, 0.8}, gamma));
    auto space = mesh->get_dg_space();
    int wall_faces = 0;
    for (const auto& face : mesh->get_boundary_face_data()) {
        if (face.bc_tag != "Bottom") {
            continue;
        }
        ++wall_faces;
        const auto& fd = mesh->get_element_face_data(face.elem_L, face.face_L);
        const DView2 R = form.viscous_boundary_face_residual(face.elem_L, coeffs[face.elem_L], fd,
                                                             face.bc_euler, space);
        ASSERT_GT(std::abs(R(0, 1)), 1.0e-3);
        EXPECT_NEAR(R(0, 3), wall_speed * R(0, 1), 1.0e-12 * std::abs(R(0, 1)));
    }
    EXPECT_EQ(wall_faces, 2);
}

// W3b h_perp check: on a wall-graded mesh with bottom-row aspect ratio >= 100 (n x 4n cells,
// y -> (e^{5y} - 1)/(e^5 - 1)) the SIPG penalty sigma0 (p+1)^2/h_perp keeps the steady problem
// solvable and the p = 1 velocity rate optimal in the diffusion-dominated box (mu = 0.21).
// Observed 1.83 (n = 4 -> 6) against 1.91 on the uniform aspect-ratio-1 mesh, with smaller
// errors (more cells).
TEST(NavierStokesSIPGTest, GradedAspectRatio100MeshKeepsTheP1VelocityRate) {
    NSManufacturedOptions opts;
    opts.family = NSManufacturedFamily::Box;
    opts.order = 1;
    opts.mu = 0.21;
    opts.y_stretch = 5.0;
    opts.y_cells_factor = 4;
    opts.cells_per_side = 4;
    const NSManufacturedResult coarse = run_ns_manufactured_solution(opts);
    opts.cells_per_side = 6;
    const NSManufacturedResult fine = run_ns_manufactured_solution(opts);
    ASSERT_TRUE(coarse.converged) << coarse.failure;
    ASSERT_TRUE(fine.converged) << fine.failure;
    EXPECT_GE(coarse.max_aspect_ratio, 100.0);
    EXPECT_GE(fine.max_aspect_ratio, 100.0);
    const double rate =
        std::log(coarse.l2_error_velocity / fine.l2_error_velocity) / std::log(6.0 / 4.0);
    EXPECT_GT(rate, 1.75);
}

// W5b: the same graded aspect-ratio ~100-112 box at p = 2 with the pseudo-transient Newton path
// (NSManufacturedOptions::pseudo_transient). The legacy ImplicitEulerNewton pseudo-step path
// failed at p = 2, n = 8 (each pseudo-step demanded a 1e-8 Newton reduction of a residual that
// was already near the round-off floor of the mass-inverted residual on the thin cells); PTC
// converges n = 4..12 in 14-41 steps (output/verification/ns_sipg_mms/w5b). Here n = 4 -> 6
// (observed velocity rate 2.88) to keep the test short.
TEST(NavierStokesSIPGTest, GradedAspectRatio100MeshPseudoTransientNewtonConvergesAtP2) {
    NSManufacturedOptions opts;
    opts.family = NSManufacturedFamily::Box;
    opts.order = 2;
    opts.mu = 0.21;
    opts.y_stretch = 5.0;
    opts.y_cells_factor = 4;
    opts.pseudo_transient = true;
    opts.cells_per_side = 4;
    const NSManufacturedResult coarse = run_ns_manufactured_solution(opts);
    opts.cells_per_side = 6;
    const NSManufacturedResult fine = run_ns_manufactured_solution(opts);
    ASSERT_TRUE(coarse.converged) << coarse.failure;
    ASSERT_TRUE(fine.converged) << fine.failure;
    EXPECT_LT(coarse.pseudo_steps, 30);
    EXPECT_LT(fine.pseudo_steps, 30);
    EXPECT_LE(fine.final_residual, 1.0e-6 * fine.initial_residual);
    EXPECT_GE(fine.max_aspect_ratio, 100.0);
    const double rate =
        std::log(coarse.l2_error_velocity / fine.l2_error_velocity) / std::log(6.0 / 4.0);
    EXPECT_GT(rate, 2.7);
}
