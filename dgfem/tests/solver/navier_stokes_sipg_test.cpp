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

#include <algorithm>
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
