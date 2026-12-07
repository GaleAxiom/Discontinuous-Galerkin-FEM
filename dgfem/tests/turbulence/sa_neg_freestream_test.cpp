#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/solver/dg_residual_assembler.hpp>
#include <dgfem/turbulence/sa_neg_coupled_residual.hpp>
#include <dgfem/turbulence/sa_neg_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/weak_forms/euler_weak_formulation.hpp>

#include <algorithm>
#include <memory>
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
