/**
 * @file n_vars_generalization_test.cpp
 * @brief Proves Phase 0 of the k-omega SST plan actually achieved its goal: the flux/residual/
 * boundary-condition layer is genuinely n_vars-generic now, not just "didn't break n_vars=4".
 *
 * Everything else in the existing suite only demonstrates that converting Vec4 -> DynVec
 * throughout the weak-form layer left n_vars=4 behavior unchanged (necessary but not
 * sufficient evidence per the plan). This test constructs a stub 6-wide weak formulation
 * (Euler's 4 mean-flow variables plus 2 extra passively-advected transport scalars, shaped
 * exactly like a future k-omega state: indices 4/5 = rho*k, rho*omega) and checks:
 *
 *   (a) the residual/solution buffers are genuinely 6-wide end-to-end (no silent truncation to
 *       4, which is exactly what the confirmed pre-refactor out-of-bounds accumulator bug would
 *       have done),
 *   (b) the passive columns advect losslessly under uniform flow, matching a closed-form exact
 *       solution (the same "constant velocity/pressure -> any extra passively-advected scalar
 *       satisfies pure linear advection" fact used in smooth_advection_limiter_test.cpp,
 *       generalized to a 5th/6th conserved variable instead of density itself),
 *   (c) the first 4 (mean-flow) columns are bit-identical to an equivalent n_vars=4 run of the
 *       same uniform-flow problem -- the extra passive columns must not perturb the physics
 *       they ride alongside.
 */

#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/solver/dg_solver.hpp>
#include <dgfem/utils/example_helpers.hpp>

#include <memory>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

namespace {

// Stub 6-wide weak formulation: identical Euler physics to EulerWeakFormulation (which already
// treats any index >= 4 as a generic passively-advected scalar, per Phase 0's get_fluxes/
// rusanov_flux generalization), just reporting a wider n_vars -- exactly the shape a future
// KOmegaSSTWeakFormulation will have, with zero new physics code needed to prove the plumbing
// itself is genuinely width-agnostic.
class SixVarEulerWeakFormulation : public EulerWeakFormulation {
public:
    explicit SixVarEulerWeakFormulation(double gamma = 1.4) : EulerWeakFormulation(gamma) {}
    [[nodiscard]] int get_n_vars() const override { return 6; }
};

constexpr double kGamma = 1.4;
constexpr double kRho0 = 1.0, kU0 = 1.0, kP0 = 1.0;
constexpr double kKBackground = 1.0;      // background "k" (index 4), rho=1 so rho*k == k
constexpr double kOmegaBackground = 2.0;  // background "omega" (index 5), left unperturbed
constexpr double kBumpAmplitude = 0.5;
constexpr double kBumpHalfWidth = 0.3;
constexpr double kX0 = 1.0;
constexpr double kXMin = 0.0, kXMax = 2.5;
constexpr double kDx = 0.05;
constexpr double kDt = 1e-3;
constexpr double kTFinal = 0.3;
constexpr int kSaveEvery = 1000;

// Same raised-cosine bump as smooth_advection_limiter_test.cpp.
double bump(double s) {
    if (std::abs(s) >= 1.0) {
        return 0.0;
    }
    return 0.5 * (1.0 + std::cos(M_PI * s));
}

double exact_k(double x, double t) {
    return kKBackground + kBumpAmplitude * bump((x - kX0 - kU0 * t) / kBumpHalfWidth);
}

std::shared_ptr<DGMesh> build_mesh(int n_vars) {
    return MeshSetup::create_standard_mesh(
        /*use_triangles=*/false, /*order=*/1, /*dx=*/kDx, n_vars,
        /*xmin=*/kXMin, /*xmax=*/kXMax, /*ymin=*/0.0, /*ymax=*/0.02);
}

void set_uniform_bcs(const std::shared_ptr<DGMesh>& mesh, const DynVec& background) {
    auto far_field = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, background);
    auto slip = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL, background);
    mesh->set_boundary_condition_euler("Left", far_field);
    mesh->set_boundary_condition_euler("Right", far_field);
    mesh->set_boundary_condition_euler("Bottom", slip);
    mesh->set_boundary_condition_euler("Top", slip);
}

class NVarsGeneralizationTest : public Test {
protected:
    void SetUp() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {}
        gmsh::initialize();
    }
    void TearDown() override {
        try {
            gmsh::clear();
            gmsh::finalize();
        } catch (...) {}
    }
};

}  // namespace

TEST_F(NVarsGeneralizationTest,
       SixWideResidualAdvectsPassiveScalarCorrectlyAndLeavesMeanFlowBitIdentical) {
    constexpr int kNVars6 = 6;
    constexpr int kNBasis = 4;  // order-1 quad

    // Conserved mean-flow background: uniform rho/u/v/p everywhere (an exact Euler solution on
    // its own, per smooth_advection_limiter_test.cpp's derivation), with a smooth bump riding
    // on the "k" passive scalar (index 4) and "omega" (index 5) left completely unperturbed.
    Vec4 mean_flow = primitive_to_conserved(Vec4{kRho0, kU0, 0.0, kP0}, kGamma);

    // --- n_vars = 6 run ---
    auto mesh6 = build_mesh(6);
    DynVec background6{mean_flow[0], mean_flow[1], mean_flow[2],
                       mean_flow[3], kKBackground, kOmegaBackground};
    set_uniform_bcs(mesh6, background6);

    auto ic6 = [mean_flow](const Vec2& x) -> DynVec {
        return DynVec{mean_flow[0], mean_flow[1],       mean_flow[2],
                      mean_flow[3], exact_k(x[0], 0.0), kOmegaBackground};
    };

    EulerDGSolver solver6(mesh6, std::make_shared<SixVarEulerWeakFormulation>(kGamma));
    auto frames6 = solver6.solve(ic6, kTFinal, kDt, kSaveEvery);
    ASSERT_FALSE(frames6.empty());
    const DView2& final6 = frames6.back();
    const int n_elem6 = static_cast<int>(final6.extent(0));

    // (a) genuinely 6-wide end-to-end -- not silently truncated to 4, which is exactly what the
    // confirmed pre-refactor out-of-bounds accumulator bug would have produced.
    ASSERT_EQ(static_cast<int>(final6.extent(1)), kNBasis * kNVars6);

    // --- n_vars = 4 run of the identical mean-flow-only problem, for the bit-identical check ---
    auto mesh4 = build_mesh(4);
    DynVec background4{mean_flow[0], mean_flow[1], mean_flow[2], mean_flow[3]};
    set_uniform_bcs(mesh4, background4);
    auto ic4 = [mean_flow](const Vec2&) -> DynVec {
        return DynVec{mean_flow[0], mean_flow[1], mean_flow[2], mean_flow[3]};
    };

    EulerDGSolver solver4(mesh4, kGamma);
    auto frames4 = solver4.solve(ic4, kTFinal, kDt, kSaveEvery);
    ASSERT_FALSE(frames4.empty());
    const DView2& final4 = frames4.back();
    ASSERT_EQ(final4.extent(0), final6.extent(0));

    // (c) the 4 mean-flow columns must be unaffected by the extra passive columns riding
    // alongside them -- the coupled Euler physics never reads indices >= 4 (confirmed by
    // inspection of get_fluxes_and_primitive/rusanov_flux), so this must hold to tight
    // tolerance, not just qualitatively.
    for (int e = 0; e < n_elem6; ++e) {
        for (int i = 0; i < kNBasis; ++i) {
            for (int v = 0; v < 4; ++v) {
                EXPECT_NEAR(final6(e, i * kNVars6 + v), final4(e, i * 4 + v), 1e-11)
                    << "element " << e << " basis mode " << i << " var " << v;
            }
        }
    }

    // (b) the passive "k" column (mode-0 = cell average for order-1) matches the closed-form
    // advected-bump exact solution, and the untouched "omega" column stays exactly at its
    // background value -- both prove the generic passive-advection flux (F[k]=u*U[k]) is
    // genuinely exercised end-to-end for indices the coupled Euler physics never touches.
    double max_k_error = 0.0;
    double max_omega_error = 0.0;
    for (int e = 0; e < n_elem6; ++e) {
        DView2 vertices = mesh6->get_element_vertices(e);
        int n_verts = static_cast<int>(vertices.extent(0));
        double x_c = 0.0;
        for (int i = 0; i < n_verts; ++i) {
            x_c += vertices(i, 0);
        }
        x_c /= n_verts;

        double k_num = final6(e, 4);
        double k_exact = exact_k(x_c, kTFinal);
        max_k_error = std::max(max_k_error, std::abs(k_num - k_exact));

        double omega_num = final6(e, 5);
        max_omega_error = std::max(max_omega_error, std::abs(omega_num - kOmegaBackground));
    }
    EXPECT_LT(max_k_error, 0.01);
    EXPECT_LT(max_omega_error, 1e-10);
}
