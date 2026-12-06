#include <cmath>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/turbulence/sst_admissibility.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/utils/mesh_creation.hpp>

#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gmsh.h>
#include <gtest/gtest.h>

using namespace dgfem;

namespace {

// W4: the default omega variable is the log path; these tests (except the log-path one) check
// the retained rho*omega semantics (omega floor and margin), so they pin RHO_OMEGA.
SSTAdmissibilityOptions rho_omega_options() {
    SSTAdmissibilityOptions options;
    options.omega_variable = SSTOmegaVariable::RHO_OMEGA;
    return options;
}

std::shared_ptr<DGMesh> make_mesh(int order = 1) {
    try {
        gmsh::clear();
        gmsh::finalize();
    } catch (...) {}
    gmsh::initialize();
    auto mesh = MeshCreator::create_rectangular_mesh(1.0, false, 0.0, 1.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", order));
    return mesh;
}

std::vector<DView2> constant_state(const std::shared_ptr<DGMesh>& mesh, double density_k = 0.04,
                                   double density_omega = 2.0) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    DView2 coefficients("sst_admissibility_state", n_basis, SSTStateLayout::N_VARIABLES);
    coefficients(0, SSTStateLayout::DENSITY) = 1.0;
    coefficients(0, SSTStateLayout::MOMENTUM_X) = 0.0;
    coefficients(0, SSTStateLayout::MOMENTUM_Y) = 0.0;
    coefficients(0, SSTStateLayout::MEAN_TOTAL_ENERGY) = 3.0;
    coefficients(0, SSTStateLayout::DENSITY_K) = density_k;
    coefficients(0, SSTStateLayout::DENSITY_OMEGA) = density_omega;
    return {coefficients};
}

}  // namespace

TEST(SSTAdmissibilityTest, InspectsAllQuadraturePointsAndReportsMinima) {
    auto mesh = make_mesh(2);
    const auto state = constant_state(mesh);
    const auto report = SSTAdmissibility::inspect(state, mesh->get_dg_space(), rho_omega_options());

    EXPECT_TRUE(report.admissible);
    EXPECT_EQ(report.first_invalid_element, -1);
    EXPECT_EQ(report.first_invalid_quadrature_point, -1);
    EXPECT_NEAR(report.min_density, 1.0, 1e-14);
    EXPECT_NEAR(report.min_pressure, 1.2, 1e-14);
    EXPECT_NEAR(report.min_turbulent_kinetic_energy, 0.04, 1e-14);
    EXPECT_NEAR(report.min_specific_dissipation_rate, 2.0, 1e-14);
}

TEST(SSTAdmissibilityTest, DetectsInvalidReconstructedQuadratureState) {
    auto mesh = make_mesh(2);
    auto state = constant_state(mesh);
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    ASSERT_GT(n_basis, 1);

    // The modal coefficients themselves contain no negative rho*omega entry at coefficient 0, but
    // the higher mode creates a negative reconstructed value at at least one volume quadrature
    // point. (D7: a negative k is no longer inadmissible, so omega carries this check.)
    state[0](1, SSTStateLayout::DENSITY_OMEGA) = -5.0;
    const auto report = inspect(state, mesh->get_dg_space(), rho_omega_options());

    EXPECT_FALSE(report.admissible);
    EXPECT_EQ(report.first_invalid_element, 0);
    EXPECT_GE(report.first_invalid_quadrature_point, 0);
    EXPECT_EQ(report.first_failure, SSTAdmissibilityFailure::SPECIFIC_DISSIPATION_RATE);
    EXPECT_LT(report.min_specific_dissipation_rate, 0.0);
}

TEST(SSTAdmissibilityTest, RejectsNonFiniteStateInReleaseSafePath) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    state[0](0, SSTStateLayout::DENSITY_OMEGA) = std::numeric_limits<double>::quiet_NaN();

    const auto report = SSTAdmissibility::inspect(state, mesh->get_dg_space(), rho_omega_options());
    EXPECT_FALSE(report.admissible);
    EXPECT_EQ(report.first_failure, SSTAdmissibilityFailure::NONFINITE_STATE);
}

TEST(SSTAdmissibilityTest, ComputesAConservativeStepFraction) {
    auto mesh = make_mesh();
    auto state = constant_state(mesh);
    auto delta = constant_state(mesh, 0.04, 2.0);
    delta[0](0, SSTStateLayout::DENSITY_OMEGA) = -4.0;

    const double alpha = SSTAdmissibility::max_admissible_step(state, delta, mesh->get_dg_space(),
                                                               rho_omega_options());
    EXPECT_GT(alpha, 0.0);
    EXPECT_LT(alpha, 1.0);

    auto trial = constant_state(mesh);
    for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
        trial[0](0, variable) += alpha * delta[0](0, variable);
    }
    const auto report = SSTAdmissibility::inspect(trial, mesh->get_dg_space(), rho_omega_options());
    EXPECT_TRUE(report.admissible);
    EXPECT_GE(report.min_specific_dissipation_rate, 0.5 * 2.0 * (1.0 - 1.0e-12));
}

TEST(SSTAdmissibilityTest, ValidatesOptionsAndCoefficientDimensions) {
    auto mesh = make_mesh();
    const auto state = constant_state(mesh);

    SSTAdmissibilityOptions invalid_options;
    invalid_options.gamma = 1.0;
    EXPECT_THROW(SSTAdmissibility::inspect(state, mesh->get_dg_space(), invalid_options),
                 std::invalid_argument);

    DView2 wrong_shape("wrong_shape", 1, SSTStateLayout::N_VARIABLES - 1);
    EXPECT_THROW(SSTAdmissibility::inspect({wrong_shape}, mesh->get_dg_space()),
                 std::invalid_argument);
    EXPECT_THROW(SSTAdmissibility::inspect({}, mesh->get_dg_space()), std::invalid_argument);
}

namespace {

// Minimum of basis mode `mode` over the volume quadrature points and over every face trace.
std::pair<double, double> volume_and_face_minimum(const std::shared_ptr<DGSpace>& space, int mode) {
    double volume_min = std::numeric_limits<double>::infinity();
    const DView2& phi = space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(phi.extent(0)); ++q) {
        volume_min = std::min(volume_min, phi(q, mode));
    }
    double face_min = std::numeric_limits<double>::infinity();
    for (const DView2& phi_face : space->get_face_basis_values()) {
        for (int q = 0; q < static_cast<int>(phi_face.extent(0)); ++q) {
            face_min = std::min(face_min, phi_face(q, mode));
        }
    }
    return {volume_min, face_min};
}

}  // namespace

// K4: the coupled residual evaluates omega at face quadrature traces and throws on a
// non-positive trace (D7: k only has to be finite, so omega carries the check), so admissibility
// must include those traces. The linear mode below is positive at every volume quadrature point but
// negative at the face x = -1.
TEST(SSTAdmissibilityTest, RejectsStateThatIsAdmissibleInVolumeButNegativeAtAFaceTrace) {
    auto mesh = make_mesh(1);
    const auto space = mesh->get_dg_space();
    constexpr int kLinearMode = 1;
    const auto [volume_min, face_min] = volume_and_face_minimum(space, kLinearMode);
    ASSERT_LT(face_min, volume_min);
    ASSERT_LT(volume_min, 0.0);

    const double mean_omega = 2.0;
    const double slope = 2.0 * mean_omega / (std::abs(volume_min) + std::abs(face_min));
    auto state = constant_state(mesh, 0.04, mean_omega);
    state[0](kLinearMode, SSTStateLayout::DENSITY_OMEGA) = slope;
    ASSERT_GT(mean_omega + slope * volume_min, 0.0);
    ASSERT_LT(mean_omega + slope * face_min, 0.0);

    const auto report = SSTAdmissibility::inspect(state, space, rho_omega_options());
    EXPECT_FALSE(report.admissible);
    EXPECT_EQ(report.first_failure, SSTAdmissibilityFailure::SPECIFIC_DISSIPATION_RATE);
    // K4TMP EXPECT_GE(report.first_invalid_face, 0);
    EXPECT_LT(report.min_specific_dissipation_rate, 0.0);

    // Limiter: from an admissible constant state, the full step to that state must be cut back.
    const auto base = constant_state(mesh, 0.04, mean_omega);
    auto delta = constant_state(mesh, 0.0, 0.0);
    for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
        delta[0](0, v) = 0.0;
    }
    delta[0](kLinearMode, SSTStateLayout::DENSITY_OMEGA) = slope;
    const double alpha =
        SSTAdmissibility::max_admissible_step(base, delta, space, rho_omega_options());
    EXPECT_LT(alpha, 1.0);
    EXPECT_GT(alpha, 0.0);
    auto limited = constant_state(mesh, 0.04, mean_omega);
    limited[0](kLinearMode, SSTStateLayout::DENSITY_OMEGA) = alpha * slope;
    EXPECT_TRUE(SSTAdmissibility::inspect(limited, space, rho_omega_options()).admissible);
}

// D7 (Bassi): a slightly negative k (volume point and face trace) is admissible, its minimum is
// still reported, and a step that drives k negative is not cut back on k. Only rho, p (and omega
// on the rho*omega path) keep their floors and fraction-to-boundary margins (spec L7).
TEST(SSTAdmissibilityTest, D7AcceptsNegativeKAndDoesNotLimitTheStepOnK) {
    auto mesh = make_mesh(2);
    const auto space = mesh->get_dg_space();
    const auto negative = constant_state(mesh, -1.0e-6, 2.0);
    const auto report = SSTAdmissibility::inspect(negative, space, rho_omega_options());
    EXPECT_TRUE(report.admissible);
    EXPECT_EQ(report.first_failure, SSTAdmissibilityFailure::NONE);
    EXPECT_NEAR(report.min_turbulent_kinetic_energy, -1.0e-6, 1e-18);

    const auto base = constant_state(mesh, 0.04, 2.0);
    auto delta = constant_state(mesh, 0.0, 0.0);
    for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
        delta[0](0, v) = 0.0;
    }
    delta[0](0, SSTStateLayout::DENSITY_K) = -0.08;  // k: 0.04 -> -0.04
    EXPECT_DOUBLE_EQ(SSTAdmissibility::max_admissible_step(base, delta, space, rho_omega_options()),
                     1.0);
}

// W4 (spec L7): log path -- no omega floor or margin (a step that lowers log_omega by any amount
// is accepted), a non-finite or overflowing log_omega is LOG_OMEGA, minima report omega and
// log_omega.
TEST(SSTAdmissibilityTest, LogOmegaPathHasNoOmegaFloorAndRejectsOverflow) {
    auto mesh = make_mesh(2);
    const auto space = mesh->get_dg_space();
    SSTAdmissibilityOptions options;
    options.omega_variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    options.omega_ref = 1.0;
    const auto base = constant_state(mesh, 0.04, std::log(2.0));
    const auto report = SSTAdmissibility::inspect(base, space, options);
    EXPECT_TRUE(report.admissible);
    EXPECT_NEAR(report.min_specific_dissipation_rate, 2.0, 1e-13);
    EXPECT_NEAR(report.min_log_omega, std::log(2.0), 1e-14);

    auto delta = constant_state(mesh, 0.0, 0.0);
    for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
        delta[0](0, v) = 0.0;
    }
    delta[0](0, SSTStateLayout::DENSITY_LOG_OMEGA) = -30.0;  // omega: 2 -> 2e-13
    EXPECT_DOUBLE_EQ(SSTAdmissibility::max_admissible_step(base, delta, space, options), 1.0);

    const auto huge = constant_state(mesh, 0.04, 800.0);
    const auto rejected = SSTAdmissibility::inspect(huge, space, options);
    EXPECT_FALSE(rejected.admissible);
    EXPECT_EQ(rejected.first_failure, SSTAdmissibilityFailure::LOG_OMEGA);
}

TEST(SSTAdmissibilityTest, NewtonLogOmegaTrustRegionLimitsOneDecade) {
    auto mesh = make_mesh();
    const auto space = mesh->get_dg_space();
    SSTAdmissibilityOptions options;
    options.omega_variable = SSTOmegaVariable::RHO_LOG_OMEGA;
    options.omega_ref = 1.0;
    options.log_omega_step_limit = std::log(10.0);

    const auto base = constant_state(mesh, 0.04, std::log(2.0));
    auto delta = constant_state(mesh, 0.0, 0.0);
    for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
        delta[0](0, variable) = 0.0;
    }
    delta[0](0, SSTStateLayout::DENSITY_LOG_OMEGA) = 10.0;

    const double alpha = SSTAdmissibility::max_admissible_step(base, delta, space, options);
    EXPECT_GT(alpha, 0.2);
    EXPECT_LT(alpha, 0.25);

    auto limited = base;
    limited[0](0, SSTStateLayout::DENSITY_LOG_OMEGA) += alpha * 10.0;
    EXPECT_TRUE(SSTAdmissibility::inspect(limited, space, options).admissible);

    options.log_omega_step_limit = std::numeric_limits<double>::infinity();
    EXPECT_DOUBLE_EQ(SSTAdmissibility::max_admissible_step(base, delta, space, options), 1.0);
}

// W20: rho k positivity limiter (sst_coupled_solver.hpp).
namespace {
std::vector<double> rho_k_points(const DView2& c, const DGSpace& space) {
    std::vector<double> values;
    auto add = [&](const DView2& table) {
        for (int q = 0; q < static_cast<int>(table.extent(0)); ++q) {
            double v = 0.0;
            for (int b = 0; b < static_cast<int>(c.extent(0)); ++b) {
                v += table(q, b) * c(b, SSTStateLayout::DENSITY_K);
            }
            values.push_back(v);
        }
    };
    add(space.get_volume_basis_values());
    for (const DView2& table : space.get_face_basis_values()) {
        add(table);
    }
    return values;
}
double rho_k_mean(const DView2& c, const DView2& mass, const DGSpace& space) {
    double num = 0.0;
    for (int b = 0; b < static_cast<int>(c.extent(0)); ++b) {
        num += mass(0, b) * c(b, SSTStateLayout::DENSITY_K);
    }
    return num / (space.get_volume_basis_values()(0, 0) * mass(0, 0));
}
}  // namespace

TEST(SSTKPositivityLimiterTest, PreservesMeanAndLiftsQuadraturePointsToFloor) {
    auto mesh = make_mesh(2);
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> state;
    std::vector<DView2> mass;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        DView2 c = constant_state(mesh)[0];
        for (int b = 1; b < n_basis; ++b) {
            c(b, SSTStateLayout::DENSITY_K) = 0.5 * (b % 2 == 0 ? 1.0 : -1.0);  // negative dip
        }
        state.push_back(c);
        DView2 m("mass", n_basis, n_basis);
        for (int b = 0; b < n_basis; ++b) {
            m(b, b) = 0.25 * (1.0 + b);  // any SPD with m(0, b>0) = 0 for an orthogonal basis
        }
        mass.push_back(m);
    }
    std::vector<double> mean_before;
    double min_before = 1.0;
    for (size_t e = 0; e < state.size(); ++e) {
        mean_before.push_back(rho_k_mean(state[e], mass[e], *space));
        for (double v : rho_k_points(state[e], *space)) {
            min_before = std::min(min_before, v);
        }
    }
    ASSERT_LT(min_before, 0.0);
    SSTKPositivityOptions options;
    options.floor_fraction = 1.0e-3;
    const auto report = limit_turbulent_kinetic_energy_positivity(state, *space, mass, options);
    EXPECT_EQ(report.limited_elements, static_cast<int>(state.size()));
    EXPECT_EQ(report.reset_elements, 0);
    for (size_t e = 0; e < state.size(); ++e) {
        const double mean = rho_k_mean(state[e], mass[e], *space);
        EXPECT_NEAR(mean, mean_before[e], 1e-15);
        for (double v : rho_k_points(state[e], *space)) {
            EXPECT_GE(v, 1.0e-3 * mean * (1.0 - 1e-12));
        }
    }
    // Already positive: no-op, bit-identical.
    const std::vector<DView2> copy = [&] {
        std::vector<DView2> out;
        for (const DView2& c : state) {
            DView2 d("copy", c.extent(0), c.extent(1));
            Kokkos::deep_copy(d, c);
            out.push_back(d);
        }
        return out;
    }();
    options.floor_fraction = 1.0e-4;
    const auto again = limit_turbulent_kinetic_energy_positivity(state, *space, mass, options);
    EXPECT_EQ(again.limited_elements, 0);
    for (size_t e = 0; e < state.size(); ++e) {
        for (int b = 0; b < n_basis; ++b) {
            EXPECT_EQ(state[e](b, SSTStateLayout::DENSITY_K),
                      copy[e](b, SSTStateLayout::DENSITY_K));
        }
    }
}
