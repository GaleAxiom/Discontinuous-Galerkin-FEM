#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/kokkos_math.hpp>

#include <stdexcept>

#include <gtest/gtest.h>

using namespace dgfem;

// ---------------------------------------------------------------------------
// BoundaryCondition (scalar): construction, evaluate(), getters
// ---------------------------------------------------------------------------

TEST(BoundaryConditionTest, DirichletConstantValue) {
    BoundaryCondition bc(BCType::DIRICHLET, 3.5);

    EXPECT_EQ(bc.get_type(), BCType::DIRICHLET);
    EXPECT_DOUBLE_EQ(bc.get_value(), 3.5);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{0.0, 0.0}), 3.5);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{1.0, -2.0}), 3.5);
}

TEST(BoundaryConditionTest, DirichletFunctionValue) {
    auto func = [](const Vec2& x) { return x[0] + 2.0 * x[1]; };
    BoundaryCondition bc(BCType::DIRICHLET, func);

    EXPECT_EQ(bc.get_type(), BCType::DIRICHLET);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{1.0, 2.0}), 5.0);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{0.0, 0.0}), 0.0);
}

TEST(BoundaryConditionTest, NeumannConstantValue) {
    BoundaryCondition bc(BCType::NEUMANN, -1.25);

    EXPECT_EQ(bc.get_type(), BCType::NEUMANN);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{0.5, 0.5}), -1.25);
}

TEST(BoundaryConditionTest, NeumannFunctionValue) {
    auto func = [](const Vec2& x) { return std::sin(x[0]); };
    BoundaryCondition bc(BCType::NEUMANN, func);

    EXPECT_EQ(bc.get_type(), BCType::NEUMANN);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{0.0, 1.0}), 0.0);
}

TEST(BoundaryConditionTest, RobinConstantValueWithAlpha) {
    BoundaryCondition bc(BCType::ROBIN, 2.0, 0.5);

    EXPECT_EQ(bc.get_type(), BCType::ROBIN);
    EXPECT_DOUBLE_EQ(bc.get_value(), 2.0);
    EXPECT_DOUBLE_EQ(bc.get_robin_alpha(), 0.5);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{0.0, 0.0}), 2.0);
}

TEST(BoundaryConditionTest, RobinFunctionValueWithAlpha) {
    auto func = [](const Vec2& x) { return x[0] * x[1]; };
    BoundaryCondition bc(BCType::ROBIN, func, 1.5);

    EXPECT_EQ(bc.get_type(), BCType::ROBIN);
    EXPECT_DOUBLE_EQ(bc.get_robin_alpha(), 1.5);
    EXPECT_DOUBLE_EQ(bc.evaluate(Vec2{2.0, 3.0}), 6.0);
}

TEST(BoundaryConditionTest, NonRobinTypeWithAlphaThrowsConstantOverload) {
    EXPECT_THROW(BoundaryCondition(BCType::DIRICHLET, 1.0, 0.5), std::invalid_argument);
    EXPECT_THROW(BoundaryCondition(BCType::NEUMANN, 1.0, 0.5), std::invalid_argument);
}

TEST(BoundaryConditionTest, NonRobinTypeWithAlphaThrowsFunctionOverload) {
    auto func = [](const Vec2& x) { return x[0]; };
    EXPECT_THROW(BoundaryCondition(BCType::DIRICHLET, func, 0.5), std::invalid_argument);
    EXPECT_THROW(BoundaryCondition(BCType::NEUMANN, func, 0.5), std::invalid_argument);
}

TEST(BoundaryConditionTest, NonRobinConstructorsDefaultAlphaToZero) {
    BoundaryCondition dirichlet(BCType::DIRICHLET, 1.0);
    BoundaryCondition neumann(BCType::NEUMANN, 1.0);

    EXPECT_DOUBLE_EQ(dirichlet.get_robin_alpha(), 0.0);
    EXPECT_DOUBLE_EQ(neumann.get_robin_alpha(), 0.0);
}

// ---------------------------------------------------------------------------
// Factory functions
// ---------------------------------------------------------------------------

TEST(BoundaryConditionFactoryTest, MakeDirichletBcConstant) {
    auto bc = make_dirichlet_bc(4.0);
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::DIRICHLET);
    EXPECT_DOUBLE_EQ(bc->evaluate(Vec2{0.0, 0.0}), 4.0);
}

TEST(BoundaryConditionFactoryTest, MakeDirichletBcFunction) {
    auto bc = make_dirichlet_bc([](const Vec2& x) { return x[1]; });
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::DIRICHLET);
    EXPECT_DOUBLE_EQ(bc->evaluate(Vec2{0.0, 7.0}), 7.0);
}

TEST(BoundaryConditionFactoryTest, MakeNeumannBcConstant) {
    auto bc = make_neumann_bc(-2.0);
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::NEUMANN);
    EXPECT_DOUBLE_EQ(bc->evaluate(Vec2{0.0, 0.0}), -2.0);
}

TEST(BoundaryConditionFactoryTest, MakeNeumannBcFunction) {
    auto bc = make_neumann_bc([](const Vec2& x) { return x[0]; });
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::NEUMANN);
    EXPECT_DOUBLE_EQ(bc->evaluate(Vec2{3.0, 0.0}), 3.0);
}

TEST(BoundaryConditionFactoryTest, MakeRobinBcConstant) {
    auto bc = make_robin_bc(1.0, 0.25);
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::ROBIN);
    EXPECT_DOUBLE_EQ(bc->get_robin_alpha(), 0.25);
    EXPECT_DOUBLE_EQ(bc->evaluate(Vec2{0.0, 0.0}), 1.0);
}

TEST(BoundaryConditionFactoryTest, MakeRobinBcFunction) {
    auto bc = make_robin_bc([](const Vec2& x) { return x[0] + x[1]; }, 0.75);
    ASSERT_NE(bc, nullptr);
    EXPECT_EQ(bc->get_type(), BCType::ROBIN);
    EXPECT_DOUBLE_EQ(bc->get_robin_alpha(), 0.75);
    EXPECT_DOUBLE_EQ(bc->evaluate(Vec2{1.0, 2.0}), 3.0);
}

// ---------------------------------------------------------------------------
// BoundaryConditionEuler
// ---------------------------------------------------------------------------

TEST(BoundaryConditionEulerTest, FarFieldConstantValue) {
    Vec4 state{1.0, 0.2, 0.0, 2.5};
    BoundaryConditionEuler bc(BCTypeEuler::FAR_FIELD, state);

    EXPECT_EQ(bc.get_type(), BCTypeEuler::FAR_FIELD);
    DynVec result = bc.evaluate(Vec2{0.0, 0.0});
    EXPECT_DOUBLE_EQ(result[0], state[0]);
    EXPECT_DOUBLE_EQ(result[1], state[1]);
    EXPECT_DOUBLE_EQ(result[2], state[2]);
    EXPECT_DOUBLE_EQ(result[3], state[3]);
}

TEST(BoundaryConditionEulerTest, SlipWallConstantValue) {
    Vec4 state{1.2, 0.0, 0.0, 3.0};
    BoundaryConditionEuler bc(BCTypeEuler::SLIP_WALL, state);

    EXPECT_EQ(bc.get_type(), BCTypeEuler::SLIP_WALL);
    DynVec result = bc.evaluate(Vec2{1.0, 1.0});
    EXPECT_DOUBLE_EQ(result[0], state[0]);
    EXPECT_DOUBLE_EQ(result[3], state[3]);
}

TEST(BoundaryConditionEulerTest, NoSlipWallConstantValue) {
    Vec4 state{1.0, 0.0, 0.0, 2.0};
    BoundaryConditionEuler bc(BCTypeEuler::NO_SLIP_WALL, state);

    EXPECT_EQ(bc.get_type(), BCTypeEuler::NO_SLIP_WALL);
    DynVec result = bc.evaluate(Vec2{0.0, 0.0});
    EXPECT_DOUBLE_EQ(result[1], 0.0);
    EXPECT_DOUBLE_EQ(result[2], 0.0);
}

TEST(BoundaryConditionEulerTest, PeriodicConstantValue) {
    Vec4 state{1.0, 0.1, 0.1, 2.0};
    BoundaryConditionEuler bc(BCTypeEuler::PERIODIC, state);

    EXPECT_EQ(bc.get_type(), BCTypeEuler::PERIODIC);
    DynVec result = bc.evaluate(Vec2{0.0, 0.0});
    EXPECT_DOUBLE_EQ(result[0], state[0]);
}

TEST(BoundaryConditionEulerTest, FunctionValue) {
    auto func = [](const Vec2& x) -> Vec4 { return Vec4{1.0 + x[0], x[1], 0.0, 2.0}; };
    BoundaryConditionEuler bc(BCTypeEuler::FAR_FIELD, func);

    EXPECT_EQ(bc.get_type(), BCTypeEuler::FAR_FIELD);
    DynVec result = bc.evaluate(Vec2{0.5, 1.5});
    EXPECT_DOUBLE_EQ(result[0], 1.5);
    EXPECT_DOUBLE_EQ(result[1], 1.5);
    EXPECT_DOUBLE_EQ(result[2], 0.0);
    EXPECT_DOUBLE_EQ(result[3], 2.0);
}

// ---------------------------------------------------------------------------
// SUBSONIC_INFLOW_TOTAL: prescribed p0, T0, direction; outgoing Riemann invariant extrapolated
// ---------------------------------------------------------------------------

namespace {
constexpr double kGammaInflow = 1.4;

struct TotalState {
    double p0;
    double T0;
};

// Totals of a primitive state {rho, u, v, p} with p = rho R T.
TotalState totals_of(const Vec4& w, double R) {
    const double T = w[3] / (w[0] * R);
    const double cp = kGammaInflow * R / (kGammaInflow - 1.0);
    const double T0 = T + 0.5 * (w[1] * w[1] + w[2] * w[2]) / cp;
    return {w[3] * std::pow(T0 / T, kGammaInflow / (kGammaInflow - 1.0)), T0};
}

// TMR bump free stream in the sa_bump units: rho = 1, a = 1, R = 1, M = 0.2 along +x.
Vec4 tmr_freestream() {
    return Vec4{1.0, 0.2, 0.0, 1.0 / kGammaInflow};
}

SubsonicInflowTotalData tmr_inflow_data() {
    const Vec4 w = tmr_freestream();
    const TotalState t = totals_of(w, 1.0);
    SubsonicInflowTotalData data;
    data.total_pressure = t.p0;
    data.total_temperature = t.T0;
    data.gas_constant = 1.0;
    data.direction = Vec2{1.0, 0.0};
    return data;
}
}  // namespace

TEST(SubsonicInflowTotalTest, TmrRatios) {
    const Vec4 w = tmr_freestream();
    const SubsonicInflowTotalData data = tmr_inflow_data();
    EXPECT_NEAR(data.total_pressure / w[3], 1.02828, 5e-6);
    EXPECT_NEAR(data.total_temperature / (w[3] / w[0]), 1.008, 1e-12);
}

TEST(SubsonicInflowTotalTest, FreestreamInteriorGivesNoJump) {
    const auto bc = make_subsonic_inflow_total_bc(tmr_inflow_data());
    EXPECT_EQ(bc->get_type(), BCTypeEuler::SUBSONIC_INFLOW_TOTAL);
    const SubsonicInflowTotalData& data = bc->get_subsonic_inflow_total();
    const Vec4 interior = tmr_freestream();
    const Vec4 boundary =
        subsonic_inflow_total_primitive(interior, Vec2{-1.0, 0.0}, data, kGammaInflow);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(boundary[v], interior[v], 1e-12) << "component " << v;
    }
    const TotalState t = totals_of(boundary, data.gas_constant);
    EXPECT_NEAR(t.p0, data.total_pressure, 1e-12 * data.total_pressure);
    EXPECT_NEAR(t.T0, data.total_temperature, 1e-12 * data.total_temperature);
}

TEST(SubsonicInflowTotalTest, ObliqueFreestreamGivesNoJump) {
    // Free stream along an oblique direction on a face with normal (-1, 0).
    const double angle = 0.3;
    const double q = 0.35;
    const Vec4 interior{1.2, q * std::cos(angle), q * std::sin(angle), 0.8};
    const double R = 0.7;
    const TotalState t = totals_of(interior, R);
    SubsonicInflowTotalData data;
    data.total_pressure = t.p0;
    data.total_temperature = t.T0;
    data.gas_constant = R;
    data.direction = Vec2{2.0 * std::cos(angle), 2.0 * std::sin(angle)};  // normalised by the BC
    const auto bc = make_subsonic_inflow_total_bc(data);
    const Vec4 boundary = subsonic_inflow_total_primitive(
        interior, Vec2{-1.0, 0.0}, bc->get_subsonic_inflow_total(), kGammaInflow);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(boundary[v], interior[v], 1e-12) << "component " << v;
    }
}

TEST(SubsonicInflowTotalTest, PerturbedInteriorKeepsExactTotalsAndInvariant) {
    const SubsonicInflowTotalData data = tmr_inflow_data();
    const Vec2 normal{-1.0, 0.0};
    const Vec4 interior{1.03, 0.17, 0.02, 1.0 / kGammaInflow * 0.97};
    const Vec4 boundary = subsonic_inflow_total_primitive(interior, normal, data, kGammaInflow);

    const TotalState t = totals_of(boundary, data.gas_constant);
    EXPECT_NEAR(t.p0, data.total_pressure, 1e-12 * data.total_pressure);
    EXPECT_NEAR(t.T0, data.total_temperature, 1e-12 * data.total_temperature);

    // Velocity along the prescribed direction (+x).
    EXPECT_GT(boundary[1], 0.0);
    EXPECT_NEAR(boundary[2], 0.0, 1e-15);

    // Outgoing invariant u.n + 2c/(gamma-1) carried over from the interior.
    const double a = 2.0 / (kGammaInflow - 1.0);
    auto invariant = [&](const Vec4& w) {
        return w[1] * normal[0] + w[2] * normal[1] + a * std::sqrt(kGammaInflow * w[3] / w[0]);
    };
    EXPECT_NEAR(invariant(boundary), invariant(interior), 1e-12);

    // The perturbation actually moved the state.
    EXPECT_GT(std::abs(boundary[1] - tmr_freestream()[1]), 1e-4);
}

TEST(SubsonicInflowTotalTest, RejectsInvalidConstruction) {
    EXPECT_THROW(
        BoundaryConditionEuler(BCTypeEuler::SUBSONIC_INFLOW_TOTAL, DynVec{1.0, 1.0, 1.0, 0.0}),
        std::invalid_argument);
    SubsonicInflowTotalData bad = tmr_inflow_data();
    bad.direction = Vec2{0.0, 0.0};
    EXPECT_THROW(make_subsonic_inflow_total_bc(bad), std::invalid_argument);
    BoundaryConditionEuler far(BCTypeEuler::FAR_FIELD, DynVec{1.0, 0.2, 0.0, 0.7});
    EXPECT_THROW((void)far.get_subsonic_inflow_total(), std::logic_error);
}

TEST(SubsonicInflowTotalTest, FreestreamTotalInflowDataMatchesTmrAndPreservesFreestream) {
    // Flat-plate / bump free stream in the driver units: rho = 1, p = 1/gamma, M = 0.2, R = 1.
    const double mach = 0.2;
    const Vec4 w = tmr_freestream();
    const SubsonicInflowTotalData data =
        freestream_total_inflow_data(w[0], w[3], mach, kGammaInflow);
    // TMR flat-plate BC figure: Pt/Pref = 1.02828, Tt/Tref = 1.008.
    EXPECT_NEAR(data.total_pressure / w[3], 1.02828, 5e-6);
    EXPECT_NEAR(data.total_temperature / (w[3] / w[0]), 1.008, 1e-14);
    EXPECT_EQ(data.gas_constant, 1.0);
    EXPECT_EQ(data.direction[0], 1.0);
    EXPECT_EQ(data.direction[1], 0.0);
    // Same totals as the direct computation from the free-stream state.
    const SubsonicInflowTotalData reference = tmr_inflow_data();
    EXPECT_NEAR(data.total_pressure, reference.total_pressure, 1e-14 * reference.total_pressure);
    EXPECT_NEAR(data.total_temperature, reference.total_temperature,
                1e-14 * reference.total_temperature);
    // The ghost of the free-stream interior on the Left face (outward normal -x) is the free
    // stream.
    const auto bc = make_subsonic_inflow_total_bc(data);
    const Vec4 boundary = subsonic_inflow_total_primitive(
        w, Vec2{-1.0, 0.0}, bc->get_subsonic_inflow_total(), kGammaInflow);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(boundary[v], w[v], 1e-12) << "component " << v;
    }
}

TEST(SubsonicInflowTotalTest, FreestreamTotalInflowDataGeneralGasConstant) {
    const double rho = 1.3, p = 0.9, R = 0.6, gamma = 1.3, mach = 0.45;
    const SubsonicInflowTotalData data =
        freestream_total_inflow_data(rho, p, mach, gamma, R, Vec2{0.0, 1.0});
    const double f = 1.0 + 0.5 * (gamma - 1.0) * mach * mach;
    EXPECT_NEAR(data.total_pressure, p * std::pow(f, gamma / (gamma - 1.0)), 1e-14);
    EXPECT_NEAR(data.total_temperature, p / (rho * R) * f, 1e-14);
    EXPECT_EQ(data.gas_constant, R);
    EXPECT_EQ(data.direction[1], 1.0);
    EXPECT_THROW((void)freestream_total_inflow_data(0.0, p, mach, gamma), std::invalid_argument);
    EXPECT_THROW((void)freestream_total_inflow_data(rho, p, mach, 1.0), std::invalid_argument);
    EXPECT_THROW((void)freestream_total_inflow_data(rho, p, -0.1, gamma), std::invalid_argument);
}
