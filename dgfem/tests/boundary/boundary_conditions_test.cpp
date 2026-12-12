#include <cmath>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/kokkos_math.hpp>

#include <stdexcept>
#include <vector>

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

TEST(SubsonicInflowTotalTest, ChokedInflowClampsAtSonicMachOne) {
    // Drive the outgoing invariant R+ = u_i.n + 2 c_i/(gamma-1) well below its sonic value so the
    // quadratic root falls below c* = c0 sqrt(2/(gamma+1)) and must clamp to M_b = 1.
    const SubsonicInflowTotalData data = tmr_inflow_data();
    const Vec2 normal{-1.0, 0.0};
    const double c0 = std::sqrt(kGammaInflow * data.gas_constant * data.total_temperature);
    const double c_star = c0 * std::sqrt(2.0 / (kGammaInflow + 1.0));

    // High inflow speed + low interior pressure -> low R+ -> choked boundary state.
    const Vec4 interior{1.0, 2.5, 0.0, 0.05};
    const Vec4 boundary = subsonic_inflow_total_primitive(interior, normal, data, kGammaInflow);

    const double c_b = std::sqrt(kGammaInflow * boundary[3] / boundary[0]);
    const double q_b = std::hypot(boundary[1], boundary[2]);
    EXPECT_NEAR(c_b, c_star, 1e-13 * c_star);
    EXPECT_NEAR(q_b / c_b, 1.0, 1e-13);

    const TotalState t = totals_of(boundary, data.gas_constant);
    EXPECT_NEAR(t.p0, data.total_pressure, 1e-12 * data.total_pressure);
    EXPECT_NEAR(t.T0, data.total_temperature, 1e-12 * data.total_temperature);
}

TEST(SubsonicInflowTotalTest, SuperStagnationInvariantClampsToStagnation) {
    // When R+ = u_i.n + a c_i >= a c0 (exceeding the maximum attainable subsonic inflow
    // invariant), the squared quadratic would yield an extraneous reversed-flow root; the
    // physical boundary state must clamp to stagnation (q = 0, M_b = 0, T_b = T0, p_b = p0).
    const SubsonicInflowTotalData data = tmr_inflow_data();
    const Vec2 normal{-1.0, 0.0};
    const double c0 = std::sqrt(kGammaInflow * data.gas_constant * data.total_temperature);
    // Construct an interior state with R+ = 5.4 > a * c0 = 5.01996.
    const double c_i = 1.1;  // a * c_i = 5.5, u_i.n = -0.1 -> R+ = 5.4
    const Vec4 interior{1.0, 0.1, 0.0, c_i * c_i / kGammaInflow};
    const Vec4 boundary = subsonic_inflow_total_primitive(interior, normal, data, kGammaInflow);

    EXPECT_NEAR(boundary[1], 0.0, 1e-14);
    EXPECT_NEAR(boundary[2], 0.0, 1e-14);
    EXPECT_NEAR(boundary[3], data.total_pressure, 1e-12 * data.total_pressure);
    EXPECT_NEAR(std::sqrt(kGammaInflow * boundary[3] / boundary[0]), c0, 1e-12 * c0);
}

// ---------------------------------------------------------------------------
// FAR_FIELD_RIEMANN: characteristic far field via the normal Riemann invariants
// ---------------------------------------------------------------------------

namespace {
constexpr double kGammaRiemann = 1.4;

double sound_speed(const Vec4& w) {
    return std::sqrt(kGammaRiemann * w[3] / w[0]);
}
double normal_velocity(const Vec4& w, const Vec2& n) {
    return w[1] * n[0] + w[2] * n[1];
}
double tangential_velocity(const Vec4& w, const Vec2& n) {
    return -w[1] * n[1] + w[2] * n[0];
}
double entropy(const Vec4& w) {
    return w[3] / std::pow(w[0], kGammaRiemann);
}
double r_plus(const Vec4& w, const Vec2& n) {
    return normal_velocity(w, n) + 2.0 * sound_speed(w) / (kGammaRiemann - 1.0);
}
double r_minus(const Vec4& w, const Vec2& n) {
    return normal_velocity(w, n) - 2.0 * sound_speed(w) / (kGammaRiemann - 1.0);
}

// Unit normals: tangential (flat-plate Top), inflow/outflow faces, oblique.
std::vector<Vec2> riemann_test_normals() {
    return {Vec2{0.0, 1.0},  Vec2{0.0, -1.0},  Vec2{-1.0, 0.0}, Vec2{1.0, 0.0},  Vec2{0.6, 0.8},
            Vec2{-0.6, 0.8}, Vec2{-0.8, -0.6}, Vec2{0.8, -0.6}, Vec2{0.28, 0.96}};
}
}  // namespace

TEST(FarFieldRiemannTest, ConstructsAsPrimitiveFarField) {
    const DynVec state{1.0, 0.2, 0.0, 1.0 / kGammaRiemann};
    BoundaryConditionEuler bc(BCTypeEuler::FAR_FIELD_RIEMANN, state);
    EXPECT_EQ(bc.get_type(), BCTypeEuler::FAR_FIELD_RIEMANN);
    const DynVec value = bc.evaluate(Vec2{0.0, 1.0});
    for (int v = 0; v < 4; ++v) {
        EXPECT_EQ(value[v], state[v]);
    }
}

TEST(FarFieldRiemannTest, FreestreamInteriorGivesFreestream) {
    // (a) interior = free stream -> boundary state = free stream for every normal (inflow,
    // outflow and tangential faces), in flat-plate (M = 0.2, rho = 1, c = 1) and dimensional units.
    const std::vector<Vec4> freestreams = {Vec4{1.0, 0.2, 0.0, 1.0 / kGammaRiemann},
                                           Vec4{1.225, 50.0, -12.0, 101325.0},
                                           Vec4{0.8, -0.3, 0.45, 0.6}};
    for (const Vec4& w_inf : freestreams) {
        for (const Vec2& n : riemann_test_normals()) {
            const Vec4 b = far_field_riemann_primitive(w_inf, n, w_inf, kGammaRiemann);
            const double speed_scale = std::hypot(w_inf[1], w_inf[2]) + sound_speed(w_inf);
            EXPECT_NEAR(b[0], w_inf[0], 1e-14 * w_inf[0]) << "n=(" << n[0] << "," << n[1] << ")";
            EXPECT_NEAR(b[1], w_inf[1], 1e-14 * speed_scale);
            EXPECT_NEAR(b[2], w_inf[2], 1e-14 * speed_scale);
            EXPECT_NEAR(b[3], w_inf[3], 1e-14 * w_inf[3]);
        }
    }
}

TEST(FarFieldRiemannTest, PerturbedInteriorPreservesInvariants) {
    // (b) the outgoing invariant comes from the interior, the incoming one from the free stream;
    // entropy and tangential velocity from the upwind side (free stream at inflow faces).
    const Vec4 w_inf{1.0, 0.2, 0.0, 1.0 / kGammaRiemann};
    const std::vector<Vec4> interiors = {Vec4{1.03, 0.17, 0.02, 0.74},
                                         Vec4{0.97, 0.23, -0.03, 0.69},
                                         Vec4{1.0, 0.2, 0.06, 1.0 / kGammaRiemann}};
    int n_inflow = 0;
    int n_outflow = 0;
    for (const Vec4& w_i : interiors) {
        for (const Vec2& n : riemann_test_normals()) {
            const Vec4 b = far_field_riemann_primitive(w_i, n, w_inf, kGammaRiemann);
            ASSERT_LT(std::abs(normal_velocity(w_i, n)), sound_speed(w_i));  // subsonic
            EXPECT_NEAR(r_plus(b, n), r_plus(w_i, n), 1e-13);
            EXPECT_NEAR(r_minus(b, n), r_minus(w_inf, n), 1e-13);
            const double un_b = normal_velocity(b, n);
            const Vec4& upwind = (un_b < 0.0) ? w_inf : w_i;
            (un_b < 0.0 ? n_inflow : n_outflow)++;
            EXPECT_NEAR(entropy(b), entropy(upwind), 1e-13 * entropy(upwind));
            EXPECT_NEAR(tangential_velocity(b, n), tangential_velocity(upwind, n), 1e-14);
            EXPECT_NEAR(b[3], b[0] * std::pow(sound_speed(b), 2) / kGammaRiemann, 1e-14);
        }
    }
    EXPECT_GT(n_inflow, 0);
    EXPECT_GT(n_outflow, 0);
}

TEST(FarFieldRiemannTest, SupersonicLimits) {
    // (c) |u_n,i| >= c_i: full free stream at a supersonic inflow face, full interior at a
    // supersonic outflow face.
    const Vec4 w_inf{1.0, 2.0, 0.1, 1.0 / kGammaRiemann};  // M ~ 2
    const Vec4 w_i{0.9, 1.8, -0.2, 0.6};                   // c_i ~ 0.97
    const Vec2 inflow_face{-1.0, 0.0};
    const Vec2 outflow_face{1.0, 0.0};
    const Vec4 b_in = far_field_riemann_primitive(w_i, inflow_face, w_inf, kGammaRiemann);
    const Vec4 b_out = far_field_riemann_primitive(w_i, outflow_face, w_inf, kGammaRiemann);
    for (int v = 0; v < 4; ++v) {
        EXPECT_EQ(b_in[v], w_inf[v]) << "component " << v;
        EXPECT_EQ(b_out[v], w_i[v]) << "component " << v;
    }
    // Exactly sonic normal velocity (u_n = -c) counts as supersonic inflow.
    const double c = sound_speed(w_inf);
    const Vec4 sonic{1.0, c, 0.0, 1.0 / kGammaRiemann};
    const Vec4 b_sonic = far_field_riemann_primitive(sonic, Vec2{-1.0, 0.0}, w_inf, kGammaRiemann);
    for (int v = 0; v < 4; ++v) {
        EXPECT_EQ(b_sonic[v], w_inf[v]);
    }
    // Just below sonic the subsonic formulas apply and stay continuous with the limit.
    const Vec4 near_sonic{1.0, 0.999 * c, 0.0, 1.0 / kGammaRiemann};
    const Vec4 w_inf_sonic{1.0, c, 0.0, 1.0 / kGammaRiemann};
    const Vec4 b_near =
        far_field_riemann_primitive(near_sonic, Vec2{-1.0, 0.0}, w_inf_sonic, kGammaRiemann);
    for (int v = 0; v < 4; ++v) {
        EXPECT_NEAR(b_near[v], w_inf_sonic[v], 2e-3) << "component " << v;
    }
}
