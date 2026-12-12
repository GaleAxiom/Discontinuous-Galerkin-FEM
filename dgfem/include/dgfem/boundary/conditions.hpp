/**
 * @file conditions.hpp
 * @brief Boundary conditions for DGFEM
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <optional>

#include <functional>
#include <memory>

namespace dgfem {

/**
 * @brief Boundary condition types
 */
enum class BCType {
    DIRICHLET,  ///< Dirichlet BC: u = g
    NEUMANN,    ///< Neumann BC: kappa*du/dn = g for scalar diffusion consumers
    ROBIN       ///< Robin BC: alpha*u + kappa*du/dn = g for scalar diffusion consumers
};

/**
 * @brief Boundary condition types for Euler equations
 */
enum class BCTypeEuler {
    FAR_FIELD,              ///< Far-field BC
    SLIP_WALL,              ///< Slip wall BC
    NO_SLIP_WALL,           ///< No-slip wall: prescribed wall velocity, rho/p extrapolated
    PERIODIC,               ///< Periodic BC
    OUTFLOW,                ///< Subsonic outflow: fixed static back-pressure, density and velocity
                            ///< extrapolated (zero-gradient) from the interior.
    SUBSONIC_INFLOW_TOTAL,  ///< Subsonic inflow: prescribed total pressure p0, total temperature
                            ///< T0 and flow direction; outgoing Riemann invariant extrapolated
                            ///< (see SubsonicInflowTotalData / subsonic_inflow_total_primitive).
    FAR_FIELD_RIEMANN       ///< Characteristic far field: data = free-stream primitive state;
                            ///< boundary state from the normal Riemann invariants
                            ///< (see far_field_riemann_primitive).
};

/**
 * @brief Data of a BCTypeEuler::SUBSONIC_INFLOW_TOTAL boundary (NASA TMR bump-in-channel inflow:
 * p0/p_inf = 1.02828, T0/T_inf = 1.008 at M = 0.2, flow along +x;
 * https://turbmodels.larc.nasa.gov/bump.html).
 */
struct SubsonicInflowTotalData {
    double total_pressure = 0.0;     ///< p0
    double total_temperature = 0.0;  ///< T0
    double gas_constant = 1.0;       ///< R in p = rho R T (same units as T0)
    Vec2 direction{1.0, 0.0};        ///< inflow direction (normalised on construction of the BC)
};

/**
 * @brief SUBSONIC_INFLOW_TOTAL data whose totals are the isentropic totals of a free stream.
 *
 * With f = 1 + (gamma-1)/2 M^2: p0 = p f^(gamma/(gamma-1)), T0 = p/(rho R) f. At M = 0.2,
 * gamma = 1.4 this gives the NASA TMR flat-plate / bump inflow p0/p_inf = 1.02828,
 * T0/T_inf = 1.008 (https://tmbwg.github.io/turbmodels/flatplate.html, BC figure). For the
 * free-stream interior state along `direction`, subsonic_inflow_total_primitive returns it exactly.
 */
[[nodiscard]] SubsonicInflowTotalData
freestream_total_inflow_data(double rho, double p, double mach, double gamma,
                             double gas_constant = 1.0, const Vec2& direction = Vec2{1.0, 0.0});

/**
 * @brief Primitive boundary state {rho, u, v, p} of a subsonic total-condition inflow.
 *
 * Characteristic formulation (Blazek, "Computational Fluid Dynamics: Principles and
 * Applications", 2nd/3rd ed., Sec. 8.7 (subsonic inflow); Carlson, NASA TM-2011-217181).
 * With the OUTWARD unit normal n, k = d.n (< 0 at an inflow), a = 2/(gamma-1),
 * c0^2 = gamma R T0:
 *   1. The outgoing invariant is extrapolated from the interior state i:
 *        R+ = u_i.n + a c_i            (= -(R-) of the inward-normal convention).
 *   2. With u_b = q d and the total enthalpy relation c_b^2 + q^2/a = c0^2, R+ = q k + a c_b
 *      gives the quadratic (k^2 + a) c_b^2 - 2 R+ c_b + (R+^2 - a k^2 c0^2)/a = 0, whose
 *      physical (larger) root is
 *        c_b = [R+ + |k| sqrt((k^2 + a) c0^2 - R+^2/a)] / (k^2 + a),
 *      with stagnation guard R+ >= a c0 -> c_b = c0 (M_b = 0), sonic guard
 *      R+ <= (a + k) c_sonic -> c_b = c_sonic = c0 sqrt(2/(gamma+1)) (M_b = 1),
 *      and clamped to [c_sonic, c0] (0 <= M_b <= 1; negative discriminant -> 0).
 *   3. Isentropic relations: T_b = T0 c_b^2/c0^2, p_b = p0 (T_b/T0)^(gamma/(gamma-1)),
 *      rho_b = p_b/(R T_b), q = sqrt(a (c0^2 - c_b^2)), (u_b, v_b) = q d.
 * For an interior state equal to the free stream whose totals are (p0, T0) and whose velocity
 * is along d, the result reproduces the interior state exactly.
 */
[[nodiscard]] Vec4 subsonic_inflow_total_primitive(const Vec4& interior_primitive,
                                                   const Vec2& outward_normal,
                                                   const SubsonicInflowTotalData& data,
                                                   double gamma);

/**
 * @brief Primitive boundary state {rho, u, v, p} of a characteristic (Riemann-invariant) far field.
 *
 * Standard subsonic far-field treatment via the 1D Riemann invariants normal to the face
 * (Blazek, "Computational Fluid Dynamics: Principles and Applications", Sec. 8.7 (far field);
 * Carlson, NASA TM-2011-217181, Sec. "Farfield Riemann"; the NASA TMR "farfield Riemann" BC).
 * With the OUTWARD unit normal n, interior state i, free stream inf, a = 2/(gamma-1):
 *   - Supersonic (|u_n,i| >= c_i): u_n,i < 0 -> the free stream; u_n,i > 0 -> the interior.
 *   - Subsonic:
 *       R+ = u_n,i + a c_i         (outgoing, from the interior),
 *       R- = u_n,inf - a c_inf     (incoming, from the free stream),
 *       u_n,b = (R+ + R-)/2,  c_b = (R+ - R-)/(2a)  (= (gamma-1)(R+ - R-)/4),
 *     entropy s = p/rho^gamma and tangential velocity from the free stream if u_n,b < 0
 *     (inflow face), else from the interior; rho_b = (c_b^2/(gamma s))^(1/(gamma-1)),
 *     p_b = rho_b c_b^2/gamma, u_b = u_t,ref + u_n,b n.
 *     c_b is floored at 1e-8 c_inf (R+ <= R-, i.e. a vacuum-forming expansion, only).
 * For an interior state equal to the free stream the result is the free stream (to round-off).
 */
[[nodiscard]] Vec4 far_field_riemann_primitive(const Vec4& interior_primitive,
                                               const Vec2& outward_normal,
                                               const Vec4& freestream_primitive, double gamma);

/**
 * @brief Base boundary condition class
 */
class BoundaryCondition {
public:
    BoundaryCondition(BCType type, double value);
    BoundaryCondition(BCType type, std::function<double(const Vec2&)> func);
    BoundaryCondition(BCType type, double value, double robin_alpha);
    BoundaryCondition(BCType type, std::function<double(const Vec2&)> func, double robin_alpha);

    virtual ~BoundaryCondition() = default;

    // Delete copy constructor and copy assignment
    BoundaryCondition(const BoundaryCondition&) = delete;
    BoundaryCondition& operator=(const BoundaryCondition&) = delete;

    // Default move constructor and move assignment
    BoundaryCondition(BoundaryCondition&&) noexcept = default;
    BoundaryCondition& operator=(BoundaryCondition&&) noexcept = default;

    /**
     * @brief Evaluate boundary condition at point x
     */
    [[nodiscard]] double evaluate(const Vec2& x) const;

    [[nodiscard]] BCType get_type() const noexcept { return type_; }
    [[nodiscard]] double get_robin_alpha() const noexcept { return robin_alpha_; }
    [[nodiscard]] double get_value() const noexcept { return constant_value_; }

private:
    BCType type_;
    double constant_value_ = 0.0;
    std::function<double(const Vec2&)> function_value_;
    bool is_function_;
    double robin_alpha_;
};

/**
 * @brief Boundary condition for the four-variable Euler/Navier--Stokes state.
 *
 * Value convention -- UNIFORM across all BC types: indices 0-3 of the stored/evaluated vector
 * are always the PRIMITIVE state {rho, u, v, p} (never conserved). Each type consumes the
 * entries it needs (euler_weak_formulation.cpp's boundary_face_residual,
 * navier_stokes_weak_formulation.cpp's viscous_boundary_face_residual, sst_coupled_residual.cpp):
 *   - FAR_FIELD: all four entries: the ghost state is primitive_to_conserved({rho, u, v, p}).
 *   - NO_SLIP_WALL: only u, v (the wall velocity); rho and p are extrapolated from the interior
 *     (a solid wall has no externally prescribed density/pressure).
 *   - SLIP_WALL: the value is ignored; the ghost state reflects the interior normal velocity.
 *   - OUTFLOW: only p (the static back-pressure); rho, u, v are extrapolated from the interior.
 *   - SUBSONIC_INFLOW_TOTAL: exception to the primitive convention -- constructed from
 *     SubsonicInflowTotalData only; evaluate() returns {p0, T0, d_x, d_y}; consumers build the
 *     boundary state with subsonic_inflow_total_primitive(interior, normal, data, gamma).
 *   - FAR_FIELD_RIEMANN: all four entries (the free stream); consumers build the boundary state
 *     with far_field_riemann_primitive(interior, normal, free_stream, gamma).
 * Entries beyond index 3 (e.g. turbulence quantities) are consumer-specific.
 */
class BoundaryConditionEuler {
public:
    BoundaryConditionEuler(BCTypeEuler type, const DynVec& value);
    BoundaryConditionEuler(BCTypeEuler type, std::function<DynVec(const Vec2&)> func);
    /// SUBSONIC_INFLOW_TOTAL boundary; evaluate() returns {p0, T0, d_x, d_y} (NOT primitive).
    explicit BoundaryConditionEuler(const SubsonicInflowTotalData& data);

    virtual ~BoundaryConditionEuler() = default;

    // Delete copy constructor and copy assignment
    BoundaryConditionEuler(const BoundaryConditionEuler&) = delete;
    BoundaryConditionEuler& operator=(const BoundaryConditionEuler&) = delete;

    // Default move constructor and move assignment
    BoundaryConditionEuler(BoundaryConditionEuler&&) noexcept = default;
    BoundaryConditionEuler& operator=(BoundaryConditionEuler&&) noexcept = default;

    /**
     * @brief Evaluate boundary condition at point x
     */
    [[nodiscard]] DynVec evaluate(const Vec2& x) const;

    [[nodiscard]] BCTypeEuler get_type() const noexcept { return type_; }

    // Opt-in isothermal-wall target, consumed only by NavierStokesWeakFormulation::
    // viscous_boundary_face_residual's NO_SLIP_WALL branch. Unset by default, which preserves
    // today's adiabatic (zero heat flux) wall treatment for every existing construction site --
    // set this to give the energy equation's SIPG penalty a genuine Dirichlet target
    // (rho_interior*R*T_wall + wall kinetic energy) instead of a zeroed penalty.
    void set_isothermal_wall_temperature(double temperature) { wall_temperature_ = temperature; }
    [[nodiscard]] std::optional<double> get_isothermal_wall_temperature() const noexcept {
        return wall_temperature_;
    }

    /// Total-condition inflow data; throws unless type is SUBSONIC_INFLOW_TOTAL.
    [[nodiscard]] const SubsonicInflowTotalData& get_subsonic_inflow_total() const;

private:
    BCTypeEuler type_;
    DynVec constant_value_ = DynVec(4);
    std::optional<SubsonicInflowTotalData> inflow_total_;
    std::function<DynVec(const Vec2&)> function_value_;
    bool is_function_;
    std::optional<double> wall_temperature_;
};

// Convenience factory functions
[[nodiscard]] std::shared_ptr<BoundaryCondition> make_dirichlet_bc(double value);
[[nodiscard]] std::shared_ptr<BoundaryCondition>
make_dirichlet_bc(std::function<double(const Vec2&)> func);
[[nodiscard]] std::shared_ptr<BoundaryCondition> make_neumann_bc(double value);
[[nodiscard]] std::shared_ptr<BoundaryCondition>
make_neumann_bc(std::function<double(const Vec2&)> func);
[[nodiscard]] std::shared_ptr<BoundaryCondition> make_robin_bc(double value, double alpha);
[[nodiscard]] std::shared_ptr<BoundaryCondition>
make_robin_bc(std::function<double(const Vec2&)> func, double alpha);
[[nodiscard]] std::shared_ptr<BoundaryConditionEuler>
make_subsonic_inflow_total_bc(const SubsonicInflowTotalData& data);

}  // namespace dgfem
