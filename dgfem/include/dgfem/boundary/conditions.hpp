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
    NEUMANN,    ///< Neumann BC: du/dn = g
    ROBIN       ///< Robin BC: alpha*u + du/dn = g
};

/**
 * @brief Boundary condition types for Euler equations
 */
enum class BCTypeEuler {
    FAR_FIELD,     ///< Far-field BC
    SLIP_WALL,     ///< Slip wall BC
    NO_SLIP_WALL,  ///< No-slip wall BC (for future use)
    PERIODIC,      ///< Periodic BC
    OUTFLOW        ///< Subsonic outflow: fixed static back-pressure, density/velocity/passive
                   ///< scalars extrapolated (zero-gradient) from the interior -- see the class
                   ///< doc comment below for the exact stored-vector convention.
};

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
 * @brief Boundary condition for Euler equations. The state value is n_vars-wide (DynVec): the
 * coupled 4-variable Euler/NS state plus any passively-advected extra transport scalars, e.g.
 * k-omega's rho*k/rho*omega. Every existing call site that builds one with a plain Vec4{...}
 * literal keeps compiling unchanged, since Vec4 converts implicitly to DynVec.
 *
 * IMPORTANT -- the stored/evaluated vector's unit convention is NOT uniform across BC types, and
 * is enforced only by convention at each consumer (euler_weak_formulation.cpp's
 * boundary_face_residual, navier_stokes_weak_formulation.cpp's viscous_boundary_face_residual),
 * not by this class. Passing the wrong convention produces a plausible-looking but silently
 * wrong ghost state (this happened twice in one session: a pre-converted vector passed to a
 * NO_SLIP_WALL constructor). The conventions, as actually consumed today:
 *   - FAR_FIELD: indices 0-3 are CONSERVED {rho, rho*u, rho*v, E}.
 *   - NO_SLIP_WALL: indices 0-3 are read as PRIMITIVE {rho, u, v, p} for the primitive<->
 *     conserved conversion, but only u,v (indices 1,2, the wall velocity) actually reach the
 *     physics -- rho and p are ignored and extrapolated from the interior solution instead (a
 *     solid wall doesn't have an externally-prescribed density/pressure). Indices >= 4 (e.g.
 *     k-omega's rho*k/rho*omega) are CONSERVED, matching FAR_FIELD, though k-omega's own wall-
 *     function boundary treatment overrides them anyway.
 *   - SLIP_WALL: the stored value is ignored entirely; the ghost state is built by reflecting
 *     the interior state's normal velocity component.
 *   - OUTFLOW: only index 3 (PRIMITIVE back-pressure) is consumed; indices 0-2 and any
 *     passive index >= 4 are ignored (the ghost state extrapolates density, velocity, and
 *     passive scalars from the interior instead).
 * When adding a new BC-consuming call site, match one of the existing conventions above -- do
 * not introduce a new one without documenting it here.
 */
class BoundaryConditionEuler {
public:
    BoundaryConditionEuler(BCTypeEuler type, const DynVec& value);
    BoundaryConditionEuler(BCTypeEuler type, std::function<DynVec(const Vec2&)> func);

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

private:
    BCTypeEuler type_;
    DynVec constant_value_ = DynVec(4);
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

}  // namespace dgfem