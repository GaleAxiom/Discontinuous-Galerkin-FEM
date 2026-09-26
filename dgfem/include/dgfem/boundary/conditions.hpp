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
    FAR_FIELD,     ///< Far-field BC
    SLIP_WALL,     ///< Slip wall BC
    NO_SLIP_WALL,  ///< No-slip wall: prescribed wall velocity, rho/p extrapolated
    PERIODIC,      ///< Periodic BC
    OUTFLOW        ///< Subsonic outflow: fixed static back-pressure, density and velocity
                   ///< extrapolated (zero-gradient) from the interior.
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
 * Entries beyond index 3 (e.g. turbulence quantities) are consumer-specific.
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
