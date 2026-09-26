/**
 * @file conditions.cpp
 * @brief Implementation of boundary conditions
 */

#include "dgfem/boundary/conditions.hpp"

#include <stdexcept>

namespace dgfem {

// BoundaryCondition implementations
BoundaryCondition::BoundaryCondition(BCType type, double value)
    : type_(type), constant_value_(value), is_function_(false), robin_alpha_(0.0) {}

BoundaryCondition::BoundaryCondition(BCType type, std::function<double(const Vec2&)> func)
    : type_(type), function_value_(func), is_function_(true), robin_alpha_(0.0) {}

BoundaryCondition::BoundaryCondition(BCType type, double value, double robin_alpha)
    : type_(type), constant_value_(value), is_function_(false), robin_alpha_(robin_alpha) {
    if (type != BCType::ROBIN) {
        throw std::invalid_argument(
            "Robin alpha parameter only valid for Robin boundary conditions");
    }
}

BoundaryCondition::BoundaryCondition(BCType type, std::function<double(const Vec2&)> func,
                                     double robin_alpha)
    : type_(type), function_value_(func), is_function_(true), robin_alpha_(robin_alpha) {
    if (type != BCType::ROBIN) {
        throw std::invalid_argument(
            "Robin alpha parameter only valid for Robin boundary conditions");
    }
}

double BoundaryCondition::evaluate(const Vec2& x) const {
    if (is_function_) {
        return function_value_(x);
    } else {
        return constant_value_;
    }
}

// BoundaryConditionEuler implementations
namespace {
// Every consumer of a BoundaryConditionEuler's evaluated vector (euler_weak_formulation.cpp,
// navier_stokes_weak_formulation.cpp) unconditionally reads indices 0-3 regardless of BC type
// (see the class doc comment's per-type convention table) -- this is the one invariant common
// to every BC type, so it's the one thing worth catching here. It does NOT catch a
// right-sized vector holding conserved values where the (uniform) primitive {rho, u, v, p}
// convention is expected; that still relies on the doc comment and caller discipline.
void check_bc_vector_size(const DynVec& v) {
    if (v.size() < 4) {
        throw std::invalid_argument(
            "BoundaryConditionEuler: value vector must have at least 4 entries (the coupled "
            "Euler/NS state), got " +
            std::to_string(v.size()));
    }
}
}  // namespace

BoundaryConditionEuler::BoundaryConditionEuler(BCTypeEuler type, const DynVec& value)
    : type_(type), constant_value_(value), is_function_(false) {
    check_bc_vector_size(constant_value_);
}

BoundaryConditionEuler::BoundaryConditionEuler(BCTypeEuler type,
                                               std::function<DynVec(const Vec2&)> func)
    : type_(type), function_value_(func), is_function_(true) {}

DynVec BoundaryConditionEuler::evaluate(const Vec2& x) const {
    if (is_function_) {
        DynVec result = function_value_(x);
        check_bc_vector_size(result);
        return result;
    } else {
        return constant_value_;
    }
}

// Factory functions
std::shared_ptr<BoundaryCondition> make_dirichlet_bc(double value) {
    return std::make_shared<BoundaryCondition>(BCType::DIRICHLET, value);
}

std::shared_ptr<BoundaryCondition> make_dirichlet_bc(std::function<double(const Vec2&)> func) {
    return std::make_shared<BoundaryCondition>(BCType::DIRICHLET, func);
}

std::shared_ptr<BoundaryCondition> make_neumann_bc(double value) {
    return std::make_shared<BoundaryCondition>(BCType::NEUMANN, value);
}

std::shared_ptr<BoundaryCondition> make_neumann_bc(std::function<double(const Vec2&)> func) {
    return std::make_shared<BoundaryCondition>(BCType::NEUMANN, func);
}

std::shared_ptr<BoundaryCondition> make_robin_bc(double value, double alpha) {
    return std::make_shared<BoundaryCondition>(BCType::ROBIN, value, alpha);
}

std::shared_ptr<BoundaryCondition> make_robin_bc(std::function<double(const Vec2&)> func,
                                                 double alpha) {
    return std::make_shared<BoundaryCondition>(BCType::ROBIN, func, alpha);
}

}  // namespace dgfem