/**
 * @file conditions.cpp
 * @brief Implementation of boundary conditions
 */

#include "dgfem/boundary/conditions.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <string>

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

namespace {
void reject_total_inflow_type(BCTypeEuler type) {
    if (type == BCTypeEuler::SUBSONIC_INFLOW_TOTAL) {
        throw std::invalid_argument("BoundaryConditionEuler: SUBSONIC_INFLOW_TOTAL must be "
                                    "constructed from SubsonicInflowTotalData");
    }
}

SubsonicInflowTotalData validated(SubsonicInflowTotalData data) {
    if (!(data.total_pressure > 0.0) || !(data.total_temperature > 0.0) ||
        !(data.gas_constant > 0.0) || !std::isfinite(data.total_pressure) ||
        !std::isfinite(data.total_temperature) || !std::isfinite(data.gas_constant)) {
        throw std::invalid_argument(
            "SubsonicInflowTotalData: p0, T0 and gas_constant must be finite and > 0");
    }
    const double norm = std::hypot(data.direction[0], data.direction[1]);
    if (!(norm > 0.0) || !std::isfinite(norm)) {
        throw std::invalid_argument("SubsonicInflowTotalData: direction must be a nonzero vector");
    }
    data.direction = Vec2{data.direction[0] / norm, data.direction[1] / norm};
    return data;
}
}  // namespace

BoundaryConditionEuler::BoundaryConditionEuler(BCTypeEuler type, const DynVec& value)
    : type_(type), constant_value_(value), is_function_(false) {
    reject_total_inflow_type(type);
    check_bc_vector_size(constant_value_);
}

BoundaryConditionEuler::BoundaryConditionEuler(BCTypeEuler type,
                                               std::function<DynVec(const Vec2&)> func)
    : type_(type), function_value_(func), is_function_(true) {
    reject_total_inflow_type(type);
}

BoundaryConditionEuler::BoundaryConditionEuler(const SubsonicInflowTotalData& data)
    : type_(BCTypeEuler::SUBSONIC_INFLOW_TOTAL), inflow_total_(validated(data)),
      is_function_(false) {
    constant_value_ = DynVec{inflow_total_->total_pressure, inflow_total_->total_temperature,
                             inflow_total_->direction[0], inflow_total_->direction[1]};
}

const SubsonicInflowTotalData& BoundaryConditionEuler::get_subsonic_inflow_total() const {
    if (type_ != BCTypeEuler::SUBSONIC_INFLOW_TOTAL || !inflow_total_) {
        throw std::logic_error("BoundaryConditionEuler: not a SUBSONIC_INFLOW_TOTAL boundary");
    }
    return *inflow_total_;
}

Vec4 subsonic_inflow_total_primitive(const Vec4& interior_primitive, const Vec2& outward_normal,
                                     const SubsonicInflowTotalData& data, double gamma) {
    // Formulas and reference: see the declaration in conditions.hpp (Blazek Sec. 8.7).
    const double a = 2.0 / (gamma - 1.0);
    const double rho_i = interior_primitive[0];
    const double p_i = interior_primitive[3];
    const double c_i = std::sqrt(std::max(gamma * p_i / rho_i, 0.0));
    const double un_i =
        interior_primitive[1] * outward_normal[0] + interior_primitive[2] * outward_normal[1];
    const double r_plus = un_i + a * c_i;

    const Vec2& d = data.direction;
    const double k = d[0] * outward_normal[0] + d[1] * outward_normal[1];
    const double c0_sq = gamma * data.gas_constant * data.total_temperature;
    const double c0 = std::sqrt(c0_sq);
    const double c_sonic = c0 * std::sqrt(2.0 / (gamma + 1.0));
    double c_b = c0;
    if (r_plus >= a * c0) {
        // Stagnation bound: R+(q) = k q + a sqrt(c0^2 - q^2/a) <= a c0 for k <= 0, q >= 0.
        // Without this guard the squared quadratic yields an extraneous reversed-flow root.
        c_b = c0;
    } else if (k < 0.0 && r_plus <= (a + k) * c_sonic) {
        // Sonic (choked) bound: R+(c_sonic) = (a + k) c_sonic at M_b = 1.
        c_b = c_sonic;
    } else {
        const double denom = k * k + a;
        const double disc = std::max(denom * c0_sq - r_plus * r_plus / a, 0.0);
        c_b = (r_plus + std::abs(k) * std::sqrt(disc)) / denom;
        c_b = std::clamp(c_b, c_sonic, c0);
    }

    const double ratio = (c_b >= c0) ? 1.0 : (c_b * c_b / c0_sq);  // T_b / T0
    const double T_b = data.total_temperature * ratio;
    const double p_b = data.total_pressure * std::pow(ratio, gamma / (gamma - 1.0));
    const double rho_b = p_b / (data.gas_constant * T_b);
    const double q = (c_b >= c0) ? 0.0 : std::sqrt(std::max(a * (c0_sq - c_b * c_b), 0.0));
    return Vec4{rho_b, q * d[0], q * d[1], p_b};
}

Vec4 far_field_riemann_primitive(const Vec4& interior_primitive, const Vec2& outward_normal,
                                 const Vec4& freestream_primitive, double gamma) {
    // Formulas and reference: see the declaration in conditions.hpp (Blazek Sec. 8.7).
    const Vec2& n = outward_normal;
    const double rho_i = interior_primitive[0];
    const double p_i = interior_primitive[3];
    const double c_i = std::sqrt(std::max(gamma * p_i / rho_i, 0.0));
    const double un_i = interior_primitive[1] * n[0] + interior_primitive[2] * n[1];
    if (un_i <= -c_i) {
        return freestream_primitive;  // supersonic inflow: all characteristics enter
    }
    if (un_i >= c_i) {
        return interior_primitive;  // supersonic outflow: all characteristics leave
    }
    const double rho_inf = freestream_primitive[0];
    const double p_inf = freestream_primitive[3];
    const double c_inf = std::sqrt(gamma * p_inf / rho_inf);
    const double un_inf = freestream_primitive[1] * n[0] + freestream_primitive[2] * n[1];
    const double a = 2.0 / (gamma - 1.0);
    const double r_plus = un_i + a * c_i;
    const double r_minus = un_inf - a * c_inf;
    const double un_b = 0.5 * (r_plus + r_minus);
    const double c_b = std::max(0.25 * (gamma - 1.0) * (r_plus - r_minus), 1e-8 * c_inf);
    // Inflow face: entropy and tangential velocity are carried in from the free stream.
    const Vec4& ref = (un_b < 0.0) ? freestream_primitive : interior_primitive;
    const double un_ref = ref[1] * n[0] + ref[2] * n[1];
    const double entropy = ref[3] / std::pow(ref[0], gamma);
    const double rho_b = std::pow(c_b * c_b / (gamma * entropy), 1.0 / (gamma - 1.0));
    const double p_b = rho_b * c_b * c_b / gamma;
    return Vec4{rho_b, ref[1] + (un_b - un_ref) * n[0], ref[2] + (un_b - un_ref) * n[1], p_b};
}

SubsonicInflowTotalData freestream_total_inflow_data(double rho, double p, double mach,
                                                     double gamma, double gas_constant,
                                                     const Vec2& direction) {
    if (!(rho > 0.0) || !(p > 0.0) || !(mach >= 0.0) || !(gamma > 1.0) || !(gas_constant > 0.0)) {
        throw std::invalid_argument(
            "freestream_total_inflow_data: rho, p, gas_constant > 0, mach >= 0, gamma > 1");
    }
    const double total_factor = 1.0 + 0.5 * (gamma - 1.0) * mach * mach;
    SubsonicInflowTotalData data;
    data.total_pressure = p * std::pow(total_factor, gamma / (gamma - 1.0));
    data.total_temperature = p / (rho * gas_constant) * total_factor;
    data.gas_constant = gas_constant;
    data.direction = direction;
    return data;
}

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
std::shared_ptr<BoundaryConditionEuler>
make_subsonic_inflow_total_bc(const SubsonicInflowTotalData& data) {
    return std::make_shared<BoundaryConditionEuler>(data);
}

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