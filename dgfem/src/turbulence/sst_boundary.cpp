/**
 * @file sst_boundary.cpp
 * @brief Explicit SST turbulence boundary contract implementation.
 */

#include "dgfem/turbulence/sst_boundary.hpp"

#include "dgfem/weak_forms/numeric_floors.hpp"

#include <stdexcept>

namespace dgfem {

void SSTTurbulenceBoundaryData::validate() const {
    if (!is_finite_strict(k_robin_alpha) || !is_finite_strict(omega_robin_alpha) ||
        k_robin_alpha < 0.0 || omega_robin_alpha < 0.0) {
        throw std::invalid_argument("SST Robin coefficients must be finite and non-negative");
    }
    if (!k_value || !omega_value) {
        throw std::invalid_argument(
            "SST boundary data require both k and omega diffusive value callbacks");
    }
}

double SSTTurbulenceBoundaryData::evaluate_k(const Vec2& x) const {
    validate();
    const double value = k_value(x);
    if (!is_finite_strict(value) || value < 0.0) {
        throw std::invalid_argument("SST boundary k must be finite and non-negative");
    }
    return value;
}

double SSTTurbulenceBoundaryData::evaluate_omega(const Vec2& x) const {
    validate();
    const double value = omega_value(x);
    if (!is_finite_strict(value) || value <= 0.0) {
        throw std::invalid_argument("SST boundary omega must be finite and positive");
    }
    return value;
}

double SSTTurbulenceBoundaryData::evaluate_k_inflow(const Vec2& x) const {
    return k_advective_inflow ? k_advective_inflow(x) : evaluate_k(x);
}

double SSTTurbulenceBoundaryData::evaluate_omega_inflow(const Vec2& x) const {
    return omega_advective_inflow ? omega_advective_inflow(x) : evaluate_omega(x);
}

}  // namespace dgfem
