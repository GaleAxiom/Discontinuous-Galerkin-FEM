/**
 * @file sst_boundary.cpp
 * @brief Explicit SST turbulence boundary contract implementation.
 */

#include "dgfem/turbulence/sst_boundary.hpp"

#include "dgfem/turbulence/sst_frozen_mean_model.hpp"
#include "dgfem/weak_forms/numeric_floors.hpp"

#include <cmath>

#include <stdexcept>
#include <string>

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

namespace {

double require_k(double value, const char* what) {
    if (!is_finite_strict(value) || value < 0.0) {
        throw std::invalid_argument(std::string("SST boundary ") + what +
                                    " must be finite and non-negative");
    }
    return value;
}

double require_omega(double value, const char* what) {
    if (!is_finite_strict(value) || value <= 0.0) {
        throw std::invalid_argument(std::string("SST boundary ") + what +
                                    " must be finite and positive");
    }
    return value;
}

double require_flux(double value, const char* what) {
    if (!is_finite_strict(value)) {
        throw std::invalid_argument(std::string("SST boundary ") + what + " must be finite");
    }
    return value;
}

}  // namespace

double SSTTurbulenceBoundaryData::evaluate_k(const Vec2& x) const {
    validate();
    return require_k(k_value(x), "k");
}

double SSTTurbulenceBoundaryData::evaluate_omega(const Vec2& x) const {
    validate();
    return require_omega(omega_value(x), "omega");
}

double SSTTurbulenceBoundaryData::evaluate_k_diffusion_data(const Vec2& x) const {
    if (k_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
        return evaluate_k(x);
    }
    validate();
    return require_flux(k_value(x), "k diffusive flux datum");
}

double SSTTurbulenceBoundaryData::evaluate_omega_diffusion_data(const Vec2& x) const {
    if (omega_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
        return evaluate_omega(x);
    }
    validate();
    return require_flux(omega_value(x), "omega diffusive flux datum");
}

double SSTTurbulenceBoundaryData::evaluate_k_inflow(const Vec2& x) const {
    if (k_advective_inflow) {
        return require_k(k_advective_inflow(x), "inflow k");
    }
    if (k_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
        return evaluate_k(x);
    }
    throw std::invalid_argument(
        "SST inflow face with Neumann/Robin k data requires k_advective_inflow");
}

double SSTTurbulenceBoundaryData::evaluate_omega_inflow(const Vec2& x) const {
    if (omega_advective_inflow) {
        return require_omega(omega_advective_inflow(x), "inflow omega");
    }
    if (omega_diffusion_type == ScalarDiffusionBoundaryType::DIRICHLET) {
        return evaluate_omega(x);
    }
    throw std::invalid_argument(
        "SST inflow face with Neumann/Robin omega data requires omega_advective_inflow");
}

double sst_wall_omega(double nu, double delta_d1) {
    if (!is_finite_strict(nu) || nu <= 0.0 || !is_finite_strict(delta_d1) || delta_d1 <= 0.0) {
        throw std::invalid_argument("sst_wall_omega requires finite positive nu and Delta_d1");
    }
    return 10.0 * 6.0 * nu / (SSTFrozenMeanModel::beta_inner() * delta_d1 * delta_d1);
}

double sst_near_wall_omega(double nu, double omega_wall, double wall_distance) {
    if (!is_finite_strict(nu) || nu <= 0.0 || !is_finite_strict(omega_wall) || omega_wall <= 0.0 ||
        !is_finite_strict(wall_distance) || wall_distance < 0.0) {
        throw std::invalid_argument(
            "sst_near_wall_omega requires finite positive nu and omega_wall and d >= 0");
    }
    const double beta1 = SSTFrozenMeanModel::beta_inner();
    const double y0 = std::sqrt(6.0 * nu / (beta1 * omega_wall));
    const double y = wall_distance + y0;
    return 6.0 * nu / (beta1 * y * y);
}

double sst_wall_first_distance(double nu, double u_tau, double delta_d1_plus) {
    if (!is_finite_strict(nu) || nu <= 0.0 || !is_finite_strict(u_tau) || u_tau <= 0.0 ||
        !is_finite_strict(delta_d1_plus) || delta_d1_plus <= 0.0) {
        throw std::invalid_argument(
            "sst_wall_first_distance requires finite positive nu, u_tau and Delta_d1+");
    }
    return delta_d1_plus * nu / u_tau;
}

}  // namespace dgfem
