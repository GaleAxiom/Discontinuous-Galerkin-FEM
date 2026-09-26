/**
 * @file sst_freestream.cpp
 * @brief Free-stream k and omega for the TMR SST model (decision D3).
 */

#include "dgfem/turbulence/sst_freestream.hpp"

#include <stdexcept>

namespace dgfem {
namespace {

void validate_reference(const SSTFreestreamReference& r) {
    for (double value : {r.density, r.velocity, r.sound_speed, r.molecular_viscosity, r.length}) {
        if (!is_finite_strict(value) || value <= 0.0) {
            throw std::invalid_argument(
                "SST free-stream reference quantities must be finite and positive");
        }
    }
}

}  // namespace

SSTFreestreamValues sst_freestream_from_values(const SSTFreestreamReference& reference, double k,
                                               double omega) {
    validate_reference(reference);
    if (!is_finite_strict(k) || k < 0.0 || !is_finite_strict(omega) || omega <= 0.0) {
        throw std::invalid_argument("SST free-stream k must be >= 0 and omega > 0");
    }
    const double U = reference.velocity;
    const double L = reference.length;
    const double re_l = reference.reynolds_number();
    SSTFreestreamValues values;
    values.k = k;
    values.omega = omega;
    values.mu_t_over_mu = reference.density * k / (omega * reference.molecular_viscosity);
    values.guidance.omega_in_range = omega >= U / L && omega <= 10.0 * U / L;
    values.guidance.k_in_range = k >= 1.0e-5 * U * U / re_l && k <= 0.1 * U * U / re_l;
    values.guidance.mu_t_ratio_in_range =
        values.mu_t_over_mu >= 1.0e-5 && values.mu_t_over_mu <= 1.0e-2;
    return values;
}

SSTFreestreamValues sst_freestream_from_tmr_guidance(const SSTFreestreamReference& reference,
                                                     double omega_factor, double k_factor) {
    validate_reference(reference);
    if (!(omega_factor >= 1.0 && omega_factor <= 10.0)) {
        throw std::invalid_argument("TMR SST guidance: omega_inf must lie in [U/L, 10 U/L]");
    }
    if (!(k_factor >= 1.0e-5 && k_factor <= 0.1)) {
        throw std::invalid_argument(
            "TMR SST guidance: k_inf must lie in [1e-5 U^2/Re_L, 0.1 U^2/Re_L]");
    }
    const double U = reference.velocity;
    return sst_freestream_from_values(reference, k_factor * U * U / reference.reynolds_number(),
                                      omega_factor * U / reference.length);
}

SSTFreestreamValues sst_tmr_flat_plate_freestream(const SSTFreestreamReference& reference) {
    validate_reference(reference);
    const double a = reference.sound_speed;
    return sst_freestream_from_values(reference, 9.0e-9 * a * a,
                                      1.0e-6 * reference.density * a * a /
                                          reference.molecular_viscosity);
}

}  // namespace dgfem
