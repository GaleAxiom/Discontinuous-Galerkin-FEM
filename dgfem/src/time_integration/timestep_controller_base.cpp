/**
 * @file timestep_controller_base.cpp
 * @brief Implementation of GlobalTimestepController and LocalTimestepController.
 */

#include "dgfem/time_integration/timestep_controller_base.hpp"

#include <algorithm>
#include <limits>

namespace dgfem {

std::vector<double> GlobalTimestepController::compute_dt(const std::vector<double>& local_rates,
                                                         double target_cfl) const {
    double max_rate = 0.0;
    for (double rate : local_rates) {
        max_rate = std::max(max_rate, rate);
    }
    const double dt_global = target_cfl / std::max(max_rate, 1e-300);
    return std::vector<double>(local_rates.size(), dt_global);
}

std::vector<double> LocalTimestepController::compute_dt(const std::vector<double>& local_rates,
                                                        double target_cfl) const {
    std::vector<double> dt(local_rates.size());
    for (size_t e = 0; e < local_rates.size(); ++e) {
        dt[e] = target_cfl / std::max(local_rates[e], 1e-300);
    }
    return dt;
}

}  // namespace dgfem
