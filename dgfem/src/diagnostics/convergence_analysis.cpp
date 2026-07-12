/**
 * @file convergence_analysis.cpp
 * @brief Implementation of compute_observed_orders.
 */

#include "dgfem/diagnostics/convergence_analysis.hpp"

#include <cmath>

#include <stdexcept>

namespace dgfem {

std::vector<double> compute_observed_orders(const std::vector<double>& param,
                                            const std::vector<double>& error) {
    if (param.size() != error.size() || param.size() < 2) {
        throw std::invalid_argument(
            "compute_observed_orders: param and error must be equal-length sequences of at "
            "least 2 points");
    }
    std::vector<double> rates;
    rates.reserve(param.size() - 1);
    for (std::size_t i = 0; i + 1 < param.size(); ++i) {
        if (error[i] <= 0.0 || error[i + 1] <= 0.0) {
            throw std::invalid_argument(
                "compute_observed_orders: error values must be strictly positive");
        }
        if (param[i] == param[i + 1]) {
            throw std::invalid_argument(
                "compute_observed_orders: adjacent param values must differ");
        }
        // abs() on the param-ratio log, not the raw ratio: h-refinement's param DECREASES with
        // refinement (h1 > h2) while p-refinement's param INCREASES (p1 < p2) -- taking the
        // absolute value of the log ratio makes the observed rate positive for a genuinely
        // converging sequence (error[i] > error[i+1]) regardless of which direction the caller's
        // param happens to move, so both conventions can share this one formula without the
        // caller needing to pass p-sequences in reverse order the way compute_p_convergence_rate
        // (p_convergence_test.cpp) does via log(p2/p1) instead of log(p1/p2).
        rates.push_back(std::log(error[i] / error[i + 1]) /
                        std::abs(std::log(param[i] / param[i + 1])));
    }
    return rates;
}

}  // namespace dgfem
