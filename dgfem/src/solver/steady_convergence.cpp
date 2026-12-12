/**
 * @file steady_convergence.cpp
 * @brief Normalised steady residual monitor (see steady_convergence.hpp).
 */

#include "dgfem/solver/steady_convergence.hpp"

#include "dgfem/kokkos_math.hpp"

#include <cmath>

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <utility>

namespace dgfem {

SteadyResidualMonitor::SteadyResidualMonitor(SteadyConvergenceCriterion criterion)
    : criterion_(std::move(criterion)) {
    if (criterion_.reference_window < 0) {
        throw std::invalid_argument("SteadyConvergenceCriterion: reference_window must be >= 0");
    }
    if (!(criterion_.reference_floor_rel >= 0.0)) {
        throw std::invalid_argument("SteadyConvergenceCriterion: reference_floor_rel must be >= 0");
    }
    for (double scale : criterion_.equation_scales) {
        if (!(is_finite_strict(scale) && scale > 0.0)) {
            throw std::invalid_argument(
                "SteadyConvergenceCriterion: equation_scales must be finite and positive");
        }
    }
    for (double scale : criterion_.preset_reference) {
        if (!(is_finite_strict(scale) && scale > 0.0)) {
            throw std::invalid_argument(
                "SteadyConvergenceCriterion: preset_reference must be finite and positive");
        }
    }
    for (double scale : criterion_.reference_scales) {
        if (!(is_finite_strict(scale) && scale > 0.0)) {
            throw std::invalid_argument(
                "SteadyConvergenceCriterion: reference_scales must be finite and positive");
        }
    }
}

const SteadyResidualRecord& SteadyResidualMonitor::record(int iteration,
                                                          const std::vector<double>& r) {
    const size_t n = r.size();
    if (n == 0) {
        throw std::invalid_argument("SteadyResidualMonitor: empty residual");
    }
    if (!history_.empty() && history_.front().per_equation.size() != n) {
        throw std::invalid_argument("SteadyResidualMonitor: equation count changed");
    }
    if (!criterion_.reference_scales.empty() && criterion_.reference_scales.size() != n) {
        throw std::invalid_argument("SteadyResidualMonitor: reference_scales size mismatch");
    }
    if (!criterion_.equation_scales.empty() && criterion_.equation_scales.size() != n) {
        throw std::invalid_argument("SteadyResidualMonitor: equation_scales size mismatch");
    }
    auto unit = [this](size_t v) {
        return criterion_.equation_scales.empty() ? 1.0 : criterion_.equation_scales[v];
    };
    if (!criterion_.preset_reference.empty()) {
        if (criterion_.preset_reference.size() != n) {
            throw std::invalid_argument("SteadyResidualMonitor: preset_reference size mismatch");
        }
        reference_ = criterion_.preset_reference;
    } else if (criterion_.reference_window == 0 ||
               static_cast<int>(history_.size()) < criterion_.reference_window) {
        if (reference_.empty()) {
            reference_.assign(n, 0.0);
        }
        for (size_t v = 0; v < n; ++v) {
            if (is_finite_strict(r[v])) {
                reference_[v] = std::max(reference_[v], r[v]);
            }
        }
        double largest = 0.0;  // in scaled units (1/time when equation_scales are set)
        for (size_t v = 0; v < n; ++v) {
            largest = std::max(largest, reference_[v] / unit(v));
        }
        for (size_t v = 0; v < n; ++v) {
            const double floor = std::max(criterion_.reference_floor_rel * largest * unit(v),
                                          std::numeric_limits<double>::min());
            reference_[v] = std::max(reference_[v], floor);
        }
    }

    SteadyResidualRecord rec;
    rec.iteration = iteration;
    rec.per_equation = r;
    rec.normalized.resize(n);
    double sum_sq = 0.0;
    double rms = 0.0;
    double max_abs = 0.0;
    bool all_finite = true;
    for (size_t v = 0; v < n; ++v) {
        if (!is_finite_strict(r[v])) {
            all_finite = false;
            rec.normalized[v] = std::numeric_limits<double>::infinity();
            rec.max_relative = std::numeric_limits<double>::infinity();
            max_abs = std::numeric_limits<double>::infinity();
            continue;
        }
        sum_sq += r[v] * r[v];
        const double scale =
            criterion_.reference_scales.empty() ? reference_[v] : criterion_.reference_scales[v];
        rec.normalized[v] = r[v] / scale;
        rms += rec.normalized[v] * rec.normalized[v];
        if (all_finite) {
            rec.max_relative = std::max(rec.max_relative, r[v] / reference_[v]);
            max_abs = std::max(max_abs, criterion_.reference_scales.empty()
                                            ? r[v]
                                            : r[v] / criterion_.reference_scales[v]);
        }
    }
    rec.total_l2 = all_finite ? std::sqrt(sum_sq) : std::numeric_limits<double>::infinity();
    rec.scaled_l2 = all_finite ? scaled_l2(r) : std::numeric_limits<double>::infinity();
    rec.normalized_rms = all_finite ? std::sqrt(rms / static_cast<double>(n))
                                    : std::numeric_limits<double>::infinity();

    const bool rel_enabled = criterion_.relative_tol > 0.0;
    const bool abs_enabled = criterion_.absolute_tol > 0.0;
    const bool rel_ok = all_finite && rel_enabled && is_finite_strict(rec.max_relative) &&
                        rec.max_relative <= criterion_.relative_tol;
    const bool abs_ok = all_finite && abs_enabled && is_finite_strict(max_abs) &&
                        max_abs <= criterion_.absolute_tol;
    if (criterion_.require_both && rel_enabled && abs_enabled) {
        rec.converged = rel_ok && abs_ok;
    } else {
        rec.converged = rel_ok || abs_ok;
    }
    history_.push_back(std::move(rec));
    return history_.back();
}

double SteadyResidualMonitor::scaled_l2(const std::vector<double>& r) const {
    double sum = 0.0;
    for (size_t v = 0; v < r.size(); ++v) {
        const double s = criterion_.equation_scales.empty() ? 1.0 : criterion_.equation_scales[v];
        sum += (r[v] / s) * (r[v] / s);
    }
    return std::sqrt(sum);
}

double SteadyResidualMonitor::orders_dropped() const {
    if (history_.empty()) {
        return 0.0;
    }
    const double first = history_.front().max_relative;
    const double last = history_.back().max_relative;
    if (!(first > 0.0) || !(last > 0.0)) {
        return 0.0;
    }
    return std::log10(first / last);
}

void SteadyResidualMonitor::write_csv(const std::string& path) const {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("SteadyResidualMonitor: cannot write " + path);
    }
    const size_t n = history_.empty() ? 0 : history_.front().per_equation.size();
    out << "iteration,total_l2";
    for (size_t v = 0; v < n; ++v) {
        out << ",r_" << v;
    }
    for (size_t v = 0; v < n; ++v) {
        out << ",rhat_" << v;
    }
    out << ",max_relative,converged\n";
    out << std::scientific << std::setprecision(10);
    for (const auto& rec : history_) {
        out << rec.iteration << "," << rec.total_l2;
        for (double value : rec.per_equation) {
            out << "," << value;
        }
        for (double value : rec.normalized) {
            out << "," << value;
        }
        out << "," << rec.max_relative << "," << (rec.converged ? 1 : 0) << "\n";
    }
}

std::vector<double> SteadyResidualMonitor::per_equation_l2(const std::vector<DView2>& residual) {
    if (residual.empty()) {
        return {};
    }
    const int n_vars = static_cast<int>(residual.front().extent(1));
    std::vector<double> sums(n_vars, 0.0);
    for (const DView2& element : residual) {
        for (int i = 0; i < static_cast<int>(element.extent(0)); ++i) {
            for (int v = 0; v < n_vars; ++v) {
                sums[v] += element(i, v) * element(i, v);
            }
        }
    }
    for (double& value : sums) {
        value = std::sqrt(value);
    }
    return sums;
}

std::vector<double> SteadyResidualMonitor::per_equation_l2(const std::vector<double>& flat,
                                                           int n_vars) {
    if (n_vars <= 0 || flat.size() % static_cast<size_t>(n_vars) != 0) {
        throw std::invalid_argument("SteadyResidualMonitor: flat size not a multiple of n_vars");
    }
    std::vector<double> sums(n_vars, 0.0);
    for (size_t j = 0; j < flat.size(); ++j) {
        sums[j % n_vars] += flat[j] * flat[j];
    }
    for (double& value : sums) {
        value = std::sqrt(value);
    }
    return sums;
}

std::vector<double>
SteadyResidualMonitor::per_equation_mass_l2(const std::vector<double>& flat, int n_vars,
                                            const std::vector<DView2>& mass_matrices) {
    if (mass_matrices.empty()) {
        throw std::invalid_argument("SteadyResidualMonitor: empty mass matrices");
    }
    const size_t n_elem = mass_matrices.size();
    const int n_basis = static_cast<int>(mass_matrices.front().extent(0));
    if (n_vars <= 0 || flat.size() != n_elem * static_cast<size_t>(n_basis * n_vars)) {
        throw std::invalid_argument("SteadyResidualMonitor: mass-weighted norm size mismatch");
    }
    std::vector<double> sums(n_vars, 0.0);
    for (size_t e = 0; e < n_elem; ++e) {
        const DView2& M = mass_matrices[e];
        const size_t base = e * static_cast<size_t>(n_basis * n_vars);
        for (int v = 0; v < n_vars; ++v) {
            double value = 0.0;
            for (int i = 0; i < n_basis; ++i) {
                const double ci = flat[base + static_cast<size_t>(i * n_vars + v)];
                double row = 0.0;
                for (int j = 0; j < n_basis; ++j) {
                    row += M(i, j) * flat[base + static_cast<size_t>(j * n_vars + v)];
                }
                value += ci * row;
            }
            sums[v] += value;
        }
    }
    for (double& value : sums) {
        value = std::sqrt(std::max(value, 0.0));
    }
    return sums;
}

}  // namespace dgfem
