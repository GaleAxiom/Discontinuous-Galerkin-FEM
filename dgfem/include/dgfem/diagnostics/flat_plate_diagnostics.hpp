/**
 * @file flat_plate_diagnostics.hpp
 * @brief Pure helpers of the TMR zero-pressure-gradient flat-plate example (sst_flat_plate):
 * geometric mesh clustering, the turbulent skin-friction correlation used for the D6 wall omega,
 * and the wall-shear post-processing (cf interpolation, drag coefficient).
 */

#pragma once

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace dgfem::flat_plate {

/**
 * Ratio r of a geometric progression of n cells over length L whose first cell is h1:
 * h1 (r^n - 1)/(r - 1) = L (r = 1 for h1 = L/n). r < 1 if h1 > L/n. Solved by bisection on the
 * monotone sum (the gmsh "Progression" coefficient of a transfinite curve).
 */
[[nodiscard]] inline double geometric_ratio_for_first_cell(double length, int n, double first) {
    if (!(length > 0.0) || n < 1 || !(first > 0.0) || first >= length) {
        throw std::invalid_argument("geometric_ratio_for_first_cell: need L > 0, n >= 1, 0<h1<L");
    }
    if (n == 1) {
        throw std::invalid_argument("geometric_ratio_for_first_cell: one cell has h1 = L");
    }
    const auto total = [&](double r) {
        double sum = 0.0;
        double cell = first;
        for (int i = 0; i < n; ++i) {
            sum += cell;
            cell *= r;
        }
        return sum;
    };
    double lo = 1.0e-3;
    double hi = 1.0e3;
    for (int iteration = 0; iteration < 200; ++iteration) {
        const double mid = std::sqrt(lo * hi);
        (total(mid) < length ? lo : hi) = mid;
    }
    return std::sqrt(lo * hi);
}

/** First cell h1 = L (r - 1)/(r^n - 1) of a geometric progression (inverse of the above). */
[[nodiscard]] inline double geometric_first_cell(double length, int n, double ratio) {
    if (std::abs(ratio - 1.0) < 1.0e-14) {
        return length / n;
    }
    return length * (ratio - 1.0) / (std::pow(ratio, n) - 1.0);
}

/** Turbulent flat-plate correlation cf = 0.0592 Re_x^(-1/5) (Schlichting, 1/7-power law). */
[[nodiscard]] inline double cf_correlation(double re_x) {
    if (!(re_x > 0.0)) {
        throw std::invalid_argument("cf_correlation requires Re_x > 0");
    }
    return 0.0592 * std::pow(re_x, -0.2);
}

/**
 * Wall-normal size of a cell with wall units y_plus, for free-stream units U_inf = rho_inf = 1
 * scaled by Re per unit length: u_tau = sqrt(cf/2), nu = 1/Re, y = y_plus nu/u_tau.
 */
[[nodiscard]] inline double first_cell_height_for_y_plus(double y_plus, double re_per_length,
                                                         double cf) {
    if (!(y_plus > 0.0) || !(re_per_length > 0.0) || !(cf > 0.0)) {
        throw std::invalid_argument("first_cell_height_for_y_plus: positive inputs required");
    }
    return y_plus / (re_per_length * std::sqrt(0.5 * cf));
}

/** One wall face: centre x, length and the face-averaged skin friction. */
struct WallSample {
    double x = 0.0;
    double length = 0.0;
    double cf = 0.0;
};

/**
 * Plate drag coefficient C_D = (1/L_plate) int cf dx: the face averages times the face lengths
 * (exact for face-averaged cf), normalised by the summed plate length (TMR convention: drag per
 * unit span over q_inf times the wetted length).
 */
[[nodiscard]] inline double drag_coefficient(const std::vector<WallSample>& samples) {
    double integral = 0.0;
    double length = 0.0;
    for (const auto& sample : samples) {
        integral += sample.cf * sample.length;
        length += sample.length;
    }
    if (!(length > 0.0)) {
        throw std::invalid_argument("drag_coefficient: no wall samples");
    }
    return integral / length;
}

/** cf at x by linear interpolation between face centres (clamped outside the sampled range). */
[[nodiscard]] inline double interpolate_cf(std::vector<WallSample> samples, double x) {
    if (samples.empty()) {
        throw std::invalid_argument("interpolate_cf: no wall samples");
    }
    std::sort(samples.begin(), samples.end(),
              [](const WallSample& a, const WallSample& b) { return a.x < b.x; });
    if (x <= samples.front().x) {
        return samples.front().cf;
    }
    if (x >= samples.back().x) {
        return samples.back().cf;
    }
    const auto upper =
        std::upper_bound(samples.begin(), samples.end(), x,
                         [](double value, const WallSample& sample) { return value < sample.x; });
    const WallSample& b = *upper;
    const WallSample& a = *(upper - 1);
    const double t = (x - a.x) / (b.x - a.x);
    return a.cf + t * (b.cf - a.cf);
}

}  // namespace dgfem::flat_plate
