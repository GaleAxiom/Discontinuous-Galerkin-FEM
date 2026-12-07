/**
 * @file tmr_bump_geometry.hpp
 * @brief Pure geometry helpers of the NASA TMR 2D bump-in-channel case (sa_bump, sst_bump_channel).
 *
 * Lower wall (TMR "2D Bump-in-channel", https://tmbwg.github.io/turbmodels/bump.html):
 *   y = 0.05 sin^4(pi x/0.9 - pi/3) for 0.3 <= x <= 1.2, y = 0 elsewhere.
 * The bump and its first three derivatives vanish at x = 0.3 and x = 1.2 (sin^4 has a
 * fourth-order zero there), so the wall is C^3 at the junctions.
 */

#pragma once

#include <cmath>
#include <numbers>

#include <stdexcept>

namespace dgfem::tmr_bump {

inline constexpr double kBumpStart = 0.3;
inline constexpr double kBumpEnd = 1.2;
inline constexpr double kBumpAmplitude = 0.05;

/** Lower-wall height y_w(x) of the TMR bump (0 outside [0.3, 1.2]). */
[[nodiscard]] inline double bump_height(double x) {
    if (x < kBumpStart || x > kBumpEnd) {
        return 0.0;
    }
    const double s = std::sin(std::numbers::pi * x / 0.9 - std::numbers::pi / 3.0);
    return kBumpAmplitude * s * s * s * s;
}

/**
 * Growth ratio r >= 1 of a geometric spacing of n cells over length whose FIRST cell is first:
 * first (r^n - 1)/(r - 1) = length (r = 1 if first*n == length). Throws if first*n > length
 * (that would need a shrinking progression) or on non-positive input. Bisection to 1e-14.
 */
[[nodiscard]] inline double geometric_ratio(double length, double first, int n) {
    if (!(length > 0.0) || !(first > 0.0) || n < 1) {
        throw std::invalid_argument("geometric_ratio: length, first and n must be positive");
    }
    const double uniform = length / static_cast<double>(n);
    if (first > uniform * (1.0 + 1.0e-12)) {
        throw std::invalid_argument("geometric_ratio: first cell larger than the uniform spacing");
    }
    if (first >= uniform * (1.0 - 1.0e-12)) {
        return 1.0;
    }
    const auto total = [&](double r) {
        return first * (std::pow(r, static_cast<double>(n)) - 1.0) / (r - 1.0);
    };
    double lo = 1.0 + 1.0e-15;
    double hi = 2.0;
    while (total(hi) < length) {
        hi *= 2.0;
        if (hi > 1.0e6) {
            throw std::invalid_argument("geometric_ratio: no ratio found");
        }
    }
    for (int it = 0; it < 200 && hi - lo > 1.0e-14 * hi; ++it) {
        const double mid = 0.5 * (lo + hi);
        (total(mid) < length ? lo : hi) = mid;
    }
    return 0.5 * (lo + hi);
}

}  // namespace dgfem::tmr_bump
