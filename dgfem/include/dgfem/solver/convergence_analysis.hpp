/**
 * @file convergence_analysis.hpp
 * @brief Generic observed-order-of-accuracy computation from a sequence of (mesh size or
 * polynomial order, error) pairs. Pure data/math -- zero dependency on DGMesh/weak-forms,
 * independently unit-testable -- mirroring dns_reference_data.hpp's split from the mesh-
 * dependent channel_flow_diagnostics.hpp.
 */

#pragma once

#include <vector>

namespace dgfem {

/**
 * @brief Generalizes the pairwise log-ratio convergence-rate formula already used ad hoc in
 * convergence_test.cpp/p_convergence_test.cpp to an N-point sequence: returns one observed rate
 * per adjacent pair, `rates[i] = log(error[i]/error[i+1]) / abs(log(param[i]/param[i+1]))`.
 *
 * Caller convention: list (param, error) in refinement order -- each entry more refined/accurate
 * than the last, so error[i] > error[i+1] for a genuinely converging sequence. The denominator's
 * abs() means this one formula works whether param DECREASES with refinement (h-refinement: h1 >
 * h2 > h3 ...) or INCREASES with refinement (p-refinement: p1 < p2 < p3 ...), unlike
 * convergence_test.cpp's h1/h2 vs. p_convergence_test.cpp's p2/p1 needing two different
 * orientations for the same underlying idea. A positive rate always means "converging as
 * expected"; a rate near 0 or negative means the sequence is NOT behaving like a converging
 * discretization, regardless of which kind of refinement produced it.
 *
 * Requires `param.size() == error.size() >= 2`; throws std::invalid_argument otherwise (a
 * mismatched or degenerate sequence is a caller bug, not a case to silently tolerate). Does not
 * require param to be sorted in any particular direction -- only that adjacent entries differ
 * from each other and error entries are strictly positive (a zero/negative error would make
 * log(error) undefined and signals either exact machine-precision agreement, not a genuine rate
 * measurement, or a caller bug).
 */
[[nodiscard]] std::vector<double> compute_observed_orders(const std::vector<double>& param,
                                                          const std::vector<double>& error);

}  // namespace dgfem
