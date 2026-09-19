/**
 * @file numeric_floors.hpp
 * @brief Named safe-divide floors shared across the weak formulations, replacing the same bare
 * literals repeated at every call site. Values are UNCHANGED from what each site already used --
 * this only gives them names, not new tuning. Each constant is a separate name even where two
 * happen to share a numeric value today (kDensityFloor and kMeshSizeFloor are both 1e-12): they
 * guard conceptually different quantities, and a future change to one must not silently drag the
 * other along just because they were merged into a single symbol.
 */
#pragma once

namespace dgfem {

/// Floor for density before it's used as a divisor (e.g. rho_u/rho -> velocity), so a
/// near-vacuum state doesn't produce inf/nan in a primitive-variable reconstruction.
inline constexpr double kDensityFloor = 1e-12;

/// Floor for element size h before it's used as a divisor in an interior-penalty parameter
/// (sigma ~ 1/h), so a degenerate (near-zero-measure) element can't blow up the penalty.
inline constexpr double kMeshSizeFloor = 1e-12;

/// Ceiling on solution-state magnitude used by the time-stepping divergence detector (see
/// all_finite_and_bounded() in kokkos_math.hpp and CompressibleDGSolverBase::run_time_integration).
/// No density/momentum/energy in any example or test in this codebase legitimately approaches
/// this scale; a state that grows beyond it is already physically meaningless even if it hasn't
/// yet produced an actual NaN/Inf, and should be flagged as diverged rather than pass a bare
/// finiteness check.
inline constexpr double kSolutionMagnitudeCeiling = 1.0e10;

}  // namespace dgfem
