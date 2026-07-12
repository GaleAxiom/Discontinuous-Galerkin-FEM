/**
 * @file dns_reference_data.hpp
 * @brief Embedded DNS reference tables for plane turbulent channel flow (Moser, Kim & Mansour
 * 1999), plus lookup/interpolation against them. Pure reference data: zero dependency on DGMesh
 * or any weak-form class, independently unit-testable.
 */

#pragma once

#include <vector>

namespace dgfem {

/**
 * @brief One row of a DNS mean-velocity table: wall-normal position and mean streamwise velocity,
 * both in the DNS's own normalization (u_tau, channel half-height h), plus the local mean-velocity
 * gradient in the same units -- needed by the total-stress-linearity "right reasons" check, which
 * compares the solver's own (mu+mu_t)*du/dy against a reference shape.
 */
struct DnsChannelRow {
    double y_plus{};    ///< Wall-normal distance in wall units, y*u_tau/nu.
    double u_plus{};    ///< Mean streamwise velocity in wall units, U/u_tau.
    double dudyplus{};  ///< d(U/u_tau)/d(y/h) -- as tabulated (not wall-unit-normalized).
};

/**
 * @brief Full 65-point Moser-Kim-Mansour (1999) chan180.means table (plane channel, half-height
 * to centerline), transcribed verbatim from the official DNS statistics repository
 * (https://turbulence.oden.utexas.edu/data/MKM/chan180/profiles/chan180.means, fetched
 * 2026-07-09). The nominal "Re_tau=180" label is a rounding of the actual simulation friction
 * Reynolds number; see mkm1999_actual_re_tau_180() for the precise value quoted in the file's own
 * header. Rows are ordered wall-to-centerline (monotonically increasing y_plus).
 */
[[nodiscard]] const std::vector<DnsChannelRow>& mkm1999_chan180_table();

/// The actual friction Reynolds number of the chan180 DNS, per the data file's own header
/// ("# Re_tau = 178.12") -- report this, not the nominal "180", when quoting a match against it.
[[nodiscard]] double mkm1999_actual_re_tau_180();

/**
 * @brief Selects the embedded DNS table whose actual Re_tau is nearest to a target value, and
 * reports that actual Re_tau alongside it so callers can honestly caveat any mismatch rather than
 * silently comparing against the wrong Reynolds number.
 *
 * Currently only the chan180 table is embedded (Phase 6's chan395/chan590 stretch tables are not
 * yet present), so this always returns chan180 -- the caller (channel_flow_diagnostics.hpp) is
 * responsible for reporting how far the requested Re_tau is from the returned table's actual
 * Re_tau, since honest bracketing/caveats are the point of the exercise, not silent snapping.
 */
struct SelectedDnsTable {
    const std::vector<DnsChannelRow>* table{};
    double actual_re_tau{};
};
[[nodiscard]] SelectedDnsTable select_nearest_mkm1999_table(double target_re_tau);

/**
 * @brief Linearly interpolates U+ at a given y+ from a y+-monotonic DNS table. Exact at tabulated
 * points (no error introduced by round-tripping through interpolation when y_plus lands exactly on
 * a row). Extrapolation (y_plus outside [table.front().y_plus, table.back().y_plus]) is signaled
 * via extrapolated=true in the return value rather than silently clamping or extrapolating a
 * possibly-nonsensical value -- callers must decide how to treat it (e.g. exclude from a pass/fail
 * average, or widen the tolerance).
 */
struct DnsInterpolationResult {
    double u_plus{};
    bool extrapolated{false};
};
[[nodiscard]] DnsInterpolationResult interpolate_dns_u_plus(const std::vector<DnsChannelRow>& table,
                                                            double y_plus);

}  // namespace dgfem
