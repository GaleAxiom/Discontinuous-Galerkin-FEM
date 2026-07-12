/**
 * @file dns_reference_data.cpp
 * @brief Embedded DNS reference tables and lookup/interpolation logic.
 */

#include "dgfem/diagnostics/dns_reference_data.hpp"

#include <cassert>

#include <algorithm>

namespace dgfem {

namespace {
constexpr double kMkm1999ActualReTau180 = 178.12;
}  // namespace

const std::vector<DnsChannelRow>& mkm1999_chan180_table() {
    // Verbatim transcription of chan180.means (y+, Umean, dUmean/dy columns), fetched from
    // https://turbulence.oden.utexas.edu/data/MKM/chan180/profiles/chan180.means on 2026-07-09.
    // Wall-to-centerline, 65 rows (ny=129 half-channel points as printed by the DNS's own header).
    static const std::vector<DnsChannelRow> table = {
        {0.0000e+00, 0.0000e+00, 1.7812e+02}, {5.3648e-02, 5.3639e-02, 1.7807e+02},
        {2.1456e-01, 2.1443e-01, 1.7791e+02}, {4.8263e-01, 4.8197e-01, 1.7763e+02},
        {8.5771e-01, 8.5555e-01, 1.7718e+02}, {1.3396e+00, 1.3339e+00, 1.7645e+02},
        {1.9279e+00, 1.9148e+00, 1.7520e+02}, {2.6224e+00, 2.5939e+00, 1.7299e+02},
        {3.4226e+00, 3.3632e+00, 1.6927e+02}, {4.3280e+00, 4.2095e+00, 1.6343e+02},
        {5.3381e+00, 5.1133e+00, 1.5502e+02}, {6.4523e+00, 6.0493e+00, 1.4402e+02},
        {7.6700e+00, 6.9892e+00, 1.3086e+02}, {8.9902e+00, 7.9052e+00, 1.1635e+02},
        {1.0412e+01, 8.7741e+00, 1.0147e+02}, {1.1936e+01, 9.5790e+00, 8.7103e+01},
        {1.3559e+01, 1.0311e+01, 7.3899e+01}, {1.5281e+01, 1.0967e+01, 6.2231e+01},
        {1.7102e+01, 1.1550e+01, 5.2226e+01}, {1.9019e+01, 1.2066e+01, 4.3827e+01},
        {2.1033e+01, 1.2520e+01, 3.6870e+01}, {2.3141e+01, 1.2921e+01, 3.1137e+01},
        {2.5342e+01, 1.3276e+01, 2.6419e+01}, {2.7635e+01, 1.3590e+01, 2.2550e+01},
        {3.0019e+01, 1.3870e+01, 1.9409e+01}, {3.2492e+01, 1.4121e+01, 1.6888e+01},
        {3.5053e+01, 1.4349e+01, 1.4871e+01}, {3.7701e+01, 1.4557e+01, 1.3254e+01},
        {4.0432e+01, 1.4750e+01, 1.1966e+01}, {4.3247e+01, 1.4931e+01, 1.0932e+01},
        {4.6143e+01, 1.5101e+01, 1.0082e+01}, {4.9118e+01, 1.5264e+01, 9.3795e+00},
        {5.2171e+01, 1.5419e+01, 8.7909e+00}, {5.5300e+01, 1.5569e+01, 8.2928e+00},
        {5.8503e+01, 1.5714e+01, 7.8631e+00}, {6.1778e+01, 1.5855e+01, 7.4936e+00},
        {6.5123e+01, 1.5993e+01, 7.1865e+00}, {6.8536e+01, 1.6128e+01, 6.9097e+00},
        {7.2016e+01, 1.6260e+01, 6.6309e+00}, {7.5559e+01, 1.6389e+01, 6.3487e+00},
        {7.9164e+01, 1.6515e+01, 6.0667e+00}, {8.2828e+01, 1.6637e+01, 5.8101e+00},
        {8.6550e+01, 1.6756e+01, 5.5762e+00}, {9.0327e+01, 1.6872e+01, 5.3572e+00},
        {9.4157e+01, 1.6985e+01, 5.1431e+00}, {9.8037e+01, 1.7094e+01, 4.9190e+00},
        {1.0197e+02, 1.7200e+01, 4.6797e+00}, {1.0594e+02, 1.7302e+01, 4.4454e+00},
        {1.0996e+02, 1.7400e+01, 4.2345e+00}, {1.1402e+02, 1.7494e+01, 4.0404e+00},
        {1.1812e+02, 1.7585e+01, 3.8498e+00}, {1.2225e+02, 1.7672e+01, 3.6641e+00},
        {1.2642e+02, 1.7756e+01, 3.4775e+00}, {1.3062e+02, 1.7835e+01, 3.2782e+00},
        {1.3484e+02, 1.7911e+01, 3.0594e+00}, {1.3910e+02, 1.7981e+01, 2.8107e+00},
        {1.4337e+02, 1.8045e+01, 2.5378e+00}, {1.4767e+02, 1.8103e+01, 2.2524e+00},
        {1.5199e+02, 1.8154e+01, 1.9614e+00}, {1.5632e+02, 1.8198e+01, 1.6656e+00},
        {1.6066e+02, 1.8235e+01, 1.3529e+00}, {1.6502e+02, 1.8264e+01, 1.0188e+00},
        {1.6938e+02, 1.8285e+01, 6.7263e-01}, {1.7375e+02, 1.8297e+01, 3.2984e-01},
        {1.7812e+02, 1.8301e+01, 0.0000e+00},
    };
    return table;
}

double mkm1999_actual_re_tau_180() {
    return kMkm1999ActualReTau180;
}

SelectedDnsTable select_nearest_mkm1999_table(double /*target_re_tau*/) {
    // Only chan180 is embedded so far (Phase 6's chan395/chan590 stretch tables are not yet
    // present) -- always return it; the caller reports how far target_re_tau is from
    // actual_re_tau so any mismatch is caveated honestly rather than silently hidden.
    return SelectedDnsTable{&mkm1999_chan180_table(), kMkm1999ActualReTau180};
}

DnsInterpolationResult interpolate_dns_u_plus(const std::vector<DnsChannelRow>& table,
                                              double y_plus) {
    assert(!table.empty());
    if (y_plus <= table.front().y_plus) {
        return DnsInterpolationResult{table.front().u_plus, y_plus < table.front().y_plus};
    }
    if (y_plus >= table.back().y_plus) {
        return DnsInterpolationResult{table.back().u_plus, y_plus > table.back().y_plus};
    }

    // First row with y_plus >= target -- table is monotonically increasing in y_plus, so this is
    // the upper bracket; the row immediately before it is the lower bracket.
    auto it = std::lower_bound(
        table.begin(), table.end(), y_plus,
        [](const DnsChannelRow& row, double target) { return row.y_plus < target; });
    if (it->y_plus == y_plus) {
        return DnsInterpolationResult{it->u_plus, false};
    }
    const auto& hi = *it;
    const auto& lo = *(it - 1);
    const double t = (y_plus - lo.y_plus) / (hi.y_plus - lo.y_plus);
    return DnsInterpolationResult{lo.u_plus + t * (hi.u_plus - lo.u_plus), false};
}

}  // namespace dgfem
