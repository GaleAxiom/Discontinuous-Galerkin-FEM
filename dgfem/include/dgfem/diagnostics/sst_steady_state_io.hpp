/**
 * @file sst_steady_state_io.hpp
 * @brief Shared helpers of the SST steady drivers (sst_implicit_steady, sst_channel): modal-state
 * restart files, PTC continuation data, and the negative-k scan at closure points.
 *
 * State file (text, 17 significant digits, so a double round-trips exactly):
 *   "<step> <n_elem> <n_basis> <n_vars>\n" then n_elem * n_basis rows of n_vars coefficients.
 * PTC continuation sidecar (<state>.ptc, same precision), key/value lines:
 *   step <n>, next_cfl <x>, equation_scales <n_vars values>, reference <n_vars values>,
 *   trust <n_elem values>.
 * Header-only; depends on DGMesh / FaceData and the SST state layout.
 */

#pragma once

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/mesh_data.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/kokkos_math.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"

#include <filesystem>

#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace dgfem::sst_io {

using ModalState = std::vector<DView2>;

/** Writes a per-element modal state (text, full precision) with a step counter. */
inline void write_state(const std::filesystem::path& path, const ModalState& s, long long step) {
    std::ofstream f(path);
    f << std::setprecision(17) << step << " " << s.size() << " " << s[0].extent(0) << " "
      << s[0].extent(1) << "\n";
    for (const auto& e : s) {
        for (int i = 0; i < static_cast<int>(e.extent(0)); ++i) {
            for (int v = 0; v < static_cast<int>(e.extent(1)); ++v) {
                f << e(i, v) << (v + 1 < static_cast<int>(e.extent(1)) ? " " : "\n");
            }
        }
    }
    if (!f) {
        throw std::runtime_error("cannot write state " + path.string());
    }
}

inline ModalState read_state(const std::filesystem::path& path, long long* step) {
    std::ifstream f(path);
    long long st = 0;
    size_t n_elem = 0;
    int n_basis = 0;
    int n_vars = 0;
    if (!(f >> st >> n_elem >> n_basis >> n_vars)) {
        throw std::runtime_error("cannot read state " + path.string());
    }
    ModalState s;
    for (size_t e = 0; e < n_elem; ++e) {
        DView2 c("restart_state", n_basis, n_vars);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                if (!(f >> c(i, v))) {
                    throw std::runtime_error("truncated state " + path.string());
                }
            }
        }
        s.push_back(c);
    }
    if (step != nullptr) {
        *step = st;
    }
    return s;
}

/** PTC continuation data (PseudoTransientResult::next_cfl / trust / reference + scales). */
struct PTCContinuation {
    long long step = 0;
    double next_cfl = 0.0;
    std::vector<double> equation_scales;
    std::vector<double> reference;
    std::vector<double> trust;
};

inline void write_continuation(const std::filesystem::path& path, const PTCContinuation& c) {
    std::ofstream f(path);
    f << std::setprecision(17) << "step " << c.step << "\nnext_cfl " << c.next_cfl << "\n";
    auto row = [&f](const char* key, const std::vector<double>& values) {
        f << key;
        for (double v : values) {
            f << " " << v;
        }
        f << "\n";
    };
    row("equation_scales", c.equation_scales);
    row("reference", c.reference);
    row("trust", c.trust);
    if (!f) {
        throw std::runtime_error("cannot write " + path.string());
    }
}

/**
 * Restart file (+ PTC sidecar if c != nullptr): write_state(path, s, step) and
 * write_continuation(path + ".ptc", *c), both written to "<file>.tmp" first and then renamed over
 * their targets (state, then sidecar), so an interrupted write never leaves a truncated file;
 * only between the two renames is the new state paired with the old sidecar.
 */
inline void write_restart_atomic(const std::string& path, const ModalState& s, long long step,
                                 const PTCContinuation* c) {
    const std::string ptc = path + ".ptc";
    write_state(path + ".tmp", s, step);
    if (c != nullptr) {
        write_continuation(ptc + ".tmp", *c);
    }
    std::filesystem::rename(path + ".tmp", path);
    if (c != nullptr) {
        std::filesystem::rename(ptc + ".tmp", ptc);
    }
}

inline PTCContinuation read_continuation(const std::filesystem::path& path) {
    std::ifstream f(path);
    if (!f) {
        throw std::runtime_error("cannot read " + path.string());
    }
    PTCContinuation c;
    std::string line;
    while (std::getline(f, line)) {
        std::istringstream in(line);
        std::string key;
        in >> key;
        std::vector<double> values;
        double v = 0.0;
        while (in >> v) {
            values.push_back(v);
        }
        if (key == "step" && values.size() == 1) {
            c.step = static_cast<long long>(values[0]);
        } else if (key == "next_cfl" && values.size() == 1) {
            c.next_cfl = values[0];
        } else if (key == "equation_scales") {
            c.equation_scales = values;
        } else if (key == "reference") {
            c.reference = values;
        } else if (key == "trust") {
            c.trust = values;
        }
    }
    if (!(c.next_cfl > 0.0) || c.reference.empty() || c.trust.empty()) {
        throw std::runtime_error("incomplete PTC continuation file " + path.string());
    }
    return c;
}

/** k = rho k / rho at every closure point (volume + face traces): {count<0, points, min k}. */
struct KScan {
    int negative = 0;
    int points = 0;
    double min_k = std::numeric_limits<double>::infinity();
    double y_min_k = 0.0;
};

inline KScan scan_k(const DGMesh& mesh, const ModalState& s) {
    KScan out;
    const auto& phi_vol = mesh.get_dg_space()->get_volume_basis_values();
    auto point_k = [](const DView2& c, const DView2& phi, int q) {
        double rho = 0.0;
        double rk = 0.0;
        for (int i = 0; i < static_cast<int>(phi.extent(1)); ++i) {
            rho += phi(q, i) * c(i, SSTStateLayout::DENSITY);
            rk += phi(q, i) * c(i, SSTStateLayout::DENSITY_K);
        }
        return rk / rho;
    };
    auto note = [&out](double k, double y) {
        ++out.points;
        out.negative += k < 0.0 ? 1 : 0;
        if (k < out.min_k) {
            out.min_k = k;
            out.y_min_k = y;
        }
    };
    for (int e = 0; e < mesh.get_n_elements(); ++e) {
        const auto& elem = mesh.get_element_data(e);
        for (int q = 0; q < static_cast<int>(phi_vol.extent(0)); ++q) {
            note(point_k(s[e], phi_vol, q), elem.quad_points_vol(q, 1));
        }
        for (int f = 0; f < 4; ++f) {
            const FaceData& fd = mesh.get_face_data(e, f);
            for (int q = 0; q < static_cast<int>(fd.phi.extent(0)); ++q) {
                note(point_k(s[e], fd.phi, q), fd.quad_points(q, 1));
            }
        }
    }
    return out;
}

}  // namespace dgfem::sst_io
