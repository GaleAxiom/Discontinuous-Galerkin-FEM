/**
 * @file state_transfer.hpp
 * @brief Mesh / polynomial-order sequencing: L2 projection of a modal DG state from one mesh
 * (and order) onto another, for restarting a steady solve from a solution computed on a
 * different discretisation.
 *
 * For every target element the projection solves the local target mass system
 *   M c = b,  M_ij = sum_q w_q |J_q| phi_i phi_j,  b_i = sum_q w_q |J_q| phi_i u_src(x_q),
 * with the target volume quadrature; u_src(x_q) is the source polynomial evaluated at the
 * physical point x_q, located in the source mesh by a bucket-grid bounding-box prefilter and the
 * inverse isoparametric map (Newton, unclamped) with a tolerance-based inside test. A point on
 * an edge shared by two source elements may pick either side (the trace is double valued for a
 * discontinuous field; quadrature points are interior, so this only matters at the 1e-8 level).
 * If the source field lies in the target space at the quadrature points (same mesh with
 * p_target >= p_source, or a reference-space refinement of the source mesh), the transfer is
 * exact to round-off. Header-only; any element type the DGSpace mapping supports.
 */

#pragma once

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/kokkos_math.hpp"

#include <cmath>

#include <algorithm>
#include <functional>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace dgfem::state_transfer {

using ModalState = std::vector<DView2>;

/** Cholesky solve of the SPD local mass system (row-major n x n), rhs n x n_vars in place. */
inline void solve_spd(std::vector<double>& a, std::vector<double>& rhs, int n, int n_vars) {
    for (int j = 0; j < n; ++j) {
        double d = a[j * n + j];
        for (int k = 0; k < j; ++k) {
            d -= a[j * n + k] * a[j * n + k];
        }
        if (!(d > 0.0)) {
            throw std::runtime_error("state_transfer: local mass matrix not positive definite");
        }
        a[j * n + j] = std::sqrt(d);
        for (int i = j + 1; i < n; ++i) {
            double s = a[i * n + j];
            for (int k = 0; k < j; ++k) {
                s -= a[i * n + k] * a[j * n + k];
            }
            a[i * n + j] = s / a[j * n + j];
        }
    }
    for (int v = 0; v < n_vars; ++v) {
        for (int i = 0; i < n; ++i) {  // L y = b
            double s = rhs[i * n_vars + v];
            for (int k = 0; k < i; ++k) {
                s -= a[i * n + k] * rhs[k * n_vars + v];
            }
            rhs[i * n_vars + v] = s / a[i * n + i];
        }
        for (int i = n - 1; i >= 0; --i) {  // L^T x = y
            double s = rhs[i * n_vars + v];
            for (int k = i + 1; k < n; ++k) {
                s -= a[k * n + i] * rhs[k * n_vars + v];
            }
            rhs[i * n_vars + v] = s / a[i * n + i];
        }
    }
}

/**
 * L2 projection of a pointwise vector field (values_at(x, out) fills n_vars values) onto the DG
 * space of one element of `mesh`.
 */
inline DView2 project_element(const DGMesh& mesh, int elem_id, int n_vars,
                              const std::function<void(const Vec2&, double*)>& values_at) {
    const auto space = mesh.get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& element = mesh.get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(static_cast<std::size_t>(n_basis * n_basis), 0.0);
    std::vector<double> rhs(static_cast<std::size_t>(n_basis * n_vars), 0.0);
    std::vector<double> values(static_cast<std::size_t>(n_vars), 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(element.J_det_vol(q, 0));
        values_at(row2(element.quad_points_vol, q), values.data());
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int v = 0; v < n_vars; ++v) {
                rhs[i * n_vars + v] += w * phi(q, i) * values[v];
            }
        }
    }
    solve_spd(mass, rhs, n_basis, n_vars);
    DView2 c("state_transfer_coeffs", n_basis, n_vars);
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < n_vars; ++v) {
            c(i, v) = rhs[i * n_vars + v];
        }
    }
    return c;
}

/** Point location in a DG mesh: bucket grid over element bounding boxes + inverse map. */
class PointLocator {
public:
    struct Hit {
        int element = -1;
        Vec2 xi{0.0, 0.0};
    };

    explicit PointLocator(const DGMesh& mesh) : mesh_(mesh) {
        const int n = mesh.get_n_elements();
        if (n == 0) {
            throw std::invalid_argument("PointLocator: empty mesh");
        }
        boxes_.resize(static_cast<std::size_t>(n));
        lo_ = {std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
        hi_ = {-std::numeric_limits<double>::max(), -std::numeric_limits<double>::max()};
        for (int e = 0; e < n; ++e) {
            const DView2& v = mesh.get_element_data(e).vertices;
            Box b{{v(0, 0), v(0, 1)}, {v(0, 0), v(0, 1)}};
            for (int i = 1; i < static_cast<int>(v.extent(0)); ++i) {
                for (int d = 0; d < 2; ++d) {
                    b.lo[d] = std::min(b.lo[d], v(i, d));
                    b.hi[d] = std::max(b.hi[d], v(i, d));
                }
            }
            const double pad = 1e-8 * std::max(b.hi[0] - b.lo[0], b.hi[1] - b.lo[1]);
            for (int d = 0; d < 2; ++d) {
                b.lo[d] -= pad;
                b.hi[d] += pad;
                lo_[d] = std::min(lo_[d], b.lo[d]);
                hi_[d] = std::max(hi_[d], b.hi[d]);
            }
            boxes_[static_cast<std::size_t>(e)] = b;
        }
        nb_ = std::max(1, static_cast<int>(std::sqrt(static_cast<double>(n))));
        buckets_.assign(static_cast<std::size_t>(nb_ * nb_), {});
        for (int e = 0; e < n; ++e) {
            const Box& b = boxes_[static_cast<std::size_t>(e)];
            const int i0 = bucket(b.lo[0], 0);
            const int i1 = bucket(b.hi[0], 0);
            const int j0 = bucket(b.lo[1], 1);
            const int j1 = bucket(b.hi[1], 1);
            for (int i = i0; i <= i1; ++i) {
                for (int j = j0; j <= j1; ++j) {
                    buckets_[static_cast<std::size_t>(i * nb_ + j)].push_back(e);
                }
            }
        }
    }

    /**
     * Locates x; `hint` (or -1) is tried first (same element id for same-mesh order changes,
     * the previous hit for neighbouring points). Throws if x lies outside the mesh.
     */
    [[nodiscard]] Hit locate(const Vec2& x, int hint = -1) const {
        constexpr double kInsideTol = 1e-8;
        constexpr double kLooseTol = 1e-5;
        Hit best;
        double best_excess = std::numeric_limits<double>::infinity();
        auto try_element = [&](int e) {
            if (e < 0 || e >= static_cast<int>(boxes_.size()) || !in_box(e, x)) {
                return false;
            }
            Vec2 xi{0.0, 0.0};
            if (!inverse_map(e, x, xi)) {
                return false;
            }
            const double excess = outside_excess(xi);
            if (excess < best_excess) {
                best_excess = excess;
                best.element = e;
                best.xi = xi;
            }
            return excess <= kInsideTol;
        };
        if (try_element(hint)) {
            return clamp(best);
        }
        if (x[0] >= lo_[0] && x[0] <= hi_[0] && x[1] >= lo_[1] && x[1] <= hi_[1]) {
            for (int e :
                 buckets_[static_cast<std::size_t>(bucket(x[0], 0) * nb_ + bucket(x[1], 1))]) {
                if (e != hint && try_element(e)) {
                    return clamp(best);
                }
            }
        }
        if (best.element >= 0 && best_excess <= kLooseTol) {
            return clamp(best);
        }
        std::ostringstream msg;
        msg << std::setprecision(17) << "state_transfer: point (" << x[0] << ", " << x[1]
            << ") is outside the source mesh";
        throw std::out_of_range(msg.str());
    }

private:
    struct Box {
        Vec2 lo;
        Vec2 hi;
    };

    const DGMesh& mesh_;
    std::vector<Box> boxes_;
    Vec2 lo_{};
    Vec2 hi_{};
    int nb_ = 1;
    std::vector<std::vector<int>> buckets_;

    [[nodiscard]] int bucket(double x, int d) const {
        const double span = hi_[d] - lo_[d];
        const int i = span > 0.0 ? static_cast<int>((x - lo_[d]) / span * nb_) : 0;
        return std::clamp(i, 0, nb_ - 1);
    }

    [[nodiscard]] bool in_box(int e, const Vec2& x) const {
        const Box& b = boxes_[static_cast<std::size_t>(e)];
        return x[0] >= b.lo[0] && x[0] <= b.hi[0] && x[1] >= b.lo[1] && x[1] <= b.hi[1];
    }

    [[nodiscard]] bool is_quad() const { return mesh_.get_element_type() == "quad"; }

    /** Distance outside the reference element (0 inside). */
    [[nodiscard]] double outside_excess(const Vec2& xi) const {
        if (is_quad()) {
            return std::max({0.0, std::abs(xi[0]) - 1.0, std::abs(xi[1]) - 1.0});
        }
        return std::max({0.0, -xi[0], -xi[1], xi[0] + xi[1] - 1.0});
    }

    [[nodiscard]] Hit clamp(Hit h) const {
        if (is_quad()) {
            h.xi[0] = std::clamp(h.xi[0], -1.0, 1.0);
            h.xi[1] = std::clamp(h.xi[1], -1.0, 1.0);
        } else {
            h.xi[0] = std::max(h.xi[0], 0.0);
            h.xi[1] = std::max(h.xi[1], 0.0);
            const double s = h.xi[0] + h.xi[1];
            if (s > 1.0) {
                h.xi[0] /= s;
                h.xi[1] /= s;
            }
        }
        return h;
    }

    /** Unclamped Newton on the isoparametric map; false if it does not converge. */
    bool inverse_map(int e, const Vec2& x, Vec2& xi) const {
        const Box& b = boxes_[static_cast<std::size_t>(e)];
        const double h = std::max(b.hi[0] - b.lo[0], b.hi[1] - b.lo[1]);
        const DView2& v = mesh_.get_element_data(e).vertices;
        const auto mapping = mesh_.get_dg_space()->get_mapping();
        xi = is_quad() ? Vec2{0.0, 0.0} : Vec2{1.0 / 3.0, 1.0 / 3.0};
        try {
            for (int it = 0; it < 50; ++it) {
                const MappingData m = mapping->compute_mapping(v, xi);
                const Vec2 r = m.x_phys - x;
                if (std::abs(r[0]) + std::abs(r[1]) <= 1e-14 * h) {
                    return true;
                }
                const Vec2 dxi = m.dxi_dx.transpose().apply(r);
                xi = xi - dxi;
                if (!std::isfinite(xi[0]) || !std::isfinite(xi[1]) || std::abs(xi[0]) > 1e3 ||
                    std::abs(xi[1]) > 1e3) {
                    return false;
                }
                if (std::abs(dxi[0]) + std::abs(dxi[1]) <= 1e-15) {
                    return true;
                }
            }
        } catch (const std::exception&) {
            return false;  // singular Jacobian on the extrapolated map
        }
        const MappingData m = mapping->compute_mapping(v, xi);
        const Vec2 r = m.x_phys - x;
        return std::abs(r[0]) + std::abs(r[1]) <= 1e-10 * h;
    }
};

/**
 * Projects `source_state` (modal coefficients in source_mesh's DG space, one n_basis x n_vars
 * view per element) onto target_mesh's DG space. Both meshes must have initialised DG spaces.
 * Throws std::out_of_range if a target quadrature point lies outside the source mesh.
 */
inline ModalState transfer_state(const DGMesh& source_mesh, const ModalState& source_state,
                                 const DGMesh& target_mesh) {
    if (static_cast<int>(source_state.size()) != source_mesh.get_n_elements()) {
        throw std::invalid_argument("transfer_state: source state / source mesh element count");
    }
    const auto source_space = source_mesh.get_dg_space();
    const auto source_basis = source_space->get_basis();
    const int n_basis_source = source_basis->get_n_basis();
    if (static_cast<int>(source_state[0].extent(0)) != n_basis_source) {
        throw std::invalid_argument("transfer_state: source state basis size != source space");
    }
    const int n_vars = static_cast<int>(source_state[0].extent(1));
    const PointLocator locator(source_mesh);
    const bool same_count = source_mesh.get_n_elements() == target_mesh.get_n_elements();
    ModalState out;
    out.reserve(static_cast<std::size_t>(target_mesh.get_n_elements()));
    int previous = -1;
    for (int e = 0; e < target_mesh.get_n_elements(); ++e) {
        const int hint = same_count ? e : previous;
        out.push_back(project_element(target_mesh, e, n_vars, [&](const Vec2& x, double* values) {
            const auto hit = locator.locate(x, hint >= 0 ? hint : previous);
            previous = hit.element;
            const DView1 phi = source_basis->evaluate(hit.xi);
            const DView2& c = source_state[static_cast<std::size_t>(hit.element)];
            for (int v = 0; v < n_vars; ++v) {
                double s = 0.0;
                for (int i = 0; i < n_basis_source; ++i) {
                    s += phi[i] * c(i, v);
                }
                values[v] = s;
            }
        }));
    }
    return out;
}

}  // namespace dgfem::state_transfer
