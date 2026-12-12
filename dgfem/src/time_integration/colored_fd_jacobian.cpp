/**
 * @file colored_fd_jacobian.cpp
 * @brief Coloured finite-difference Jacobian in element blocks (see colored_fd_jacobian.hpp).
 */

#include "dgfem/time_integration/colored_fd_jacobian.hpp"

#include "dgfem/profiling.hpp"

#include <Teuchos_BLAS.hpp>
#include <cmath>

#include <algorithm>
#include <exception>
#include <limits>
#include <mutex>
#include <set>
#include <stdexcept>
#include <tuple>

namespace dgfem {

using namespace newton_detail;

ElementBlockJacobian::ElementBlockJacobian(const std::vector<std::vector<int>>& adjacency,
                                           int n_basis, int n_vars)
    : n_local_(n_basis * n_vars), n_basis_(n_basis),
      block_stride_(static_cast<size_t>(n_local_) * n_local_) {
    if (n_basis <= 0 || n_vars <= 0) {
        throw std::invalid_argument("ElementBlockJacobian: n_basis and n_vars must be positive");
    }
    const int n_elem = static_cast<int>(adjacency.size());
    columns_.resize(n_elem);
    offsets_.resize(n_elem + 1, 0);
    for (int e = 0; e < n_elem; ++e) {
        columns_[e].push_back(e);
        for (int c : adjacency[e]) {
            if (c >= 0 && c < n_elem && c != e &&
                std::find(columns_[e].begin(), columns_[e].end(), c) == columns_[e].end()) {
                columns_[e].push_back(c);
            }
        }
        offsets_[e + 1] = offsets_[e] + static_cast<int>(columns_[e].size());
    }
    values_.assign(static_cast<size_t>(offsets_[n_elem]) * block_stride_, 0.0);
}

int ElementBlockJacobian::slot(int e, int c) const {
    const auto& cols = columns_[e];
    for (size_t s = 0; s < cols.size(); ++s) {
        if (cols[s] == c) {
            return static_cast<int>(s);
        }
    }
    return -1;
}

void ElementBlockJacobian::set_zero() {
    std::fill(values_.begin(), values_.end(), 0.0);
}

long long ElementBlockJacobian::n_entries() const noexcept {
    return static_cast<long long>(values_.size());
}

void ElementBlockJacobian::apply(const std::vector<double>& x, std::vector<double>& y) const {
    y.assign(static_cast<size_t>(n_dofs()), 0.0);
    for (int e = 0; e < n_elements(); ++e) {
        double* y_e = y.data() + static_cast<size_t>(e) * n_local_;
        for (size_t s = 0; s < columns_[e].size(); ++s) {
            const double* x_c = x.data() + static_cast<size_t>(columns_[e][s]) * n_local_;
            const double* block = block_data(e, static_cast<int>(s));
            for (int r = 0; r < n_local_; ++r) {
                double sum = 0.0;
                const double* row = block + static_cast<size_t>(r) * n_local_;
                for (int k = 0; k < n_local_; ++k) {
                    sum += row[k] * x_c[k];
                }
                y_e[r] += sum;
            }
        }
    }
}

void ElementBlockJacobian::apply_shifted_negative(const double* x, double* y,
                                                  const std::vector<double>& shift) const {
    // y = (diag(shift) - J) x by element block rows (block-sparse, Kokkos-parallel over rows;
    // BLAS DGEMV for n_local >= 36, 4-row register-blocked below).
    constexpr int kBlasGemvThreshold = 36;
    const int n_local = n_local_;
    const size_t stride = block_stride_;
    const double* __restrict__ vals = values_.data();
    const double* __restrict__ shift_ptr = shift.data();
    const bool use_blas = (n_local >= kBlasGemvThreshold);
    Kokkos::parallel_for(
        "block_jacobian_apply_shifted",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, n_elements()), [&](const int e) {
            const size_t row0 = static_cast<size_t>(e) * n_local;
            double* __restrict__ y_e = y + row0;
            const double* __restrict__ x_e = x + row0;
            for (int r = 0; r < n_local; ++r) {
                y_e[r] = shift_ptr[row0 + r] * x_e[r];
            }
            const auto& cols = columns_[e];
            const size_t n_cols = cols.size();
            const int off = offsets_[e];
            if (use_blas) {
                Teuchos::BLAS<int, double> blas;
                for (size_t s = 0; s < n_cols; ++s) {
                    const double* __restrict__ x_c = x + static_cast<size_t>(cols[s]) * n_local;
                    const double* __restrict__ block = vals + static_cast<size_t>(off + s) * stride;
                    // Row-major block is col-major block^T -> TRANS gives block * x_c.
                    blas.GEMV(Teuchos::TRANS, n_local, n_local, -1.0, block, n_local, x_c, 1, 1.0,
                              y_e, 1);
                }
                return;
            }
            for (size_t s = 0; s < n_cols; ++s) {
                const double* __restrict__ x_c = x + static_cast<size_t>(cols[s]) * n_local;
                const double* __restrict__ block = vals + static_cast<size_t>(off + s) * stride;
                int r = 0;
                for (; r + 3 < n_local; r += 4) {
                    const double* __restrict__ r0 = block + static_cast<size_t>(r) * n_local;
                    const double* __restrict__ r1 = r0 + n_local;
                    const double* __restrict__ r2 = r1 + n_local;
                    const double* __restrict__ r3 = r2 + n_local;
                    double s0 = 0.0;
                    double s1 = 0.0;
                    double s2 = 0.0;
                    double s3 = 0.0;
                    for (int k = 0; k < n_local; ++k) {
                        const double xk = x_c[k];
                        s0 += r0[k] * xk;
                        s1 += r1[k] * xk;
                        s2 += r2[k] * xk;
                        s3 += r3[k] * xk;
                    }
                    y_e[r] -= s0;
                    y_e[r + 1] -= s1;
                    y_e[r + 2] -= s2;
                    y_e[r + 3] -= s3;
                }
                for (; r < n_local; ++r) {
                    const double* __restrict__ rr = block + static_cast<size_t>(r) * n_local;
                    double sum = 0.0;
                    for (int k = 0; k < n_local; ++k) {
                        sum += rr[k] * x_c[k];
                    }
                    y_e[r] -= sum;
                }
            }
        });
}

void ShiftedBlockJacobianOperator::apply(const TpetraMultiVector& X, TpetraMultiVector& Y,
                                         Teuchos::ETransp mode, TpetraScalar alpha,
                                         TpetraScalar beta) const {
    if (mode != Teuchos::NO_TRANS) {
        throw std::invalid_argument("ShiftedBlockJacobianOperator: only NO_TRANS is supported");
    }
    const size_t n = X.getLocalLength();
    if (static_cast<int>(n) != jacobian_->n_dofs() || shift_.size() != n ||
        Y.getLocalLength() != n || Y.getNumVectors() != X.getNumVectors()) {
        throw std::invalid_argument("ShiftedBlockJacobianOperator: size mismatch (update() first)");
    }
    if (n == 0 || X.getNumVectors() == 0) {
        return;
    }
    const bool aliased = (&X == &Y);
    const bool plain = (alpha == 1.0 && beta == 0.0 && !aliased);
    auto xv = X.getLocalViewHost(Tpetra::Access::ReadOnly);
    auto yv = plain ? Y.getLocalViewHost(Tpetra::Access::OverwriteAll)
                    : Y.getLocalViewHost(Tpetra::Access::ReadWrite);
    for (size_t col = 0; col < X.getNumVectors(); ++col) {
        // Multivector columns are contiguous (LayoutLeft).
        const double* x = &xv(0, col);
        double* y = &yv(0, col);
        if (plain && x != y) {
            jacobian_->apply_shifted_negative(x, y, shift_);
        } else {
            work_.resize(n);
            jacobian_->apply_shifted_negative(x, work_.data(), shift_);
            if (alpha == 1.0 && beta == 0.0) {
                std::copy(work_.begin(), work_.end(), y);
            } else {
                for (size_t i = 0; i < n; ++i) {
                    y[i] = alpha * work_[i] + (beta == 0.0 ? 0.0 : beta * y[i]);
                }
            }
        }
    }
}

std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>>
ElementBlockJacobian::to_rows(double drop_tol) const {
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
    for (int e = 0; e < n_elements(); ++e) {
        for (size_t s = 0; s < columns_[e].size(); ++s) {
            const double* block = block_data(e, static_cast<int>(s));
            const TpetraGlobalOrdinal col0 =
                static_cast<TpetraGlobalOrdinal>(columns_[e][s]) * n_local_;
            for (int r = 0; r < n_local_; ++r) {
                const TpetraGlobalOrdinal row = static_cast<TpetraGlobalOrdinal>(e) * n_local_ + r;
                for (int k = 0; k < n_local_; ++k) {
                    const double value = block[static_cast<size_t>(r) * n_local_ + k];
                    if (std::abs(value) > drop_tol) {
                        rows[row][col0 + k] = value;
                    }
                }
            }
        }
    }
    return rows;
}

Teuchos::RCP<TpetraCrsMatrix> ElementBlockJacobian::make_crs_pattern() const {
    const int n = n_dofs();
    auto map = make_serial_map(n);
    std::vector<size_t> entries_per_row(n);
    for (int e = 0; e < n_elements(); ++e) {
        for (int r = 0; r < n_local_; ++r) {
            entries_per_row[static_cast<size_t>(e) * n_local_ + r] = columns_[e].size() * n_local_;
        }
    }
    auto matrix =
        Teuchos::rcp(new TpetraCrsMatrix(map, Teuchos::ArrayView<const size_t>(entries_per_row)));
    std::vector<TpetraGlobalOrdinal> cols;
    std::vector<TpetraScalar> zeros;
    for (int e = 0; e < n_elements(); ++e) {
        cols.clear();
        for (int c : columns_[e]) {
            for (int k = 0; k < n_local_; ++k) {
                cols.push_back(static_cast<TpetraGlobalOrdinal>(c) * n_local_ + k);
            }
        }
        zeros.assign(cols.size(), 0.0);
        for (int r = 0; r < n_local_; ++r) {
            matrix->insertGlobalValues(static_cast<TpetraGlobalOrdinal>(e) * n_local_ + r, cols,
                                       zeros);
        }
    }
    matrix->fillComplete();
    return matrix;
}

void ElementBlockJacobian::fill_shifted_negative(TpetraCrsMatrix& matrix,
                                                 const std::vector<double>& shift) const {
    if (static_cast<int>(shift.size()) != n_dofs()) {
        throw std::invalid_argument("ElementBlockJacobian: shift size mismatch");
    }
    const auto graph = matrix.getCrsGraph()->getLocalGraphHost();
    const auto row_map = graph.row_map;
    const auto entries = graph.entries;
    const int n_rows = n_dofs();
    if (static_cast<int>(row_map.extent(0)) != n_rows + 1) {
        throw std::runtime_error("ElementBlockJacobian: matrix pattern mismatch");
    }
    // Position of every (row, slot s, local column k) entry in the CRS values array, computed
    // once per matrix (the pattern of make_crs_pattern is static). Per-row entry order:
    // slots ascending, k ascending (the column order replaceGlobalValues received before).
    const size_t nnz = static_cast<size_t>(row_map(n_rows));
    const auto col_map = matrix.getColMap();
    // Cache key: the matrix's graph itself (row pointers, local column indices, column map's
    // global ids), hashed on every call (O(nnz) integer pass, small next to the fill), so a
    // different matrix -- even one reallocated at the same address with the same nnz -- never
    // reuses stale positions.
    std::uint64_t key = 1469598103934665603ULL;
    const auto mix = [&key](std::uint64_t v) {
        key ^= v;
        key *= 1099511628211ULL;
    };
    mix(nnz);
    for (int row = 0; row <= n_rows; ++row) {
        mix(static_cast<std::uint64_t>(row_map(row)));
    }
    for (size_t p = 0; p < nnz; ++p) {
        mix(static_cast<std::uint64_t>(entries(p)));
    }
    {
        const auto gids = col_map->getMyGlobalIndices();
        mix(static_cast<std::uint64_t>(gids.extent(0)));
        for (size_t i = 0; i < gids.extent(0); ++i) {
            mix(static_cast<std::uint64_t>(gids(i)));
        }
    }
    if (fill_key_ != key || fill_position_.size() != nnz) {
        fill_position_.assign(nnz, -1);
        for (int e = 0; e < n_elements(); ++e) {
            for (int r = 0; r < n_local_; ++r) {
                const int row = e * n_local_ + r;
                const size_t begin = row_map(row);
                const size_t end = row_map(row + 1);
                if (end - begin != columns_[e].size() * static_cast<size_t>(n_local_)) {
                    throw std::runtime_error("ElementBlockJacobian: matrix pattern mismatch");
                }
                for (size_t p = begin; p < end; ++p) {
                    const TpetraGlobalOrdinal gcol = col_map->getGlobalElement(entries(p));
                    const int c = static_cast<int>(gcol / n_local_);
                    const int k = static_cast<int>(gcol % n_local_);
                    const int s = slot(e, c);
                    if (s < 0) {
                        throw std::runtime_error("ElementBlockJacobian: matrix pattern mismatch");
                    }
                    fill_position_[begin + static_cast<size_t>(s) * n_local_ + k] =
                        static_cast<long long>(p);
                }
            }
        }
        for (const long long p : fill_position_) {
            if (p < 0) {
                throw std::runtime_error("ElementBlockJacobian: matrix pattern mismatch");
            }
        }
        fill_key_ = key;
    }
    matrix.resumeFill();
    {
        // Direct writes of A = diag(shift) - J into the local values (same values as the former
        // per-row replaceGlobalValues: -J entry, plus shift on the diagonal). Rows independent.
        auto values = matrix.getLocalValuesHost(Tpetra::Access::OverwriteAll);
        const long long* position = fill_position_.data();
        const int n_local = n_local_;
        Kokkos::parallel_for(
            "block_jacobian_fill_shifted",
            Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, n_elements()),
            [&](const int e) {
                for (int r = 0; r < n_local; ++r) {
                    const int row = e * n_local + r;
                    const size_t begin = row_map(row);
                    for (size_t s = 0; s < columns_[e].size(); ++s) {
                        const double* block = block_data(e, static_cast<int>(s));
                        for (int k = 0; k < n_local; ++k) {
                            double value = -block[static_cast<size_t>(r) * n_local + k];
                            // Column slot 0 is the element itself: the diagonal is k == r.
                            if (s == 0 && k == r) {
                                value += shift[row];
                            }
                            values(position[begin + s * n_local + k]) = value;
                        }
                    }
                }
            });
    }
    matrix.fillComplete();
}

namespace {

/// Distance-2 neighbour lists (sorted, unique, without e itself) of the face-adjacency graph.
std::vector<std::vector<int>> distance2_neighbours(const std::vector<std::vector<int>>& adjacency) {
    const int n = static_cast<int>(adjacency.size());
    std::vector<std::vector<int>> d2(static_cast<size_t>(n));
    for (int e = 0; e < n; ++e) {
        std::vector<int>& list = d2[e];
        for (const int nbr : adjacency[e]) {
            if (nbr < 0 || nbr >= n) {
                continue;
            }
            list.push_back(nbr);
            for (const int nbr2 : adjacency[nbr]) {
                if (nbr2 >= 0 && nbr2 < n) {
                    list.push_back(nbr2);
                }
            }
        }
        std::sort(list.begin(), list.end());
        list.erase(std::unique(list.begin(), list.end()), list.end());
        list.erase(std::remove(list.begin(), list.end(), e), list.end());
    }
    return d2;
}

/**
 * DSATUR (Brelaz 1979) on the distance-2 graph: colour next the uncoloured vertex with the most
 * distinct neighbour colours (ties: most uncoloured neighbours, then lowest index), with the
 * smallest free colour. Deterministic. On structured quad meshes it typically reaches the
 * 5-colour lower bound of the 5-point closed neighbourhood where the index-order greedy needs 7.
 */
std::vector<int> dsatur_coloring(const std::vector<std::vector<int>>& d2) {
    const int n = static_cast<int>(d2.size());
    std::vector<int> color(static_cast<size_t>(n), -1);
    std::vector<std::vector<char>> seen(static_cast<size_t>(n));
    std::vector<int> saturation(static_cast<size_t>(n), 0);
    std::vector<int> uncoloured_degree(static_cast<size_t>(n), 0);
    for (int e = 0; e < n; ++e) {
        uncoloured_degree[e] = static_cast<int>(d2[e].size());
    }
    // Buckets keyed by (saturation, uncoloured degree): an ordered set gives the max in O(log n).
    struct Key {
        int saturation;
        int degree;
        int vertex;
        bool operator<(const Key& o) const {
            if (saturation != o.saturation) {
                return saturation > o.saturation;
            }
            if (degree != o.degree) {
                return degree > o.degree;
            }
            return vertex < o.vertex;
        }
    };
    std::set<Key> queue;
    for (int e = 0; e < n; ++e) {
        queue.insert({0, uncoloured_degree[e], e});
    }
    while (!queue.empty()) {
        const int v = queue.begin()->vertex;
        queue.erase(queue.begin());
        int c = 0;
        while (c < static_cast<int>(seen[v].size()) && seen[v][c] != 0) {
            ++c;
        }
        color[v] = c;
        for (const int w : d2[v]) {
            if (color[w] >= 0) {
                continue;
            }
            queue.erase({saturation[w], uncoloured_degree[w], w});
            if (static_cast<int>(seen[w].size()) <= c) {
                seen[w].resize(static_cast<size_t>(c) + 1, 0);
            }
            if (seen[w][c] == 0) {
                seen[w][c] = 1;
                ++saturation[w];
            }
            --uncoloured_degree[w];
            queue.insert({saturation[w], uncoloured_degree[w], w});
        }
    }
    return color;
}

int count_colors(const std::vector<int>& color) {
    int n_colors = 0;
    for (const int c : color) {
        n_colors = std::max(n_colors, c + 1);
    }
    return n_colors;
}

}  // namespace

ElementColoring make_distance2_coloring(const std::vector<std::vector<int>>& adjacency) {
    // Index-order greedy (the original colouring) and DSATUR; keep the one with fewer colours
    // (the greedy one on a tie). Any distance-2 colouring gives the same Jacobian entries: each
    // changed row is attributed to its unique perturbed element whatever the grouping; only the
    // number of residual evaluations (n_basis * n_vars * n_colours) changes.
    ElementColoring coloring;
    coloring.color = compute_greedy_coloring(adjacency, /*distance=*/2);
    const std::vector<std::vector<int>> d2 = distance2_neighbours(adjacency);
    {
        std::vector<int> dsatur = dsatur_coloring(d2);
        if (count_colors(dsatur) < count_colors(coloring.color)) {
            coloring.color = std::move(dsatur);
        }
    }
    // Validity (cheap, always on): no two elements of one colour within distance 2, every
    // element coloured.
    for (int e = 0; e < static_cast<int>(d2.size()); ++e) {
        if (coloring.color[e] < 0) {
            throw std::logic_error("make_distance2_coloring: uncoloured element");
        }
        for (const int w : d2[e]) {
            if (coloring.color[w] == coloring.color[e]) {
                throw std::logic_error(
                    "make_distance2_coloring: two elements within distance 2 share a colour");
            }
        }
    }
    const int n_colors = count_colors(coloring.color);
    coloring.groups.resize(n_colors);
    for (int e = 0; e < static_cast<int>(coloring.color.size()); ++e) {
        coloring.groups[coloring.color[e]].push_back(e);
    }
    return coloring;
}

FDJacobianStats assemble_colored_fd_jacobian(
    const std::vector<double>& u_flat, const std::vector<DView2>& u_state,
    const std::vector<double>& F0, const FlatResidualFunction& F, const ElementColoring& coloring,
    const std::vector<std::vector<int>>& adjacency, const StepFractionFunction& max_physical_step,
    const FDJacobianOptions& options, NewtonScratch& scratch, ElementBlockJacobian& jacobian) {
    DGFEM_SCOPED_TIMER("colored_fd_jacobian");
    const int n_elem = static_cast<int>(u_state.size());
    if (n_elem == 0) {
        return {};
    }
    const int n_basis = static_cast<int>(u_state[0].extent(0));
    const int n_vars = static_cast<int>(u_state[0].extent(1));
    const int n_local = n_basis * n_vars;
    if (jacobian.n_elements() != n_elem || jacobian.n_local() != n_local ||
        static_cast<int>(adjacency.size()) != n_elem ||
        static_cast<int>(coloring.color.size()) != n_elem) {
        throw std::invalid_argument("assemble_colored_fd_jacobian: size mismatch");
    }
    jacobian.set_zero();
    FDJacobianStats stats;
    stats.n_colors = coloring.n_colors();

    // DOFs where choose_feasible_eps found neither pure one-sided direction feasible (next to a
    // hard realizability bound). The coloured pass still fills them one-sided (fe.eps_fwd); a
    // correction pass afterwards overwrites just these columns with a single-element central
    // difference.
    std::vector<std::tuple<int, int, int>> central_dofs;
    std::vector<double> eps_of_elem(n_elem, 0.0);
    std::vector<char> in_group(n_elem, 0);
    std::vector<char> visited(n_elem, 0);
    std::vector<FeasibleEps> group_eps;
    // Parallel feasibility probes only for predicates marked thread-safe (see
    // ThreadSafeElementStepFraction); others may allocate Views / dispatch kernels.
    const bool parallel_probes = is_thread_safe(options.element_step_fraction);
    std::mutex error_mutex;
    std::size_t error_index = std::numeric_limits<std::size_t>::max();
    std::exception_ptr error;

    std::vector<double> elem_var_floor;
    if (options.element_local_variable_floor) {
        std::vector<double> var_sq(static_cast<size_t>(n_vars), 0.0);
        const double inv_cnt = 1.0 / static_cast<double>(std::max(n_elem * n_basis, 1));
        for (size_t j = 0; j < u_flat.size(); ++j) {
            var_sq[j % static_cast<size_t>(n_vars)] += u_flat[j] * u_flat[j];
        }
        std::vector<double> min_floor(static_cast<size_t>(n_vars), 0.0);
        std::vector<char> use_local(static_cast<size_t>(n_vars), 0);
        for (int v = 0; v < n_vars; ++v) {
            const double rms = std::sqrt(var_sq[static_cast<size_t>(v)] * inv_cnt);
            if (rms > 0.0 && rms < options.floor(v)) {
                use_local[static_cast<size_t>(v)] = 1;
                min_floor[static_cast<size_t>(v)] = 1.0e-6 * rms;
            } else {
                min_floor[static_cast<size_t>(v)] = options.floor(v);
            }
        }
        elem_var_floor.resize(static_cast<size_t>(n_elem) * n_vars);
        for (int e = 0; e < n_elem; ++e) {
            for (int v = 0; v < n_vars; ++v) {
                if (use_local[static_cast<size_t>(v)]) {
                    double m = 0.0;
                    for (int b = 0; b < n_basis; ++b) {
                        const size_t idx = (static_cast<size_t>(e) * n_basis + b) * n_vars + v;
                        m = std::max(m, std::abs(u_flat[idx]));
                    }
                    elem_var_floor[static_cast<size_t>(e) * n_vars + v] =
                        std::max(m, min_floor[static_cast<size_t>(v)]);
                } else {
                    elem_var_floor[static_cast<size_t>(e) * n_vars + v] = options.floor(v);
                }
            }
        }
    }
    const auto dof_eps = [&](int e, int i, int v) -> double {
        const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
        const double fl = options.element_local_variable_floor
                              ? elem_var_floor[static_cast<size_t>(e) * n_vars + v]
                              : options.floor(v);
        return options.fd_eps_rel * std::max(std::abs(u_flat[j]), fl);
    };

    // Precompute per-color topology (affected, responsible, jacobian slot) once per Jacobian
    // refresh instead of rebuilding it on every (basis, var, color) probe.
    const size_t n_colors = coloring.groups.size();
    std::vector<ColorProbeTopology> color_topos(n_colors);
    for (size_t c = 0; c < n_colors; ++c) {
        const std::vector<int>& group = coloring.groups[c];
        ColorProbeTopology& topo = color_topos[c];
        topo.color_id = static_cast<int>(c);
        topo.group = group;
        if (group.empty()) {
            continue;
        }
        for (int e : group) {
            in_group[e] = 1;
        }
        topo.affected.reserve(group.size() * 5);
        for (int e : group) {
            if (!visited[e]) {
                visited[e] = 1;
                topo.affected.push_back(e);
            }
            for (int nbr : adjacency[e]) {
                if (nbr >= 0 && nbr < n_elem && !visited[nbr]) {
                    visited[nbr] = 1;
                    topo.affected.push_back(nbr);
                }
            }
        }
        std::sort(topo.affected.begin(), topo.affected.end());
        topo.responsible.resize(topo.affected.size(), -1);
        topo.jacobian_slot.resize(topo.affected.size(), -1);
        for (size_t k = 0; k < topo.affected.size(); ++k) {
            const int e_row = topo.affected[k];
            int resp = -1;
            if (in_group[e_row]) {
                resp = e_row;
            } else {
                for (int nbr : adjacency[e_row]) {
                    if (nbr >= 0 && nbr < n_elem && in_group[nbr]) {
                        resp = nbr;
                        break;
                    }
                }
            }
            topo.responsible[k] = resp;
            if (resp >= 0) {
                topo.jacobian_slot[k] = jacobian.slot(e_row, resp);
            }
        }
        for (int e : topo.affected) {
            visited[e] = 0;
        }
        for (int e : group) {
            in_group[e] = 0;
        }
    }

    // Reuse a single probe buffer across all (i, v, colour) probes: perturb only `group` indices
    // in place and restore them immediately after the residual call.
    std::vector<double> u_pert_flat = u_flat;
    bool color_probe_base_verified = false;
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < n_vars; ++v) {
            const int local_col = i * n_vars + v;
            for (const ColorProbeTopology& topo : color_topos) {
                const std::vector<int>& group = topo.group;
                if (group.empty()) {
                    continue;
                }
                if (parallel_probes) {
                    // Element-local feasibility probes are independent (thread_local buffers in
                    // choose_feasible_eps, no shared scratch): evaluate the group in parallel,
                    // then apply them in group order below (same values, same order).
                    group_eps.resize(group.size());
                    Kokkos::parallel_for(
                        "fd_feasible_eps",
                        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, group.size()),
                        [&](const std::size_t k) {
                            const int e = group[k];
                            const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                            const double eps = dof_eps(e, i, v);
                            try {
                                group_eps[k] = choose_feasible_eps(
                                    u_state, n_elem, n_basis, n_vars, static_cast<int>(j), eps,
                                    max_physical_step, scratch, options.element_step_fraction);
                            } catch (...) {
                                // No exception may leave a parallel region: keep the first
                                // (lowest k, as the serial loop would throw) and rethrow below.
                                const std::lock_guard<std::mutex> lock(error_mutex);
                                if (k < error_index) {
                                    error_index = k;
                                    error = std::current_exception();
                                }
                            }
                        });
                    if (error) {
                        std::rethrow_exception(error);
                    }
                }
                for (size_t k = 0; k < group.size(); ++k) {
                    const int e = group[k];
                    const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                    FeasibleEps fe;
                    if (parallel_probes) {
                        fe = group_eps[k];
                    } else {
                        const double eps = dof_eps(e, i, v);
                        fe = choose_feasible_eps(u_state, n_elem, n_basis, n_vars,
                                                 static_cast<int>(j), eps, max_physical_step,
                                                 scratch, options.element_step_fraction);
                    }
                    if (fe.central) {
                        central_dofs.emplace_back(e, i, v);
                    }
                    eps_of_elem[e] = fe.eps_fwd;
                }

                if (options.color_probe_jacobian) {
                    const bool ok = options.color_probe_jacobian(
                        topo, i, v, u_state, !color_probe_base_verified, eps_of_elem, F0, jacobian);
                    if (ok) {
                        color_probe_base_verified = true;
                        ++stats.residual_evaluations;
                        continue;
                    }
                }

                for (int e : group) {
                    const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                    u_pert_flat[j] += eps_of_elem[e];
                }

                const std::vector<double> F_pert = F(u_pert_flat);
                ++stats.residual_evaluations;

                // Restore perturbed entries immediately so u_pert_flat == u_flat for the next
                // probe.
                for (int e : group) {
                    const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                    u_pert_flat[j] = u_flat[j];
                }

                for (size_t k = 0; k < topo.affected.size(); ++k) {
                    const int s = topo.jacobian_slot[k];
                    if (s < 0) {
                        continue;
                    }
                    const int e_row = topo.affected[k];
                    const double eps = eps_of_elem[topo.responsible[k]];
                    for (int r = 0; r < n_local; ++r) {
                        const size_t row = static_cast<size_t>(e_row) * n_local + r;
                        jacobian.at(e_row, s, r, local_col) = (F_pert[row] - F0[row]) / eps;
                    }
                }
            }
        }
    }

    // Correction pass: single-element forward + backward probe for each flagged DOF, overwriting
    // just its column (bounded cost: 2 evaluations per flagged DOF, i.e. per DOF next to a bound).
    for (const auto& [e, i, v] : central_dofs) {
        const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
        const double eps = dof_eps(e, i, v);
        const FeasibleEps fe =
            choose_feasible_eps(u_state, n_elem, n_basis, n_vars, static_cast<int>(j), eps,
                                max_physical_step, scratch, options.element_step_fraction);
        if (!fe.central) {
            continue;  // u_state/predicate unchanged since the main pass -- shouldn't happen.
        }
        std::vector<double> u_fwd_flat = u_flat;
        u_fwd_flat[j] += fe.eps_fwd;
        std::vector<double> u_bwd_flat = u_flat;
        u_bwd_flat[j] += fe.eps_bwd;
        const std::vector<double> F_fwd = F(u_fwd_flat);
        const std::vector<double> F_bwd = F(u_bwd_flat);
        stats.residual_evaluations += 2;
        ++stats.central_corrections;
        const double denom = fe.eps_fwd - fe.eps_bwd;
        const int local_col = i * n_vars + v;
        std::vector<int> rows_elems{e};
        for (int nbr : adjacency[e]) {
            if (nbr >= 0 && nbr < n_elem) {
                rows_elems.push_back(nbr);
            }
        }
        for (int e_row : rows_elems) {
            const int s = jacobian.slot(e_row, e);
            if (s < 0) {
                continue;
            }
            for (int r = 0; r < n_local; ++r) {
                const size_t row = static_cast<size_t>(e_row) * n_local + r;
                jacobian.at(e_row, s, r, local_col) = (F_fwd[row] - F_bwd[row]) / denom;
            }
        }
    }
    return stats;
}

}  // namespace dgfem
