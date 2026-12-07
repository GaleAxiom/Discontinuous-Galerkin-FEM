/**
 * @file colored_fd_jacobian.cpp
 * @brief Coloured finite-difference Jacobian in element blocks (see colored_fd_jacobian.hpp).
 */

#include "dgfem/time_integration/colored_fd_jacobian.hpp"

#include "dgfem/profiling.hpp"

#include <cmath>

#include <algorithm>
#include <stdexcept>
#include <tuple>

namespace dgfem {

using namespace newton_detail;

ElementBlockJacobian::ElementBlockJacobian(const std::vector<std::vector<int>>& adjacency,
                                           int n_basis, int n_vars)
    : n_local_(n_basis * n_vars), n_basis_(n_basis) {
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
    values_.assign(offsets_[n_elem], std::vector<double>(static_cast<size_t>(n_local_) * n_local_));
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
    for (auto& block : values_) {
        std::fill(block.begin(), block.end(), 0.0);
    }
}

long long ElementBlockJacobian::n_entries() const noexcept {
    return static_cast<long long>(values_.size()) * n_local_ * n_local_;
}

void ElementBlockJacobian::apply(const std::vector<double>& x, std::vector<double>& y) const {
    y.assign(static_cast<size_t>(n_dofs()), 0.0);
    for (int e = 0; e < n_elements(); ++e) {
        double* y_e = y.data() + static_cast<size_t>(e) * n_local_;
        for (size_t s = 0; s < columns_[e].size(); ++s) {
            const double* x_c = x.data() + static_cast<size_t>(columns_[e][s]) * n_local_;
            const std::vector<double>& block = values_[offsets_[e] + s];
            for (int r = 0; r < n_local_; ++r) {
                double sum = 0.0;
                const double* row = block.data() + static_cast<size_t>(r) * n_local_;
                for (int k = 0; k < n_local_; ++k) {
                    sum += row[k] * x_c[k];
                }
                y_e[r] += sum;
            }
        }
    }
}

std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>>
ElementBlockJacobian::to_rows(double drop_tol) const {
    std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>> rows;
    for (int e = 0; e < n_elements(); ++e) {
        for (size_t s = 0; s < columns_[e].size(); ++s) {
            const std::vector<double>& block = values_[offsets_[e] + s];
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
    matrix.resumeFill();
    std::vector<TpetraGlobalOrdinal> cols;
    std::vector<TpetraScalar> vals;
    for (int e = 0; e < n_elements(); ++e) {
        cols.clear();
        for (int c : columns_[e]) {
            for (int k = 0; k < n_local_; ++k) {
                cols.push_back(static_cast<TpetraGlobalOrdinal>(c) * n_local_ + k);
            }
        }
        vals.resize(cols.size());
        for (int r = 0; r < n_local_; ++r) {
            const TpetraGlobalOrdinal row = static_cast<TpetraGlobalOrdinal>(e) * n_local_ + r;
            size_t idx = 0;
            for (size_t s = 0; s < columns_[e].size(); ++s) {
                const std::vector<double>& block = values_[offsets_[e] + s];
                for (int k = 0; k < n_local_; ++k) {
                    vals[idx++] = -block[static_cast<size_t>(r) * n_local_ + k];
                }
            }
            // Column slot 0 is the element itself: the diagonal entry is at local column r.
            vals[r] += shift[row];
            const auto replaced = matrix.replaceGlobalValues(row, cols, vals);
            if (replaced != static_cast<decltype(replaced)>(cols.size())) {
                throw std::runtime_error("ElementBlockJacobian: matrix pattern mismatch");
            }
        }
    }
    matrix.fillComplete();
}

ElementColoring make_distance2_coloring(const std::vector<std::vector<int>>& adjacency) {
    ElementColoring coloring;
    coloring.color = compute_greedy_coloring(adjacency, /*distance=*/2);
    int n_colors = 0;
    for (int c : coloring.color) {
        n_colors = std::max(n_colors, c + 1);
    }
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

    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < n_vars; ++v) {
            for (const std::vector<int>& group : coloring.groups) {
                if (group.empty()) {
                    continue;
                }
                std::vector<double> u_pert_flat = u_flat;
                for (int e : group) {
                    in_group[e] = 1;
                    const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
                    const double eps =
                        options.fd_eps_rel * std::max(std::abs(u_flat[j]), options.floor(v));
                    const FeasibleEps fe = choose_feasible_eps(
                        u_state, n_elem, n_basis, n_vars, static_cast<int>(j), eps,
                        max_physical_step, scratch, options.element_step_fraction);
                    if (fe.central) {
                        central_dofs.emplace_back(e, i, v);
                    }
                    eps_of_elem[e] = fe.eps_fwd;
                    u_pert_flat[j] += fe.eps_fwd;
                }

                const std::vector<double> F_pert = F(u_pert_flat);
                ++stats.residual_evaluations;

                // Only this colour's elements and their face neighbours can have a changed
                // residual (single-hop coupling).
                std::vector<int> affected;
                affected.reserve(group.size() * 5);
                for (int e : group) {
                    if (!visited[e]) {
                        visited[e] = 1;
                        affected.push_back(e);
                    }
                    for (int nbr : adjacency[e]) {
                        if (nbr >= 0 && nbr < n_elem && !visited[nbr]) {
                            visited[nbr] = 1;
                            affected.push_back(nbr);
                        }
                    }
                }

                const int local_col = i * n_vars + v;
                for (int e_row : affected) {
                    int responsible = -1;
                    if (in_group[e_row]) {
                        responsible = e_row;
                    } else {
                        for (int nbr : adjacency[e_row]) {
                            if (nbr >= 0 && nbr < n_elem && in_group[nbr]) {
                                responsible = nbr;
                                break;
                            }
                        }
                    }
                    if (responsible < 0) {
                        continue;
                    }
                    const int s = jacobian.slot(e_row, responsible);
                    if (s < 0) {
                        continue;
                    }
                    const double eps = eps_of_elem[responsible];
                    for (int r = 0; r < n_local; ++r) {
                        const size_t row = static_cast<size_t>(e_row) * n_local + r;
                        jacobian.at(e_row, s, r, local_col) = (F_pert[row] - F0[row]) / eps;
                    }
                }
                for (int e : affected) {
                    visited[e] = 0;
                }
                for (int e : group) {
                    in_group[e] = 0;
                }
            }
        }
    }

    // Correction pass: single-element forward + backward probe for each flagged DOF, overwriting
    // just its column (bounded cost: 2 evaluations per flagged DOF, i.e. per DOF next to a bound).
    for (const auto& [e, i, v] : central_dofs) {
        const size_t j = (static_cast<size_t>(e) * n_basis + i) * n_vars + v;
        const double eps = options.fd_eps_rel * std::max(std::abs(u_flat[j]), options.floor(v));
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
