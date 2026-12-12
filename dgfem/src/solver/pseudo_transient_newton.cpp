/**
 * @file pseudo_transient_newton.cpp
 * @brief Pseudo-transient continuation Newton steady solver (see pseudo_transient_newton.hpp).
 */

#include "dgfem/solver/pseudo_transient_newton.hpp"

#include "dgfem/profiling.hpp"
#include "dgfem/solver/first_error.hpp"
#include "dgfem/time_integration/colored_fd_jacobian.hpp"
#include "dgfem/time_integration/newton_integrator_detail.hpp"
#include "dgfem/trilinos_types.hpp"

#include <Amesos2.hpp>
#include <BelosBlockGmresSolMgr.hpp>
#include <BelosLinearProblem.hpp>
#include <BelosPseudoBlockGmresSolMgr.hpp>
#include <BelosTpetraAdapter.hpp>
#include <Ifpack2_RILUK.hpp>
#include <Teuchos_BLAS.hpp>
#include <Teuchos_LAPACK.hpp>
#include <cmath>
#include <cstdlib>

#include <algorithm>
#include <chrono>
#include <complex>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <ostream>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>

namespace dgfem {

namespace {
/// Per-variable RMS of the flat coefficient vector (DOF order (e*n_basis+i)*n_vars+v), floored
/// at 1e-300; used as the FD probe floor when PTCConfig::fd_variable_floor is set.
std::vector<double> fd_variable_floor_of(const std::vector<double>& u, int n_vars,
                                         double floor_min) {
    std::vector<double> sum(static_cast<size_t>(n_vars), 0.0);
    std::vector<double> count(static_cast<size_t>(n_vars), 0.0);
    for (size_t j = 0; j < u.size(); ++j) {
        const size_t v = j % static_cast<size_t>(n_vars);
        sum[v] += u[j] * u[j];
        count[v] += 1.0;
    }
    for (size_t v = 0; v < sum.size(); ++v) {
        sum[v] = std::max(std::sqrt(sum[v] / std::max(count[v], 1.0)), floor_min);
    }
    return sum;
}
}  // namespace

using namespace newton_detail;

namespace {

/** Frobenius norm of block (e, c) of J (0 if (e, c) is not in the pattern). */
double block_norm(const ElementBlockJacobian& jac, int e, int c) {
    const int s = jac.slot(e, c);
    if (s < 0) {
        return 0.0;
    }
    const int n = jac.n_local();
    double sum = 0.0;
    for (int r = 0; r < n; ++r) {
        for (int k = 0; k < n; ++k) {
            const double v = jac.at(e, s, r, k);
            sum += v * v;
        }
    }
    return std::sqrt(sum);
}

/** y = alpha f(x) + beta y, column by column, for a flat-vector map f (JFNK operators). */
class FlatFunctionOperator : public TpetraOperator {
public:
    using Function = std::function<void(const std::vector<double>&, std::vector<double>&)>;
    FlatFunctionOperator(Teuchos::RCP<const TpetraMap> map, Function f)
        : map_(std::move(map)), f_(std::move(f)) {}
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override { return map_; }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override { return map_; }
    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y,
               Teuchos::ETransp /*mode*/ = Teuchos::NO_TRANS,
               TpetraScalar alpha = Teuchos::ScalarTraits<TpetraScalar>::one(),
               TpetraScalar beta = Teuchos::ScalarTraits<TpetraScalar>::zero()) const override {
        const size_t n = X.getLocalLength();
        std::vector<double> x(n);
        std::vector<double> y(n);
        for (size_t col = 0; col < X.getNumVectors(); ++col) {
            {
                auto xv = X.getLocalViewHost(Tpetra::Access::ReadOnly);
                for (size_t i = 0; i < n; ++i) {
                    x[i] = xv(i, col);
                }
            }
            f_(x, y);
            auto yv = Y.getLocalViewHost(Tpetra::Access::ReadWrite);
            for (size_t i = 0; i < n; ++i) {
                yv(i, col) = alpha * y[i] + (beta == 0.0 ? 0.0 : beta * yv(i, col));
            }
        }
    }

private:
    Teuchos::RCP<const TpetraMap> map_;
    Function f_;
};

/**
 * Mavriplis-style lines: elements sorted by anisotropy of their couplings (strongest / weakest
 * face-neighbour block norm, symmetrised) seed lines that are extended in both directions to the
 * strongest unassigned neighbour c of the current end element while that coupling is at least
 * `ratio` times the strongest competing coupling (excluding the line's previous element; at the
 * seed the two strongest are the candidate directions) and the end element is among c's two
 * strongest couplings. Every element belongs to exactly one line (possibly a singleton).
 */
std::vector<std::vector<int>> build_lines(const ElementBlockJacobian& jac, double ratio) {
    const int n_elem = jac.n_elements();
    // Sorted neighbour lists (strongest first) with symmetrised weights.
    std::vector<std::vector<std::pair<double, int>>> nbr(n_elem);
    std::vector<double> anisotropy(n_elem, 1.0);
    for (int e = 0; e < n_elem; ++e) {
        const auto& cols = jac.column_elements(e);
        for (size_t s = 1; s < cols.size(); ++s) {
            const int c = cols[s];
            nbr[e].emplace_back(block_norm(jac, e, c) + block_norm(jac, c, e), c);
        }
        std::sort(nbr[e].begin(), nbr[e].end(), [](const auto& a, const auto& b) {
            return a.first > b.first || (a.first == b.first && a.second < b.second);
        });
        if (nbr[e].size() >= 2) {
            anisotropy[e] = nbr[e].front().first / std::max(nbr[e].back().first, 1.0e-300);
        }
    }
    auto weight = [&](int e, int c) {
        for (const auto& [w, k] : nbr[e]) {
            if (k == c) {
                return w;
            }
        }
        return 0.0;
    };
    auto in_top2 = [&](int c, int e) {
        for (size_t i = 0; i < std::min<size_t>(2, nbr[c].size()); ++i) {
            if (nbr[c][i].second == e) {
                return true;
            }
        }
        return false;
    };
    std::vector<int> order(n_elem);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return anisotropy[a] > anisotropy[b]; });
    std::vector<char> assigned(n_elem, 0);
    std::vector<std::vector<int>> lines;
    for (int seed : order) {
        if (assigned[seed]) {
            continue;
        }
        assigned[seed] = 1;
        std::vector<int> fwd{seed};
        std::vector<int> bwd;
        for (int dir = 0; dir < 2; ++dir) {
            std::vector<int>& chain = dir == 0 ? fwd : bwd;
            int cur = seed;
            // Neighbour of the seed already used by the other direction.
            int prev = dir == 0 ? -1 : (fwd.size() > 1 ? fwd[1] : -1);
            if (dir == 1 && prev < 0) {
                break;  // the seed found no partner: singleton line
            }
            while (true) {
                int cand = -1;
                for (const auto& [w, c] : nbr[cur]) {
                    if (!assigned[c]) {
                        cand = c;
                        break;
                    }
                }
                if (cand < 0) {
                    break;
                }
                double competing = 0.0;
                int skipped = 0;
                for (const auto& [w, c] : nbr[cur]) {
                    if (c == cand || c == prev) {
                        continue;
                    }
                    // At the seed (forward walk) the opposite line direction is not competing.
                    if (cur == seed && dir == 0 && skipped == 0 && c != cand) {
                        ++skipped;
                        continue;
                    }
                    competing = w;
                    break;
                }
                if (weight(cur, cand) < ratio * competing || !in_top2(cand, cur)) {
                    break;
                }
                assigned[cand] = 1;
                chain.push_back(cand);
                prev = cur;
                cur = cand;
            }
        }
        std::vector<int> line(bwd.rbegin(), bwd.rend());
        line.insert(line.end(), fwd.begin(), fwd.end());
        lines.push_back(std::move(line));
    }
    return lines;
}

/**
 * Line-implicit block-Jacobi preconditioner for A = diag(shift) - J: each line's block-tridiagonal
 * system is factorised exactly (block Thomas, dense LU of the Schur-complement diagonal blocks);
 * couplings between lines (and along non-consecutive line elements) are dropped.
 */
class LineJacobiOperator : public TpetraOperator {
public:
    LineJacobiOperator(Teuchos::RCP<const TpetraMap> map, std::vector<std::vector<int>> lines,
                       int n_local)
        : map_(std::move(map)), lines_(std::move(lines)), n_(n_local) {
        const size_t nn = static_cast<size_t>(n_) * n_;
        int n_elem = 0;
        for (const auto& line : lines_) {
            n_elem += static_cast<int>(line.size());
        }
        dp_.assign(static_cast<size_t>(n_elem), std::vector<double>(nn));
        lower_.assign(static_cast<size_t>(n_elem), std::vector<double>(nn));
        w_.assign(static_cast<size_t>(n_elem), std::vector<double>(nn));
        piv_.assign(static_cast<size_t>(n_elem), std::vector<int>(n_));
        // Element blocks are stored per line position; offset_[l] = first position of line l.
        offset_.resize(lines_.size());
        int pos = 0;
        for (size_t l = 0; l < lines_.size(); ++l) {
            offset_[l] = pos;
            pos += static_cast<int>(lines_[l].size());
        }
    }

    /** Factorise the lines of A = diag(shift) - J. */
    void compute(const ElementBlockJacobian& jac, const std::vector<double>& shift) {
        Teuchos::LAPACK<int, double> lapack;
        Teuchos::BLAS<int, double> blas;
        const int n = n_;
        // Column-major copy of -J(e, c) (+ shift on the diagonal when e == c).
        auto load = [&](int e, int c, std::vector<double>& out) {
            const int s = jac.slot(e, c);
            for (int r = 0; r < n; ++r) {
                for (int k = 0; k < n; ++k) {
                    out[static_cast<size_t>(k) * n + r] = -jac.at(e, s, r, k);
                }
            }
            if (e == c) {
                for (int r = 0; r < n; ++r) {
                    out[static_cast<size_t>(r) * n + r] += shift[static_cast<size_t>(e) * n + r];
                }
            }
        };
        for (size_t l = 0; l < lines_.size(); ++l) {
            const auto& line = lines_[l];
            const int m = static_cast<int>(line.size());
            for (int i = 0; i < m; ++i) {
                const size_t p = static_cast<size_t>(offset_[l] + i);
                std::vector<double>& d = dp_[p];
                load(line[i], line[i], d);
                if (i > 0) {
                    load(line[i], line[i - 1], lower_[p]);
                    // D'_i = D_i - L_i W_{i-1}
                    blas.GEMM(Teuchos::NO_TRANS, Teuchos::NO_TRANS, n, n, n, -1.0, lower_[p].data(),
                              n, w_[p - 1].data(), n, 1.0, d.data(), n);
                }
                int info = 0;
                lapack.GETRF(n, n, d.data(), n, piv_[p].data(), &info);
                if (info != 0) {
                    throw std::runtime_error("PTC line preconditioner: singular line block");
                }
                if (i + 1 < m) {
                    load(line[i], line[i + 1], w_[p]);
                    lapack.GETRS('N', n, n, d.data(), n, piv_[p].data(), w_[p].data(), n, &info);
                }
            }
        }
    }

    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override { return map_; }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override { return map_; }

    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y,
               Teuchos::ETransp mode = Teuchos::NO_TRANS, TpetraScalar alpha = 1.0,
               TpetraScalar beta = 0.0) const override {
        if (mode != Teuchos::NO_TRANS) {
            throw std::logic_error("LineJacobiOperator: transpose apply not supported");
        }
        DGFEM_SCOPED_TIMER("ptc_line_prec_apply");
        Teuchos::LAPACK<int, double> lapack;
        Teuchos::BLAS<int, double> blas;
        const int n = n_;
        auto xv = X.getLocalViewHost(Tpetra::Access::ReadOnly);
        auto yv = Y.getLocalViewHost(Tpetra::Access::ReadWrite);
        const size_t n_rows = xv.extent(0);
        std::vector<double> z(n_rows);
        for (size_t col = 0; col < X.getNumVectors(); ++col) {
            for (size_t l = 0; l < lines_.size(); ++l) {
                const auto& line = lines_[l];
                const int m = static_cast<int>(line.size());
                for (int i = 0; i < m; ++i) {
                    const size_t p = static_cast<size_t>(offset_[l] + i);
                    double* zi = z.data() + static_cast<size_t>(line[i]) * n;
                    for (int r = 0; r < n; ++r) {
                        zi[r] = xv(static_cast<size_t>(line[i]) * n + r, col);
                    }
                    if (i > 0) {
                        const double* zprev = z.data() + static_cast<size_t>(line[i - 1]) * n;
                        blas.GEMV(Teuchos::NO_TRANS, n, n, -1.0, lower_[p].data(), n, zprev, 1, 1.0,
                                  zi, 1);
                    }
                    int info = 0;
                    lapack.GETRS('N', n, 1, dp_[p].data(), n, piv_[p].data(), zi, n, &info);
                }
                for (int i = m - 2; i >= 0; --i) {
                    const size_t p = static_cast<size_t>(offset_[l] + i);
                    double* zi = z.data() + static_cast<size_t>(line[i]) * n;
                    const double* znext = z.data() + static_cast<size_t>(line[i + 1]) * n;
                    blas.GEMV(Teuchos::NO_TRANS, n, n, -1.0, w_[p].data(), n, znext, 1, 1.0, zi, 1);
                }
            }
            for (size_t r = 0; r < n_rows; ++r) {
                yv(r, col) = (beta == 0.0 ? 0.0 : beta * yv(r, col)) + alpha * z[r];
            }
        }
    }

private:
    Teuchos::RCP<const TpetraMap> map_;
    std::vector<std::vector<int>> lines_;
    int n_;
    std::vector<int> offset_;
    std::vector<std::vector<double>> dp_;     ///< LU factors of D'_i (column-major)
    std::vector<std::vector<double>> lower_;  ///< L_i = A(e_i, e_{i-1})
    std::vector<std::vector<double>> w_;      ///< W_i = D'_i^{-1} A(e_i, e_{i+1})
    std::vector<std::vector<int>> piv_;
};

/**
 * Element-block ILU(0) of A = diag(shift) - J on the element adjacency pattern (Persson & Peraire
 * 2008): dense n_local x n_local blocks, no fill outside the block pattern. Elements are
 * eliminated in natural order or, with PTCBlockIluOrdering::MDF, in a greedy Minimum Discarded
 * Fill order (see mdf_order()). All factor storage is indexed by elimination position p
 * (element perm_[p]); natural order is the identity permutation and bit-identical to the
 * unpermuted factorisation. Factor stored in place: strictly lower blocks hold
 * L_ik = A_ik U_kk^{-1}, the diagonal blocks hold U_kk^{-1} (explicit inverse), the strictly
 * upper blocks hold U_ij.
 */
class BlockILU0 final : public TpetraOperator {
public:
    static constexpr int kParallelLevelThreshold = 16;
    static constexpr int kStackVecLimit = 64;

    BlockILU0(const ElementBlockJacobian& pattern, Teuchos::RCP<const TpetraMap> map,
              PTCBlockIluOrdering ordering = PTCBlockIluOrdering::NATURAL, int reorder_age = 1)
        : map_(std::move(map)), n_(pattern.n_local()), ordering_(ordering),
          reorder_age_(reorder_age) {
        std::vector<int> identity(pattern.n_elements());
        for (int e = 0; e < pattern.n_elements(); ++e) {
            identity[e] = e;
        }
        build(pattern, identity);
        const size_t bs = static_cast<size_t>(n_) * n_;
        lwork_ = std::max(1, n_ * 64);
        if (n_ >= kLapackInvertThreshold) {
            Teuchos::LAPACK<int, double> lapack;
            double work_opt = 0.0;
            int info = 0;
            int dummy_piv = 0;
            double dummy_a = 0.0;
            lapack.GETRI(n_, &dummy_a, n_, &dummy_piv, &work_opt, -1, &info);
            if (info == 0 && work_opt >= 1.0) {
                lwork_ = std::max(lwork_, static_cast<int>(work_opt));
            }
        }
        factor_scratch_.for_each_slot([&](FactorScratch& sc) {
            sc.dinv.resize(bs);
            sc.aij.resize(bs);
            sc.prod.resize(bs);
            sc.tmp.resize(bs);
            sc.piv.resize(static_cast<size_t>(n_));
            sc.apply_tmp.resize(static_cast<size_t>(n_));
            sc.lapack_work.resize(static_cast<size_t>(lwork_));
        });
    }

    /** Copy A = diag(shift) - J and factor it (MDF: reorder first when due on fresh J). */
    void compute(const ElementBlockJacobian& jacobian, const std::vector<double>& shift,
                 bool jacobian_refreshed = true) {
        DGFEM_SCOPED_TIMER("ptc_block_ilu_compute");
        if (ordering_ == PTCBlockIluOrdering::MDF &&
            (computes_ == 0 ||
             (jacobian_refreshed && reorder_age_ > 0 && refresh_computes_ % reorder_age_ == 0))) {
            DGFEM_SCOPED_TIMER("ptc_block_ilu_mdf_order");
            build(jacobian, mdf_order(jacobian, shift));
        }
        ++computes_;
        if (jacobian_refreshed || refresh_computes_ == 0) {
            ++refresh_computes_;
        }
        const int n_elem = static_cast<int>(row_.size());
        const size_t bs = static_cast<size_t>(n_) * n_;
        auto load_elem = [&](const int p) {
            const int elem = perm_[p];
            const int n_slots = offsets_[p + 1] - offsets_[p];
            for (int s = 0; s < n_slots; ++s) {
                load_shifted(jacobian, shift, elem, s, block(p, s));
            }
        };
        if (n_elem >= kParallelLevelThreshold) {
            Kokkos::parallel_for("block_ilu_load",
                                 Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, n_elem),
                                 load_elem);
        } else {
            for (int p = 0; p < n_elem; ++p) {
                load_elem(p);
            }
        }
        const int n_levels = static_cast<int>(fwd_level_offsets_.size()) - 1;
        auto factor_idx = [&](const int idx) {
            const int i = fwd_level_elems_[idx];
            FactorScratch& sc = factor_scratch_.local();
            std::size_t u = 0;
            for (const Entry& ik : row_[i]) {
                if (ik.col >= i) {
                    continue;
                }
                // L_ik = A_ik inv(U_kk)
                double* a_ik = block(i, ik.slot);
                std::copy(a_ik, a_ik + bs, sc.tmp.begin());
                gemm_set(sc.tmp.data(), block(ik.col, 0), a_ik);
                // A_ij -= L_ik U_kj for j > k in both patterns (precomputed list, in k order).
                while (u < updates_[i].size() && updates_[i][u].ik == ik.slot) {
                    const Update& up = updates_[i][u];
                    gemm_sub(a_ik, block(ik.col, up.kj), block(i, up.ij));
                    ++u;
                }
            }
            invert(block(i, 0), sc.piv.data(), sc.lapack_work.data(), lwork_);
        };
        const int team_size = std::max(
            1, std::min(static_cast<int>(Kokkos::DefaultHostExecutionSpace().concurrency()), 64));
        if (team_size > 1 && n_elem >= kParallelLevelThreshold) {
            using TeamPolicy = Kokkos::TeamPolicy<Kokkos::DefaultHostExecutionSpace>;
            using MemberType = typename TeamPolicy::member_type;
            FirstError error;
            std::atomic<bool> failed{false};
            Kokkos::parallel_for(
                "block_ilu_factor_wavefront", TeamPolicy(1, team_size),
                [&](const MemberType& team) {
                    for (int lv = 0; lv < n_levels; ++lv) {
                        if (failed.load(std::memory_order_relaxed)) {
                            return;
                        }
                        const int begin = fwd_level_offsets_[lv];
                        const int end = fwd_level_offsets_[lv + 1];
                        Kokkos::parallel_for(
                            Kokkos::TeamThreadRange(team, begin, end), [&](const int idx) {
                                try {
                                    factor_idx(idx);
                                } catch (...) {
                                    failed.store(true, std::memory_order_relaxed);
                                    error.capture(static_cast<std::size_t>(fwd_level_elems_[idx]));
                                }
                            });
                        team.team_barrier();
                    }
                });
            error.rethrow();
        } else {
            for (int lv = 0; lv < n_levels; ++lv) {
                const int begin = fwd_level_offsets_[lv];
                const int end = fwd_level_offsets_[lv + 1];
                for (int idx = begin; idx < end; ++idx) {
                    factor_idx(idx);
                }
            }
        }
    }

    /** Elimination order: position p eliminates element permutation()[p]. */
    [[nodiscard]] const std::vector<int>& permutation() const noexcept { return perm_; }

    /** Strictly single-threaded forward+backward reference sweep (bitwise baseline for tests). */
    void apply_serial_reference(const double* x_ptr, double* y_ptr) const {
        const int n_elem = static_cast<int>(row_.size());
        const int n = n_;
        const size_t bs = static_cast<size_t>(n) * n;
        z_.resize(static_cast<size_t>(n_elem) * n);
        std::vector<double> work(static_cast<size_t>(n));
        for (int i = 0; i < n_elem; ++i) {
            double* zi = &z_[static_cast<size_t>(i) * n];
            const size_t gi = static_cast<size_t>(perm_[i]) * n;
            for (int r = 0; r < n; ++r) {
                zi[r] = x_ptr[gi + r];
            }
            for (int p = lower_offsets_[i]; p < lower_offsets_[i + 1]; ++p) {
                const BlockRef& ref = lower_entries_[p];
                gemv_sub(blocks_.data() + ref.block_offset, &z_[static_cast<size_t>(ref.col) * n],
                         zi);
            }
        }
        for (int i = n_elem - 1; i >= 0; --i) {
            double* zi = &z_[static_cast<size_t>(i) * n];
            for (int p = upper_offsets_[i]; p < upper_offsets_[i + 1]; ++p) {
                const BlockRef& ref = upper_entries_[p];
                gemv_sub(blocks_.data() + ref.block_offset, &z_[static_cast<size_t>(ref.col) * n],
                         zi);
            }
            const double* d = blocks_.data() + static_cast<size_t>(offsets_[i]) * bs;
            gemv_mul(d, zi, work.data());
            std::copy(work.begin(), work.end(), zi);
        }
        for (int i = 0; i < n_elem; ++i) {
            const size_t gi = static_cast<size_t>(perm_[i]) * n;
            const double* zi = &z_[static_cast<size_t>(i) * n];
            for (int r = 0; r < n; ++r) {
                y_ptr[gi + r] = zi[r];
            }
        }
    }

    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y, Teuchos::ETransp mode,
               TpetraScalar alpha, TpetraScalar beta) const override {
        if (mode != Teuchos::NO_TRANS) {
            throw std::logic_error("BlockILU0: transpose apply not supported");
        }
        DGFEM_SCOPED_TIMER("ptc_block_ilu_apply");
        const int n_elem = static_cast<int>(row_.size());
        const int n = n_;
        const size_t bs = static_cast<size_t>(n) * n;
        auto x = X.getLocalViewHost(Tpetra::Access::ReadOnly);
        auto y = Y.getLocalViewHost(Tpetra::Access::ReadWrite);
        z_.resize(static_cast<size_t>(n_elem) * n);
        double* z_ptr = z_.data();
        const double* blocks_ptr = blocks_.data();
        const int* perm_ptr = perm_.data();
        const int* offsets_ptr = offsets_.data();
        const int* lower_off = lower_offsets_.data();
        const BlockRef* lower_ent = lower_entries_.data();
        const int* upper_off = upper_offsets_.data();
        const BlockRef* upper_ent = upper_entries_.data();
        const int* fwd_elems = fwd_level_elems_.data();
        const int* bwd_elems = bwd_level_elems_.data();
        const int n_fwd_levels = static_cast<int>(fwd_level_offsets_.size()) - 1;
        const int n_bwd_levels = static_cast<int>(bwd_level_offsets_.size()) - 1;

        const int team_size = std::max(
            1, std::min(static_cast<int>(Kokkos::DefaultHostExecutionSpace().concurrency()), 64));
        const bool use_team = (team_size > 1 && n_elem >= kParallelLevelThreshold);

        for (size_t col = 0; col < X.getNumVectors(); ++col) {
            if (!use_team) {
                for (int i = 0; i < n_elem; ++i) {
                    double* zi = z_ptr + static_cast<size_t>(i) * n;
                    const size_t gi = static_cast<size_t>(perm_ptr[i]) * n;
                    for (int r = 0; r < n; ++r) {
                        zi[r] = x(gi + r, col);
                    }
                    const int p0 = lower_off[i];
                    const int p1 = lower_off[i + 1];
                    for (int p = p0; p < p1; ++p) {
                        const BlockRef& ref = lower_ent[p];
                        gemv_sub(blocks_ptr + ref.block_offset,
                                 z_ptr + static_cast<size_t>(ref.col) * n, zi);
                    }
                }
                for (int i = n_elem - 1; i >= 0; --i) {
                    double* zi = z_ptr + static_cast<size_t>(i) * n;
                    const int p0 = upper_off[i];
                    const int p1 = upper_off[i + 1];
                    for (int p = p0; p < p1; ++p) {
                        const BlockRef& ref = upper_ent[p];
                        gemv_sub(blocks_ptr + ref.block_offset,
                                 z_ptr + static_cast<size_t>(ref.col) * n, zi);
                    }
                    const double* d = blocks_ptr + static_cast<size_t>(offsets_ptr[i]) * bs;
                    if (n <= kStackVecLimit) {
                        double tmp[kStackVecLimit];
                        gemv_mul(d, zi, tmp);
                        for (int r = 0; r < n; ++r) {
                            zi[r] = tmp[r];
                        }
                    } else {
                        double* tmp = factor_scratch_.local().apply_tmp.data();
                        gemv_mul(d, zi, tmp);
                        for (int r = 0; r < n; ++r) {
                            zi[r] = tmp[r];
                        }
                    }
                }
                for (int i = 0; i < n_elem; ++i) {
                    const size_t gi = static_cast<size_t>(perm_ptr[i]) * n;
                    const double* zi = z_ptr + static_cast<size_t>(i) * n;
                    if (beta == 0.0) {
                        for (int r = 0; r < n; ++r) {
                            y(gi + r, col) = alpha * zi[r];
                        }
                    } else {
                        for (int r = 0; r < n; ++r) {
                            y(gi + r, col) = alpha * zi[r] + beta * y(gi + r, col);
                        }
                    }
                }
                continue;
            }

            // Single Kokkos::TeamPolicy dispatch across all forward + backward DAG levels:
            // eliminates per-level OpenMP fork/join barriers while remaining 100% Kokkos-portable
            // and bitwise identical to the serial sweep.
            using TeamPolicy = Kokkos::TeamPolicy<Kokkos::DefaultHostExecutionSpace>;
            using MemberType = TeamPolicy::member_type;
            const int* fwd_off = fwd_level_offsets_.data();
            const int* bwd_off = bwd_level_offsets_.data();
            Kokkos::parallel_for(
                "block_ilu_apply_wavefront", TeamPolicy(1, team_size), [&](const MemberType& team) {
                    // 1. Pre-gather z_i = x_{perm(i)}.
                    Kokkos::parallel_for(Kokkos::TeamThreadRange(team, 0, n_elem),
                                         [&](const int i) {
                                             double* zi = z_ptr + static_cast<size_t>(i) * n;
                                             const size_t gi = static_cast<size_t>(perm_ptr[i]) * n;
                                             for (int r = 0; r < n; ++r) {
                                                 zi[r] = x(gi + r, col);
                                             }
                                         });
                    team.team_barrier();

                    // 2. Forward DAG levels: z_i -= sum_{k<i} L_ik z_k.
                    for (int lv = 0; lv < n_fwd_levels; ++lv) {
                        const int begin = fwd_off[lv];
                        const int end = fwd_off[lv + 1];
                        Kokkos::parallel_for(
                            Kokkos::TeamThreadRange(team, begin, end), [&](const int idx) {
                                const int i = fwd_elems[idx];
                                double* zi = z_ptr + static_cast<size_t>(i) * n;
                                const int p0 = lower_off[i];
                                const int p1 = lower_off[i + 1];
                                for (int p = p0; p < p1; ++p) {
                                    const BlockRef& ref = lower_ent[p];
                                    gemv_sub(blocks_ptr + ref.block_offset,
                                             z_ptr + static_cast<size_t>(ref.col) * n, zi);
                                }
                            });
                        team.team_barrier();
                    }

                    // 3. Backward DAG levels: z_i = inv(U_ii) (z_i - sum_{j>i} U_ij z_j).
                    for (int lv = 0; lv < n_bwd_levels; ++lv) {
                        const int begin = bwd_off[lv];
                        const int end = bwd_off[lv + 1];
                        Kokkos::parallel_for(
                            Kokkos::TeamThreadRange(team, begin, end), [&](const int idx) {
                                const int i = bwd_elems[idx];
                                double* zi = z_ptr + static_cast<size_t>(i) * n;
                                const int p0 = upper_off[i];
                                const int p1 = upper_off[i + 1];
                                for (int p = p0; p < p1; ++p) {
                                    const BlockRef& ref = upper_ent[p];
                                    gemv_sub(blocks_ptr + ref.block_offset,
                                             z_ptr + static_cast<size_t>(ref.col) * n, zi);
                                }
                                const double* d =
                                    blocks_ptr + static_cast<size_t>(offsets_ptr[i]) * bs;
                                if (n <= kStackVecLimit) {
                                    double tmp[kStackVecLimit];
                                    gemv_mul(d, zi, tmp);
                                    for (int r = 0; r < n; ++r) {
                                        zi[r] = tmp[r];
                                    }
                                } else {
                                    double* tmp = factor_scratch_.local().apply_tmp.data();
                                    gemv_mul(d, zi, tmp);
                                    for (int r = 0; r < n; ++r) {
                                        zi[r] = tmp[r];
                                    }
                                }
                            });
                        team.team_barrier();
                    }

                    // 4. Scatter y_{perm(i)} = alpha * z_i + beta * y_{perm(i)}.
                    Kokkos::parallel_for(
                        Kokkos::TeamThreadRange(team, 0, n_elem), [&](const int i) {
                            const size_t gi = static_cast<size_t>(perm_ptr[i]) * n;
                            const double* zi = z_ptr + static_cast<size_t>(i) * n;
                            if (beta == 0.0) {
                                for (int r = 0; r < n; ++r) {
                                    y(gi + r, col) = alpha * zi[r];
                                }
                            } else {
                                for (int r = 0; r < n; ++r) {
                                    y(gi + r, col) = alpha * zi[r] + beta * y(gi + r, col);
                                }
                            }
                        });
                });
        }
    }

    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override { return map_; }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override { return map_; }

private:
    struct Entry {
        int col;
        int slot;
    };
    struct BlockRef {
        int col;
        size_t block_offset;
    };
    struct Update {
        int ik;
        int ij;
        int kj;
    };
    struct FactorScratch {
        std::vector<double> dinv;
        std::vector<double> aij;
        std::vector<double> prod;
        std::vector<double> tmp;
        std::vector<int> piv;
        std::vector<double> apply_tmp;
        std::vector<double> lapack_work;
    };
    static constexpr int kLapackInvertThreshold = 36;

    /** Symbolic structure + DAG wavefront levels for elimination order perm. */
    void build(const ElementBlockJacobian& pattern, std::vector<int> perm) {
        const int n_elem = pattern.n_elements();
        const size_t bs = static_cast<size_t>(n_) * n_;
        perm_ = std::move(perm);
        std::vector<int> pos(n_elem);
        for (int p = 0; p < n_elem; ++p) {
            pos[perm_[p]] = p;
        }
        row_.assign(n_elem, {});
        offsets_.assign(n_elem + 1, 0);
        for (int p = 0; p < n_elem; ++p) {
            offsets_[p + 1] =
                offsets_[p] + static_cast<int>(pattern.column_elements(perm_[p]).size());
        }
        blocks_.assign(static_cast<size_t>(offsets_[n_elem]) * bs, 0.0);
        updates_.assign(n_elem, {});
        lower_offsets_.assign(n_elem + 1, 0);
        upper_offsets_.assign(n_elem + 1, 0);
        lower_entries_.clear();
        upper_entries_.clear();
        for (int i = 0; i < n_elem; ++i) {
            const auto& cols = pattern.column_elements(perm_[i]);
            for (int s = 0; s < static_cast<int>(cols.size()); ++s) {
                row_[i].push_back({pos[cols[s]], s});
            }
            std::sort(row_[i].begin(), row_[i].end(),
                      [](const Entry& a, const Entry& b) { return a.col < b.col; });
            for (const Entry& ik : row_[i]) {
                if (ik.col < i) {
                    lower_entries_.push_back(
                        {ik.col, static_cast<size_t>(offsets_[i] + ik.slot) * bs});
                    const int k = ik.col;
                    for (const Entry& ij : row_[i]) {
                        if (ij.col <= k) {
                            continue;
                        }
                        const int kj = pattern.slot(perm_[k], perm_[ij.col]);
                        if (kj >= 0) {
                            updates_[i].push_back({ik.slot, ij.slot, kj});
                        }
                    }
                } else if (ik.col > i) {
                    upper_entries_.push_back(
                        {ik.col, static_cast<size_t>(offsets_[i] + ik.slot) * bs});
                }
            }
            lower_offsets_[i + 1] = static_cast<int>(lower_entries_.size());
            upper_offsets_[i + 1] = static_cast<int>(upper_entries_.size());
        }

        // Forward DAG levels: level[i] = max_{k < i, (i,k) in row[i]} (level[k] + 1).
        std::vector<int> fwd_lvl(n_elem, 0);
        int max_fwd = 0;
        for (int i = 0; i < n_elem; ++i) {
            int lv = 0;
            for (int p = lower_offsets_[i]; p < lower_offsets_[i + 1]; ++p) {
                lv = std::max(lv, fwd_lvl[lower_entries_[p].col] + 1);
            }
            fwd_lvl[i] = lv;
            max_fwd = std::max(max_fwd, lv);
        }
        const int n_fwd = n_elem > 0 ? max_fwd + 1 : 0;
        fwd_level_offsets_.assign(static_cast<size_t>(n_fwd) + 1, 0);
        for (int i = 0; i < n_elem; ++i) {
            ++fwd_level_offsets_[fwd_lvl[i] + 1];
        }
        for (int lv = 0; lv < n_fwd; ++lv) {
            fwd_level_offsets_[lv + 1] += fwd_level_offsets_[lv];
        }
        fwd_level_elems_.resize(n_elem);
        {
            std::vector<int> cursor = fwd_level_offsets_;
            for (int i = 0; i < n_elem; ++i) {
                fwd_level_elems_[cursor[fwd_lvl[i]]++] = i;
            }
        }

        // Backward DAG levels: level[i] = max_{j > i, (i,j) in row[i]} (level[j] + 1).
        std::vector<int> bwd_lvl(n_elem, 0);
        int max_bwd = 0;
        for (int i = n_elem - 1; i >= 0; --i) {
            int lv = 0;
            for (int p = upper_offsets_[i]; p < upper_offsets_[i + 1]; ++p) {
                lv = std::max(lv, bwd_lvl[upper_entries_[p].col] + 1);
            }
            bwd_lvl[i] = lv;
            max_bwd = std::max(max_bwd, lv);
        }
        const int n_bwd = n_elem > 0 ? max_bwd + 1 : 0;
        bwd_level_offsets_.assign(static_cast<size_t>(n_bwd) + 1, 0);
        for (int i = 0; i < n_elem; ++i) {
            ++bwd_level_offsets_[bwd_lvl[i] + 1];
        }
        for (int lv = 0; lv < n_bwd; ++lv) {
            bwd_level_offsets_[lv + 1] += bwd_level_offsets_[lv];
        }
        bwd_level_elems_.resize(n_elem);
        {
            std::vector<int> cursor = bwd_level_offsets_;
            for (int i = n_elem - 1; i >= 0; --i) {
                bwd_level_elems_[cursor[bwd_lvl[i]]++] = i;
            }
        }
    }

    /** dst = A(e, slot s) = (s == 0 ? diag(shift_e) : 0) - J(e, s), row-major. */
    void load_shifted(const ElementBlockJacobian& jacobian, const std::vector<double>& shift, int e,
                      int s, double* dst) const {
        const double* src = jacobian.block_data(e, s);
        const size_t bs = static_cast<size_t>(n_) * n_;
        for (size_t idx = 0; idx < bs; ++idx) {
            dst[idx] = -src[idx];
        }
        if (s == 0) {
            const size_t row0 = static_cast<size_t>(e) * n_;
            for (int r = 0; r < n_; ++r) {
                dst[static_cast<size_t>(r) * n_ + r] += shift[row0 + r];
            }
        }
    }

    /**
     * Greedy Minimum Discarded Fill ordering (Persson & Peraire 2008, Sec. 4.2). Element weight
     * computation (invert + GEMM per neighbour block) is Kokkos-parallel across elements using
     * pre-sized per-thread scratch; the greedy pass stays deterministic and serial.
     */
    std::vector<int> mdf_order(const ElementBlockJacobian& jacobian,
                               const std::vector<double>& shift) {
        const int n_elem = jacobian.n_elements();
        // weight[e][s] = C_{e, col(e,s)} (s > 0). Pre-allocated serially before parallel loop.
        std::vector<std::vector<double>> weight(n_elem);
        for (int e = 0; e < n_elem; ++e) {
            weight[e].assign(jacobian.column_elements(e).size(), 0.0);
        }
        auto compute_elem_weights = [&](const int e) {
            FactorScratch& sc = factor_scratch_.local();
            const int ns = static_cast<int>(weight[e].size());
            load_shifted(jacobian, shift, e, 0, sc.dinv.data());
            invert(sc.dinv.data(), sc.piv.data(), sc.lapack_work.data(), lwork_);
            for (int s = 1; s < ns; ++s) {
                load_shifted(jacobian, shift, e, s, sc.aij.data());
                gemm_set(sc.dinv.data(), sc.aij.data(), sc.prod.data());
                double f = 0.0;
                for (double v : sc.prod) {
                    f += v * v;
                }
                weight[e][s] = std::sqrt(f);
            }
        };
        if (n_elem >= kParallelLevelThreshold) {
            FirstError error;
            Kokkos::parallel_for("block_ilu_mdf_weights",
                                 Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, n_elem),
                                 [&](const int e) {
                                     try {
                                         compute_elem_weights(e);
                                     } catch (...) {
                                         error.capture(static_cast<std::size_t>(e));
                                     }
                                 });
            error.rethrow();
        } else {
            for (int e = 0; e < n_elem; ++e) {
                compute_elem_weights(e);
            }
        }
        std::vector<char> done(n_elem, 0);
        auto fill_of = [&](int m) {
            const auto& cols = jacobian.column_elements(m);
            double sum = 0.0;
            for (size_t a = 1; a < cols.size(); ++a) {
                const int j = cols[a];
                if (done[j] != 0) {
                    continue;
                }
                const int jm = jacobian.slot(j, m);
                const double c_jm = jm > 0 ? weight[j][jm] : 0.0;
                if (c_jm == 0.0) {
                    continue;
                }
                for (size_t b = 1; b < cols.size(); ++b) {
                    const int k = cols[b];
                    if (k == j || done[k] != 0 || jacobian.slot(j, k) >= 0) {
                        continue;
                    }
                    const double f = c_jm * weight[m][b];
                    sum += f * f;
                }
            }
            return std::sqrt(sum);
        };
        std::vector<double> d(n_elem);
        std::set<std::pair<double, int>> queue;
        for (int e = 0; e < n_elem; ++e) {
            d[e] = fill_of(e);
            queue.insert(std::make_pair(d[e], e));
        }
        std::vector<int> perm;
        perm.reserve(n_elem);
        while (!queue.empty()) {
            const int m = queue.begin()->second;
            queue.erase(queue.begin());
            done[m] = 1;
            perm.push_back(m);
            for (const int j : jacobian.column_elements(m)) {
                if (done[j] != 0) {
                    continue;
                }
                queue.erase(std::make_pair(d[j], j));
                d[j] = fill_of(j);
                queue.insert(std::make_pair(d[j], j));
            }
        }
        return perm;
    }

    double* block(int e, int s) { return &blocks_[static_cast<size_t>(offsets_[e] + s) * n_ * n_]; }
    [[nodiscard]] const double* block(int e, int s) const {
        return &blocks_[static_cast<size_t>(offsets_[e] + s) * n_ * n_];
    }
    /** C = A B (row-major n x n). */
    void gemm_set(const double* a, const double* b, double* c) const noexcept {
        if (n_ >= kLapackInvertThreshold) {
            Teuchos::BLAS<int, double> blas;
            blas.GEMM(Teuchos::NO_TRANS, Teuchos::NO_TRANS, n_, n_, n_, 1.0, b, n_, a, n_, 0.0, c,
                      n_);
            return;
        }
        std::fill(c, c + static_cast<size_t>(n_) * n_, 0.0);
        gemm_acc(a, b, c, 1.0);
    }
    /** C -= A B. */
    void gemm_sub(const double* a, const double* b, double* c) const noexcept {
        gemm_acc(a, b, c, -1.0);
    }
    /** Row-major C += sign * A * B (BLAS DGEMM for n >= 36, 4-row blocked below). */
    void gemm_acc(const double* a, const double* b, double* c, double sign) const noexcept {
        const int n = n_;
        if (n >= kLapackInvertThreshold) {
            Teuchos::BLAS<int, double> blas;
            blas.GEMM(Teuchos::NO_TRANS, Teuchos::NO_TRANS, n, n, n, sign, b, n, a, n, 1.0, c, n);
            return;
        }
        int r = 0;
        for (; r + 3 < n; r += 4) {
            double* c0 = c + static_cast<size_t>(r) * n;
            double* c1 = c0 + n;
            double* c2 = c1 + n;
            double* c3 = c2 + n;
            const double* a0 = a + static_cast<size_t>(r) * n;
            const double* a1 = a0 + n;
            const double* a2 = a1 + n;
            const double* a3 = a2 + n;
            for (int k = 0; k < n; ++k) {
                const double s0 = sign * a0[k];
                const double s1 = sign * a1[k];
                const double s2 = sign * a2[k];
                const double s3 = sign * a3[k];
                const double* bk = b + static_cast<size_t>(k) * n;
                for (int j = 0; j < n; ++j) {
                    const double bkj = bk[j];
                    c0[j] += s0 * bkj;
                    c1[j] += s1 * bkj;
                    c2[j] += s2 * bkj;
                    c3[j] += s3 * bkj;
                }
            }
        }
        for (; r < n; ++r) {
            double* cr = c + static_cast<size_t>(r) * n;
            const double* ar = a + static_cast<size_t>(r) * n;
            for (int k = 0; k < n; ++k) {
                const double ark = sign * ar[k];
                const double* bk = b + static_cast<size_t>(k) * n;
                for (int j = 0; j < n; ++j) {
                    cr[j] += ark * bk[j];
                }
            }
        }
    }
    /** y -= A x: BLAS DGEMV (row-major A == col-major A^T) for n >= 36, 4-row unroll below. */
    void gemv_sub(const double* __restrict__ a, const double* __restrict__ x,
                  double* __restrict__ y) const noexcept {
        const int n = n_;
        if (n >= kLapackInvertThreshold) {
            Teuchos::BLAS<int, double> blas;
            blas.GEMV(Teuchos::TRANS, n, n, -1.0, a, n, x, 1, 1.0, y, 1);
            return;
        }
        int r = 0;
        for (; r + 3 < n; r += 4) {
            const double* __restrict__ r0 = a + static_cast<size_t>(r) * n;
            const double* __restrict__ r1 = r0 + n;
            const double* __restrict__ r2 = r1 + n;
            const double* __restrict__ r3 = r2 + n;
            double s0 = 0.0;
            double s1 = 0.0;
            double s2 = 0.0;
            double s3 = 0.0;
            for (int c = 0; c < n; ++c) {
                const double xc = x[c];
                s0 += r0[c] * xc;
                s1 += r1[c] * xc;
                s2 += r2[c] * xc;
                s3 += r3[c] * xc;
            }
            y[r] -= s0;
            y[r + 1] -= s1;
            y[r + 2] -= s2;
            y[r + 3] -= s3;
        }
        for (; r < n; ++r) {
            double acc = 0.0;
            const double* __restrict__ ar = a + static_cast<size_t>(r) * n;
            for (int c = 0; c < n; ++c) {
                acc += ar[c] * x[c];
            }
            y[r] -= acc;
        }
    }
    /** y = A x: BLAS DGEMV (row-major A == col-major A^T) for n >= 36, 4-row unroll below. */
    void gemv_mul(const double* __restrict__ a, const double* __restrict__ x,
                  double* __restrict__ y) const noexcept {
        const int n = n_;
        if (n >= kLapackInvertThreshold) {
            Teuchos::BLAS<int, double> blas;
            blas.GEMV(Teuchos::TRANS, n, n, 1.0, a, n, x, 1, 0.0, y, 1);
            return;
        }
        int r = 0;
        for (; r + 3 < n; r += 4) {
            const double* __restrict__ r0 = a + static_cast<size_t>(r) * n;
            const double* __restrict__ r1 = r0 + n;
            const double* __restrict__ r2 = r1 + n;
            const double* __restrict__ r3 = r2 + n;
            double s0 = 0.0;
            double s1 = 0.0;
            double s2 = 0.0;
            double s3 = 0.0;
            for (int c = 0; c < n; ++c) {
                const double xc = x[c];
                s0 += r0[c] * xc;
                s1 += r1[c] * xc;
                s2 += r2[c] * xc;
                s3 += r3[c] * xc;
            }
            y[r] = s0;
            y[r + 1] = s1;
            y[r + 2] = s2;
            y[r + 3] = s3;
        }
        for (; r < n; ++r) {
            double acc = 0.0;
            const double* __restrict__ ar = a + static_cast<size_t>(r) * n;
            for (int c = 0; c < n; ++c) {
                acc += ar[c] * x[c];
            }
            y[r] = acc;
        }
    }
    /** In-place dense inverse: LAPACK GETRF+GETRI for n >= 36 (row-major A is col-major A^T,
     *  so (A^T)^{-1} = (A^{-1})^T in-place without transpose), Gauss-Jordan for smaller blocks. */
    void invert(double* a, int* piv, double* lapack_work, int lwork) const {
        if (n_ >= kLapackInvertThreshold) {
            Teuchos::LAPACK<int, double> lapack;
            int info = 0;
            lapack.GETRF(n_, n_, a, n_, piv, &info);
            if (info != 0) {
                throw std::runtime_error("BlockILU0: singular diagonal block");
            }
            lapack.GETRI(n_, a, n_, piv, lapack_work, lwork, &info);
            if (info != 0) {
                throw std::runtime_error("BlockILU0: singular diagonal block");
            }
            return;
        }
        invert_gauss_jordan(a, piv);
    }

    /** In-place Gauss-Jordan inverse with partial pivoting (thread-safe with caller piv buffer). */
    void invert_gauss_jordan(double* a, int* piv) const {
        const int n = n_;
        for (int c = 0; c < n; ++c) {
            int p = c;
            double best = std::abs(a[static_cast<size_t>(c) * n + c]);
            for (int r = c + 1; r < n; ++r) {
                const double v = std::abs(a[static_cast<size_t>(r) * n + c]);
                if (v > best) {
                    best = v;
                    p = r;
                }
            }
            if (!(best > 0.0)) {
                throw std::runtime_error("BlockILU0: singular diagonal block");
            }
            piv[c] = p;
            if (p != c) {
                std::swap_ranges(a + static_cast<size_t>(c) * n, a + static_cast<size_t>(c + 1) * n,
                                 a + static_cast<size_t>(p) * n);
            }
            double* ac = a + static_cast<size_t>(c) * n;
            const double inv = 1.0 / ac[c];
            ac[c] = 1.0;
            for (int j = 0; j < n; ++j) {
                ac[j] *= inv;
            }
            for (int r = 0; r < n; ++r) {
                if (r == c) {
                    continue;
                }
                double* ar = a + static_cast<size_t>(r) * n;
                const double f = ar[c];
                if (f == 0.0) {
                    continue;
                }
                ar[c] = 0.0;
                for (int j = 0; j < n; ++j) {
                    ar[j] -= f * ac[j];
                }
            }
        }
        for (int c = n - 1; c >= 0; --c) {
            if (piv[c] != c) {
                for (int r = 0; r < n; ++r) {
                    std::swap(a[static_cast<size_t>(r) * n + c],
                              a[static_cast<size_t>(r) * n + piv[c]]);
                }
            }
        }
    }

    Teuchos::RCP<const TpetraMap> map_;
    int n_;
    int lwork_ = 1;
    PTCBlockIluOrdering ordering_;
    int reorder_age_;
    int computes_ = 0;
    int refresh_computes_ = 0;
    std::vector<int> perm_;  ///< perm_[p] = element eliminated at position p
    std::vector<std::vector<Entry>> row_;
    std::vector<int> offsets_;
    std::vector<std::vector<Update>> updates_;
    std::vector<int> lower_offsets_;
    std::vector<BlockRef> lower_entries_;
    std::vector<int> upper_offsets_;
    std::vector<BlockRef> upper_entries_;
    std::vector<int> fwd_level_offsets_;
    std::vector<int> fwd_level_elems_;
    std::vector<int> bwd_level_offsets_;
    std::vector<int> bwd_level_elems_;
    std::vector<double> blocks_;
    mutable PerThreadScratch<FactorScratch> factor_scratch_;
    mutable std::vector<double> z_;
};

/**
 * Modal indices (within an element) of the coarse space of the two-level preconditioner. The
 * basis is orthonormal and hierarchical with mode 0 the constant. Level 0: {0}. Level 1: the
 * tensor-degree <= 1 modes of the tensor-product Legendre quad basis, whose mode index is
 * j * (p + 1) + i for P_i(x) P_j(y) (legendre.cpp): {1, x, y, xy} = {0, 1, p + 1, p + 2}.
 */
std::vector<int> coarse_modes(int n_basis, int level) {
    if (level == 0) {
        return {0};
    }
    const int q = static_cast<int>(std::lround(std::sqrt(static_cast<double>(n_basis))));
    if (level != 1 || q * q != n_basis || q < 2) {
        throw std::invalid_argument(
            "PTC: block_ilu_coarse_level 1 needs a tensor-Legendre quad basis with p >= 1");
    }
    return {0, 1, q, q + 1};
}

/**
 * Two-level multiplicative preconditioner (Persson & Peraire, SIAM J. Sci. Comput. 30(6), 2008,
 * Sec. 5): for r, x = P A0^{-1} R r, then x += M^{-1} (r - A x) with M the block ILU(0). The
 * restriction R = P^T injects the coarse modes (coarse_modes()) of every element and variable;
 * A0 = R A P is the same block pattern with n_coarse_modes * n_vars blocks, KLU2-factorised at
 * every compute() (symbolic once). Cost per apply: one coarse KLU2 solve, one A apply (CRS) and
 * one block-ILU apply; per refresh: a coarse numeric factorisation.
 */
class TwoLevelCoarseCorrection final : public TpetraOperator {
public:
    TwoLevelCoarseCorrection(const ElementBlockJacobian& pattern, Teuchos::RCP<const TpetraMap> map,
                             Teuchos::RCP<const BlockILU0> fine,
                             Teuchos::RCP<const TpetraCrsMatrix> a, int level)
        : map_(std::move(map)), fine_(std::move(fine)), a_(std::move(a)), n_vars_(pattern.n_vars()),
          n_local_(pattern.n_local()), modes_(coarse_modes(pattern.n_basis(), level)) {
        const int n_elem = pattern.n_elements();
        std::vector<std::vector<int>> adjacency(n_elem);
        for (int e = 0; e < n_elem; ++e) {
            const auto& cols = pattern.column_elements(e);
            adjacency[e].assign(cols.begin() + 1, cols.end());
        }
        coarse_ = ElementBlockJacobian(adjacency, static_cast<int>(modes_.size()), n_vars_);
        n_coarse_local_ = coarse_.n_local();
        fine_index_.resize(n_coarse_local_);
        for (int rc = 0; rc < n_coarse_local_; ++rc) {
            fine_index_[rc] = modes_[rc / n_vars_] * n_vars_ + rc % n_vars_;
        }
        a0_ = coarse_.make_crs_pattern();
        rc_ = Teuchos::rcp(new TpetraMultiVector(a0_->getRowMap(), 1));
        xc_ = Teuchos::rcp(new TpetraMultiVector(a0_->getRowMap(), 1));
        x_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
        res_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
        z_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
        shift_c_.resize(static_cast<size_t>(coarse_.n_dofs()));
    }

    /** A0 = R (diag(shift) - J) P, then KLU2 numeric factorisation (symbolic reused). */
    void compute(const ElementBlockJacobian& jacobian, const std::vector<double>& shift) {
        DGFEM_SCOPED_TIMER("ptc_coarse_compute");
        const int n_elem = coarse_.n_elements();
        for (int e = 0; e < n_elem; ++e) {
            const auto& cols = coarse_.column_elements(e);
            for (int s = 0; s < static_cast<int>(cols.size()); ++s) {
                const int fs = jacobian.slot(e, cols[s]);
                for (int r = 0; r < n_coarse_local_; ++r) {
                    for (int k = 0; k < n_coarse_local_; ++k) {
                        coarse_.at(e, s, r, k) = jacobian.at(e, fs, fine_index_[r], fine_index_[k]);
                    }
                }
            }
            for (int r = 0; r < n_coarse_local_; ++r) {
                shift_c_[static_cast<size_t>(e) * n_coarse_local_ + r] =
                    shift[static_cast<size_t>(e) * n_local_ + fine_index_[r]];
            }
        }
        coarse_.fill_shifted_negative(*a0_, shift_c_);
        if (klu_.is_null()) {
            klu_ = Amesos2::create<TpetraCrsMatrix, TpetraMultiVector>("klu2", a0_, xc_, rc_);
            klu_->symbolicFactorization();
        }
        klu_->numericFactorization();
    }

    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y, Teuchos::ETransp mode,
               TpetraScalar alpha, TpetraScalar beta) const override {
        if (mode != Teuchos::NO_TRANS) {
            throw std::logic_error("TwoLevelCoarseCorrection: transpose apply not supported");
        }
        DGFEM_SCOPED_TIMER("ptc_coarse_apply");
        const int n_elem = coarse_.n_elements();
        const size_t n = static_cast<size_t>(n_elem) * n_local_;
        for (size_t col = 0; col < X.getNumVectors(); ++col) {
            {
                auto xin = X.getLocalViewHost(Tpetra::Access::ReadOnly);
                auto rc = rc_->getLocalViewHost(Tpetra::Access::OverwriteAll);
                auto res = res_->getLocalViewHost(Tpetra::Access::OverwriteAll);
                for (size_t i = 0; i < n; ++i) {
                    res(i, 0) = xin(i, col);
                }
                for (int e = 0; e < n_elem; ++e) {
                    for (int r = 0; r < n_coarse_local_; ++r) {
                        rc(static_cast<size_t>(e) * n_coarse_local_ + r, 0) =
                            xin(static_cast<size_t>(e) * n_local_ + fine_index_[r], col);
                    }
                }
            }
            // Coarse solve, prolongation x = P A0^{-1} R r.
            klu_->solve(xc_.get(), rc_.get());
            {
                auto xc = xc_->getLocalViewHost(Tpetra::Access::ReadOnly);
                auto x = x_->getLocalViewHost(Tpetra::Access::OverwriteAll);
                for (size_t i = 0; i < n; ++i) {
                    x(i, 0) = 0.0;
                }
                for (int e = 0; e < n_elem; ++e) {
                    for (int r = 0; r < n_coarse_local_; ++r) {
                        x(static_cast<size_t>(e) * n_local_ + fine_index_[r], 0) =
                            xc(static_cast<size_t>(e) * n_coarse_local_ + r, 0);
                    }
                }
            }
            // Fine smoothing: x += M^{-1} (r - A x).
            a_->apply(*x_, *res_, Teuchos::NO_TRANS, -1.0, 1.0);
            fine_->apply(*res_, *z_, Teuchos::NO_TRANS, 1.0, 0.0);
            auto x = x_->getLocalViewHost(Tpetra::Access::ReadOnly);
            auto z = z_->getLocalViewHost(Tpetra::Access::ReadOnly);
            auto y = Y.getLocalViewHost(Tpetra::Access::ReadWrite);
            for (size_t i = 0; i < n; ++i) {
                const double v = x(i, 0) + z(i, 0);
                y(i, col) = beta == 0.0 ? alpha * v : alpha * v + beta * y(i, col);
            }
        }
    }

    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override { return map_; }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override { return map_; }

private:
    Teuchos::RCP<const TpetraMap> map_;
    Teuchos::RCP<const BlockILU0> fine_;
    Teuchos::RCP<const TpetraCrsMatrix> a_;
    int n_vars_;
    int n_local_;
    std::vector<int> modes_;
    int n_coarse_local_ = 0;
    std::vector<int> fine_index_;  ///< coarse local DOF -> fine local DOF (mode * n_vars + v)
    ElementBlockJacobian coarse_;
    std::vector<double> shift_c_;
    Teuchos::RCP<TpetraCrsMatrix> a0_;
    Teuchos::RCP<Amesos2::Solver<TpetraCrsMatrix, TpetraMultiVector>> klu_;
    Teuchos::RCP<TpetraMultiVector> rc_;
    Teuchos::RCP<TpetraMultiVector> xc_;
    Teuchos::RCP<TpetraMultiVector> x_;
    Teuchos::RCP<TpetraMultiVector> res_;
    Teuchos::RCP<TpetraMultiVector> z_;
};

/**
 * Modal indices (within an element) of the tensor order-q subspace Q_q of the tensor-Legendre
 * quad basis with n_basis = (p + 1)^2 modes: P_i(x) P_j(y), i, j <= q, mode j * (p + 1) + i.
 * q = p returns the identity ordering.
 */
std::vector<int> tensor_order_modes(int n_basis, int q) {
    const int np1 = static_cast<int>(std::lround(std::sqrt(static_cast<double>(n_basis))));
    if (np1 * np1 != n_basis || q < 0 || q >= np1) {
        throw std::invalid_argument("PTC: pmg needs a tensor-Legendre quad basis");
    }
    std::vector<int> modes;
    for (int j = 0; j <= q; ++j) {
        for (int i = 0; i <= q; ++i) {
            modes.push_back(j * np1 + i);
        }
    }
    return modes;
}

/**
 * Linear p-multigrid V-cycle preconditioner (Fidkowski, Oliver, Lu & Darmofal, JCP 207 (2005);
 * Diosady & Darmofal, JCP 228 (2009)) for A = diag(shift) - J. Levels l = 0..p hold the tensor
 * orders q = p - l. The orthonormal hierarchical basis makes the restriction R_q an injection of
 * the Q_q modes and the prolongation P_q = R_q^T, so the Galerkin operator R_q A P_q is the
 * sub-block extraction of the fine element blocks (no triple products). Level 0 reuses the fine
 * CRS matrix and block ILU(0); each coarser level has its own CRS matrix and block ILU(0) (same
 * ordering setting). Smoother: block-ILU Richardson x += M_q^{-1} (b - A_q x). Coarsest level
 * (q = 0): coarse_gmres_iters > 0 => M_0-preconditioned GMRES to coarse_tol (makes the
 * preconditioner nonlinear: the outer solver must be flexible GMRES); 0 => 10 Richardson sweeps.
 */
class PMultigridPreconditioner final : public TpetraOperator {
public:
    PMultigridPreconditioner(const ElementBlockJacobian& pattern, Teuchos::RCP<const TpetraMap> map,
                             Teuchos::RCP<const BlockILU0> fine_ilu,
                             Teuchos::RCP<const TpetraCrsMatrix> fine_a,
                             const PseudoTransientConfig& config)
        : n_vars_(pattern.n_vars()), n_fine_local_(pattern.n_local()), pre_(config.pmg_pre_smooth),
          post_(config.pmg_post_smooth), coarse_iters_(config.pmg_coarse_gmres_iters),
          coarse_tol_(config.pmg_coarse_tol) {
        const int n_basis = pattern.n_basis();
        const int np1 = static_cast<int>(std::lround(std::sqrt(static_cast<double>(n_basis))));
        tensor_order_modes(n_basis, 0);  // validates the basis
        const int p = np1 - 1;
        const int n_elem = pattern.n_elements();
        std::vector<std::vector<int>> adjacency(n_elem);
        for (int e = 0; e < n_elem; ++e) {
            const auto& cols = pattern.column_elements(e);
            adjacency[e].assign(cols.begin() + 1, cols.end());
        }
        levels_.resize(static_cast<size_t>(p) + 1);
        for (int l = 0; l <= p; ++l) {
            Level& lev = levels_[l];
            const std::vector<int> modes = tensor_order_modes(n_basis, p - l);
            if (l == 0) {
                lev.map = map;
                lev.a = fine_a;
                lev.ilu = fine_ilu;
                lev.n_local = n_fine_local_;
            } else {
                lev.block =
                    ElementBlockJacobian(adjacency, static_cast<int>(modes.size()), n_vars_);
                lev.n_local = lev.block.n_local();
                lev.a_own = lev.block.make_crs_pattern();
                lev.a = lev.a_own;
                lev.map = lev.a_own->getRowMap();
                lev.ilu_own = Teuchos::rcp(new BlockILU0(
                    lev.block, lev.map, config.block_ilu_ordering, config.block_ilu_reorder_age));
                lev.ilu = lev.ilu_own;
                lev.shift.resize(static_cast<size_t>(lev.block.n_dofs()));
            }
            lev.fine_index.resize(lev.n_local);
            for (int rc = 0; rc < lev.n_local; ++rc) {
                lev.fine_index[rc] = modes[rc / n_vars_] * n_vars_ + rc % n_vars_;
            }
            lev.b = Teuchos::rcp(new TpetraMultiVector(lev.map, 1));
            lev.x = Teuchos::rcp(new TpetraMultiVector(lev.map, 1));
            lev.r = Teuchos::rcp(new TpetraMultiVector(lev.map, 1));
            lev.z = Teuchos::rcp(new TpetraMultiVector(lev.map, 1));
        }
        // to_parent[rc]: local index of level-l DOF rc inside level l-1 (both subsets of fine).
        for (int l = 1; l <= p; ++l) {
            std::vector<int> fine_to_parent(n_fine_local_, -1);
            const auto& parent = levels_[l - 1].fine_index;
            for (int i = 0; i < static_cast<int>(parent.size()); ++i) {
                fine_to_parent[parent[i]] = i;
            }
            Level& lev = levels_[l];
            lev.to_parent.resize(lev.n_local);
            for (int rc = 0; rc < lev.n_local; ++rc) {
                lev.to_parent[rc] = fine_to_parent[lev.fine_index[rc]];
            }
        }
    }

    /** Level operators R_q (diag(shift) - J) P_q and their block ILU(0) (fine level: by caller). */
    void compute(const ElementBlockJacobian& jacobian, const std::vector<double>& shift) {
        DGFEM_SCOPED_TIMER("ptc_pmg_compute");
        for (size_t l = 1; l < levels_.size(); ++l) {
            Level& lev = levels_[l];
            const int n_elem = lev.block.n_elements();
            const int nl = lev.n_local;
            for (int e = 0; e < n_elem; ++e) {
                const auto& cols = lev.block.column_elements(e);
                for (int s = 0; s < static_cast<int>(cols.size()); ++s) {
                    const int fs = jacobian.slot(e, cols[s]);
                    for (int r = 0; r < nl; ++r) {
                        for (int k = 0; k < nl; ++k) {
                            lev.block.at(e, s, r, k) =
                                jacobian.at(e, fs, lev.fine_index[r], lev.fine_index[k]);
                        }
                    }
                }
                for (int r = 0; r < nl; ++r) {
                    lev.shift[static_cast<size_t>(e) * nl + r] =
                        shift[static_cast<size_t>(e) * n_fine_local_ + lev.fine_index[r]];
                }
            }
            lev.block.fill_shifted_negative(*lev.a_own, lev.shift);
            lev.ilu_own->compute(lev.block, lev.shift);
        }
    }

    /** True when the coarse solve is a Krylov iteration (outer solver must be flexible). */
    [[nodiscard]] bool nonlinear() const noexcept { return coarse_iters_ > 0; }

    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y, Teuchos::ETransp mode,
               TpetraScalar alpha, TpetraScalar beta) const override {
        if (mode != Teuchos::NO_TRANS) {
            throw std::logic_error("PMultigridPreconditioner: transpose apply not supported");
        }
        DGFEM_SCOPED_TIMER("ptc_pmg_apply");
        const Level& top = levels_[0];
        const size_t n = X.getLocalLength();
        for (size_t col = 0; col < X.getNumVectors(); ++col) {
            {
                auto xin = X.getLocalViewHost(Tpetra::Access::ReadOnly);
                auto b = top.b->getLocalViewHost(Tpetra::Access::OverwriteAll);
                for (size_t i = 0; i < n; ++i) {
                    b(i, 0) = xin(i, col);
                }
            }
            vcycle(0);
            auto x = top.x->getLocalViewHost(Tpetra::Access::ReadOnly);
            auto y = Y.getLocalViewHost(Tpetra::Access::ReadWrite);
            for (size_t i = 0; i < n; ++i) {
                y(i, col) = beta == 0.0 ? alpha * x(i, 0) : alpha * x(i, 0) + beta * y(i, col);
            }
        }
    }

    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override {
        return levels_[0].map;
    }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override {
        return levels_[0].map;
    }

private:
    struct Level {
        Teuchos::RCP<const TpetraMap> map;
        Teuchos::RCP<const TpetraCrsMatrix> a;
        Teuchos::RCP<const BlockILU0> ilu;
        Teuchos::RCP<TpetraCrsMatrix> a_own;
        Teuchos::RCP<BlockILU0> ilu_own;
        ElementBlockJacobian block;
        std::vector<double> shift;
        int n_local = 0;
        std::vector<int> fine_index;  ///< level local DOF -> fine local DOF (mode * n_vars + v)
        std::vector<int> to_parent;   ///< level local DOF -> level l-1 local DOF
        Teuchos::RCP<TpetraMultiVector> b, x, r, z;
    };

    /** x += M^{-1} (b - A x); with x == 0 on entry (first sweep) x = M^{-1} b. */
    void smooth(const Level& lev, int sweeps, bool zero_guess) const {
        for (int s = 0; s < sweeps; ++s) {
            if (zero_guess && s == 0) {
                lev.ilu->apply(*lev.b, *lev.x, Teuchos::NO_TRANS, 1.0, 0.0);
                continue;
            }
            lev.r->assign(*lev.b);
            lev.a->apply(*lev.x, *lev.r, Teuchos::NO_TRANS, -1.0, 1.0);
            lev.ilu->apply(*lev.r, *lev.z, Teuchos::NO_TRANS, 1.0, 0.0);
            lev.x->update(1.0, *lev.z, 1.0);
        }
    }

    /** Coarsest level: x ~ A_0^{-1} b (GMRES or fixed Richardson sweeps), zero initial guess. */
    void coarse_solve(const Level& lev) const {
        lev.x->putScalar(0.0);
        if (coarse_iters_ <= 0) {
            smooth(lev, 10, true);
            return;
        }
        Teuchos::Array<double> bn(1);
        lev.b->norm2(bn());
        if (!(bn[0] > 0.0)) {
            return;
        }
        using LinearProblem = Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        using SolverManager =
            Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        auto problem = Teuchos::rcp(new LinearProblem(
            Teuchos::rcp_implicit_cast<const TpetraOperator>(lev.a), lev.x, lev.b));
        problem->setRightPrec(Teuchos::rcp_implicit_cast<const TpetraOperator>(lev.ilu));
        if (!problem->setProblem()) {
            throw std::runtime_error("PTC pmg: coarse Belos setProblem failed");
        }
        auto params = Teuchos::rcp(new Teuchos::ParameterList());
        params->set("Maximum Iterations", coarse_iters_);
        params->set("Num Blocks", coarse_iters_);
        params->set("Convergence Tolerance", coarse_tol_);
        SolverManager manager(problem, params);
        manager.solve();  // inexact by design: any achieved reduction is acceptable
    }

    void vcycle(size_t l) const {
        const Level& lev = levels_[l];
        if (l + 1 == levels_.size()) {
            coarse_solve(lev);
            return;
        }
        // Pre-smoothing from a zero initial guess.
        if (pre_ > 0) {
            smooth(lev, pre_, true);
        } else {
            lev.x->putScalar(0.0);
        }
        // Restrict the residual: b_c = R (b - A x).
        lev.r->assign(*lev.b);
        lev.a->apply(*lev.x, *lev.r, Teuchos::NO_TRANS, -1.0, 1.0);
        const Level& c = levels_[l + 1];
        const int n_elem = static_cast<int>(lev.x->getLocalLength()) / lev.n_local;
        {
            auto r = lev.r->getLocalViewHost(Tpetra::Access::ReadOnly);
            auto bc = c.b->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (int e = 0; e < n_elem; ++e) {
                for (int rc = 0; rc < c.n_local; ++rc) {
                    bc(static_cast<size_t>(e) * c.n_local + rc, 0) =
                        r(static_cast<size_t>(e) * lev.n_local + c.to_parent[rc], 0);
                }
            }
        }
        vcycle(l + 1);
        // Prolongate the correction: x += P x_c.
        {
            auto xc = c.x->getLocalViewHost(Tpetra::Access::ReadOnly);
            auto x = lev.x->getLocalViewHost(Tpetra::Access::ReadWrite);
            for (int e = 0; e < n_elem; ++e) {
                for (int rc = 0; rc < c.n_local; ++rc) {
                    x(static_cast<size_t>(e) * lev.n_local + c.to_parent[rc], 0) +=
                        xc(static_cast<size_t>(e) * c.n_local + rc, 0);
                }
            }
        }
        smooth(lev, post_, false);
    }

    int n_vars_;
    int n_fine_local_;
    int pre_;
    int post_;
    int coarse_iters_;
    double coarse_tol_;
    std::vector<Level> levels_;
};

/**
 * Run GMRES on `problem`: flexible block GMRES (variable / nonlinear preconditioner, e.g. the
 * p-multigrid V-cycle with a Krylov coarse solve) or pseudo-block GMRES. Returns the status;
 * iterations and the achieved tolerance through the out-parameters.
 */
Belos::ReturnType
run_gmres(const Teuchos::RCP<Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>>&
              problem,
          const Teuchos::RCP<Teuchos::ParameterList>& params, bool flexible, int& iterations,
          double& achieved) {
    if (flexible) {
        params->set("Flexible Gmres", true);
        Belos::BlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator> manager(problem,
                                                                                         params);
        const Belos::ReturnType status = manager.solve();
        iterations = manager.getNumIters();
        achieved = manager.achievedTol();
        return status;
    }
    Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator> manager(problem,
                                                                                           params);
    const Belos::ReturnType status = manager.solve();
    iterations = manager.getNumIters();
    achieved = manager.achievedTol();
    return status;
}

/**
 * Persistent linear solver for (diag(shift) - J) x = b on a fixed ElementBlockJacobian pattern:
 * the CRS matrix, the KLU2 solver object (symbolic factorisation computed once) or the RILUK
 * preconditioner (initialize() = symbolic phase, computed once) live across refreshes.
 */
class ShiftedJacobianLinearSolver {
public:
    ShiftedJacobianLinearSolver(const ElementBlockJacobian& pattern,
                                const PseudoTransientConfig& config)
        : config_(config), kind_(preconditioner_kind(config)) {
        if (block_operator()) {
            map_ = make_serial_map(pattern.n_dofs());
        } else {
            matrix_ = pattern.make_crs_pattern();
            map_ = matrix_->getRowMap();
        }
        rhs_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
        sol_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
    }

    /** New values A = diag(shift) - J, then numeric factorisation (symbolic reused). */
    void refactor(const ElementBlockJacobian& jacobian, const std::vector<double>& shift,
                  bool jacobian_refreshed = true) {
        // The CRS matrix is needed by KLU2 / RILUK and as the GMRES operator; JFNK with a
        // block-ILU or line preconditioner and one-level GMRES_BLOCK_ILU with
        // gmres_block_operator work on the ElementBlockJacobian blocks only.
        if (block_operator()) {
            // GMRES operator straight from the blocks: no CRS matrix needed at all.
            if (block_op_.is_null()) {
                block_op_ = Teuchos::rcp(new ShiftedBlockJacobianOperator(map_, jacobian));
            }
            block_op_->update(jacobian, shift);
        } else if (config_.linear_solver != PTCLinearSolver::JFNK || kind_ == PrecKind::KLU ||
                   two_level() || pmg()) {
            DGFEM_SCOPED_TIMER("ptc_fill_matrix");
            jacobian.fill_shifted_negative(*matrix_, shift);
        }
        DGFEM_SCOPED_TIMER("ptc_factorization");
        if (kind_ == PrecKind::KLU) {
            if (klu_.is_null()) {
                klu_ = Amesos2::create<TpetraCrsMatrix, TpetraMultiVector>("klu2", matrix_, sol_,
                                                                           rhs_);
                klu_->symbolicFactorization();
                ++symbolic_;
            }
            klu_->numericFactorization();
        } else if (kind_ == PrecKind::BLOCK_ILU) {
            if (block_ilu_.is_null()) {
                block_ilu_ = Teuchos::rcp(new BlockILU0(jacobian, map_, config_.block_ilu_ordering,
                                                        config_.block_ilu_reorder_age));
                ++symbolic_;
            }
            block_ilu_->compute(jacobian, shift, jacobian_refreshed);
            if (two_level()) {
                if (coarse_.is_null()) {
                    coarse_ = Teuchos::rcp(new TwoLevelCoarseCorrection(
                        jacobian, map_, block_ilu_, matrix_, config_.block_ilu_coarse_level));
                }
                coarse_->compute(jacobian, shift);
            }
            if (pmg()) {
                if (pmg_.is_null()) {
                    pmg_ = Teuchos::rcp(
                        new PMultigridPreconditioner(jacobian, map_, block_ilu_, matrix_, config_));
                }
                pmg_->compute(jacobian, shift);
            }
        } else if (kind_ == PrecKind::LINE) {
            if (line_.is_null()) {
                auto lines = build_lines(jacobian, config_.line_coupling_ratio);
                size_t longest = 0;
                size_t in_lines = 0;
                size_t multi = 0;
                for (const auto& line : lines) {
                    longest = std::max(longest, line.size());
                    if (line.size() > 1) {
                        ++multi;
                        in_lines += line.size();
                    }
                }
                if (config_.verbose || std::getenv("DGFEM_PTC_VERBOSE") != nullptr) {
                    std::cout << "PTC line preconditioner: " << lines.size() << " lines (" << multi
                              << " with >1 element, mean length "
                              << (multi > 0 ? static_cast<double>(in_lines) / multi : 0.0)
                              << ", longest " << longest << ", " << in_lines << "/"
                              << jacobian.n_elements() << " elements on lines)\n";
                }
                line_ = Teuchos::rcp(
                    new LineJacobiOperator(map_, std::move(lines), jacobian.n_local()));
                ++symbolic_;
            }
            line_->compute(jacobian, shift);
        } else {
            if (ilu_.is_null()) {
                ilu_ = Teuchos::rcp(new Ifpack2::RILUK<TpetraRowMatrix>(
                    Teuchos::rcp_implicit_cast<const TpetraRowMatrix>(matrix_)));
                Teuchos::ParameterList params;
                params.set("fact: iluk level-of-fill", config_.iluk_level);
                ilu_->setParameters(params);
                ilu_->initialize();
                ++symbolic_;
            }
            ilu_->compute();
        }
        ++numeric_;
    }

    /** x = A^{-1} b; returns the Krylov iteration count (0 for KLU2). */
    int solve(const std::vector<double>& b, std::vector<double>& x, double tol_override = -1.0) {
        DGFEM_SCOPED_TIMER("ptc_linear_solve");
        const size_t n = b.size();
        {
            auto view = rhs_->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (size_t i = 0; i < n; ++i) {
                view(i, 0) = b[i];
            }
        }
        sol_->putScalar(0.0);
        int iterations = 0;
        if (kind_ == PrecKind::KLU) {
            klu_->solve();
            // Diagnostic (W32): DGFEM_PTC_LINCHECK=1 prints the true relative linear residual
            // |A x - b| / |b| of the direct solve (exposes loss of digits to ill-conditioning).
            if (std::getenv("DGFEM_PTC_LINCHECK") != nullptr) {
                TpetraMultiVector Ax(map_, 1);
                matrix_->apply(*sol_, Ax);
                Ax.update(-1.0, *rhs_, 1.0);
                Teuchos::Array<double> rn(1), bn(1);
                Ax.norm2(rn());
                rhs_->norm2(bn());
                std::cout << "PTC lincheck: |Ax-b|/|b| = " << rn[0] / std::max(bn[0], 1e-300)
                          << "\n";
            }
        } else {
            using LinearProblem =
                Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>;
            using SolverManager =
                Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator>;
            auto problem = Teuchos::rcp(new LinearProblem(gmres_operator(), sol_, rhs_));
            if (pmg()) {
                problem->setRightPrec(pmg_);
            } else if (kind_ == PrecKind::BLOCK_ILU && two_level()) {
                problem->setRightPrec(coarse_);
            } else if (kind_ == PrecKind::BLOCK_ILU) {
                problem->setRightPrec(block_ilu_);
            } else if (kind_ == PrecKind::LINE) {
                problem->setRightPrec(line_);
            } else {
                problem->setRightPrec(ilu_);
            }
            if (!problem->setProblem()) {
                throw std::runtime_error("PTC: Belos setProblem failed");
            }
            const double tol = tol_override > 0.0 ? tol_override : config_.gmres_tol;
            const double fail_tol = std::max(1.0e-3, tol);
            auto params = Teuchos::rcp(new Teuchos::ParameterList());
            params->set("Maximum Iterations", config_.gmres_max_iters);
            params->set("Num Blocks", config_.gmres_restart);
            params->set("Convergence Tolerance", tol);
            const std::string ortho = !config_.gmres_ortho.empty()
                                          ? config_.gmres_ortho
                                          : (block_operator() ? "DGKS" : "");
            if (!ortho.empty()) {
                params->set("Orthogonalization", ortho);
            }
            if (pmg()) {
                double achieved = 0.0;
                const Belos::ReturnType status =
                    run_gmres(problem, params, pmg_->nonlinear(), iterations, achieved);
                if (status != Belos::Converged && achieved > fail_tol) {
                    throw std::runtime_error("PTC: GMRES (p-multigrid) did not converge");
                }
                return finish_solve(n, x, iterations);
            }
            SolverManager manager(problem, params);
            const Belos::ReturnType status = manager.solve();
            iterations = manager.getNumIters();
            if (status != Belos::Converged && manager.achievedTol() > fail_tol) {
                throw std::runtime_error("PTC: GMRES did not converge");
            }
        }
        return finish_solve(n, x, iterations);
    }

    /** Copy the solution out, reject non-finite values, return `iterations`. */
    int finish_solve(size_t n, std::vector<double>& x, int iterations) const {
        x.resize(n);
        auto view = sol_->getLocalViewHost(Tpetra::Access::ReadOnly);
        for (size_t i = 0; i < n; ++i) {
            x[i] = view(i, 0);
        }
        for (double value : x) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("PTC: non-finite linear solution");
            }
        }
        return iterations;
    }

    /**
     * JFNK: x ~ A^{-1} b by GMRES on the matrix-free operator `matvec` (y = A v), right-
     * preconditioned by the last factorisation (lagged): KLU2, element-block ILU(0) or line
     * block Jacobi (config.jfnk_preconditioner). Returns the iteration count.
     */
    int solve_jfnk(const std::vector<double>& b, std::vector<double>& x,
                   const FlatFunctionOperator::Function& matvec) {
        DGFEM_SCOPED_TIMER("ptc_jfnk_solve");
        const size_t n = b.size();
        {
            auto view = rhs_->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (size_t i = 0; i < n; ++i) {
                view(i, 0) = b[i];
            }
        }
        sol_->putScalar(0.0);
        Teuchos::RCP<const TpetraOperator> prec;
        if (pmg()) {
            prec = Teuchos::rcp_implicit_cast<const TpetraOperator>(pmg_);
        } else if (kind_ == PrecKind::BLOCK_ILU && two_level()) {
            prec = Teuchos::rcp_implicit_cast<const TpetraOperator>(coarse_);
        } else if (kind_ == PrecKind::BLOCK_ILU) {
            prec = Teuchos::rcp_implicit_cast<const TpetraOperator>(block_ilu_);
        } else if (kind_ == PrecKind::LINE) {
            prec = Teuchos::rcp_implicit_cast<const TpetraOperator>(line_);
        } else {
            prec = Teuchos::rcp_implicit_cast<const TpetraOperator>(make_klu_preconditioner());
        }
        auto op = Teuchos::rcp(new FlatFunctionOperator(map_, matvec));
        using LinearProblem = Belos::LinearProblem<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        using SolverManager =
            Belos::PseudoBlockGmresSolMgr<TpetraScalar, TpetraMultiVector, TpetraOperator>;
        auto problem = Teuchos::rcp(
            new LinearProblem(Teuchos::rcp_implicit_cast<const TpetraOperator>(op), sol_, rhs_));
        problem->setRightPrec(prec);
        if (!problem->setProblem()) {
            throw std::runtime_error("PTC: Belos setProblem failed");
        }
        auto params = Teuchos::rcp(new Teuchos::ParameterList());
        params->set("Maximum Iterations", config_.jfnk_max_iters);
        params->set("Num Blocks", config_.jfnk_max_iters);
        params->set("Convergence Tolerance", config_.jfnk_tol);
        int iterations = 0;
        Belos::ReturnType status = Belos::Unconverged;
        if (pmg()) {
            status = run_gmres(problem, params, pmg_->nonlinear(), iterations, last_achieved_);
        } else {
            SolverManager manager(problem, params);
            status = manager.solve();
            iterations = manager.getNumIters();
            last_achieved_ = manager.achievedTol();
        }
        if (status != Belos::Converged && !(last_achieved_ < 0.5)) {
            throw std::runtime_error("PTC: JFNK GMRES did not converge (achieved " +
                                     std::to_string(last_achieved_) + ")");
        }
        x.resize(n);
        auto view = sol_->getLocalViewHost(Tpetra::Access::ReadOnly);
        for (size_t i = 0; i < n; ++i) {
            x[i] = view(i, 0);
            if (!std::isfinite(x[i])) {
                throw std::runtime_error("PTC: non-finite linear solution");
            }
        }
        return iterations;
    }

    [[nodiscard]] double last_achieved_tol() const noexcept { return last_achieved_; }
    [[nodiscard]] int numeric_factorizations() const noexcept { return numeric_; }
    [[nodiscard]] int symbolic_factorizations() const noexcept { return symbolic_; }

private:
    /** Which factorisation backs refactor(): the direct solve or a GMRES / JFNK preconditioner. */
    enum class PrecKind { KLU, RILUK, BLOCK_ILU, LINE };

    /** Block ILU(0) with the two-level coarse correction (config.block_ilu_coarse_level >= 0). */
    [[nodiscard]] bool two_level() const noexcept {
        return kind_ == PrecKind::BLOCK_ILU && config_.block_ilu_coarse_level >= 0 && !config_.pmg;
    }

    /** Block ILU(0) smoothers inside the p-multigrid V-cycle (config.pmg); overrides two_level. */
    [[nodiscard]] bool pmg() const noexcept { return kind_ == PrecKind::BLOCK_ILU && config_.pmg; }

    /** GMRES_BLOCK_ILU, one level: GMRES operator from the blocks (config.gmres_block_operator). */
    [[nodiscard]] bool block_operator() const noexcept {
        return config_.gmres_block_operator &&
               config_.linear_solver == PTCLinearSolver::GMRES_BLOCK_ILU &&
               kind_ == PrecKind::BLOCK_ILU && !two_level() && !pmg();
    }

    /** Out-of-line GMRES operator selection (keeps CRS path bitwise identical when disabled). */
    [[nodiscard]] Teuchos::RCP<const TpetraOperator> gmres_operator() const;

    static PrecKind preconditioner_kind(const PseudoTransientConfig& config) {
        switch (config.linear_solver) {
        case PTCLinearSolver::KLU2:
            return PrecKind::KLU;
        case PTCLinearSolver::GMRES_ILU:
            return PrecKind::RILUK;
        case PTCLinearSolver::GMRES_BLOCK_ILU:
            return PrecKind::BLOCK_ILU;
        case PTCLinearSolver::GMRES_LINE:
            return PrecKind::LINE;
        case PTCLinearSolver::JFNK:
            switch (config.jfnk_preconditioner) {
            case PTCJfnkPreconditioner::KLU2:
                return PrecKind::KLU;
            case PTCJfnkPreconditioner::BLOCK_ILU:
                return PrecKind::BLOCK_ILU;
            case PTCJfnkPreconditioner::LINE:
                return PrecKind::LINE;
            }
            break;
        }
        throw std::invalid_argument("PTC: unknown linear solver / JFNK preconditioner");
    }

    /** Lagged KLU2 back-solve wrapped as a Tpetra operator (JFNK, jfnk_preconditioner = KLU2). */
    Teuchos::RCP<FlatFunctionOperator> make_klu_preconditioner() {
        if (prec_rhs_.is_null()) {
            prec_rhs_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
            prec_sol_ = Teuchos::rcp(new TpetraMultiVector(map_, 1));
        }
        return Teuchos::rcp(new FlatFunctionOperator(
            map_, [this](const std::vector<double>& in, std::vector<double>& out) {
                DGFEM_SCOPED_TIMER("ptc_jfnk_precond");
                {
                    auto view = prec_rhs_->getLocalViewHost(Tpetra::Access::OverwriteAll);
                    for (size_t i = 0; i < in.size(); ++i) {
                        view(i, 0) = in[i];
                    }
                }
                klu_->solve(prec_sol_.get(), prec_rhs_.get());
                auto view = prec_sol_->getLocalViewHost(Tpetra::Access::ReadOnly);
                out.resize(in.size());
                for (size_t i = 0; i < in.size(); ++i) {
                    out[i] = view(i, 0);
                }
            }));
    }

    PseudoTransientConfig config_;
    PrecKind kind_;
    Teuchos::RCP<TpetraCrsMatrix> matrix_;
    Teuchos::RCP<ShiftedBlockJacobianOperator> block_op_;
    Teuchos::RCP<const TpetraMap> map_;
    Teuchos::RCP<TpetraMultiVector> rhs_;
    Teuchos::RCP<TpetraMultiVector> sol_;
    Teuchos::RCP<Amesos2::Solver<TpetraCrsMatrix, TpetraMultiVector>> klu_;
    Teuchos::RCP<Ifpack2::RILUK<TpetraRowMatrix>> ilu_;
    Teuchos::RCP<BlockILU0> block_ilu_;
    Teuchos::RCP<TwoLevelCoarseCorrection> coarse_;
    Teuchos::RCP<PMultigridPreconditioner> pmg_;
    Teuchos::RCP<LineJacobiOperator> line_;
    Teuchos::RCP<TpetraMultiVector> prec_rhs_;
    Teuchos::RCP<TpetraMultiVector> prec_sol_;
    double last_achieved_ = 0.0;
    int numeric_ = 0;
    int symbolic_ = 0;
};

Teuchos::RCP<const TpetraOperator> ShiftedJacobianLinearSolver::gmres_operator() const {
    if (block_operator()) {
        return Teuchos::rcp_implicit_cast<const TpetraOperator>(block_op_);
    }
    return Teuchos::rcp_implicit_cast<const TpetraOperator>(matrix_);
}

bool all_finite(const std::vector<double>& v) {
    return std::all_of(v.begin(), v.end(), [](double x) { return is_finite_strict(x); });
}

}  // namespace

PseudoTransientNewtonSolver::PseudoTransientNewtonSolver(PseudoTransientConfig config)
    : config_(std::move(config)) {
    if (!(config_.cfl_initial > 0.0) || !(config_.cfl_min > 0.0) ||
        !(config_.cfl_max >= config_.cfl_min) || !(config_.cfl_growth_max >= 1.0) ||
        !(config_.cfl_cut_on_reject > 0.0 && config_.cfl_cut_on_reject < 1.0) ||
        config_.newton_iters_per_step < 1 || config_.jacobian_max_age < 1 ||
        config_.jfnk_precond_age < 1 || config_.jfnk_max_iters < 1 ||
        !(config_.jfnk_tol > 0.0 && config_.jfnk_tol < 1.0) || config_.max_steps < 0) {
        throw std::invalid_argument("PseudoTransientConfig: invalid parameters");
    }
    if (!(config_.cfl_min_growth >= 1.0 && config_.cfl_min_growth <= config_.cfl_growth_max)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: cfl_min_growth must be in [1, cfl_growth_max]");
    }
    if (config_.block_ilu_coarse_level < -1 || config_.block_ilu_coarse_level > 1) {
        throw std::invalid_argument(
            "PseudoTransientConfig: block_ilu_coarse_level must be -1, 0, 1");
    }
    if (config_.pmg_pre_smooth < 0 || config_.pmg_post_smooth < 0 ||
        config_.pmg_pre_smooth + config_.pmg_post_smooth < 1 ||
        config_.pmg_coarse_gmres_iters < 0 ||
        !(config_.pmg_coarse_tol > 0.0 && config_.pmg_coarse_tol < 1.0)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: pmg smoothing counts >= 0 (sum >= 1), coarse_gmres_iters >= 0, "
            "coarse_tol in (0, 1) required");
    }
    if (config_.local_trust_attempts < 0) {
        throw std::invalid_argument("PseudoTransientConfig: local_trust_attempts must be >= 0");
    }
    if (!is_finite_strict(config_.jacobian_reuse_max_cfl) || config_.jacobian_reuse_max_cfl < 0.0) {
        throw std::invalid_argument(
            "PseudoTransientConfig: jacobian_reuse_max_cfl must be finite and >= 0");
    }
    if (!(config_.slow_growth_tolerance >= 0.0) ||
        (config_.slow_growth_tolerance > 0.0 &&
         (!(config_.slow_growth_factor >= 1.0) ||
          !(config_.slow_growth_factor <= config_.cfl_growth_max)))) {
        throw std::invalid_argument(
            "PseudoTransientConfig: slow_growth_tolerance >= 0 and slow_growth_factor in [1, "
            "cfl_growth_max] required");
    }
    if (!(config_.max_cumulative_growth >= 0.0) || !std::isfinite(config_.max_cumulative_growth) ||
        (config_.max_cumulative_growth > 0.0 && config_.max_cumulative_growth < 1.0)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: max_cumulative_growth must be 0 (off) or >= 1");
    }
    if (!(config_.max_residual_growth >= 1.0) || !std::isfinite(config_.max_residual_growth)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: max_residual_growth must be finite and >= 1");
    }
    if (config_.stagnation_window < 0 || config_.stagnation_window == 1 ||
        !(config_.stagnation_improvement > 0.0 && config_.stagnation_improvement < 1.0) ||
        !(config_.stagnation_cfl_fraction >= 0.0 && config_.stagnation_cfl_fraction <= 1.0) ||
        !(config_.floor_max_relative > 0.0)) {
        throw std::invalid_argument("PseudoTransientConfig: invalid stagnation parameters");
    }
    if (config_.gmres_adaptive_tol) {
        const double eta_min =
            config_.gmres_ew_min_tol > 0.0 ? config_.gmres_ew_min_tol : config_.gmres_tol;
        if (!(config_.gmres_ew_eta_max > 0.0 && config_.gmres_ew_eta_max < 1.0) ||
            !(config_.gmres_ew_gamma > 0.0 && config_.gmres_ew_gamma <= 1.0) ||
            !(config_.gmres_ew_alpha > 1.0 && config_.gmres_ew_alpha <= 2.0) ||
            !(config_.gmres_ew_min_tol >= 0.0) || !is_finite_strict(config_.gmres_ew_min_tol) ||
            !(eta_min > 0.0 && eta_min <= config_.gmres_ew_eta_max)) {
            throw std::invalid_argument(
                "PseudoTransientConfig: invalid Eisenstat-Walker parameters "
                "(eta_max in (0, 1), gamma in (0, 1], alpha in (1, 2], 0 < eta_min <= eta_max)");
        }
    }
    if (config_.constrained &&
        (!(config_.max_relative_change > 0.0) || config_.line_search_max_halvings < 0 ||
         !(config_.line_search_min_fraction > 0.0 && config_.line_search_min_fraction <= 1.0) ||
         !(config_.cfl_increase >= 1.0) ||
         !(config_.cfl_decrease > 0.0 && config_.cfl_decrease < 1.0) ||
         config_.newton_iters_per_step != 1)) {
        throw std::invalid_argument(
            "PseudoTransientConfig: invalid constrained-PTC parameters (max_relative_change > 0, "
            "line_search_max_halvings >= 0, line_search_min_fraction in (0, 1], cfl_increase >= "
            "1, cfl_decrease in (0, 1), newton_iters_per_step == 1)");
    }
    // Logging-only diagnostic switch for drivers that do not expose verbose: config_ (and so the
    // solve) is unchanged.
    log_ = config_.verbose || std::getenv("DGFEM_PTC_VERBOSE") != nullptr;
}

PseudoTransientResult PseudoTransientNewtonSolver::solve(const PseudoTransientProblem& problem,
                                                         const State& initial) const {
    using clock = std::chrono::steady_clock;
    const auto t_start = clock::now();
    auto elapsed = [&t_start]() {
        return std::chrono::duration<double>(clock::now() - t_start).count();
    };
    if (!problem.rhs || !problem.stability_rates) {
        throw std::invalid_argument("PseudoTransientProblem: rhs and stability_rates are required");
    }
    if (initial.empty()) {
        throw std::invalid_argument("PseudoTransientNewtonSolver: empty state");
    }
    const int n_elem = static_cast<int>(initial.size());
    const int n_basis = static_cast<int>(initial[0].extent(0));
    const int n_vars = static_cast<int>(initial[0].extent(1));
    const int n_local = n_basis * n_vars;
    const int n_dofs = n_elem * n_local;
    if (static_cast<int>(problem.adjacency.size()) != n_elem) {
        throw std::invalid_argument("PseudoTransientProblem: adjacency size mismatch");
    }
    const auto feasibility = problem.fd_feasibility ? problem.fd_feasibility : problem.max_step;

    PseudoTransientResult result;
    SteadyConvergenceCriterion criterion = config_.criterion;
    if (criterion.equation_scales.empty() && problem.equation_scales) {
        criterion.equation_scales = problem.equation_scales(initial);
    }
    result.equation_scales = criterion.equation_scales;
    if (!problem.mass_matrices.empty() &&
        static_cast<int>(problem.mass_matrices.size()) != static_cast<int>(initial.size())) {
        throw std::invalid_argument("PseudoTransientProblem: mass_matrices size mismatch");
    }
    SteadyResidualMonitor monitor(criterion);
    auto norms = [&problem](const std::vector<double>& flat, int n_vars) {
        return problem.mass_matrices.empty() ? SteadyResidualMonitor::per_equation_l2(flat, n_vars)
                                             : SteadyResidualMonitor::per_equation_mass_l2(
                                                   flat, n_vars, problem.mass_matrices);
    };

    StateVector u_state = initial;
    std::vector<double> u = flatten(initial, n_basis, n_vars);
    StateVector pert_state;
    StateVector delta_state_scratch;
    int last_delta_dof = -1;
    NewtonScratch scratch{pert_state, delta_state_scratch, last_delta_dof};

    auto eval_rhs = [&](const std::vector<double>& flat) {
        unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
        ++result.residual_evaluations;
        if (problem.rhs_flat) {
            return problem.rhs_flat(scratch.pert_state);
        }
        return flatten(problem.rhs(scratch.pert_state), n_basis, n_vars);
    };

    std::vector<double> F = eval_rhs(u);
    if (!all_finite(F)) {
        throw std::runtime_error("PseudoTransientNewtonSolver: non-finite initial residual");
    }
    const SteadyResidualRecord* rec = &monitor.record(0, norms(F, n_vars));
    {
        PseudoTransientStep row;
        row.step = 0;
        row.cfl = config_.cfl_initial;
        row.residual = *rec;
        row.residual_evaluations = result.residual_evaluations;
        row.wall_seconds = elapsed();
        result.history.push_back(row);
    }
    if (problem.on_accepted_step) {
        problem.on_accepted_step(0, u_state);
    }
    if (problem.on_accepted_record) {
        problem.on_accepted_record(result.history.back(), u_state);
    }

    const ElementColoring coloring = make_distance2_coloring(problem.adjacency);
    ElementBlockJacobian jacobian(problem.adjacency, n_basis, n_vars);
    std::unique_ptr<ShiftedJacobianLinearSolver> linear;
    bool jacobian_valid = false;
    int jacobian_age = 0;
    bool force_refresh = false;

    double cfl = config_.cfl_initial;
    std::vector<double> trust(n_elem, 1.0);
    if (!config_.initial_trust.empty()) {
        if (static_cast<int>(config_.initial_trust.size()) != n_elem) {
            throw std::invalid_argument("PseudoTransientConfig: initial_trust size mismatch");
        }
        for (double t : config_.initial_trust) {
            if (!(t > 0.0 && t <= 1.0)) {
                throw std::invalid_argument("PseudoTransientConfig: initial_trust not in (0, 1]");
            }
        }
        trust = config_.initial_trust;
    }
    std::vector<double> shift(n_dofs, 0.0);
    std::vector<double> delta;
    const bool jfnk = config_.linear_solver == PTCLinearSolver::JFNK;
    bool need_factor = true;  // JFNK: the lagged preconditioner must be refactored
    int last_factored_refresh = -1;
    // JFNK matrix-free operator y = diag(shift) v - [L(u + eps v) - L(u)] / eps at the current
    // (u, F = L(u)); eps = sqrt(eps_mach) (1 + ||u||) / ||v||, shrunk until u + eps v is an
    // admissible FD probe (fd_feasibility).
    std::vector<double> jfnk_probe(n_dofs);
    const FlatFunctionOperator::Function jfnk_matvec = [&](const std::vector<double>& v,
                                                           std::vector<double>& y) {
        y.assign(v.size(), 0.0);
        const double v_norm = l2_norm(v);
        if (!(v_norm > 0.0)) {
            return;
        }
        double eps =
            std::sqrt(std::numeric_limits<double>::epsilon()) * (1.0 + l2_norm(u)) / v_norm;
        if (feasibility) {
            for (int j = 0; j < n_dofs; ++j) {
                jfnk_probe[j] = eps * v[j];
            }
            const StateVector probe_view = unflatten(jfnk_probe, n_elem, n_basis, n_vars);
            const double a = std::clamp(feasibility(u_state, probe_view), 0.0, 1.0);
            if (a < 1.0) {
                eps *= std::max(0.5 * a, 1.0e-3);
            }
        }
        for (int j = 0; j < n_dofs; ++j) {
            jfnk_probe[j] = u[j] + eps * v[j];
        }
        const std::vector<double> F_pert = eval_rhs(jfnk_probe);
        for (int j = 0; j < n_dofs; ++j) {
            y[j] = shift[j] * v[j] - (F_pert[j] - F[j]) / eps;
        }
    };

    auto refresh_jacobian = [&]() {
        DGFEM_SCOPED_TIMER("ptc_jacobian");
        const FlatResidualFunction residual = [&](const std::vector<double>& probe) {
            return eval_rhs(probe);
        };
        FDJacobianOptions fd_options{config_.fd_eps_rel};
        fd_options.element_step_fraction = problem.fd_element_feasibility;
        if (config_.fd_variable_floor) {
            fd_options.variable_floor = fd_variable_floor_of(u, n_vars, config_.fd_floor_min);
        }
        fd_options.element_local_variable_floor = config_.fd_element_local_floor;
        fd_options.color_probe_jacobian = problem.color_probe_jacobian;
        const long long evals_before = result.residual_evaluations;
        const FDJacobianStats fd_stats =
            assemble_colored_fd_jacobian(u, u_state, F, residual, coloring, problem.adjacency,
                                         feasibility, fd_options, scratch, jacobian);
        const long long evals_via_cb = result.residual_evaluations - evals_before;
        if (fd_stats.residual_evaluations > evals_via_cb) {
            result.residual_evaluations += (fd_stats.residual_evaluations - evals_via_cb);
        }
        if (!linear) {
            linear = std::make_unique<ShiftedJacobianLinearSolver>(jacobian, config_);
        }
        jacobian_valid = true;
        need_factor = true;
        jacobian_age = 0;
        force_refresh = false;
        ++result.jacobian_refreshes;
    };

    if (rec->converged) {
        result.converged = true;
        result.status = PTCStatus::CONVERGED;
        result.stop_reason = "converged";
    }

    double best_rhat = rec->scaled_l2;
    const double ew_eta_min =
        config_.gmres_ew_min_tol > 0.0 ? config_.gmres_ew_min_tol : config_.gmres_tol;
    const double ew_eta_max = config_.gmres_ew_eta_max;
    bool ew_has_prev = false;
    double ew_prev_rhat = 0.0;
    double ew_prev_eta = ew_eta_max;
    const bool cfl_gated_reuse =
        !jfnk && config_.jacobian_max_age > 1 && config_.jacobian_reuse_max_cfl > 0.0;
    bool has_prev_step = false;
    double prev_alpha = 1.0;
    int prev_loc = 0;
    int prev_rejections = 0;
    double prev_ratio = 0.0;
    double prev_cfl = 0.0;
    int prev_lin = 0;
    for (int step = 1; step <= config_.max_steps && !result.converged; ++step) {
        if (config_.time_limit_seconds > 0.0 && elapsed() > config_.time_limit_seconds) {
            result.status = PTCStatus::TIME_LIMIT;
            result.stop_reason = "time_limit";
            break;
        }
        const std::vector<double> rates = problem.stability_rates(u_state);
        if (static_cast<int>(rates.size()) != n_elem) {
            throw std::runtime_error("PTC: stability_rates size mismatch");
        }
        bool refreshed_this_step = false;
        const int max_age = jfnk ? config_.jfnk_precond_age : config_.jacobian_max_age;
        bool need_refresh = !jacobian_valid || force_refresh || jacobian_age >= max_age;
        if (!need_refresh && cfl_gated_reuse) {
            const int lin_gate = std::max(50, config_.gmres_max_iters / 4);
            const bool reuse_allowed = has_prev_step && cfl <= config_.jacobian_reuse_max_cfl &&
                                       prev_alpha >= 1.0 && prev_loc == 0 && prev_rejections == 0 &&
                                       (prev_ratio <= 0.85 || prev_cfl <= 50.0) &&
                                       prev_lin <= lin_gate;
            if (!reuse_allowed) {
                need_refresh = true;
            }
        }
        if (need_refresh) {
            refresh_jacobian();
            refreshed_this_step = true;
        }

        const double rhat_old = rec->scaled_l2;
        double step_gmres_tol = config_.gmres_tol;
        if (config_.gmres_adaptive_tol && !jfnk) {
            double eta = ew_eta_max;
            if (ew_has_prev && ew_prev_rhat > 0.0 && rhat_old >= 0.0) {
                const double r_ratio = rhat_old / ew_prev_rhat;
                double eta_a = config_.gmres_ew_gamma * std::pow(r_ratio, config_.gmres_ew_alpha);
                const double safeguard =
                    config_.gmres_ew_gamma * std::pow(ew_prev_eta, config_.gmres_ew_alpha);
                if (safeguard > 0.1) {
                    eta_a = std::max(eta_a, safeguard);
                }
                eta = std::clamp(eta_a, ew_eta_min, ew_eta_max);
            }
            const double rel_tol = criterion.relative_tol;
            const double max_rel = rec->max_relative;
            if (rel_tol > 0.0 && max_rel > 0.0 && max_rel <= 1.0e3 * rel_tol) {
                const double eta_endgame = 0.5 * rel_tol / max_rel;
                eta = std::clamp(std::min(eta, eta_endgame), ew_eta_min, ew_eta_max);
            }
            step_gmres_tol = eta;
        }
        double try_gmres_tol = step_gmres_tol;
        int rejections = 0;
        int local_limited = 0;
        int linear_iters = 0;
        bool accepted = false;
        double alpha = 1.0;
        double alpha_max_used = 1.0;  // constrained PTC: admissible fraction
        int halvings = 0;             // constrained PTC: line-search halvings
        double cfl_used = cfl;
        double min_dt = 0.0;
        double max_dt = 0.0;
        std::vector<double> u_new;
        std::vector<double> F_new;
        while (!accepted) {
            if (rejections > config_.max_rejections_per_step) {
                break;
            }
            const std::vector<double> trust_before_attempt =
                (cfl_gated_reuse && !refreshed_this_step) ? trust : std::vector<double>{};
            const int local_limited_before_attempt = local_limited;
            cfl_used = cfl;
            try_gmres_tol = step_gmres_tol;
            if (config_.gmres_adaptive_tol && !jfnk && rejections > 0) {
                const double reject_cap = (rejections == 1) ? 1.0e-3 : ew_eta_min;
                try_gmres_tol =
                    std::clamp(std::min(step_gmres_tol, reject_cap), ew_eta_min, ew_eta_max);
            }
            const double solve_tol_arg = config_.gmres_adaptive_tol ? try_gmres_tol : -1.0;
            std::vector<double> dt(n_elem);
            for (int e = 0; e < n_elem; ++e) {
                if (!(rates[e] > 0.0) || !std::isfinite(rates[e])) {
                    throw std::runtime_error("PTC: non-positive stability rate");
                }
                dt[e] = cfl * trust[e] / rates[e];
            }
            min_dt = *std::min_element(dt.begin(), dt.end());
            max_dt = *std::max_element(dt.begin(), dt.end());

            bool failed = false;
            std::string why;
            try {
                // Local trust region: repeat the (cheap) linear solve with the offending
                // elements' pseudo-time steps cut.
                for (int attempt = 0;; ++attempt) {
                    for (int e = 0; e < n_elem; ++e) {
                        const double s = 1.0 / dt[e];
                        for (int k = 0; k < n_local; ++k) {
                            shift[static_cast<size_t>(e) * n_local + k] = s;
                        }
                    }
                    if (!jfnk) {
                        const bool jac_refreshed =
                            (result.jacobian_refreshes != last_factored_refresh);
                        linear->refactor(jacobian, shift, jac_refreshed);
                        last_factored_refresh = result.jacobian_refreshes;
                        linear_iters += linear->solve(F, delta, solve_tol_arg);
                    } else {
                        if (need_factor) {
                            const bool jac_refreshed =
                                (result.jacobian_refreshes != last_factored_refresh);
                            linear->refactor(jacobian, shift, jac_refreshed);
                            last_factored_refresh = result.jacobian_refreshes;
                            need_factor = false;
                        }
                        linear_iters += linear->solve_jfnk(F, delta, jfnk_matvec);
                    }
                    if (!problem.element_max_step || attempt >= config_.local_trust_attempts) {
                        break;
                    }
                    const StateVector delta_view = unflatten(delta, n_elem, n_basis, n_vars);
                    const std::vector<double> alpha_e =
                        problem.element_max_step(u_state, delta_view);
                    bool any = false;
                    for (int e = 0; e < n_elem; ++e) {
                        if (alpha_e[e] < 1.0) {
                            const double factor = std::max(0.5 * alpha_e[e], 1.0e-3);
                            trust[e] *= factor;
                            dt[e] *= factor;
                            any = true;
                            ++local_limited;
                        }
                    }
                    if (!any) {
                        break;
                    }
                }
                // Constrained PTC (config comment): admissible fraction, then Armijo backtracking
                // on the scaled norm of the unsteady residual G(a) = a delta / dt - L(u + a delta).
                // G(0) = -L(u), so its norm is rhat_old.
                std::vector<double> u_k = u;
                alpha = 1.0;
                alpha_max_used = 1.0;
                halvings = 0;
                if (config_.constrained) {
                    const StateVector delta_view = unflatten(delta, n_elem, n_basis, n_vars);
                    double a_max = problem.max_step ? problem.max_step(u_state, delta_view) : 1.0;
                    a_max =
                        std::min(a_max, problem.max_admissible_fraction
                                            ? problem.max_admissible_fraction(u_state, delta_view)
                                            : relative_change_fraction(u_state, delta_view,
                                                                       config_.max_relative_change,
                                                                       config_.limited_variables));
                    a_max = std::isfinite(a_max) ? std::clamp(a_max, 0.0, 1.0) : 0.0;
                    alpha_max_used = a_max;
                    double a = a_max;
                    bool found = false;
                    std::vector<double> G(n_dofs);
                    for (int h = 0; h <= config_.line_search_max_halvings &&
                                    a >= config_.line_search_min_fraction;
                         ++h) {
                        halvings = h;
                        for (int j = 0; j < n_dofs; ++j) {
                            u_k[j] = u[j] + a * delta[j];
                        }
                        F_new = eval_rhs(u_k);
                        if (all_finite(F_new)) {
                            for (int e = 0; e < n_elem; ++e) {
                                for (int k = 0; k < n_local; ++k) {
                                    const size_t j = static_cast<size_t>(e) * n_local + k;
                                    G[j] = a * delta[j] / dt[e] - F_new[j];
                                }
                            }
                            const double q = monitor.scaled_l2(norms(G, n_vars));
                            if (q <= (1.0 - 1.0e-4 * a) * rhat_old) {
                                found = true;
                                break;
                            }
                        }
                        a *= 0.5;
                    }
                    alpha = a;
                    if (!found) {
                        failed = true;
                        why = "line search (alpha_max " + std::to_string(a_max) + ", alpha " +
                              std::to_string(a) + ")";
                    }
                }
                // Chord Newton iterations within the pseudo-step (first one done above).
                for (int it = 0; it < config_.newton_iters_per_step && !config_.constrained; ++it) {
                    if (it > 0) {
                        std::vector<double> G(n_dofs);
                        for (int e = 0; e < n_elem; ++e) {
                            for (int k = 0; k < n_local; ++k) {
                                const size_t j = static_cast<size_t>(e) * n_local + k;
                                G[j] = (u_k[j] - u[j]) / dt[e] - F_new[j];
                            }
                        }
                        std::vector<double> minus_G(n_dofs);
                        for (int j = 0; j < n_dofs; ++j) {
                            minus_G[j] = -G[j];
                        }
                        if (l2_norm(G) <= config_.inner_newton_tol_rel * l2_norm(F)) {
                            break;
                        }
                        linear_iters += jfnk ? linear->solve_jfnk(minus_G, delta, jfnk_matvec)
                                             : linear->solve(minus_G, delta, solve_tol_arg);
                    }
                    const StateVector base_view = unflatten(u_k, n_elem, n_basis, n_vars);
                    const StateVector delta_view = unflatten(delta, n_elem, n_basis, n_vars);
                    double a = problem.max_step ? problem.max_step(base_view, delta_view) : 1.0;
                    a = std::clamp(a, 0.0, 1.0);
                    if (a < config_.min_step_fraction) {
                        failed = true;
                        why = "step fraction " + std::to_string(a);
                        break;
                    }
                    alpha = std::min(alpha, a);
                    for (int j = 0; j < n_dofs; ++j) {
                        u_k[j] += a * delta[j];
                    }
                    F_new = eval_rhs(u_k);
                    if (!all_finite(F_new)) {
                        failed = true;
                        why = "non-finite residual";
                        break;
                    }
                }
                u_new = std::move(u_k);
            } catch (const std::exception& error) {
                failed = true;
                why = error.what();
            }
            if (!failed) {
                const double rhat_trial = monitor.scaled_l2(norms(F_new, n_vars));
                if (!is_finite_strict(rhat_trial)) {
                    failed = true;
                    why = "non-finite trial residual norm";
                } else if (rhat_trial > config_.max_residual_growth * rhat_old) {
                    failed = true;
                    why = "residual growth";
                } else if (config_.max_cumulative_growth > 0.0 &&
                           rhat_trial > config_.max_cumulative_growth * best_rhat) {
                    failed = true;
                    why = "cumulative residual growth";
                }
            }
            if (failed) {
                if (cfl_gated_reuse && !refreshed_this_step && jacobian_age > 0) {
                    if (log_) {
                        std::cout << "PTC step " << step << " stale-J retry (" << why << ") at CFL "
                                  << cfl << std::endl;
                    }
                    trust = trust_before_attempt;
                    local_limited = local_limited_before_attempt;
                    refresh_jacobian();
                    refreshed_this_step = true;
                    need_factor = true;
                    continue;
                }
                ++rejections;
                ++result.rejected_steps;
                if (log_) {
                    std::cout << "PTC step " << step << " rejected (" << why << ") at CFL " << cfl
                              << std::endl;
                }
                cfl = std::max(
                    cfl * (config_.constrained ? config_.cfl_decrease : config_.cfl_cut_on_reject),
                    config_.cfl_min);
                need_factor = true;  // JFNK: refactor the preconditioner at the new shift
                if (jacobian_age > 0) {
                    refresh_jacobian();
                    refreshed_this_step = true;
                }
                continue;
            }
            accepted = true;
        }
        if (!accepted) {
            result.status = PTCStatus::REJECTIONS;
            result.stop_reason = "rejections";
            break;
        }

        u = std::move(u_new);
        F = std::move(F_new);
        u_state = unflatten(u, n_elem, n_basis, n_vars);
        rec = &monitor.record(step, norms(F, n_vars));
        best_rhat = std::min(best_rhat, rec->scaled_l2);
        const bool stale = !refreshed_this_step;
        ++jacobian_age;
        ++result.steps;

        const double rhat_new = rec->scaled_l2;
        const double ratio = rhat_new / rhat_old;
        if (!jfnk && !cfl_gated_reuse && stale && ratio > config_.jacobian_refresh_ratio) {
            force_refresh = true;
        }
        // JFNK: the Newton direction does not depend on the lagged preconditioner, only the
        // GMRES iteration count does -- refresh when it degrades.
        if (jfnk && linear_iters > config_.jfnk_refresh_iters) {
            force_refresh = true;
        }
        if (config_.constrained) {
            // Constrained PTC: grow only after a full step; a limited step keeps the CFL.
            cfl = std::clamp(alpha >= 1.0 ? cfl_used * config_.cfl_increase : cfl_used,
                             config_.cfl_min, config_.cfl_max);
        } else {
            const double growth = pseudo_transient_cfl_growth(config_, ratio, alpha, local_limited);
            cfl = std::clamp(cfl_used * growth, config_.cfl_min, config_.cfl_max);
        }
        for (double& t : trust) {
            t = std::min(1.0, 2.0 * t);
        }

        if (config_.gmres_adaptive_tol && !jfnk) {
            ew_has_prev = true;
            ew_prev_rhat = rhat_old;
            ew_prev_eta = try_gmres_tol;
        }
        has_prev_step = true;
        prev_alpha = alpha;
        prev_loc = local_limited;
        prev_rejections = rejections;
        prev_ratio = ratio;
        prev_cfl = cfl_used;
        prev_lin = linear_iters;

        PseudoTransientStep row;
        row.step = step;
        row.cfl = cfl_used;
        row.min_dt = min_dt;
        row.max_dt = max_dt;
        row.step_fraction = alpha;
        row.rejections = rejections;
        row.locally_limited_elements = local_limited;
        row.jacobian_refreshed = refreshed_this_step;
        row.linear_iterations = linear_iters;
        row.gmres_tol = (config_.linear_solver == PTCLinearSolver::KLU2)
                            ? 0.0
                            : (jfnk ? config_.jfnk_tol : try_gmres_tol);
        row.residual_evaluations = result.residual_evaluations;
        row.jacobian_refreshes = result.jacobian_refreshes;
        row.wall_seconds = elapsed();
        row.residual = *rec;
        row.max_admissible = alpha_max_used;
        row.line_search_halvings = halvings;
        result.history.push_back(row);
        result.linear_iterations += linear_iters;
        if (log_) {
            std::cout << std::scientific << std::setprecision(3) << "PTC " << step
                      << " cfl=" << cfl_used << " rel=" << rec->max_relative << " rms=" << rhat_new
                      << " alpha=" << alpha << " rej=" << rejections << " loc=" << local_limited
                      << " jac=" << refreshed_this_step << " evals=" << result.residual_evaluations
                      << " lin=" << linear_iters << " t=" << row.wall_seconds;
            if (config_.constrained) {
                std::cout << " amax=" << alpha_max_used << " ls=" << halvings;
            }
            if (config_.gmres_adaptive_tol && !jfnk &&
                config_.linear_solver != PTCLinearSolver::KLU2) {
                std::cout << " eta=" << try_gmres_tol;
            }
            std::cout << std::endl;
        }
        if (problem.on_accepted_step) {
            problem.on_accepted_step(step, u_state);
        }
        if (problem.on_accepted_record) {
            problem.on_accepted_record(result.history.back(), u_state);
        }
        if (problem.on_checkpoint) {
            PseudoTransientContinuation c;
            c.next_cfl = cfl;
            c.trust = trust;
            c.equation_scales = criterion.equation_scales;
            c.reference = monitor.measured_reference();
            problem.on_checkpoint(step, u_state, c);
        }
        if (rec->converged) {
            result.converged = true;
            result.status = PTCStatus::CONVERGED;
            result.stop_reason = "converged";
        } else if (config_.stagnation_window > 0 && step > config_.stagnation_window) {
            // Stagnation in the Newton regime (file comment).
            const int w = config_.stagnation_window;
            const auto& h = result.history;  // h[k].step == k
            bool newton_regime = true;
            double best_recent = std::numeric_limits<double>::infinity();
            for (int k = step - w + 1; k <= step; ++k) {
                newton_regime =
                    newton_regime && h[k].cfl >= config_.stagnation_cfl_fraction * config_.cfl_max;
                best_recent = std::min(best_recent, h[k].residual.max_relative);
            }
            double best_before = std::numeric_limits<double>::infinity();
            for (int k = 0; k <= step - w; ++k) {
                best_before = std::min(best_before, h[k].residual.max_relative);
            }
            if (newton_regime && best_recent > config_.stagnation_improvement * best_before) {
                const double best = std::min(best_recent, best_before);
                if (best <= config_.floor_max_relative) {
                    result.floor_reached = true;
                    result.status = PTCStatus::FLOOR_REACHED;
                    result.stop_reason = "floor";
                } else {
                    result.status = PTCStatus::STAGNATED;
                    result.stop_reason = "stagnated";
                }
                if (log_) {
                    std::cout << "PTC stop: " << result.stop_reason << " (best max_relative "
                              << best << " over the last " << w << " Newton-regime steps)"
                              << std::endl;
                }
                break;
            }
        }
    }
    if (result.stop_reason.empty()) {
        result.status = PTCStatus::MAX_STEPS;
        result.stop_reason = "max_steps";
    }
    result.state = unflatten(u, n_elem, n_basis, n_vars);
    if (linear) {
        result.numeric_factorizations = linear->numeric_factorizations();
        result.symbolic_factorizations = linear->symbolic_factorizations();
    }
    result.orders_dropped = monitor.orders_dropped();
    result.next_cfl = cfl;
    result.trust = trust;
    result.reference = monitor.measured_reference();
    result.wall_seconds = elapsed();
    return result;
}

void PseudoTransientResult::write_csv(const std::string& path) const {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("PseudoTransientResult: cannot write " + path);
    }
    const size_t n = history.empty() ? 0 : history.front().residual.per_equation.size();
    out << "step,cfl,min_dt,max_dt,step_fraction,rejections,local_limited,jacobian_refreshed,"
           "linear_iters,residual_evals,jacobian_refreshes,wall_s,total_l2,scaled_l2,max_relative,"
           "normalized_rms";
    for (size_t v = 0; v < n; ++v) {
        out << ",r_" << v;
    }
    for (size_t v = 0; v < n; ++v) {
        out << ",rhat_" << v;
    }
    out << ",alpha_max,line_search_halvings";
    out << "\n" << std::scientific << std::setprecision(10);
    for (const auto& row : history) {
        out << row.step << "," << row.cfl << "," << row.min_dt << "," << row.max_dt << ","
            << row.step_fraction << "," << row.rejections << "," << row.locally_limited_elements
            << "," << (row.jacobian_refreshed ? 1 : 0) << "," << row.linear_iterations << ","
            << row.residual_evaluations << "," << row.jacobian_refreshes << "," << row.wall_seconds
            << "," << row.residual.total_l2 << "," << row.residual.scaled_l2 << ","
            << row.residual.max_relative << "," << row.residual.normalized_rms;
        for (double value : row.residual.per_equation) {
            out << "," << value;
        }
        for (double value : row.residual.normalized) {
            out << "," << value;
        }
        out << "," << row.max_admissible << "," << row.line_search_halvings;
        out << "\n";
    }
}

double relative_change_fraction(const std::vector<DView2>& u, const std::vector<DView2>& du,
                                double max_relative_change,
                                const std::vector<int>& limited_variables) {
    constexpr double tiny = 1.0e-14;
    double a = 1.0;
    for (size_t e = 0; e < u.size(); ++e) {
        const int nb = static_cast<int>(u[e].extent(0));
        const int nv = static_cast<int>(u[e].extent(1));
        auto limit = [&](int v) {
            if (v < 0 || v >= nv) {
                throw std::invalid_argument("relative_change_fraction: variable out of range");
            }
            for (int i = 0; i < nb; ++i) {
                const double ui = std::abs(u[e](i, v));
                const double di = std::abs(du[e](i, v));
                if (ui > tiny && max_relative_change * ui < a * di) {
                    a = max_relative_change * ui / di;
                }
            }
        };
        if (limited_variables.empty()) {
            for (int v = 0; v < nv; ++v) {
                limit(v);
            }
        } else {
            for (int v : limited_variables) {
                limit(v);
            }
        }
    }
    return a;
}

std::function<void(const std::vector<double>&, std::vector<double>&)>
ptc_fd_jacobian_matvec(const PseudoTransientProblem& problem, const std::vector<DView2>& u,
                       double fd_eps_rel, bool variable_floor, double fd_floor_min) {
    if (!problem.rhs || u.empty() ||
        static_cast<int>(problem.adjacency.size()) != static_cast<int>(u.size())) {
        throw std::invalid_argument("ptc_fd_jacobian_matvec: rhs/state/adjacency mismatch");
    }
    const int n_elem = static_cast<int>(u.size());
    const int n_basis = static_cast<int>(u[0].extent(0));
    const int n_vars = static_cast<int>(u[0].extent(1));
    const auto feasibility = problem.fd_feasibility ? problem.fd_feasibility : problem.max_step;
    StateVector u_state = u;
    const std::vector<double> u_flat = flatten(u, n_basis, n_vars);
    StateVector pert_state;
    StateVector delta_state_scratch;
    int last_delta_dof = -1;
    NewtonScratch scratch{pert_state, delta_state_scratch, last_delta_dof};
    const FlatResidualFunction residual = [&](const std::vector<double>& flat) {
        unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
        return flatten(problem.rhs(scratch.pert_state), n_basis, n_vars);
    };
    const std::vector<double> F0 = residual(u_flat);
    const ElementColoring coloring = make_distance2_coloring(problem.adjacency);
    auto jacobian = std::make_shared<ElementBlockJacobian>(problem.adjacency, n_basis, n_vars);
    FDJacobianOptions fd_options{fd_eps_rel};
    fd_options.element_step_fraction = problem.fd_element_feasibility;
    if (variable_floor) {
        fd_options.variable_floor = fd_variable_floor_of(u_flat, n_vars, fd_floor_min);
    }
    assemble_colored_fd_jacobian(u_flat, u_state, F0, residual, coloring, problem.adjacency,
                                 feasibility, fd_options, scratch, *jacobian);
    return
        [jacobian](const std::vector<double>& x, std::vector<double>& y) { jacobian->apply(x, y); };
}

std::vector<DView2> mass_matrices_from_inverse(const std::vector<DView2>& inverse) {
    std::vector<DView2> mass;
    mass.reserve(inverse.size());
    for (const DView2& block : inverse) {
        mass.push_back(invert_dense(block));
    }
    return mass;
}

double pseudo_transient_cfl_growth(const PseudoTransientConfig& config, double ratio, double alpha,
                                   int local_limited) {
    double growth = std::pow(1.0 / std::max(ratio, 1.0e-300), config.ser_exponent);
    growth = std::clamp(growth, 1.0 / config.cfl_growth_max, config.cfl_growth_max);
    const bool clean = alpha >= 1.0 && local_limited == 0;
    if (clean && ratio <= 1.0) {
        // Clean step that did not raise the residual: grow at least geometrically, so a
        // slowly decaying residual (SER ratio ~ 1) does not freeze the CFL near CFL0.
        growth = std::max(growth, config.cfl_min_growth);
    } else if (clean && config.slow_growth_tolerance > 0.0 &&
               ratio <= 1.0 + config.slow_growth_tolerance) {
        // W18: a clean step with only a slow residual rise (physical transient) keeps growing.
        growth = std::max(growth, config.slow_growth_factor);
    }
    if (alpha < 1.0) {
        growth = std::min(growth, std::max(alpha, 1.0 / config.cfl_growth_max));
    }
    return growth;
}

std::vector<double> conserved_equation_scales(const std::vector<DView2>& state,
                                              const std::vector<DView2>& mass,
                                              const std::vector<int>& momentum_components,
                                              const std::vector<int>& density_scaled) {
    if (state.empty() || mass.size() != state.size()) {
        throw std::invalid_argument("conserved_equation_scales: state / mass size mismatch");
    }
    const int n_basis = static_cast<int>(state[0].extent(0));
    const int n_vars = static_cast<int>(state[0].extent(1));
    const std::vector<double> flat = flatten(state, n_basis, n_vars);
    const std::vector<double> norms =
        SteadyResidualMonitor::per_equation_mass_l2(flat, n_vars, mass);
    std::vector<double> scales = norms;
    double momentum_sq = 0.0;
    for (int v : momentum_components) {
        momentum_sq += norms.at(v) * norms.at(v);
    }
    for (int v : momentum_components) {
        scales.at(v) = std::sqrt(momentum_sq);
    }
    for (int v : density_scaled) {
        scales.at(v) = norms.at(0);
    }
    for (double& value : scales) {
        if (!(value > 0.0)) {
            value = norms.at(0);
        }
    }
    return scales;
}

void ptc_report_jacobian_consistency(const PseudoTransientProblem& problem,
                                     const std::vector<DView2>& u, double fd_eps_rel,
                                     bool variable_floor, int n_vectors, std::ostream& out,
                                     double fd_floor_min) {
    const int n_elem = static_cast<int>(u.size());
    const int n_basis = static_cast<int>(u[0].extent(0));
    const int n_vars = static_cast<int>(u[0].extent(1));
    const std::vector<double> u_flat = flatten(u, n_basis, n_vars);
    const size_t n = u_flat.size();
    const auto rhs = [&](const std::vector<double>& flat) {
        return flatten(problem.rhs(unflatten(flat, n_elem, n_basis, n_vars)), n_basis, n_vars);
    };
    const std::vector<double> F0 = rhs(u_flat);
    const auto J = ptc_fd_jacobian_matvec(problem, u, fd_eps_rel, variable_floor, fd_floor_min);
    const std::vector<double> scale = fd_variable_floor_of(u_flat, n_vars, 1.0e-300);
    std::mt19937 gen(12345);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    out << "jacobian_consistency: n_dofs=" << n << " fd_eps_rel=" << fd_eps_rel
        << " variable_floor=" << variable_floor << "\n";
    for (const double eps : {1.0e-3, 1.0e-5, 1.0e-7}) {
        std::vector<double> worst_err(static_cast<size_t>(n_vars), 0.0);
        std::vector<double> worst_kink(static_cast<size_t>(n_vars), 0.0);
        for (int k = 0; k < n_vectors; ++k) {
            std::vector<double> v(n);
            for (size_t j = 0; j < n; ++j) {
                v[j] = dist(gen) * std::max(std::abs(u_flat[j]), scale[j % n_vars]);
            }
            std::vector<double> up(n), um(n), Jv(n);
            for (size_t j = 0; j < n; ++j) {
                up[j] = u_flat[j] + eps * v[j];
                um[j] = u_flat[j] - eps * v[j];
            }
            const std::vector<double> Fp = rhs(up);
            const std::vector<double> Fm = rhs(um);
            J(v, Jv);
            std::vector<double> e2(n_vars, 0.0), k2(n_vars, 0.0), d2(n_vars, 0.0);
            for (size_t j = 0; j < n; ++j) {
                const size_t var = j % n_vars;
                const double dp = (Fp[j] - F0[j]) / eps;
                const double dm = (F0[j] - Fm[j]) / eps;
                e2[var] += (Jv[j] - dp) * (Jv[j] - dp);
                k2[var] += (dp - dm) * (dp - dm);
                d2[var] += dp * dp;
            }
            for (int var = 0; var < n_vars; ++var) {
                const double d = std::sqrt(std::max(d2[var], 1.0e-300));
                worst_err[var] = std::max(worst_err[var], std::sqrt(e2[var]) / d);
                worst_kink[var] = std::max(worst_kink[var], std::sqrt(k2[var]) / d);
            }
        }
        out << "  eps=" << eps << " rel_err_J|kink per var:";
        for (int var = 0; var < n_vars; ++var) {
            out << " [" << var << "] " << worst_err[var] << "|" << worst_kink[var];
        }
        out << "\n";
    }
}

void ptc_report_rightmost_eigenvalues(const PseudoTransientProblem& problem,
                                      const std::vector<DView2>& u, double fd_eps_rel,
                                      bool variable_floor, double sigma, int n_krylov, int n_report,
                                      const std::string& csv_path, std::ostream& out,
                                      double fd_floor_min) {
    const int n_elem = static_cast<int>(u.size());
    const int n_basis = static_cast<int>(u[0].extent(0));
    const int n_vars = static_cast<int>(u[0].extent(1));
    const auto feasibility = problem.fd_feasibility ? problem.fd_feasibility : problem.max_step;
    StateVector u_state = u;
    const std::vector<double> u_flat = flatten(u, n_basis, n_vars);
    StateVector pert_state;
    StateVector delta_state_scratch;
    int last_delta_dof = -1;
    NewtonScratch scratch{pert_state, delta_state_scratch, last_delta_dof};
    const FlatResidualFunction residual = [&](const std::vector<double>& flat) {
        unflatten_into(flat, n_elem, n_basis, n_vars, scratch.pert_state);
        return flatten(problem.rhs(scratch.pert_state), n_basis, n_vars);
    };
    const std::vector<double> F0 = residual(u_flat);
    const ElementColoring coloring = make_distance2_coloring(problem.adjacency);
    ElementBlockJacobian jacobian(problem.adjacency, n_basis, n_vars);
    FDJacobianOptions fd_options{fd_eps_rel};
    fd_options.element_step_fraction = problem.fd_element_feasibility;
    if (variable_floor) {
        fd_options.variable_floor = fd_variable_floor_of(u_flat, n_vars, fd_floor_min);
    }
    assemble_colored_fd_jacobian(u_flat, u_state, F0, residual, coloring, problem.adjacency,
                                 feasibility, fd_options, scratch, jacobian);
    const size_t n = u_flat.size();
    auto matrix = jacobian.make_crs_pattern();
    jacobian.fill_shifted_negative(*matrix, std::vector<double>(n, sigma));
    auto map = matrix->getRowMap();
    auto rhs = Teuchos::rcp(new TpetraMultiVector(map, 1));
    auto sol = Teuchos::rcp(new TpetraMultiVector(map, 1));
    auto klu = Amesos2::create<TpetraCrsMatrix, TpetraMultiVector>("klu2", matrix, sol, rhs);
    klu->symbolicFactorization();
    klu->numericFactorization();
    const auto apply_inverse = [&](const std::vector<double>& x, std::vector<double>& y) {
        {
            auto view = rhs->getLocalViewHost(Tpetra::Access::OverwriteAll);
            for (size_t i = 0; i < n; ++i)
                view(i, 0) = x[i];
        }
        klu->solve();
        auto view = sol->getLocalViewHost(Tpetra::Access::ReadOnly);
        y.resize(n);
        for (size_t i = 0; i < n; ++i)
            y[i] = view(i, 0);
    };
    const int m = n_krylov;
    std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(n, 0.0));
    std::vector<double> H(static_cast<size_t>((m + 1) * m), 0.0);  // column-major (m+1) x m
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    double nrm = 0.0;
    for (size_t i = 0; i < n; ++i) {
        V[0][i] = dist(gen);
        nrm += V[0][i] * V[0][i];
    }
    nrm = std::sqrt(nrm);
    for (auto& v : V[0])
        v /= nrm;
    int k_used = m;
    std::vector<double> w;
    for (int j = 0; j < m; ++j) {
        apply_inverse(V[j], w);
        for (int pass = 0; pass < 2; ++pass) {  // classical Gram-Schmidt, reorthogonalised
            for (int i = 0; i <= j; ++i) {
                double h = 0.0;
                for (size_t q = 0; q < n; ++q)
                    h += V[i][q] * w[q];
                H[static_cast<size_t>(j) * (m + 1) + i] += h;
                for (size_t q = 0; q < n; ++q)
                    w[q] -= h * V[i][q];
            }
        }
        double hn = 0.0;
        for (double v : w)
            hn += v * v;
        hn = std::sqrt(hn);
        H[static_cast<size_t>(j) * (m + 1) + j + 1] = hn;
        if (hn < 1.0e-14) {
            k_used = j + 1;
            break;
        }
        for (size_t q = 0; q < n; ++q)
            V[j + 1][q] = w[q] / hn;
    }
    const int k = k_used;
    std::vector<double> Hk(static_cast<size_t>(k * k));
    for (int c = 0; c < k; ++c)
        for (int r = 0; r < k; ++r)
            Hk[static_cast<size_t>(c) * k + r] = H[static_cast<size_t>(c) * (m + 1) + r];
    std::vector<double> wr(k), wi(k), vr(static_cast<size_t>(k * k)),
        work(static_cast<size_t>(8 * k));
    double dummy = 0.0;
    int info = 0;
    Teuchos::LAPACK<int, double> lapack;
    lapack.GEEV('N', 'V', k, Hk.data(), k, wr.data(), wi.data(), &dummy, 1, vr.data(), k,
                work.data(), static_cast<int>(work.size()), nullptr, &info);
    std::vector<std::pair<double, int>> order;  // by Re(lambda), descending
    std::vector<std::complex<double>> lambda(k);
    for (int i = 0; i < k; ++i) {
        const std::complex<double> mu(wr[i], wi[i]);
        lambda[i] = (std::abs(mu) > 1e-300) ? sigma - 1.0 / mu : std::complex<double>(-1e300, 0);
        order.emplace_back(lambda[i].real(), i);
    }
    std::sort(order.begin(), order.end(), [](auto a, auto b) { return a.first > b.first; });
    out << "eigen: sigma=" << sigma << " krylov=" << k << " info=" << info << " n_dofs=" << n
        << "\n";
    for (int r = 0; r < std::min(n_report, k); ++r) {
        const int i = order[r].second;
        // Ritz residual estimate |h_{k+1,k} * last component| (on the inverted operator)
        const double last = std::abs(vr[static_cast<size_t>(i) * k + (k - 1)]);
        out << "  lambda[" << r << "] = " << lambda[i].real()
            << (lambda[i].imag() >= 0 ? " + " : " - ") << std::abs(lambda[i].imag())
            << " i   (|mu|=" << std::abs(std::complex<double>(wr[i], wi[i])) << ", ritz_res~"
            << H[static_cast<size_t>(k - 1) * (m + 1) + k] * last << ")\n";
    }
    // Rightmost Ritz vector amplitude per element (complex pair: use both columns).
    const int i0 = order[0].second;
    std::vector<double> re(n, 0.0), im(n, 0.0);
    const bool cplx = wi[i0] != 0.0;
    const int c_re = (cplx && wi[i0] < 0.0) ? i0 - 1 : i0;
    for (int j = 0; j < k; ++j) {
        const double a = vr[static_cast<size_t>(c_re) * k + j];
        const double b = cplx ? vr[static_cast<size_t>(c_re + 1) * k + j] : 0.0;
        for (size_t q = 0; q < n; ++q) {
            re[q] += a * V[j][q];
            im[q] += b * V[j][q];
        }
    }
    std::ofstream csv(csv_path);
    csv << "elem";
    for (int v = 0; v < n_vars; ++v)
        csv << ",amp_v" << v;
    csv << ",amp\n";
    const int n_local = n_basis * n_vars;
    for (int e = 0; e < n_elem; ++e) {
        std::vector<double> a(n_vars, 0.0);
        double tot = 0.0;
        for (int l = 0; l < n_local; ++l) {
            const size_t q = static_cast<size_t>(e) * n_local + l;
            const double s2 = re[q] * re[q] + im[q] * im[q];
            a[l % n_vars] += s2;
            tot += s2;
        }
        csv << e;
        for (double x : a)
            csv << "," << std::sqrt(x);
        csv << "," << std::sqrt(tot) << "\n";
    }
}

namespace ptc_detail {

void compare_block_ilu0_apply(const ElementBlockJacobian& jacobian,
                              const std::vector<double>& shift, const std::vector<double>& rhs,
                              PTCBlockIluOrdering ordering, std::vector<double>& parallel_out,
                              std::vector<double>& serial_out) {
    const int n_dofs = jacobian.n_dofs();
    auto map = make_serial_map(n_dofs);
    BlockILU0 ilu(jacobian, map, ordering, /*reorder_age=*/1);
    ilu.compute(jacobian, shift, /*jacobian_refreshed=*/true);

    TpetraMultiVector X(map, 1);
    TpetraMultiVector Y(map, 1);
    {
        auto xv = X.getLocalViewHost(Tpetra::Access::OverwriteAll);
        for (int i = 0; i < n_dofs; ++i) {
            xv(i, 0) = rhs[static_cast<size_t>(i)];
        }
    }
    ilu.apply(X, Y, Teuchos::NO_TRANS, 1.0, 0.0);
    parallel_out.resize(static_cast<size_t>(n_dofs));
    {
        auto yv = Y.getLocalViewHost(Tpetra::Access::ReadOnly);
        for (int i = 0; i < n_dofs; ++i) {
            parallel_out[static_cast<size_t>(i)] = yv(i, 0);
        }
    }
    serial_out.resize(static_cast<size_t>(n_dofs));
    ilu.apply_serial_reference(rhs.data(), serial_out.data());
}

double compare_block_ilu0_invert_error(int n, const std::vector<double>& row_major) {
    if (n <= 0 || static_cast<int>(row_major.size()) != n * n) {
        throw std::invalid_argument("compare_block_ilu0_invert_error: size mismatch");
    }
    std::vector<double> lap = row_major;
    std::vector<double> gj = row_major;
    std::vector<int> piv(static_cast<size_t>(n), 0);

    // LAPACK GETRF + GETRI in-place (row-major A is col-major A^T -> (A^{-1})^T).
    Teuchos::LAPACK<int, double> lapack;
    int info = 0;
    double work_opt = 0.0;
    lapack.GETRF(n, n, lap.data(), n, piv.data(), &info);
    if (info != 0) {
        throw std::runtime_error("compare_block_ilu0_invert_error: GETRF singular");
    }
    lapack.GETRI(n, lap.data(), n, piv.data(), &work_opt, -1, &info);
    const int lwork = std::max(1, info == 0 ? static_cast<int>(work_opt) : n * 64);
    std::vector<double> work(static_cast<size_t>(lwork));
    lapack.GETRI(n, lap.data(), n, piv.data(), work.data(), lwork, &info);
    if (info != 0) {
        throw std::runtime_error("compare_block_ilu0_invert_error: GETRI singular");
    }

    // Reference Gauss-Jordan with partial pivoting.
    for (int c = 0; c < n; ++c) {
        int p = c;
        double best = std::abs(gj[static_cast<size_t>(c) * n + c]);
        for (int r = c + 1; r < n; ++r) {
            const double v = std::abs(gj[static_cast<size_t>(r) * n + c]);
            if (v > best) {
                best = v;
                p = r;
            }
        }
        piv[c] = p;
        if (p != c) {
            std::swap_ranges(gj.begin() + static_cast<ptrdiff_t>(c) * n,
                             gj.begin() + static_cast<ptrdiff_t>(c + 1) * n,
                             gj.begin() + static_cast<ptrdiff_t>(p) * n);
        }
        double* ac = gj.data() + static_cast<size_t>(c) * n;
        const double inv = 1.0 / ac[c];
        ac[c] = 1.0;
        for (int j = 0; j < n; ++j) {
            ac[j] *= inv;
        }
        for (int r = 0; r < n; ++r) {
            if (r == c) {
                continue;
            }
            double* ar = gj.data() + static_cast<size_t>(r) * n;
            const double f = ar[c];
            if (f == 0.0) {
                continue;
            }
            ar[c] = 0.0;
            for (int j = 0; j < n; ++j) {
                ar[j] -= f * ac[j];
            }
        }
    }
    for (int c = n - 1; c >= 0; --c) {
        if (piv[c] != c) {
            for (int r = 0; r < n; ++r) {
                std::swap(gj[static_cast<size_t>(r) * n + c],
                          gj[static_cast<size_t>(r) * n + piv[c]]);
            }
        }
    }

    double max_err = 0.0;
    for (size_t i = 0; i < lap.size(); ++i) {
        max_err = std::max(max_err, std::abs(lap[i] - gj[i]));
    }
    return max_err;
}

}  // namespace ptc_detail

}  // namespace dgfem
