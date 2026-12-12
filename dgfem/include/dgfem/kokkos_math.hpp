/**
 * @file kokkos_math.hpp
 * @brief Small local (per-element) dense math on Kokkos types, replacing what Eigen's
 * expression templates used to provide for 2D points/vectors and 2x2 Jacobians. Kokkos
 * itself has no built-in small-matrix linear algebra -- these are the hand-written
 * replacements the migration plan called for.
 *
 * Convention: a 2D point/vector is Kokkos::Array<double, 2> ("Vec2"); a dynamically-sized
 * vector is Kokkos::View<double*>; a dynamically-sized (n_rows x n_cols) matrix is
 * Kokkos::View<double**> (row-major access via operator(i,j)).
 */
#pragma once

#include <KokkosBatched_InverseLU_Decl.hpp>
#include <KokkosBatched_LU_Decl.hpp>
#include <KokkosBatched_LU_Serial_Impl.hpp>
#include <KokkosBlas2_gemv.hpp>
#include <KokkosBlas3_gemm.hpp>
#include <KokkosBlas_util.hpp>
#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdint>
#include <cstring>

#include <algorithm>
#include <array>
#include <initializer_list>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace dgfem {

using Vec2 = Kokkos::Array<double, 2>;
using Vec4 = Kokkos::Array<double, 4>;
using DView1 = Kokkos::View<double*, Kokkos::HostSpace>;
using DView2 = Kokkos::View<double**, Kokkos::HostSpace>;
using IView1 = Kokkos::View<int*, Kokkos::HostSpace>;
using IView2 = Kokkos::View<int**, Kokkos::HostSpace>;

// --- Vec2 helpers -----------------------------------------------------------------------

[[nodiscard]] inline Vec2 operator+(const Vec2& a, const Vec2& b) {
    return {a[0] + b[0], a[1] + b[1]};
}
[[nodiscard]] inline Vec2 operator-(const Vec2& a, const Vec2& b) {
    return {a[0] - b[0], a[1] - b[1]};
}
[[nodiscard]] inline Vec2 operator*(double s, const Vec2& a) {
    return {s * a[0], s * a[1]};
}
[[nodiscard]] inline Vec2 operator*(const Vec2& a, double s) {
    return s * a;
}
[[nodiscard]] inline Vec2 operator-(const Vec2& a) {
    return {-a[0], -a[1]};
}
inline Vec2& operator+=(Vec2& a, const Vec2& b) {
    a[0] += b[0];
    a[1] += b[1];
    return a;
}
inline Vec2& operator/=(Vec2& a, double s) {
    a[0] /= s;
    a[1] /= s;
    return a;
}

[[nodiscard]] inline double dot(const Vec2& a, const Vec2& b) {
    return a[0] * b[0] + a[1] * b[1];
}
[[nodiscard]] inline double norm(const Vec2& a) {
    return std::sqrt(dot(a, a));
}
[[nodiscard]] inline Vec2 normalized(const Vec2& a) {
    const double n = norm(a);
    return {a[0] / n, a[1] / n};
}

// --- Vec4 helpers (conserved/primitive-variable tuples, e.g. [rho, rho*u, rho*v, E]) --

[[nodiscard]] inline Vec4 operator+(const Vec4& a, const Vec4& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]};
}
[[nodiscard]] inline Vec4 operator-(const Vec4& a, const Vec4& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]};
}
[[nodiscard]] inline Vec4 operator*(double s, const Vec4& a) {
    return {s * a[0], s * a[1], s * a[2], s * a[3]};
}
[[nodiscard]] inline Vec4 operator*(const Vec4& a, double s) {
    return s * a;
}
[[nodiscard]] inline Vec4 operator-(const Vec4& a) {
    return {-a[0], -a[1], -a[2], -a[3]};
}
inline Vec4& operator+=(Vec4& a, const Vec4& b) {
    a[0] += b[0];
    a[1] += b[1];
    a[2] += b[2];
    a[3] += b[3];
    return a;
}
inline Vec4& operator-=(Vec4& a, const Vec4& b) {
    a[0] -= b[0];
    a[1] -= b[1];
    a[2] -= b[2];
    a[3] -= b[3];
    return a;
}

[[nodiscard]] inline double dot(const Vec4& a, const Vec4& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
}
[[nodiscard]] inline double norm(const Vec4& a) {
    return std::sqrt(dot(a, a));
}

// --- DynVec: small-buffer-optimized dynamic-width state vector ------------------------
//
// Generalizes Vec4's per-quadrature-point conserved/primitive tuple to a runtime width
// n_vars = 4 + N for callers that need a general small vector; the supported compressible weak
// forms use the first four conserved variables.
// Same operator surface as Vec4 (+, -, scalar*, unary-, +=, -=, dot, norm) so call sites read
// the same way; this is a drop-in replacement for Vec4 as the *outer* per-quadrature-point
// container, not a new calling convention. Genuinely fixed-width-4 physics (the Euler flux
// Jacobian, the primitive<->conserved conversion) keeps using Vec4 internally -- DynVec's job
// is only to carry however many variables actually exist through the generic plumbing around
// that fixed-4 core (quadrature-point interpolation, boundary conditions, the public IC/BC
// callback signature), the same split cell_average_primitives() in euler_eigensystem.cpp
// already uses one layer up (build a Vec4 from indices 0-3, run it through the unchanged
// 4-wide conversion, loop v>=4 generically for passives).
//
// Deliberately NOT a plain std::vector<double>: every arithmetic op below would then
// heap-allocate a fresh vector, and this type lives inside per-quadrature-point, per-RK-stage
// hot loops (thousands to millions of evaluations per solve). Inline storage covers n_vars up
// to kInlineCapacity (8: Euler's 4 + up to 4 extra transport scalars, comfortably covering
// small state) with zero heap allocation; only n_vars > 8 spills to a heap buffer, which no
// currently-planned physics needs -- if you're hitting this, revisit kInlineCapacity rather
// than silently taking the allocation hit in a hot loop.
class DynVec {
public:
    static constexpr int kInlineCapacity = 8;

    explicit DynVec(int n) : n_(n) {
        if (n_ > kInlineCapacity) {
            heap_.assign(n_, 0.0);
        } else {
            inline_.fill(0.0);
        }
    }

    DynVec(std::initializer_list<double> vals)
        : DynVec(static_cast<int>(vals.size()), UninitializedTag{}) {
        std::copy(vals.begin(), vals.end(), data());
    }

    // Deliberately implicit (not `explicit`): every existing call site across the codebase that
    // builds a plain 4-variable Euler/NS state as `Vec4{rho, rho*u, rho*v, E}` -- boundary
    // condition constructors, initial-condition callbacks -- keeps compiling unchanged once
    // those signatures are generalized to take a DynVec, since the compiler performs this one
    // user-defined conversion automatically at the call site. Widens a fixed-4 tuple to an
    // n_vars=4 DynVec.
    DynVec(const Vec4& v) : DynVec(4, UninitializedTag{}) {  // NOLINT(google-explicit-constructor)
        for (int i = 0; i < 4; ++i) {
            inline_[i] = v[i];
        }
    }

    [[nodiscard]] int size() const noexcept { return n_; }
    [[nodiscard]] double& operator[](int i) noexcept { return data()[i]; }
    [[nodiscard]] double operator[](int i) const noexcept { return data()[i]; }

private:
    struct UninitializedTag {};
    DynVec(int n, UninitializedTag) : n_(n) {
        if (n_ > kInlineCapacity) {
            heap_.resize(static_cast<std::size_t>(n_));
        }
    }

    friend DynVec operator+(const DynVec& a, const DynVec& b);
    friend DynVec operator-(const DynVec& a, const DynVec& b);
    friend DynVec operator*(double s, const DynVec& a);
    friend DynVec operator-(const DynVec& a);

    [[nodiscard]] double* data() noexcept {
        return n_ > kInlineCapacity ? heap_.data() : inline_.data();
    }
    [[nodiscard]] const double* data() const noexcept {
        return n_ > kInlineCapacity ? heap_.data() : inline_.data();
    }

    int n_;
    std::array<double, kInlineCapacity> inline_;
    std::vector<double> heap_;  // only touched when n_ > kInlineCapacity
};

[[nodiscard]] inline DynVec operator+(const DynVec& a, const DynVec& b) {
    DynVec r(a.size(), DynVec::UninitializedTag{});
    for (int i = 0; i < a.size(); ++i) {
        r[i] = a[i] + b[i];
    }
    return r;
}
[[nodiscard]] inline DynVec operator-(const DynVec& a, const DynVec& b) {
    DynVec r(a.size(), DynVec::UninitializedTag{});
    for (int i = 0; i < a.size(); ++i) {
        r[i] = a[i] - b[i];
    }
    return r;
}
[[nodiscard]] inline DynVec operator*(double s, const DynVec& a) {
    DynVec r(a.size(), DynVec::UninitializedTag{});
    for (int i = 0; i < a.size(); ++i) {
        r[i] = s * a[i];
    }
    return r;
}
[[nodiscard]] inline DynVec operator*(const DynVec& a, double s) {
    return s * a;
}
[[nodiscard]] inline DynVec operator-(const DynVec& a) {
    DynVec r(a.size(), DynVec::UninitializedTag{});
    for (int i = 0; i < a.size(); ++i) {
        r[i] = -a[i];
    }
    return r;
}
inline DynVec& operator+=(DynVec& a, const DynVec& b) {
    for (int i = 0; i < a.size(); ++i) {
        a[i] += b[i];
    }
    return a;
}
inline DynVec& operator-=(DynVec& a, const DynVec& b) {
    for (int i = 0; i < a.size(); ++i) {
        a[i] -= b[i];
    }
    return a;
}

[[nodiscard]] inline double dot(const DynVec& a, const DynVec& b) {
    double s = 0.0;
    for (int i = 0; i < a.size(); ++i) {
        s += a[i] * b[i];
    }
    return s;
}
[[nodiscard]] inline double norm(const DynVec& a) {
    return std::sqrt(dot(a, a));
}

// --- Mat2: a 2x2 matrix stored row-major as {m00, m01, m10, m11} -----------------------

struct Mat2 {
    double m00, m01, m10, m11;

    [[nodiscard]] double det() const { return m00 * m11 - m01 * m10; }

    [[nodiscard]] Mat2 transpose() const { return {m00, m10, m01, m11}; }

    [[nodiscard]] Mat2 inverse() const {
        const double d = det();
        if (std::abs(d) < 1e-14) {
            throw std::runtime_error("Mat2::inverse() called on a singular (or near-singular) "
                                     "matrix -- would silently produce Inf/NaN");
        }
        return {m11 / d, -m01 / d, -m10 / d, m00 / d};
    }

    [[nodiscard]] Vec2 apply(const Vec2& v) const {
        return {m00 * v[0] + m01 * v[1], m10 * v[0] + m11 * v[1]};
    }

    [[nodiscard]] double operator()(int i, int j) const {
        if (i == 0)
            return j == 0 ? m00 : m01;
        return j == 0 ? m10 : m11;
    }

    [[nodiscard]] static Mat2 identity() { return {1.0, 0.0, 0.0, 1.0}; }
};

[[nodiscard]] inline Mat2 operator*(const Mat2& a, const Mat2& b) {
    return {a.m00 * b.m00 + a.m01 * b.m10, a.m00 * b.m01 + a.m01 * b.m11,
            a.m10 * b.m00 + a.m11 * b.m10, a.m10 * b.m01 + a.m11 * b.m11};
}
[[nodiscard]] inline Mat2 operator-(const Mat2& a, const Mat2& b) {
    return {a.m00 - b.m00, a.m01 - b.m01, a.m10 - b.m10, a.m11 - b.m11};
}
/// Frobenius norm of a 2x2 matrix (replaces Eigen's `.norm()` on a Matrix2d).
[[nodiscard]] inline double norm(const Mat2& m) {
    return std::sqrt(m.m00 * m.m00 + m.m01 * m.m01 + m.m10 * m.m10 + m.m11 * m.m11);
}

// --- DView2 row helpers (Kokkos::subview replaces Eigen's .row()) ---------------------

/// Copy row `i` of a (n_rows x 2) view into a Vec2.
[[nodiscard]] inline Vec2 row2(const DView2& m, int i) {
    return {m(i, 0), m(i, 1)};
}

/// Read a (2,1)-shaped view (e.g. a stored "normal" element/face-data entry) as a Vec2.
[[nodiscard]] inline Vec2 to_vec2(const DView2& col) {
    return {col(0, 0), col(1, 0)};
}

/// Read a (1,1)-shaped view (e.g. a stored scalar element/face-data entry) as a double.
[[nodiscard]] inline double scalar_of(const DView2& m) {
    return m(0, 0);
}

/// Write a Vec2 into row `i` of a (n_rows x 2) view.
inline void set_row2(DView2& m, int i, const Vec2& v) {
    m(i, 0) = v[0];
    m(i, 1) = v[1];
}

/// L2 norm of an arbitrary-length vector view (distinct overload from the fixed-size Vec2/Vec4
/// norm() above).
[[nodiscard]] inline double norm(const DView1& v) {
    double s = 0.0;
    for (int i = 0; i < static_cast<int>(v.extent(0)); ++i) {
        s += v[i] * v[i];
    }
    return std::sqrt(s);
}

/// Dot product of two arbitrary-length vector views (replaces Eigen's `a.dot(b)`).
[[nodiscard]] inline double dot(const DView1& a, const DView1& b) {
    double s = 0.0;
    for (int i = 0; i < static_cast<int>(a.extent(0)); ++i) {
        s += a[i] * b[i];
    }
    return s;
}

// Strict IEEE-754 finiteness check via integer exponent bit-mask: an IEEE-754 binary64 value is
// infinite or NaN iff all 11 exponent bits (bits 62..52) are set. Pure integer bit ops compile
// to ~2 instructions and stay immune even to external -ffast-math / -ffinite-math-only flags.
[[nodiscard]] inline bool is_finite_strict(double x) noexcept {
    static_assert(std::numeric_limits<double>::is_iec559);
    static_assert(sizeof(double) == sizeof(std::uint64_t));
    std::uint64_t bits = 0;
    std::memcpy(&bits, &x, sizeof(bits));
    return (bits & 0x7FF0000000000000ULL) != 0x7FF0000000000000ULL;
}

/// True if every entry is finite (replaces Eigen's `.allFinite()`).
[[nodiscard]] inline bool all_finite(const DView1& v) {
    for (int i = 0; i < static_cast<int>(v.extent(0)); ++i) {
        if (!is_finite_strict(v[i]))
            return false;
    }
    return true;
}

/// True if every entry is finite (replaces Eigen's `.allFinite()`), matrix overload.
[[nodiscard]] inline bool all_finite(const DView2& m) {
    for (int i = 0; i < static_cast<int>(m.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(m.extent(1)); ++j) {
            if (!is_finite_strict(m(i, j)))
                return false;
        }
    }
    return true;
}

/// True if every entry is finite AND within a sane magnitude ceiling. Distinct from
/// all_finite(): a state that has grown to just under DBL_MAX through repeated multiplication
/// before an actual NaN/Inf appears is already physically meaningless for any problem in this
/// codebase, and should be flagged as diverged rather than pass a bare finiteness check.
[[nodiscard]] inline bool all_finite_and_bounded(const DView2& m, double ceiling) {
    for (int i = 0; i < static_cast<int>(m.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(m.extent(1)); ++j) {
            const double val = m(i, j);
            if (!is_finite_strict(val) || std::abs(val) > ceiling)
                return false;
        }
    }
    return true;
}

/// Extract row `i` of an (n_rows x n_cols) view as a fresh DView1 (arbitrary width; row2()
/// is the 2-wide specialization for physical/reference points).
[[nodiscard]] inline DView1 row_of(const DView2& m, int i) {
    DView1 r("row", m.extent(1));
    for (int j = 0; j < static_cast<int>(m.extent(1)); ++j) {
        r[j] = m(i, j);
    }
    return r;
}

/// Extract column `j` of an (n_rows x n_cols) view as a fresh DView1.
[[nodiscard]] inline DView1 col_of(const DView2& m, int j) {
    DView1 c("col", m.extent(0));
    for (int i = 0; i < static_cast<int>(m.extent(0)); ++i) {
        c[i] = m(i, j);
    }
    return c;
}

/// Resizes `buf` to (rows, cols) if its shape doesn't already match, else zeros it in place --
/// the "reuse a persistent scratch buffer instead of allocating fresh every call" pattern.
/// Confirmed via profiling (real wall-clock instrumentation + call-tree tracing) that
/// Kokkos::View construction is a dominant per-step cost in the residual-assembly hot path: each
/// named View allocation goes through a real aligned heap allocation plus Kokkos' own
/// reference-counted allocation-record bookkeeping. Mirrors DGAssembler::assemble_euler_residual's
/// own pre-existing resize-or-zero pattern for its output buffers. The buffer must not be shared
/// between concurrently running threads: callers whose methods can run inside a threaded
/// Kokkos::parallel_for keep their scratch in a PerThreadScratch<T> (below) and pass the calling
/// thread's slot here.
inline void ensure_zeroed_scratch(DView2& buf, int rows, int cols) {
    if (static_cast<int>(buf.extent(0)) != rows || static_cast<int>(buf.extent(1)) != cols) {
        buf = DView2("scratch", rows, cols);
        return;
    }
    // Manual zero-fill, not Kokkos::deep_copy: these buffers are tiny (n_basis x n_vars, a few
    // dozen doubles) and this is called on every residual-function call -- profiling showed
    // deep_copy's generic dispatch allocates/frees a small internal functor on every call even
    // when the View itself isn't resized, reintroducing per-call allocation churn on the exact
    // hot path this scratch-buffer caching was meant to eliminate.
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            buf(i, j) = 0.0;
        }
    }
}

/// SERIAL ONLY: (re)allocate `buf` to (rows, cols) if its shape differs. Used to pre-size scratch
/// outside parallel regions (View allocation inside a Kokkos parallel region dispatches a nested
/// fill kernel and deadlocks under Kokkos::OpenMP).
inline void reserve_view(DView2& buf, int rows, int cols) {
    if (static_cast<int>(buf.extent(0)) != rows || static_cast<int>(buf.extent(1)) != cols) {
        buf = DView2("scratch", rows, cols);
    }
}

/// One T per host thread, for scratch buffers that methods called from inside a
/// Kokkos::parallel_for (DefaultHostExecutionSpace) reuse across calls. local() returns the slot
/// of the calling thread, indexed by DefaultHostExecutionSpace::impl_hardware_thread_id()
/// (omp_get_thread_num() under Kokkos::OpenMP, always 0 under Kokkos::Serial -- so Serial keeps
/// exactly one buffer and the old single-buffer behaviour). Slots are created on first use under
/// a mutex sized to impl_max_hardware_threads(); after that local() is lock-free. Copying or
/// moving an owner yields a FRESH (empty) scratch: scratch contents are never part of an
/// object's value, and sharing slots between copies would reintroduce the race.
/// Caveat: valid only for non-nested host parallelism (one Kokkos parallel level), which is all
/// this code base uses.
template <class T>
class PerThreadScratch {
public:
    PerThreadScratch() = default;
    PerThreadScratch(const PerThreadScratch& /*other*/) {}
    PerThreadScratch& operator=(const PerThreadScratch& /*other*/) { return *this; }
    PerThreadScratch(PerThreadScratch&& /*other*/) noexcept {}
    PerThreadScratch& operator=(PerThreadScratch&& /*other*/) noexcept { return *this; }

    [[nodiscard]] T& local() const {
        std::call_once(init_, [this] {
            const int n = std::max(
                1,
                static_cast<int>(Kokkos::DefaultHostExecutionSpace::impl_max_hardware_threads()));
            slots_ = std::make_unique<T[]>(static_cast<std::size_t>(n));
            n_slots_ = n;
        });
        const int tid =
            static_cast<int>(Kokkos::DefaultHostExecutionSpace::impl_hardware_thread_id());
        if (tid < 0 || tid >= n_slots_) {
            throw std::out_of_range("PerThreadScratch: thread id outside the host thread pool");
        }
        return slots_[static_cast<std::size_t>(tid)];
    }

    /// SERIAL ONLY (never inside a Kokkos parallel region): visit every thread's slot, e.g. to
    /// pre-size the Views it holds so that local() users inside parallel_for never allocate.
    template <class F>
    void for_each_slot(F&& f) const {
        (void)local();  // ensures the slots exist
        for (int i = 0; i < n_slots_; ++i) {
            f(slots_[static_cast<std::size_t>(i)]);
        }
    }

private:
    mutable std::once_flag init_;
    mutable std::unique_ptr<T[]> slots_;
    mutable int n_slots_ = 0;
};

/// Element-wise M += alpha * X (replaces Eigen's `M += X` on same-shaped matrices).
inline void axpy(DView2& M, double alpha, const DView2& X) {
    for (int i = 0; i < static_cast<int>(M.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(M.extent(1)); ++j) {
            M(i, j) += alpha * X(i, j);
        }
    }
}

/// Trace of a square matrix view (replaces Eigen's `.trace()`).
[[nodiscard]] inline double trace(const DView2& m) {
    double s = 0.0;
    for (int i = 0; i < static_cast<int>(m.extent(0)); ++i) {
        s += m(i, i);
    }
    return s;
}

/// Frobenius norm of an (n x n) matrix view (replaces Eigen's `.norm()` on a MatrixXd).
[[nodiscard]] inline double frobenius_norm(const DView2& m) {
    double s = 0.0;
    for (int i = 0; i < static_cast<int>(m.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(m.extent(1)); ++j) {
            s += m(i, j) * m(i, j);
        }
    }
    return std::sqrt(s);
}

/// Frobenius norm of (M - M^T), i.e. how far a square matrix is from symmetric.
[[nodiscard]] inline double asymmetry_norm(const DView2& m) {
    double s = 0.0;
    for (int i = 0; i < static_cast<int>(m.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(m.extent(1)); ++j) {
            const double d = m(i, j) - m(j, i);
            s += d * d;
        }
    }
    return std::sqrt(s);
}

/// Rank-1 update M += alpha * v * u^T (outer product accumulate). Genuine matrix-matrix and
/// matrix-vector products use KokkosBlas::gemm/gemv instead (see below) -- this one is just
/// element-wise indexing, not real linear algebra, so it isn't worth a BLAS call.
inline void outer_add(DView2& M, double alpha, const DView1& v, const DView1& u) {
    if (static_cast<int>(M.extent(0)) != static_cast<int>(v.extent(0)) ||
        static_cast<int>(M.extent(1)) != static_cast<int>(u.extent(0))) {
        throw std::invalid_argument("outer_add: M's shape must be (v.extent(0), u.extent(0))");
    }
    for (int i = 0; i < static_cast<int>(v.extent(0)); ++i) {
        for (int j = 0; j < static_cast<int>(u.extent(0)); ++j) {
            M(i, j) += alpha * v[i] * u[j];
        }
    }
}

/// C = alpha * A * B + beta * C, via KokkosBlas::gemm (Trilinos-provided, not hand-rolled).
inline void gemm(char transA, char transB, double alpha, const DView2& A, const DView2& B,
                 double beta, DView2& C) {
    const int a_rows =
        (transA == 'N') ? static_cast<int>(A.extent(0)) : static_cast<int>(A.extent(1));
    const int a_cols =
        (transA == 'N') ? static_cast<int>(A.extent(1)) : static_cast<int>(A.extent(0));
    const int b_rows =
        (transB == 'N') ? static_cast<int>(B.extent(0)) : static_cast<int>(B.extent(1));
    const int b_cols =
        (transB == 'N') ? static_cast<int>(B.extent(1)) : static_cast<int>(B.extent(0));
    if (a_cols != b_rows || a_rows != static_cast<int>(C.extent(0)) ||
        b_cols != static_cast<int>(C.extent(1))) {
        throw std::invalid_argument("gemm: incompatible shapes for C = alpha*op(A)*op(B) + beta*C");
    }
    const char ta[2] = {transA, '\0'};
    const char tb[2] = {transB, '\0'};
    KokkosBlas::gemm(ta, tb, alpha, A, B, beta, C);
}

/// y = alpha * A * x + beta * y, via KokkosBlas::gemv (Trilinos-provided, not hand-rolled).
inline void gemv(char trans, double alpha, const DView2& A, const DView1& x, double beta,
                 DView1& y) {
    const int a_rows =
        (trans == 'N') ? static_cast<int>(A.extent(0)) : static_cast<int>(A.extent(1));
    const int a_cols =
        (trans == 'N') ? static_cast<int>(A.extent(1)) : static_cast<int>(A.extent(0));
    if (a_cols != static_cast<int>(x.extent(0)) || a_rows != static_cast<int>(y.extent(0))) {
        throw std::invalid_argument("gemv: incompatible shapes for y = alpha*op(A)*x + beta*y");
    }
    const char t[2] = {trans, '\0'};
    KokkosBlas::gemv(t, alpha, A, x, beta, y);
}

/// Dense inverse of a small square matrix, via KokkosBatched::SerialInverseLU (Trilinos-
/// provided LU-based inverse, not hand-rolled). Used for mass-matrix blocks, which are
/// n_basis x n_basis (not always 2x2, so Mat2 doesn't apply here).
[[nodiscard]] inline DView2 invert_dense(const DView2& A) {
    const int n = static_cast<int>(A.extent(0));
    if (static_cast<int>(A.extent(1)) != n) {
        throw std::invalid_argument("invert_dense: A must be square");
    }
    DView2 A_copy("invert_dense_A", n, n);
    Kokkos::deep_copy(A_copy, A);
    // SerialInverseLU expects A already LU-factored (it only copies A and runs SolveLU on it), so
    // factor first. No pivoting: every caller inverts SPD (mass) or diagonally dominant blocks.
    if (KokkosBatched::SerialLU<KokkosBlas::Algo::LU::Unblocked>::invoke(A_copy) != 0) {
        throw std::runtime_error("invert_dense: LU factorisation failed");
    }
    DView1 workspace("invert_dense_ws", n * n);
    KokkosBatched::SerialInverseLU<KokkosBlas::Algo::LU::Unblocked>::invoke(A_copy, workspace);
    return A_copy;
}

}  // namespace dgfem
