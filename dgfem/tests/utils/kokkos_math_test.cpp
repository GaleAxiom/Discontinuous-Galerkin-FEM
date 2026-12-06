/**
 * @file kokkos_math_test.cpp
 * @brief Unit tests for DynVec, the small-buffer-optimized dynamic-width state vector added in
 * runtime-width state vector. Exercises the type in complete isolation before any production
 * call site references it, per the plan's TDD-safe rollout sequence.
 */

#include <dgfem/kokkos_math.hpp>

#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

TEST(DynVecTest, ConstructsZeroInitializedAtGivenSize) {
    DynVec v(6);
    EXPECT_EQ(v.size(), 6);
    for (int i = 0; i < v.size(); ++i) {
        EXPECT_DOUBLE_EQ(v[i], 0.0);
    }
}

TEST(DynVecTest, ImplicitlyConvertsFromVec4) {
    Vec4 v4{1.0, 2.0, 3.0, 4.0};
    DynVec v = v4;  // implicit conversion, exercised directly
    ASSERT_EQ(v.size(), 4);
    for (int i = 0; i < 4; ++i) {
        EXPECT_DOUBLE_EQ(v[i], v4[i]);
    }
}

TEST(DynVecTest, Vec4LiteralImplicitlyConvertsWhenPassedToADynVecParameter) {
    // The actual motivating case: a function taking `const DynVec&` called with a bare Vec4{...}
    // literal, matching how BoundaryConditionEuler/IC callbacks are used throughout the
    // codebase's examples and tests.
    auto takes_dynvec = [](const DynVec& v) { return v.size(); };
    EXPECT_EQ(takes_dynvec(Vec4{1.0, 0.0, 0.0, 1.0}), 4);
}

TEST(DynVecTest, ConstructsFromInitializerList) {
    DynVec v{1.0, 2.0, 3.0, 4.0};
    ASSERT_EQ(v.size(), 4);
    EXPECT_DOUBLE_EQ(v[0], 1.0);
    EXPECT_DOUBLE_EQ(v[1], 2.0);
    EXPECT_DOUBLE_EQ(v[2], 3.0);
    EXPECT_DOUBLE_EQ(v[3], 4.0);
}

TEST(DynVecTest, AdditionAndSubtraction) {
    DynVec a{1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    DynVec b{0.5, 0.5, 0.5, 0.5, 0.5, 0.5};

    DynVec sum = a + b;
    DynVec diff = a - b;
    for (int i = 0; i < 6; ++i) {
        EXPECT_DOUBLE_EQ(sum[i], a[i] + 0.5);
        EXPECT_DOUBLE_EQ(diff[i], a[i] - 0.5);
    }
}

TEST(DynVecTest, ScalarMultiplicationBothOrders) {
    DynVec a{1.0, -2.0, 3.0};
    DynVec r1 = 2.0 * a;
    DynVec r2 = a * 2.0;
    for (int i = 0; i < 3; ++i) {
        EXPECT_DOUBLE_EQ(r1[i], 2.0 * a[i]);
        EXPECT_DOUBLE_EQ(r2[i], 2.0 * a[i]);
    }
}

TEST(DynVecTest, UnaryNegation) {
    DynVec a{1.0, -2.0, 3.0};
    DynVec neg = -a;
    EXPECT_DOUBLE_EQ(neg[0], -1.0);
    EXPECT_DOUBLE_EQ(neg[1], 2.0);
    EXPECT_DOUBLE_EQ(neg[2], -3.0);
}

TEST(DynVecTest, CompoundAssignment) {
    DynVec a{1.0, 2.0, 3.0};
    DynVec b{10.0, 20.0, 30.0};

    DynVec a_plus = a;
    a_plus += b;
    EXPECT_DOUBLE_EQ(a_plus[0], 11.0);
    EXPECT_DOUBLE_EQ(a_plus[1], 22.0);
    EXPECT_DOUBLE_EQ(a_plus[2], 33.0);

    DynVec a_minus = a;
    a_minus -= b;
    EXPECT_DOUBLE_EQ(a_minus[0], -9.0);
    EXPECT_DOUBLE_EQ(a_minus[1], -18.0);
    EXPECT_DOUBLE_EQ(a_minus[2], -27.0);
}

TEST(DynVecTest, DotAndNorm) {
    // A 3-4-5 right triangle extended with a zero component: norm should be exactly 5.
    DynVec a{3.0, 4.0, 0.0};
    EXPECT_DOUBLE_EQ(dot(a, a), 25.0);
    EXPECT_DOUBLE_EQ(norm(a), 5.0);

    DynVec b{1.0, 0.0, 0.0};
    DynVec c{0.0, 1.0, 0.0};
    EXPECT_DOUBLE_EQ(dot(b, c), 0.0);
}

TEST(DynVecTest, InlineCapacityBoundaryAtEightStaysCorrect) {
    // kInlineCapacity == 8: this must NOT spill to the heap path.
    std::vector<double> vals(8);
    for (int i = 0; i < 8; ++i) {
        vals[i] = static_cast<double>(i + 1);
    }
    DynVec v(8);
    for (int i = 0; i < 8; ++i) {
        v[i] = vals[i];
    }
    EXPECT_EQ(v.size(), 8);
    for (int i = 0; i < 8; ++i) {
        EXPECT_DOUBLE_EQ(v[i], vals[i]);
    }
    double expected_dot = 0.0;
    for (double x : vals) {
        expected_dot += x * x;
    }
    EXPECT_DOUBLE_EQ(dot(v, v), expected_dot);
}

TEST(DynVecTest, SpillsToHeapPastCapacityAndStaysCorrect) {
    // n=9 > kInlineCapacity (8): must spill to the heap-backed path and still behave correctly.
    constexpr int kN = 9;
    DynVec v(kN);
    for (int i = 0; i < kN; ++i) {
        v[i] = static_cast<double>(i + 1);
    }
    EXPECT_EQ(v.size(), kN);
    for (int i = 0; i < kN; ++i) {
        EXPECT_DOUBLE_EQ(v[i], static_cast<double>(i + 1));
    }

    DynVec w(kN);
    for (int i = 0; i < kN; ++i) {
        w[i] = 1.0;
    }
    DynVec sum = v + w;
    for (int i = 0; i < kN; ++i) {
        EXPECT_DOUBLE_EQ(sum[i], static_cast<double>(i + 1) + 1.0);
    }
}
namespace invert_dense_test {

// A non-diagonal SPD matrix like a mass matrix on a distorted element.
DView2 spd_matrix(int n) {
    DView2 A("A", n, n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A(i, j) = 1.0 / (1.0 + i + j) + (i == j ? 1.0 : 0.0);  // Hilbert + I
        }
    }
    return A;
}

double max_abs_A_Ainv_minus_I(const DView2& A, const DView2& Ainv) {
    const int n = static_cast<int>(A.extent(0));
    double err = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int k = 0; k < n; ++k)
                s += A(i, k) * Ainv(k, j);
            err = std::max(err, std::abs(s - (i == j ? 1.0 : 0.0)));
        }
    }
    return err;
}

TEST(KokkosMathTest, InvertDenseInvertsANonDiagonalSPDMatrix) {
    for (int n : {2, 4, 9, 16}) {
        const DView2 A = spd_matrix(n);
        const DView2 Ainv = dgfem::invert_dense(A);
        EXPECT_LT(max_abs_A_Ainv_minus_I(A, Ainv), 1e-12) << "n=" << n;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < i; ++j) {
                EXPECT_NEAR(Ainv(i, j), Ainv(j, i), 1e-12) << "inverse of SPD must be symmetric";
            }
        }
    }
}

TEST(KokkosMathTest, InvertDenseLeavesTheInputUntouched) {
    const DView2 A = spd_matrix(5);
    const double a01 = A(0, 1);
    (void)dgfem::invert_dense(A);
    EXPECT_EQ(A(0, 1), a01);
}

}  // namespace invert_dense_test
