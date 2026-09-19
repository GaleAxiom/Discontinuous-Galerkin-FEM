#include <dgfem/core/solution.hpp>
#include <dgfem/kokkos_math.hpp>

#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

using namespace dgfem;

TEST(DGSolutionElementCoeffsTest, SetAndGetMatrixRoundTrips) {
    DGSolution solution(/*n_elements=*/3, /*n_basis=*/4, /*n_variables=*/2);

    DView2 coeffs("coeffs", 4, 2);
    for (int b = 0; b < 4; ++b) {
        for (int v = 0; v < 2; ++v) {
            coeffs(b, v) = 10.0 * b + v;
        }
    }
    solution.set_element_coeffs(1, coeffs);

    DView2 retrieved = solution.get_element_coeffs(1);
    ASSERT_EQ(retrieved.extent(0), 4u);
    ASSERT_EQ(retrieved.extent(1), 2u);
    for (int b = 0; b < 4; ++b) {
        for (int v = 0; v < 2; ++v) {
            EXPECT_DOUBLE_EQ(retrieved(b, v), 10.0 * b + v) << "basis " << b << " var " << v;
        }
    }

    // Untouched elements stay zero-initialized.
    DView2 other = solution.get_element_coeffs(0);
    for (int b = 0; b < 4; ++b) {
        for (int v = 0; v < 2; ++v) {
            EXPECT_DOUBLE_EQ(other(b, v), 0.0);
        }
    }
}

TEST(DGSolutionElementCoeffsTest, SetMatrixThrowsOnSizeMismatch) {
    DGSolution solution(2, 4, 2);
    DView2 wrong_shape("coeffs", 3, 2);
    EXPECT_THROW(solution.set_element_coeffs(0, wrong_shape), std::invalid_argument);
}

TEST(DGSolutionElementCoeffsTest, MatrixAccessorsThrowOnOutOfRangeElement) {
    DGSolution solution(2, 4, 1);
    DView2 coeffs("coeffs", 4, 1);
    EXPECT_THROW(solution.get_element_coeffs(-1), std::out_of_range);
    EXPECT_THROW(solution.get_element_coeffs(2), std::out_of_range);
    EXPECT_THROW(solution.set_element_coeffs(-1, coeffs), std::out_of_range);
    EXPECT_THROW(solution.set_element_coeffs(2, coeffs), std::out_of_range);
}

TEST(DGSolutionElementCoeffsTest, SetAndGetPerVariableRoundTrips) {
    DGSolution solution(/*n_elements=*/2, /*n_basis=*/3, /*n_variables=*/2);

    DView1 var1_coeffs("var1", 3);
    var1_coeffs[0] = 1.5;
    var1_coeffs[1] = -2.25;
    var1_coeffs[2] = 4.0;
    solution.set_element_coeffs(0, /*var_id=*/1, var1_coeffs);

    DView1 retrieved = solution.get_element_coeffs(0, 1);
    ASSERT_EQ(retrieved.extent(0), 3u);
    EXPECT_DOUBLE_EQ(retrieved[0], 1.5);
    EXPECT_DOUBLE_EQ(retrieved[1], -2.25);
    EXPECT_DOUBLE_EQ(retrieved[2], 4.0);

    // Variable 0 of the same element was never touched.
    DView1 var0 = solution.get_element_coeffs(0, 0);
    for (int b = 0; b < 3; ++b) {
        EXPECT_DOUBLE_EQ(var0[b], 0.0);
    }
}

TEST(DGSolutionElementCoeffsTest, PerVariableAccessorsThrowOnOutOfRangeVariable) {
    DGSolution solution(2, 3, 2);
    DView1 coeffs("coeffs", 3);
    EXPECT_THROW(solution.get_element_coeffs(0, -1), std::out_of_range);
    EXPECT_THROW(solution.get_element_coeffs(0, 2), std::out_of_range);
    EXPECT_THROW(solution.set_element_coeffs(0, -1, coeffs), std::out_of_range);
    EXPECT_THROW(solution.set_element_coeffs(0, 2, coeffs), std::out_of_range);
}

TEST(DGSolutionGlobalCoeffsTest, SetAndGetGlobalVectorRoundTrips) {
    DGSolution solution(/*n_elements=*/2, /*n_basis=*/3, /*n_variables=*/2);
    ASSERT_EQ(solution.get_total_dofs(), 12);

    DView1 flat("flat", 12);
    for (int i = 0; i < 12; ++i) {
        flat[i] = static_cast<double>(100 + i);
    }
    solution.set_global_coeffs(flat);

    DView1 retrieved = solution.get_global_coeffs();
    ASSERT_EQ(retrieved.extent(0), 12u);
    for (int i = 0; i < 12; ++i) {
        EXPECT_DOUBLE_EQ(retrieved[i], 100.0 + i) << "flat index " << i;
    }

    // Cross-check against the documented layout used by get_dof_indices: flat index for
    // (elem, basis, var) is elem*n_basis*n_vars + basis*n_vars + var.
    DView2 elem1_coeffs = solution.get_element_coeffs(1);
    EXPECT_DOUBLE_EQ(elem1_coeffs(2, 1), 100.0 + (1 * 3 * 2 + 2 * 2 + 1));
}

TEST(DGSolutionGlobalCoeffsTest, SetGlobalThrowsOnSizeMismatch) {
    DGSolution solution(2, 3, 2);
    DView1 wrong_size("flat", 5);
    EXPECT_THROW(solution.set_global_coeffs(wrong_size), std::invalid_argument);
}

TEST(DGSolutionZeroTest, ZeroesPreviouslyNonzeroData) {
    DGSolution solution(2, 2, 2);

    DView1 flat("flat", solution.get_total_dofs());
    for (int i = 0; i < solution.get_total_dofs(); ++i) {
        flat[i] = static_cast<double>(i + 1);
    }
    solution.set_global_coeffs(flat);

    // Sanity check the data actually landed before zeroing.
    ASSERT_NE(solution.get_global_coeffs()[0], 0.0);

    solution.zero();

    DView1 zeroed = solution.get_global_coeffs();
    for (int i = 0; i < solution.get_total_dofs(); ++i) {
        EXPECT_DOUBLE_EQ(zeroed[i], 0.0) << "flat index " << i;
    }
    for (int e = 0; e < solution.get_n_elements(); ++e) {
        DView2 elem_coeffs = solution.get_element_coeffs(e);
        for (int b = 0; b < solution.get_n_basis(); ++b) {
            for (int v = 0; v < solution.get_n_variables(); ++v) {
                EXPECT_DOUBLE_EQ(elem_coeffs(b, v), 0.0);
            }
        }
    }
}

TEST(DGSolutionDofIndicesTest, MatchesDocumentedFlatIndexFormula) {
    // indices_to_flat(elem, basis, var) = elem*n_basis*n_vars + basis*n_vars + var (see
    // solution.cpp); get_dof_indices(elem_id, var_id) must produce exactly that sequence over
    // basis = 0..n_basis-1 for the fixed (elem_id, var_id).
    DGSolution solution(/*n_elements=*/3, /*n_basis=*/4, /*n_variables=*/2);

    std::vector<int> indices = solution.get_dof_indices(1, 1);
    ASSERT_EQ(indices.size(), 4u);
    std::vector<int> expected = {9, 11, 13, 15};
    EXPECT_EQ(indices, expected);

    // var_id defaults to 0.
    std::vector<int> default_var_indices = solution.get_dof_indices(1);
    std::vector<int> expected_default = {8, 10, 12, 14};
    EXPECT_EQ(default_var_indices, expected_default);
}

TEST(DGSolutionDofIndicesTest, DofIndicesAreConsistentWithGlobalCoeffsLayout) {
    DGSolution solution(2, 3, 2);
    DView1 flat("flat", solution.get_total_dofs());
    for (int i = 0; i < solution.get_total_dofs(); ++i) {
        flat[i] = static_cast<double>(i);
    }
    solution.set_global_coeffs(flat);

    // For every (elem, var), the values at get_dof_indices(elem, var) in the global vector must
    // equal the per-variable element coefficients themselves (elementwise, in basis order).
    for (int e = 0; e < solution.get_n_elements(); ++e) {
        for (int v = 0; v < solution.get_n_variables(); ++v) {
            std::vector<int> indices = solution.get_dof_indices(e, v);
            DView1 var_coeffs = solution.get_element_coeffs(e, v);
            DView1 global = solution.get_global_coeffs();
            for (int b = 0; b < solution.get_n_basis(); ++b) {
                EXPECT_DOUBLE_EQ(global[indices[b]], var_coeffs[b])
                    << "elem " << e << " var " << v << " basis " << b;
            }
        }
    }
}

TEST(DGSolutionDofIndicesTest, ThrowsOnOutOfRangeElementOrVariable) {
    DGSolution solution(2, 3, 2);
    EXPECT_THROW(solution.get_dof_indices(-1, 0), std::out_of_range);
    EXPECT_THROW(solution.get_dof_indices(2, 0), std::out_of_range);
    EXPECT_THROW(solution.get_dof_indices(0, -1), std::out_of_range);
    EXPECT_THROW(solution.get_dof_indices(0, 2), std::out_of_range);
}

TEST(DGSolutionGettersTest, ReportConstructorDimensions) {
    DGSolution solution(5, 6, 3);
    EXPECT_EQ(solution.get_n_elements(), 5);
    EXPECT_EQ(solution.get_n_basis(), 6);
    EXPECT_EQ(solution.get_n_variables(), 3);
    EXPECT_EQ(solution.get_total_dofs(), 5 * 6 * 3);
}
