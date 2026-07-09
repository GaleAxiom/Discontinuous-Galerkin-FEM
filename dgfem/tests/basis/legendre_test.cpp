#include <cmath>
#include <dgfem/basis/legendre.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/quadrature/factory.hpp>
#include <dgfem/reference/elements.hpp>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

TEST(LegendreBasisTest, ThrowsErrorForHighOrder) {
    // MAX_ORDER is now 10, so 11 should throw
    EXPECT_THROW(LegendreBasis(11), std::invalid_argument);
}

TEST(LegendreBasisTest, CorrectBasisCount) {
    // Test for various orders up to MAX_ORDER
    for (int order = 1; order <= 10; ++order) {
        LegendreBasis basis(order);
        auto n_basis = basis.compute_n_basis();
        EXPECT_EQ(n_basis, std::pow(order + 1, 2));
    }
}

TEST(LegendreBasisTest, EvaluateAtOrigin) {
    LegendreBasis basis(2);  // Test with order 2
    Vec2 origin{0.0, 0.0};

    DView1 values = basis.evaluate(origin);
    EXPECT_EQ(values.size(), 9);  // (2+1)^2 = 9 basis functions

    // Expected values at origin for order 2
    // phi_ij(x,y) = P_i(x) * P_j(y)
    // P_0(0) = 1, P_1(0) = 0, P_2(0) = -0.5
    // The basis functions are ordered by j, then i.
    // i=0, j=0: P_0(0)P_0(0) = 1
    // i=1, j=0: P_1(0)P_0(0) = 0
    // i=2, j=0: P_2(0)P_0(0) = -0.5
    // i=0, j=1: P_0(0)P_1(0) = 0
    // i=1, j=1: P_1(0)P_1(0) = 0
    // i=2, j=1: P_2(0)P_1(0) = 0
    // i=0, j=2: P_0(0)P_2(0) = -0.5
    // i=1, j=2: P_1(0)P_2(0) = 0
    // i=2, j=2: P_2(0)P_2(0) = 0.25
    double expected_values[9] = {1.0, 0.0, -0.5, 0.0, 0.0, 0.0, -0.5, 0.0, 0.25};

    for (int i = 0; i < static_cast<int>(values.size()); ++i) {
        EXPECT_NEAR(values(i), expected_values[i], 1e-12);
    }
}

TEST(LegendreBasisTest, EvaluateGradientAtOrigin) {
    LegendreBasis basis(2);
    Vec2 origin{0.0, 0.0};

    DView2 gradient = basis.evaluate_gradient(origin);
    EXPECT_EQ(gradient.extent(0), 9);  // (2+1)^2 = 9 basis functions
    EXPECT_EQ(gradient.extent(1), 2);  // 2D gradient

    // At origin, grad(phi_ij) = (P'_i(0)P_j(0), P_i(0)P'_j(0))
    // P_0(0)=1, P_1(0)=0, P_2(0)=-0.5
    // P'_0(0)=0, P'_1(0)=1, P'_2(0)=0
    // The basis functions are ordered by j, then i.
    DView2 expected_gradient("expected_gradient", 9, 2);
    // k=1: phi_10 = P_1(x)P_0(y) -> grad(P'_1(0)P_0(0), P_1(0)P'_0(0)) = (1*1, 0*0) = (1,0)
    expected_gradient(1, 0) = 1.0;
    expected_gradient(1, 1) = 0.0;
    // k=3: phi_01 = P_0(x)P_1(y) -> grad(P'_0(0)P_1(0), P_0(0)P'_1(0)) = (0*0, 1*1) = (0,1)
    expected_gradient(3, 0) = 0.0;
    expected_gradient(3, 1) = 1.0;
    // k=7: phi_12 = P_1(x)P_2(y) -> grad(P'_1(0)P_2(0), P_1(0)P'_2(0)) = (1*(-0.5), 0*0) = (-0.5,0)
    expected_gradient(7, 0) = -0.5;
    expected_gradient(7, 1) = 0.0;
    // k=5: phi_21 = P_2(x)P_1(y) -> grad(P'_2(0)P_1(0), P_2(0)P'_1(0)) = (0*0, -0.5*1) = (0,-0.5)
    expected_gradient(5, 0) = 0.0;
    expected_gradient(5, 1) = -0.5;

    for (int i = 0; i < static_cast<int>(gradient.extent(0)); ++i) {
        EXPECT_NEAR(gradient(i, 0), expected_gradient(i, 0), 1e-12);
        EXPECT_NEAR(gradient(i, 1), expected_gradient(i, 1), 1e-12);
    }
}

TEST(LegendreBasisTest, EvaluateAtCorners) {
    LegendreBasis basis(1);  // Test with linear basis

    // Test at all four corners of reference quad [-1,1]²
    std::vector<std::pair<Vec2, std::string>> corners = {{Vec2{-1.0, -1.0}, "bottom-left"},
                                                         {Vec2{1.0, -1.0}, "bottom-right"},
                                                         {Vec2{1.0, 1.0}, "top-right"},
                                                         {Vec2{-1.0, 1.0}, "top-left"}};

    for (const auto& [corner, name] : corners) {
        DView1 values = basis.evaluate(corner);
        EXPECT_EQ(values.size(), 4) << "At corner: " << name;

        // For tensor product: φᵢⱼ(x,y) = Pᵢ(x)Pⱼ(y)
        // Ordering: (i,j) = (0,0), (1,0), (0,1), (1,1)
        double x = corner[0], y = corner[1];
        EXPECT_NEAR(values(0), 1.0, 1e-12) << "P₀(x)P₀(y) at " << name;    // 1*1 = 1
        EXPECT_NEAR(values(1), x, 1e-12) << "P₁(x)P₀(y) at " << name;      // x*1 = x
        EXPECT_NEAR(values(2), y, 1e-12) << "P₀(x)P₁(y) at " << name;      // 1*y = y
        EXPECT_NEAR(values(3), x * y, 1e-12) << "P₁(x)P₁(y) at " << name;  // x*y
    }
}

// Test orthogonality of Legendre basis over reference quad
TEST(LegendreBasisTest, OrthogonalityVerification) {
    LegendreBasis basis(2);  // Quadratic basis

    // Use Gauss-Legendre quadrature - order 3 is sufficient for degree 4 polynomials
    auto quad = QuadratureFactory::gauss_legendre_quad(3);

    int n_basis = basis.compute_n_basis();  // 9 for order 2
    DView2 gram_matrix("gram_matrix", n_basis, n_basis);

    for (int q = 0; q < quad->size(); ++q) {
        Vec2 qp = row2(quad->points, q);
        double w = quad->weights(q);
        DView1 phi = basis.evaluate(qp);

        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                gram_matrix(i, j) += w * phi(i) * phi(j);
            }
        }
    }

    // Reference quad [-1,1]² has area 4, but Legendre polynomials
    // are orthogonal with ∫₋₁¹ Pᵢ Pⱼ dx = 2/(2i+1) δᵢⱼ
    // For tensor product: ∫∫ Pᵢ(x)Pⱼ(y)Pₖ(x)Pₗ(y) = [2/(2i+1)δᵢₖ][2/(2j+1)δⱼₗ]

    // Expected normalization for Legendre polynomials
    auto norm_factor = [](int n) { return std::sqrt(2.0 / (2.0 * n + 1.0)); };

    for (int i = 0; i < n_basis; ++i) {
        for (int j = 0; j < n_basis; ++j) {
            // Basis is ordered: (0,0), (1,0), (2,0), (0,1), (1,1), (2,1), (0,2), (1,2), (2,2)
            int i_x = i % 3;  // x polynomial degree
            int i_y = i / 3;  // y polynomial degree
            int j_x = j % 3;
            int j_y = j / 3;

            double expected;
            if (i_x == j_x && i_y == j_y) {
                // Diagonal: ||Pᵢ(x)||² ||Pⱼ(y)||² = [2/(2i+1)][2/(2j+1)]
                expected = (2.0 / (2.0 * i_x + 1.0)) * (2.0 / (2.0 * i_y + 1.0));
            } else {
                // Off-diagonal: should be zero (orthogonal)
                expected = 0.0;
            }

            EXPECT_NEAR(gram_matrix(i, j), expected, 1e-10)
                << "Orthogonality failed for basis (" << i_x << "," << i_y << ") and (" << j_x
                << "," << j_y << ")";
        }
    }
}

// Test numerical gradient verification
TEST(LegendreBasisTest, NumericalGradientVerification) {
    LegendreBasis basis(2);
    Vec2 test_point{0.3, -0.5};
    double h = 1e-7;

    DView2 grad_analytical = basis.evaluate_gradient(test_point);

    int n_basis = basis.compute_n_basis();
    DView2 grad_numerical("grad_numerical", n_basis, 2);

    for (int i = 0; i < n_basis; ++i) {
        // x-derivative
        double val_plus_x = basis.evaluate(test_point + Vec2{h, 0})(i);
        double val_minus_x = basis.evaluate(test_point - Vec2{h, 0})(i);
        grad_numerical(i, 0) = (val_plus_x - val_minus_x) / (2 * h);

        // y-derivative
        double val_plus_y = basis.evaluate(test_point + Vec2{0, h})(i);
        double val_minus_y = basis.evaluate(test_point - Vec2{0, h})(i);
        grad_numerical(i, 1) = (val_plus_y - val_minus_y) / (2 * h);
    }

    for (int i = 0; i < n_basis; ++i) {
        EXPECT_NEAR(grad_analytical(i, 0), grad_numerical(i, 0), 1e-5)
            << "x-gradient mismatch for basis " << i;
        EXPECT_NEAR(grad_analytical(i, 1), grad_numerical(i, 1), 1e-5)
            << "y-gradient mismatch for basis " << i;
    }
}

TEST(LegendreBasisTest, GradientAtDomainEdgesMatchesExactEndpointDerivatives) {
    // Regression test for a wrong-signed endpoint branch in legendre_derivative: the exact
    // identities are P'_n(+1) = n(n+1)/2 (positive for ALL n) and P'_n(-1) =
    // (-1)^(n+1)*n(n+1)/2. The old code applied the parity factor at BOTH endpoints, flipping
    // every odd-degree derivative at x = +1 (P'_1(1) returned -1 instead of +1). Face
    // quadrature points of a quad element lie exactly on xi = +-1 / eta = +-1, so this
    // corrupted the sign of "dphi_dx_face" for every face on the reference xi=+1/eta=+1 edges
    // -- confirmed as the root cause of the turbulent channel flow example's top-wall viscous
    // flux INJECTING momentum (anti-drag) instead of draining it.
    //
    // Checked through the public evaluate_gradient interface at points on the domain edges,
    // against one-sided numerical differentiation from the interior.
    LegendreBasis basis(3);
    int n_basis = basis.compute_n_basis();
    double h = 1e-7;

    for (Vec2 edge_point : {Vec2{0.3, 1.0}, Vec2{0.3, -1.0}, Vec2{1.0, -0.2}, Vec2{-1.0, -0.2}}) {
        DView2 grad_analytical = basis.evaluate_gradient(edge_point);
        for (int i = 0; i < n_basis; ++i) {
            for (int d = 0; d < 2; ++d) {
                // One-sided (interior-pointing) finite difference, second order.
                Vec2 step{0.0, 0.0};
                step[d] = (edge_point[d] > 0.5 || edge_point[d] < -0.5)
                              ? ((edge_point[d] > 0) ? -h : h)
                              : h;
                // Use a symmetric difference along d if the point is interior in d.
                double numerical;
                if (std::abs(edge_point[d]) < 0.999) {
                    Vec2 dp{0.0, 0.0};
                    dp[d] = h;
                    numerical = (basis.evaluate(edge_point + dp)(i) -
                                 basis.evaluate(edge_point - dp)(i)) /
                                (2 * h);
                } else {
                    // Second-order one-sided difference into the domain.
                    double s = (edge_point[d] > 0) ? -1.0 : 1.0;
                    Vec2 d1{0.0, 0.0}, d2{0.0, 0.0};
                    d1[d] = s * h;
                    d2[d] = 2 * s * h;
                    double f0 = basis.evaluate(edge_point)(i);
                    double f1 = basis.evaluate(edge_point + d1)(i);
                    double f2 = basis.evaluate(edge_point + d2)(i);
                    numerical = s * (-3.0 * f0 + 4.0 * f1 - f2) / (2 * h);
                }
                EXPECT_NEAR(grad_analytical(i, d), numerical, 1e-4)
                    << "gradient mismatch for basis " << i << " direction " << d << " at edge ("
                    << edge_point[0] << "," << edge_point[1] << ")";
            }
        }
    }
}
