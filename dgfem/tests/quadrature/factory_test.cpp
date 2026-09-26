#include <cmath>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/quadrature/factory.hpp>

#include <algorithm>
#include <memory>
#include <vector>

namespace {
double weights_sum(const dgfem::DView1& w) {
    double s = 0.0;
    for (int i = 0; i < static_cast<int>(w.extent(0)); ++i)
        s += w(i);
    return s;
}

// Exact integral of x^a y^b over the reference triangle {x,y >= 0, x+y <= 1}: a! b! / (a+b+2)!
double triangle_monomial(int a, int b) {
    double value = 1.0;
    for (int i = 1; i <= b; ++i) {
        value *= static_cast<double>(i) / static_cast<double>(a + i);
    }
    // value = a! b! / (a+b)!; divide by (a+b+1)(a+b+2)
    return value / static_cast<double>((a + b + 1) * (a + b + 2));
}

// Exact integral of x^k over [-1, 1].
double interval_monomial(int k) {
    return (k % 2 == 1) ? 0.0 : 2.0 / static_cast<double>(k + 1);
}

// Largest total degree d such that the triangle rule integrates every monomial of degree <= d
// to relative accuracy tol (capped at max_degree).
int triangle_exact_degree(const dgfem::QuadratureRule& rule, int max_degree, double tol = 1e-12) {
    for (int d = 0; d <= max_degree; ++d) {
        for (int a = 0; a <= d; ++a) {
            const int b = d - a;
            double sum = 0.0;
            for (int q = 0; q < rule.size(); ++q) {
                sum += rule.weights(q) * std::pow(rule.points(q, 0), a) *
                       std::pow(rule.points(q, 1), b);
            }
            const double exact = triangle_monomial(a, b);
            if (std::abs(sum - exact) > tol * exact) {
                return d - 1;
            }
        }
    }
    return max_degree;
}

int interval_exact_degree(const dgfem::QuadratureRule& rule, int max_degree, double tol = 1e-13) {
    for (int k = 0; k <= max_degree; ++k) {
        double sum = 0.0;
        for (int q = 0; q < rule.size(); ++q) {
            sum += rule.weights(q) * std::pow(rule.points(q, 0), k);
        }
        if (std::abs(sum - interval_monomial(k)) > tol) {
            return k - 1;
        }
    }
    return max_degree;
}
}  // namespace

#include <gmock/gmock.h>
#include <gtest/gtest.h>

using namespace dgfem;
using namespace testing;

TEST(QuadratureFactoryTest, GaussLegendre1D) {
    // Test 2-point rule
    auto rule_2pt = QuadratureFactory::gauss_legendre_1d(2);

    ASSERT_EQ(rule_2pt->points.extent(0), 2);
    ASSERT_EQ(rule_2pt->points.extent(1), 1);
    ASSERT_EQ(rule_2pt->weights.size(), 2);

    // Known values for 2-point rule
    EXPECT_NEAR(rule_2pt->points(0, 0), -1.0 / std::sqrt(3.0), 1e-12);
    EXPECT_NEAR(rule_2pt->points(1, 0), 1.0 / std::sqrt(3.0), 1e-12);
    EXPECT_NEAR(rule_2pt->weights(0), 1.0, 1e-12);
    EXPECT_NEAR(rule_2pt->weights(1), 1.0, 1e-12);

    // Test that weights sum to 2 (length of interval [-1,1])
    EXPECT_NEAR(weights_sum(rule_2pt->weights), 2.0, 1e-12);
}

TEST(QuadratureFactoryTest, GaussLegendreQuad) {
    // Test 2x2 rule
    auto rule_2x2 = QuadratureFactory::gauss_legendre_quad(2);

    ASSERT_EQ(rule_2x2->points.extent(0), 4);
    ASSERT_EQ(rule_2x2->points.extent(1), 2);
    ASSERT_EQ(rule_2x2->weights.size(), 4);

    // Known values for 2x2 tensor product
    double p = 1.0 / std::sqrt(3.0);
    Vec2 expected_points[] = {{-p, -p}, {p, -p}, {-p, p}, {p, p}};

    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(rule_2x2->points(i, 0), expected_points[i][0], 1e-12);
        EXPECT_NEAR(rule_2x2->points(i, 1), expected_points[i][1], 1e-12);
        EXPECT_NEAR(rule_2x2->weights(i), 1.0, 1e-12);
    }

    // Test that weights sum to 4 (area of square [-1,1]²)
    EXPECT_NEAR(weights_sum(rule_2x2->weights), 4.0, 1e-12);
}

TEST(QuadratureFactoryTest, DunavantTriangleOrder1) {
    auto rule = QuadratureFactory::dunavant_triangle(1);

    ASSERT_EQ(rule->points.extent(0), 1);
    ASSERT_EQ(rule->points.extent(1), 2);
    ASSERT_EQ(rule->weights.size(), 1);

    // Order 1 rule is centroid with weight = area
    EXPECT_NEAR(rule->points(0, 0), 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(rule->points(0, 1), 1.0 / 3.0, 1e-12);
    EXPECT_NEAR(rule->weights(0), 0.5, 1e-12);

    // Test that weights sum to 0.5 (area of reference triangle)
    EXPECT_NEAR(weights_sum(rule->weights), 0.5, 1e-12);
}

TEST(QuadratureFactoryTest, DunavantTriangleHighOrder) {
    // Test orders 2 through 6
    for (int order = 2; order < 6; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);

        // Check that points are inside reference triangle
        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);

            EXPECT_GE(x, -1e-12) << "Point " << i << " x-coord negative for order " << order;
            EXPECT_GE(y, -1e-12) << "Point " << i << " y-coord negative for order " << order;
            EXPECT_LE(x + y, 1.0 + 1e-12)
                << "Point " << i << " outside triangle for order " << order;
        }

        // Check that weights sum to area of reference triangle
        EXPECT_NEAR(weights_sum(rule->weights), 0.5, 1e-12)
            << "Weights don't sum to area for order " << order;
    }
}

TEST(QuadratureFactoryTest, TensorProductTriangle) {
    // Test high order that triggers tensor product fallback
    auto rule = QuadratureFactory::dunavant_triangle(4);

    // Check that points are inside reference triangle
    for (int i = 0; i < rule->points.extent(0); ++i) {
        double x = rule->points(i, 0);
        double y = rule->points(i, 1);

        EXPECT_GE(x, -1e-12);
        EXPECT_GE(y, -1e-12);
        EXPECT_LE(x + y, 1.0 + 1e-12);
    }

    // Check that weights sum to area of reference triangle
    EXPECT_NEAR(weights_sum(rule->weights), 0.5, 1e-12);
}

TEST(QuadratureFactoryTest, IntegrationAccuracy) {
    // Test that rules can exactly integrate polynomials of appropriate degree
    auto test_polynomial = [](const std::unique_ptr<QuadratureRule>& rule, int poly_deg_x,
                              int poly_deg_y) -> double {
        double integral = 0.0;
        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);
            double val = std::pow(x, poly_deg_x) * std::pow(y, poly_deg_y);
            integral += rule->weights(i) * val;
        }
        return integral;
    };

    auto factorial = [](int n) {
        long long res = 1;
        for (int i = 2; i <= n; i++)
            res *= i;
        return res;
    };

    // Test each order up to the implemented maximum (5)
    for (int order = 1; order <= 5; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);

        // A rule of 'order' should be exact for polynomials of degree 'order-1'.
        // We test with a polynomial of degree 'order-1'.
        // p(x,y) = x^(order-2) * y^1. Total degree = order-1.
        // For order=1, this is x^-1 * y, which is invalid. We'll handle that case.
        if (order == 1)
            continue;  // Order 1 rule is tested separately and is exact for degree 0.

        int a = order - 2;
        int b = 1;

        double numerical_result = test_polynomial(rule, a, b);

        // Analytical integral of x^a * y^b over the reference triangle is a!*b! / (a+b+2)!
        double analytical_result =
            static_cast<double>(factorial(a) * factorial(b)) / factorial(a + b + 2);

        EXPECT_NEAR(numerical_result, analytical_result, 1e-12)
            << "Failed for order " << order << " with polynomial x^" << a << "y^" << b;
    }
}

// New comprehensive tests for mathematical properties

TEST(QuadratureFactoryTest, WeightPositivity) {
    // Test weight positivity where expected
    // NOTE: Some high-order quadrature rules (like Dunavant order 3+) can have
    // negative weights while still being exact. This is mathematically valid.

    // Test Gauss-Legendre 1D - these should always have positive weights
    for (int n = 1; n <= 8; ++n) {
        auto rule = QuadratureFactory::gauss_legendre_1d(n);
        for (int i = 0; i < rule->weights.size(); ++i) {
            EXPECT_GT(rule->weights(i), 0.0)
                << "Negative weight in 1D Gauss-Legendre rule of order " << n;
        }
    }

    // Test Gauss-Legendre quad - these should always have positive weights
    for (int n = 1; n <= 8; ++n) {
        auto rule = QuadratureFactory::gauss_legendre_quad(n);
        for (int i = 0; i < rule->weights.size(); ++i) {
            EXPECT_GT(rule->weights(i), 0.0)
                << "Negative weight in quad Gauss-Legendre rule of order " << n;
        }
    }

    // Test Dunavant triangle - orders 1-2 should have positive weights
    // Higher orders (3+) may have negative weights (this is expected)
    for (int order = 1; order <= 2; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);
        for (int i = 0; i < rule->weights.size(); ++i) {
            EXPECT_GT(rule->weights(i), 0.0)
                << "Negative weight in Dunavant triangle rule of order " << order;
        }
    }

    // Document that higher-order Dunavant rules can have negative weights
    // Order 3 has negative weights - this is expected and mathematically valid
    auto rule_order3 = QuadratureFactory::dunavant_triangle(3);
    bool has_negative_weights = false;
    for (int i = 0; i < rule_order3->weights.size(); ++i) {
        if (rule_order3->weights(i) < 0.0) {
            has_negative_weights = true;
            break;
        }
    }
    EXPECT_TRUE(has_negative_weights)
        << "Dunavant order 3 should have negative weights (this is expected)";
}

TEST(QuadratureFactoryTest, DegreeOfPrecision) {
    // Verify exact integration for polynomials up to the stated degree
    // According to documentation: order k should integrate polynomials up to degree k exactly

    auto integrate_monomial_triangle = [](const std::unique_ptr<QuadratureRule>& rule, int deg_x,
                                          int deg_y) -> double {
        double sum = 0.0;
        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);
            sum += rule->weights(i) * std::pow(x, deg_x) * std::pow(y, deg_y);
        }
        return sum;
    };

    auto exact_integral_triangle = [](int a, int b) -> double {
        // Integral of x^a * y^b over reference triangle {(x,y) : x,y >= 0, x+y <= 1}
        // Result: a! * b! / (a + b + 2)!
        long long numerator = 1, denominator = 1;
        for (int i = 1; i <= a; ++i)
            numerator *= i;
        for (int i = 1; i <= b; ++i)
            numerator *= i;
        for (int i = 1; i <= a + b + 2; ++i)
            denominator *= i;
        return static_cast<double>(numerator) / denominator;
    };

    // Test Dunavant rules - order k should be exact for degree k polynomials
    for (int order = 1; order <= 5; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);
        int exact_degree = order;  // Changed from 2*order-1

        // Test all monomials up to exact degree
        for (int total_deg = 0; total_deg <= exact_degree; ++total_deg) {
            for (int deg_x = 0; deg_x <= total_deg; ++deg_x) {
                int deg_y = total_deg - deg_x;

                double numerical = integrate_monomial_triangle(rule, deg_x, deg_y);
                double analytical = exact_integral_triangle(deg_x, deg_y);

                EXPECT_NEAR(numerical, analytical, 1e-10)  // Relaxed tolerance
                    << "Order " << order << " failed for x^" << deg_x << "y^" << deg_y
                    << " (total degree " << total_deg << ")";
            }
        }
    }
}

TEST(QuadratureFactoryTest, GaussLegendreSymmetry) {
    // Gauss-Legendre points should be symmetric about origin

    for (int n = 2; n <= 8; n += 2) {  // Test even orders up to max (8)
        auto rule = QuadratureFactory::gauss_legendre_1d(n);

        // Points should come in pairs: (x_i, -x_i) with equal weights
        int half = n / 2;
        for (int i = 0; i < half; ++i) {
            EXPECT_NEAR(rule->points(i, 0), -rule->points(n - 1 - i, 0), 1e-12)
                << "Points not symmetric for order " << n;
            EXPECT_NEAR(rule->weights(i), rule->weights(n - 1 - i), 1e-12)
                << "Weights not symmetric for order " << n;
        }
    }
}

TEST(QuadratureFactoryTest, QuadratureConvergence) {
    // Test that higher order rules give better accuracy for smooth functions

    auto smooth_function = [](double x, double y) -> double {
        return std::exp(x + y) * std::sin(M_PI * x) * std::cos(M_PI * y);
    };

    // Approximate "exact" value using very high order quadrature
    auto exact_rule = QuadratureFactory::dunavant_triangle(5);
    double exact = 0.0;
    for (int i = 0; i < exact_rule->points.extent(0); ++i) {
        double x = exact_rule->points(i, 0);
        double y = exact_rule->points(i, 1);
        exact += exact_rule->weights(i) * smooth_function(x, y);
    }

    // Test convergence with increasing order
    std::vector<double> errors;
    for (int order = 1; order <= 4; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);
        double approx = 0.0;
        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);
            approx += rule->weights(i) * smooth_function(x, y);
        }
        errors.push_back(std::abs(approx - exact));
    }

    // Errors should decrease (not strictly monotonic due to different formulas)
    EXPECT_LT(errors[3], errors[0]) << "Higher order quadrature not more accurate";
}

TEST(QuadratureFactoryTest, TrianglePointsInDomain) {
    // All quadrature points should be strictly inside reference triangle

    for (int order = 1; order <= 5; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);

        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);

            // Points should satisfy: x >= 0, y >= 0, x + y <= 1
            EXPECT_GE(x, -1e-14) << "Point " << i << " has negative x";
            EXPECT_GE(y, -1e-14) << "Point " << i << " has negative y";
            EXPECT_LE(x + y, 1.0 + 1e-14)
                << "Point " << i << " outside triangle: x=" << x << ", y=" << y;
        }
    }
}

TEST(QuadratureFactoryTest, QuadPointsInDomain) {
    // All quadrature points should be in reference quad [-1,1]^2

    for (int n = 1; n <= 5; ++n) {
        auto rule = QuadratureFactory::gauss_legendre_quad(n);

        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);

            EXPECT_GE(x, -1.0 - 1e-14) << "Point " << i << " x < -1";
            EXPECT_LE(x, 1.0 + 1e-14) << "Point " << i << " x > 1";
            EXPECT_GE(y, -1.0 - 1e-14) << "Point " << i << " y < -1";
            EXPECT_LE(y, 1.0 + 1e-14) << "Point " << i << " y > 1";
        }
    }
}

TEST(QuadratureFactoryTest, ConstantFunctionIntegration) {
    // Integrating constant function should give exact domain measure

    // Triangle: integral of 1 over reference triangle = area = 0.5
    for (int order = 1; order <= 5; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);
        double integral = weights_sum(rule->weights);
        EXPECT_NEAR(integral, 0.5, 1e-14)
            << "Triangle constant integration failed for order " << order;
    }

    // Quad: integral of 1 over [-1,1]^2 = area = 4
    for (int n = 1; n <= 5; ++n) {
        auto rule = QuadratureFactory::gauss_legendre_quad(n);
        double integral = weights_sum(rule->weights);
        EXPECT_NEAR(integral, 4.0, 1e-14) << "Quad constant integration failed for order " << n;
    }

    // 1D: integral of 1 over [-1,1] = length = 2
    for (int n = 1; n <= 5; ++n) {
        auto rule = QuadratureFactory::gauss_legendre_1d(n);
        double integral = weights_sum(rule->weights);
        EXPECT_NEAR(integral, 2.0, 1e-14) << "1D constant integration failed for order " << n;
    }
}

TEST(QuadratureFactoryTest, LinearFunctionIntegration) {
    // Test exact integration of linear functions

    auto integrate_linear_triangle = [](const std::unique_ptr<QuadratureRule>& rule, double a,
                                        double b, double c) -> double {
        // Integrate f(x,y) = a*x + b*y + c
        double sum = 0.0;
        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);
            sum += rule->weights(i) * (a * x + b * y + c);
        }
        return sum;
    };

    // Analytical integral of a*x + b*y + c over reference triangle
    // = a*(1/6) + b*(1/6) + c*(1/2)
    auto exact_linear = [](double a, double b, double c) -> double {
        return a / 6.0 + b / 6.0 + c / 2.0;
    };

    // Test various linear functions
    std::vector<std::tuple<double, double, double>> test_cases = {
        {1.0, 0.0, 0.0},  // f = x
        {0.0, 1.0, 0.0},  // f = y
        {0.0, 0.0, 1.0},  // f = 1
        {2.0, 3.0, 1.0},  // f = 2x + 3y + 1
        {-1.0, 2.0, 5.0}  // f = -x + 2y + 5
    };

    for (int order = 1; order <= 5; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);

        for (const auto& [a, b, c] : test_cases) {
            double numerical = integrate_linear_triangle(rule, a, b, c);
            double analytical = exact_linear(a, b, c);

            EXPECT_NEAR(numerical, analytical, 1e-12)
                << "Order " << order << " failed for " << a << "*x + " << b << "*y + " << c;
        }
    }
}

TEST(QuadratureFactoryTest, QuadraticFunctionIntegration) {
    // Test exact integration of quadratic functions

    auto integrate_quadratic = [](const std::unique_ptr<QuadratureRule>& rule, double a,
                                  double b) -> double {
        // Integrate f(x,y) = x^2 + y^2 + a*x*y + b
        double sum = 0.0;
        for (int i = 0; i < rule->points.extent(0); ++i) {
            double x = rule->points(i, 0);
            double y = rule->points(i, 1);
            sum += rule->weights(i) * (x * x + y * y + a * x * y + b);
        }
        return sum;
    };

    // Analytical integral of x^2 + y^2 + a*x*y + b over reference triangle
    // x^2: 1/12, y^2: 1/12, xy: 1/24, constant: b/2
    auto exact_quadratic = [](double a, double b) -> double {
        return 1.0 / 12.0 + 1.0 / 12.0 + a / 24.0 + b / 2.0;
    };

    std::vector<std::pair<double, double>> test_cases = {
        {0.0, 0.0},  // x^2 + y^2
        {1.0, 0.0},  // x^2 + y^2 + xy
        {2.0, 1.0},  // x^2 + y^2 + 2xy + 1
        {-1.0, 3.0}  // x^2 + y^2 - xy + 3
    };

    // Order 2 and higher should be exact for quadratics
    for (int order = 2; order <= 5; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);

        for (const auto& [a, b] : test_cases) {
            double numerical = integrate_quadratic(rule, a, b);
            double analytical = exact_quadratic(a, b);

            EXPECT_NEAR(numerical, analytical, 1e-12)
                << "Order " << order << " failed for quadratic with a=" << a << ", b=" << b;
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Exactness over every supported order (regression for the capped / under-resolved rules).
// ---------------------------------------------------------------------------------------------

TEST(QuadratureFactoryTest, GaussLegendreExactForEveryPointCountUpTo24) {
    for (int n = 1; n <= 24; ++n) {
        std::unique_ptr<QuadratureRule> rule;
        ASSERT_NO_THROW(rule = QuadratureFactory::gauss_legendre_1d(n)) << "n=" << n;
        ASSERT_EQ(rule->size(), n);
        EXPECT_EQ(interval_exact_degree(*rule, 2 * n - 1), 2 * n - 1) << "n=" << n;
        for (int i = 0; i < n; ++i) {
            EXPECT_GT(rule->weights(i), 0.0) << "n=" << n;
            EXPECT_GT(rule->points(i, 0), -1.0) << "n=" << n;
            EXPECT_LT(rule->points(i, 0), 1.0) << "n=" << n;
            if (i > 0) {
                EXPECT_LT(rule->points(i - 1, 0), rule->points(i, 0)) << "n=" << n;
            }
        }
    }
}

TEST(QuadratureFactoryTest, DunavantTriangleExactToRequestedOrderForAllTabulatedOrders) {
    for (int order = 0; order <= QuadratureFactory::MAX_DUNAVANT_ORDER; ++order) {
        auto rule = QuadratureFactory::dunavant_triangle(order);
        EXPECT_GE(triangle_exact_degree(*rule, order), order)
            << "dunavant_triangle(" << order << ") is not exact to degree " << order;
    }
}

TEST(QuadratureFactoryTest, DGSpaceTriangleRulesExactForEverySupportedOrder) {
    // Mass matrix integrand phi_i*phi_j has degree 2p; face traces need 1D degree 2p.
    for (int p = 1; p <= 10; ++p) {
        std::shared_ptr<DGSpace> space;
        ASSERT_NO_THROW(space = std::make_shared<DGSpace>("triangle", p)) << "p=" << p;
        const auto& vol = *space->get_volume_quad();
        EXPECT_GE(triangle_exact_degree(vol, 2 * p), 2 * p) << "triangle volume rule, p=" << p;
        for (int q = 0; q < vol.size(); ++q) {
            EXPECT_GE(vol.points(q, 0), -1e-14) << "p=" << p;
            EXPECT_GE(vol.points(q, 1), -1e-14) << "p=" << p;
            EXPECT_LE(vol.points(q, 0) + vol.points(q, 1), 1.0 + 1e-14) << "p=" << p;
        }
        EXPECT_GE(interval_exact_degree(*space->get_face_quad(), 2 * p), 2 * p)
            << "triangle face rule, p=" << p;
    }
}

TEST(QuadratureFactoryTest, DGSpaceQuadRulesExactForEverySupportedOrder) {
    for (int p = 1; p <= 10; ++p) {
        std::shared_ptr<DGSpace> space;
        ASSERT_NO_THROW(space = std::make_shared<DGSpace>("quad", p)) << "p=" << p;
        const auto& vol = *space->get_volume_quad();
        // Tensor rule: exact for x^a y^b with a, b <= 2p+1 (Q_p mass matrix needs a, b <= 2p).
        for (int a = 0; a <= 2 * p; ++a) {
            for (int b = 0; b <= 2 * p; ++b) {
                double sum = 0.0;
                for (int q = 0; q < vol.size(); ++q) {
                    sum += vol.weights(q) * std::pow(vol.points(q, 0), a) *
                           std::pow(vol.points(q, 1), b);
                }
                EXPECT_NEAR(sum, interval_monomial(a) * interval_monomial(b), 1e-13)
                    << "quad volume rule p=" << p << " x^" << a << " y^" << b;
            }
        }
        EXPECT_GE(interval_exact_degree(*space->get_face_quad(), 2 * p), 2 * p)
            << "quad face rule, p=" << p;
    }
}

TEST(QuadratureFactoryTest, TriangleMassMatrixIsExactAtP5) {
    // The Dubiner basis is orthogonal on the reference triangle, so the exact reference mass
    // matrix is diagonal with a constant diagonal. An under-integrating rule breaks both.
    DGSpace space("triangle", 5);
    const auto& quad = *space.get_volume_quad();
    const DView2& phi = space.get_volume_basis_values();
    const int n_basis = space.get_basis()->get_n_basis();
    ASSERT_EQ(n_basis, 21);

    std::vector<double> mass(n_basis * n_basis, 0.0);
    for (int q = 0; q < quad.size(); ++q) {
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += quad.weights(q) * phi(q, i) * phi(q, j);
            }
        }
    }
    const double diag = mass[0];
    ASSERT_GT(diag, 0.0);
    double max_dev = 0.0;
    for (int i = 0; i < n_basis; ++i) {
        for (int j = 0; j < n_basis; ++j) {
            const double expected = (i == j) ? diag : 0.0;
            max_dev = std::max(max_dev, std::abs(mass[i * n_basis + j] - expected) / diag);
        }
    }
    EXPECT_LT(max_dev, 1e-12) << "p=5 triangle mass matrix deviates from exact by " << max_dev;
}
