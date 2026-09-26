/**
 * @file factory.hpp
 * @brief Quadrature rules for numerical integration
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

#include <memory>
#include <vector>

namespace dgfem {

/**
 * @brief Quadrature rule container
 */
struct QuadratureRule {
    DView2 points;   ///< Quadrature points (n_points x dim)
    DView1 weights;  ///< Quadrature weights (n_points)

    // Constructor with move semantics
    QuadratureRule(DView2 pts, DView1 wts) : points(std::move(pts)), weights(std::move(wts)) {}

    // Delete copy, default move
    QuadratureRule(const QuadratureRule&) = delete;
    QuadratureRule& operator=(const QuadratureRule&) = delete;
    QuadratureRule(QuadratureRule&&) noexcept = default;
    QuadratureRule& operator=(QuadratureRule&&) noexcept = default;

    [[nodiscard]] int size() const noexcept { return static_cast<int>(weights.extent(0)); }
    [[nodiscard]] int dimension() const noexcept { return static_cast<int>(points.extent(1)); }

    // Validate the rule
    [[nodiscard]] bool is_valid() const noexcept {
        return points.extent(0) == weights.extent(0) && points.extent(0) > 0;
    }
};

/**
 * @brief Factory class for creating quadrature rules
 */
class QuadratureFactory {
public:
    // Maximum supported Gauss-Legendre points. Nodes/weights are computed by Newton iteration
    // (not tabulated), so this is only a sanity bound, far above anything a DGSpace requests.
    static constexpr int MAX_GL_POINTS = 64;
    // Maximum supported Dunavant order
    static constexpr int MAX_DUNAVANT_ORDER = 14;

    /**
     * @brief Create 1D Gauss-Legendre quadrature rule
     * @param n_points Number of quadrature points (1..MAX_GL_POINTS); exact to degree 2n-1
     * @return Quadrature rule on [-1, 1]
     */
    [[nodiscard]] static std::unique_ptr<QuadratureRule> gauss_legendre_1d(int n_points);

    /**
     * @brief Create 2D Gauss-Legendre quadrature rule for quadrilaterals
     * @param n_points_1d Number of points in each direction
     * @return Tensor product quadrature rule on [-1, 1]^2
     */
    [[nodiscard]] static std::unique_ptr<QuadratureRule> gauss_legendre_quad(int n_points_1d);

    /**
     * @brief Create Dunavant quadrature rule for triangles
     * @param order Polynomial order to integrate exactly (0-14, see MAX_DUNAVANT_ORDER)
     * @return Quadrature rule on reference triangle
     */
    [[nodiscard]] static std::unique_ptr<QuadratureRule> dunavant_triangle(int order);

    /**
     * @brief Collapsed-coordinate (Duffy) tensor Gauss-Legendre rule on the reference triangle
     * @param order Total polynomial degree to integrate exactly (any order >= 0)
     *
     * Maps [0,1]^2 onto the triangle via x = s(1-t), y = t with Jacobian (1-t), using
     * ceil((order+1)/2) points in s and ceil((order+2)/2) points in t. Not as economical as a
     * symmetric Dunavant rule, but exact for every order and built from computed GL nodes only.
     */
    [[nodiscard]] static std::unique_ptr<QuadratureRule> collapsed_triangle(int order);

    /**
     * @brief Triangle rule exact to the given total degree: the tabulated Dunavant rule for
     * order <= MAX_DUNAVANT_ORDER, otherwise collapsed_triangle(order).
     */
    [[nodiscard]] static std::unique_ptr<QuadratureRule> triangle_rule(int order);

    // Validate inputs
    [[nodiscard]] static constexpr bool is_valid_gl_order(int n) noexcept {
        return n >= 1 && n <= MAX_GL_POINTS;
    }

    [[nodiscard]] static constexpr bool is_valid_dunavant_order(int order) noexcept {
        return order >= 0 && order <= MAX_DUNAVANT_ORDER;
    }

private:
    /**
     * @brief Compute Gauss-Legendre points and weights
     */
    static void compute_gauss_legendre(int n, DView1& points, DView1& weights);

    /**
     * @brief Get pre-computed Dunavant rules
     */
    static void get_dunavant_rule(int order, DView2& points, DView1& weights);
};

}  // namespace dgfem
