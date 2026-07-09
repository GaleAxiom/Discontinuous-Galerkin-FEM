/**
 * @file legendre.cpp
 * @brief Implementation of Legendre tensor product basis with modern C++ optimizations
 */

#include "dgfem/basis/legendre.hpp"

#include "dgfem/reference/elements.hpp"

#include <cmath>
#include <numbers>

namespace dgfem {

LegendreBasis::LegendreBasis(int order)
    : OrthogonalBasisCRTP<LegendreBasis>(std::make_shared<ReferenceQuad>(), order) {
    // Order bounds are validated once, for every basis type, in OrthogonalBasis's own
    // constructor (via is_order_valid()) -- MAX_ORDER here exists only to size the fixed
    // stack arrays below, and happens to equal that same bound.
    n_basis_ = compute_n_basis_impl();
}

int LegendreBasis::compute_n_basis_impl() const {
    return n_basis_for_order(order_);
}

double LegendreBasis::legendre_derivative(int n, double x) const noexcept {
    if (n == 0)
        return 0.0;

    // Handle endpoints where x^2 - 1 = 0 (the recurrence formula below divides by it).
    // Exact identities: P'_n(+1) = n(n+1)/2 (positive for ALL n), and P'_n(-1) =
    // (-1)^(n+1) * n(n+1)/2. The previous version applied the (-1)^n parity factor at BOTH
    // endpoints, flipping the sign of every odd-degree derivative at x = +1 (e.g. P'_1(1)
    // returned -1 instead of +1). Faces of a quad element lying on the reference xi=+1 or
    // eta=+1 edges evaluate basis gradients exactly at this endpoint, so every such face's
    // "dphi_dx_face" carried wrong-signed odd-mode gradients -- confirmed as the root cause of
    // the top-wall viscous boundary flux in the turbulent channel example INJECTING x-momentum
    // (anti-drag) instead of draining it, while the bottom wall (eta=-1, where the old formula
    // happened to be correct) behaved fine.
    constexpr double eps = 1e-12;
    if (std::abs(std::abs(x) - 1.0) < eps) {
        const double endpoint_magnitude = 0.5 * n * (n + 1);
        if (x > 0) {
            return endpoint_magnitude;
        }
        return ((n % 2 == 0) ? -1.0 : 1.0) * endpoint_magnitude;
    }

    // Use formula: P'_n(x) = n * (x * P_n(x) - P_{n-1}(x)) / (x^2 - 1)
    double P_n = legendre_polynomial(n, x);
    double P_nm1 = legendre_polynomial(n - 1, x);
    return n * (x * P_n - P_nm1) / (x * x - 1.0);
}

void LegendreBasis::evaluate_legendre_sequence(int max_n, double x, double* results,
                                               int size) const noexcept {
    if (!results || size == 0 || max_n < 0)
        return;

    results[0] = 1.0;
    if (max_n == 0 || size == 1)
        return;

    results[1] = x;
    if (max_n == 1 || size == 2)
        return;

    // Compute all polynomials up to max_n using recurrence
    for (int i = 2; i <= max_n && i < size; ++i) {
        results[i] = ((2 * i - 1) * x * results[i - 1] - (i - 1) * results[i - 2]) / i;
    }
}

DView1 LegendreBasis::evaluate_impl(const Vec2& xi) const {
    DView1 phi("legendre_phi", n_basis_);

    // Preallocate for vectorized computation
    std::array<double, MAX_ORDER + 1> P_x, P_y;
    evaluate_legendre_sequence(order_, xi[0], P_x.data(), order_ + 1);
    evaluate_legendre_sequence(order_, xi[1], P_y.data(), order_ + 1);

    // Tensor product: phi_{i,j} = P_i(x) * P_j(y)
    int idx = 0;
    for (int j = 0; j <= order_; ++j) {
        for (int i = 0; i <= order_; ++i) {
            phi[idx++] = P_x[i] * P_y[j];
        }
    }

    return phi;
}

DView2 LegendreBasis::evaluate_gradient_impl(const Vec2& xi) const {
    DView2 grad("legendre_grad", n_basis_, 2);

    // Precompute polynomial values and derivatives
    std::array<double, MAX_ORDER + 1> P_x, P_y, dP_x, dP_y;
    evaluate_legendre_sequence(order_, xi[0], P_x.data(), order_ + 1);
    evaluate_legendre_sequence(order_, xi[1], P_y.data(), order_ + 1);

    for (int i = 0; i <= order_; ++i) {
        dP_x[i] = legendre_derivative(i, xi[0]);
        dP_y[i] = legendre_derivative(i, xi[1]);
    }

    // Tensor product gradients
    int idx = 0;
    for (int j = 0; j <= order_; ++j) {
        for (int i = 0; i <= order_; ++i) {
            grad(idx, 0) = dP_x[i] * P_y[j];  // d/d_xi
            grad(idx, 1) = P_x[i] * dP_y[j];  // d/d_eta
            ++idx;
        }
    }

    return grad;
}

}  // namespace dgfem