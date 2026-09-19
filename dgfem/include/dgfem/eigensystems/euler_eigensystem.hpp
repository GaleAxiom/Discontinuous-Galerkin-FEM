/**
 * @file euler_eigensystem.hpp
 * @brief Concrete x-direction 1D Euler flux-Jacobian eigensystem provider.
 */

#pragma once

#include "dgfem/eigensystems/flux_eigensystem_base.hpp"
#include "dgfem/kokkos_math.hpp"

namespace dgfem {

// Right/left eigenvector matrices of the 1D Euler flux Jacobian (x-direction), acting on the
// 3-field coupled subsystem (rho, rho*u, E), with transverse momentum rho*v as the remaining
// advected component of the four-variable 2D state.
// Standard closed form, e.g. Toro, "Riemann Solvers and Numerical
// Methods for Fluid Dynamics", eq. 3.79-3.82. Verified numerically, not just algebraically,
// before use: max|L*R-I| ~1e-16 for representative states (see euler_eigensystem_test.cpp).
class EulerXDirectionEigensystem : public FluxEigensystemProvider {
public:
    // n_vars must be 4 for the supported Euler/Navier--Stokes state.
    explicit EulerXDirectionEigensystem(int n_vars);

    [[nodiscard]] std::string get_type() const override { return "EulerXDirection"; }

    // Only supports direction == {1.0, 0.0} this pass (throws std::invalid_argument
    // otherwise) -- concrete callers this pass (PerssonPeraireIndicator, MinmodReconstruction,
    // WenoReconstruction) always pass exactly that, so this validates the contract rather than
    // silently producing wrong physics if some future caller passes something else before a
    // genuine multi-direction provider exists.
    [[nodiscard]] LocalEigensystem build(const std::vector<double>& direction,
                                         const std::vector<double>& cell_avg_primitives,
                                         double gamma) const override;

    [[nodiscard]] const CoupledFieldConfig& coupled_field_config() const override {
        return config_;
    }

private:
    CoupledFieldConfig config_;
};

// Builds the four-component primitive-state vector used by the reconstruction providers.
// Shared by PerssonPeraireIndicator, MinmodReconstruction, and WenoReconstruction so this
// Euler-specific conversion exists in exactly one place.
[[nodiscard]] std::vector<double> cell_average_primitives(const DView2& u_elem, int n_vars,
                                                          double gamma);

}  // namespace dgfem
