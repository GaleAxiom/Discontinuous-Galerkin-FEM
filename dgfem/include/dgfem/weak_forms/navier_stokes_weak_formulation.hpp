/**
 * @file navier_stokes_weak_formulation.hpp
 * @brief Weak formulation for the compressible Navier-Stokes equations
 *
 * Extends the inviscid EulerWeakFormulation with viscous (Newtonian stress) and
 * heat-conduction (Fourier) terms, discretized with a Symmetric Interior Penalty
 * (SIPG) DG scheme. The inviscid convective part (volume/interior/boundary residual
 * and the Rusanov flux) is inherited unchanged; only the viscous contributions are
 * added by overriding has_viscous_terms() and the three viscous_*_residual methods.
 */

#pragma once

#include "dgfem/weak_forms/euler_weak_formulation.hpp"

#include <Eigen/Dense>

#include <map>
#include <memory>
#include <string>
#include <tuple>

namespace dgfem {

/**
 * @brief Compressible Navier-Stokes weak formulation (Euler + viscous SIPG terms)
 */
class NavierStokesWeakFormulation : public EulerWeakFormulation {
public:
    /**
     * @param gamma             Ratio of specific heats
     * @param dynamic_viscosity Constant dynamic viscosity mu
     * @param prandtl           Prandtl number (sets thermal conductivity)
     * @param penalty_prefactor Dimensionless SIPG penalty prefactor C in eta = C*mu*p^2/h
     */
    explicit NavierStokesWeakFormulation(double gamma = 1.4, double dynamic_viscosity = 1.0e-3,
                                         double prandtl = 0.72, double penalty_prefactor = 5.0);

    [[nodiscard]] std::string get_type() const override { return "NavierStokes"; }
    [[nodiscard]] bool has_viscous_terms() const noexcept override { return true; }

    [[nodiscard]] Eigen::MatrixXd
    viscous_volume_residual(const Eigen::MatrixXd& u_coeffs_elem,
                            const std::map<std::string, Eigen::MatrixXd>& elem_data,
                            std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] std::tuple<Eigen::MatrixXd, Eigen::MatrixXd> viscous_interior_face_residual(
        const Eigen::MatrixXd& u_coeffs_L, const Eigen::MatrixXd& u_coeffs_R,
        const std::map<std::string, Eigen::MatrixXd>& face_data_L,
        const std::map<std::string, Eigen::MatrixXd>& face_data_R,
        std::shared_ptr<DGSpace> dg_space,
        const Eigen::VectorXi& permutation = Eigen::VectorXi()) const override;

    [[nodiscard]] Eigen::MatrixXd
    viscous_boundary_face_residual(const Eigen::MatrixXd& u_coeffs,
                                   const std::map<std::string, Eigen::MatrixXd>& face_data,
                                   std::shared_ptr<BoundaryConditionEuler> bc,
                                   std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] double get_viscosity() const noexcept { return mu_; }
    [[nodiscard]] double get_prandtl() const noexcept { return prandtl_; }
    [[nodiscard]] double get_penalty_prefactor() const noexcept { return penalty_prefactor_; }

private:
    double gamma_;              ///< local copy (base gamma_ is private)
    double mu_;                 ///< dynamic viscosity
    double prandtl_;            ///< Prandtl number
    double penalty_prefactor_;  ///< SIPG penalty prefactor C
    double kappa_;              ///< thermal conductivity = mu * gamma * R / ((gamma-1) * Pr), R=1
};

}  // namespace dgfem
