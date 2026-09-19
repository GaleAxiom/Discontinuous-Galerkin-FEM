/**
 * @file scalar_advection_diffusion_weak_formulation.hpp
 * @brief Scalar advection-diffusion weak formulation with variable SIPG diffusion.
 */

#pragma once

#include "dgfem/weak_forms/weak_formulation_base.hpp"

#include <functional>

namespace dgfem {

/**
 * @brief Boundary condition used for the scalar diffusive operator.
 *
 * The advection part always uses the supplied scalar boundary value on inflow faces and
 * extrapolates on outflow faces.  The diffusive part either weakly imposes that value as a
 * Dirichlet trace or interprets it as the outward diffusive flux Gamma grad(u).n for a Neumann
 * condition.
 */
enum class ScalarDiffusionBoundaryType {
    DIRICHLET,
    NEUMANN,
    ROBIN,
};

/**
 * @brief Linear scalar advection-diffusion operator.
 *
 * This is the reusable transport layer for future turbulence variables.  It solves the spatial
 * operator
 *
 *     u_t + div(beta u) - div(kappa grad(u)) = 0,
 *
 * using an upwind advective flux and symmetric interior penalty diffusion.  The diffusion
 * coefficient is evaluated at physical quadrature points and must remain positive.  A scalar
 * coefficient function is intentionally independent of the four-variable compressible state;
 * coupling it to a constitutive or turbulence model is a later milestone.
 */
class ScalarAdvectionDiffusionWeakFormulation : public TimeDependentWeakFormulation {
public:
    using VelocityField = std::function<Vec2(const Vec2&)>;
    using DiffusionCoefficient = std::function<double(const Vec2&)>;

    ScalarAdvectionDiffusionWeakFormulation(
        VelocityField advection_velocity, DiffusionCoefficient diffusion_coefficient,
        double penalty_prefactor = 10.0,
        ScalarDiffusionBoundaryType diffusion_boundary = ScalarDiffusionBoundaryType::DIRICHLET);

    ScalarAdvectionDiffusionWeakFormulation(
        const Vec2& advection_velocity, DiffusionCoefficient diffusion_coefficient,
        double penalty_prefactor = 10.0,
        ScalarDiffusionBoundaryType diffusion_boundary = ScalarDiffusionBoundaryType::DIRICHLET);

    ScalarAdvectionDiffusionWeakFormulation(
        const Vec2& advection_velocity, double diffusion, double penalty_prefactor = 10.0,
        ScalarDiffusionBoundaryType diffusion_boundary = ScalarDiffusionBoundaryType::DIRICHLET);

    ~ScalarAdvectionDiffusionWeakFormulation() override = default;

    ScalarAdvectionDiffusionWeakFormulation(const ScalarAdvectionDiffusionWeakFormulation&) =
        delete;
    ScalarAdvectionDiffusionWeakFormulation&
    operator=(const ScalarAdvectionDiffusionWeakFormulation&) = delete;
    ScalarAdvectionDiffusionWeakFormulation(ScalarAdvectionDiffusionWeakFormulation&&) noexcept =
        default;
    ScalarAdvectionDiffusionWeakFormulation&
    operator=(ScalarAdvectionDiffusionWeakFormulation&&) noexcept = default;

    [[nodiscard]] std::string get_type() const override { return "ScalarAdvectionDiffusion"; }
    [[nodiscard]] int get_n_vars() const override { return 1; }

    [[nodiscard]] double evaluate_diffusion(const Vec2& x) const;

    [[nodiscard]] DView2 compute_volume_integral(const ElementData& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const override;

    [[nodiscard]] DView1 compute_source_integral(int elem_id,
                                                 std::function<double(const Vec2&)> source_func,
                                                 std::shared_ptr<DGMesh> mesh) const override;

    [[nodiscard]] std::tuple<DView2, DView2, DView2, DView2>
    compute_interior_face_integral(int elem_L, int face_L, int elem_R, int face_R,
                                   std::shared_ptr<DGMesh> mesh,
                                   const IView1& permutation = IView1()) const override;

    [[nodiscard]] std::tuple<DView2, DView1>
    compute_boundary_face_integral(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                   std::function<double(const Vec2&)> bc_func) const override;

    [[nodiscard]] std::tuple<DView2, DView1> compute_boundary_face_integral_with_bc(
        int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
        std::shared_ptr<BoundaryCondition> bc,
        std::function<double(const Vec2&)> bc_func) const override;

private:
    [[nodiscard]] double compute_penalty(double diffusion, double h_perp, int p) const;
    [[nodiscard]] Vec2 evaluate_velocity(const Vec2& x) const;

    [[nodiscard]] std::tuple<DView2, DView1>
    compute_boundary_face_integral_impl(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                        ScalarDiffusionBoundaryType diffusion_boundary,
                                        double robin_alpha,
                                        std::function<double(const Vec2&)> diffusion_bc,
                                        std::function<double(const Vec2&)> advection_bc) const;

    VelocityField advection_velocity_;
    DiffusionCoefficient diffusion_coefficient_;
    double penalty_prefactor_;
    ScalarDiffusionBoundaryType diffusion_boundary_;
};

}  // namespace dgfem
