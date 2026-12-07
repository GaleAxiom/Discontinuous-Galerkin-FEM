/**
 * @file sa_neg_manufactured_solution.hpp
 * @brief Steady manufactured-solution (MMS) order-of-accuracy verification of the coupled
 *        five-state SA-neg discretisation (SANegCoupledResidualOperator).
 *
 * Mirrors sst_manufactured_solution.hpp (steady path). Manufactured fields on the unit square:
 *
 *   rho = 1 + a_rho sin(pi x + 0.5) cos(pi y + 0.25)
 *   u   = 0.5  + a_u cos(pi x) sin(pi y + 0.3)
 *   v   = 0.15 + a_u sin(pi x + 0.2) cos(pi y)
 *   T   = (1/gamma) (1 + 0.1 cos(pi x + 0.1) sin(pi y + 0.7)),  p = rho T (R = 1)
 *   (the SST MMS mean flow at t = 0), and one of two nu_tilde families:
 *   POSITIVE: nu~ = nt0 (1 + a_nt sin(0.9 pi x + 0.4) cos(0.8 pi y + 0.2))      (nu~ > 0)
 *   CROSSING: nu~ = nt0 (c_nt + sin(1.4 pi x - 0.5) cos(0.8 pi y + 0.2))          (changes sign
 *             inside the domain for |c_nt| < ~0.9: exercises the SA-neg negative branch)
 *
 * with the analytic wall distance d = y + d0. The forcing S = div(F_inv - F_visc) - S_model of
 * every equation is evaluated exactly (to rounding) by nested forward-mode AD of a templated copy
 * of SANegModel::evaluate (positive branch with the cv2/cv3 S-tilde modification, r clipped at 10,
 * fw, optional ft2; negative branch with fn; compressible (nu + nu~ fn) grad rho . grad nu~ term;
 * mu_t = rho nu~ fv1 for nu~ >= 0, else 0), and of the SANegCoupledResidualOperator mean flow
 * (rho E excludes turbulence, turbulent stress mu_t (2S - 2/3 div u I), heat flux
 * mu_t gamma/(Pr_t (gamma-1)) grad T).
 *
 * Note: with include_ft2 = false (default, "SA-neg-noft2") the production is only C0 at nu~ = 0
 * (cb1 Omega nu~ vs cb1 (1-ct3) Omega nu~), so the CROSSING forcing has a kink along the zero level
 * set; with include_ft2 = true both branches match to C1 there (ft2(0) = ct3).
 */

#pragma once

#include "dgfem/solver/dg_residual_operator.hpp"
#include "dgfem/turbulence/sa_neg_coupled_residual.hpp"
#include "dgfem/turbulence/sa_neg_model.hpp"
#include "dgfem/turbulence/sa_neg_state_layout.hpp"

#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace dgfem {

/** nu_tilde family: positive everywhere, or crossing zero inside the domain. */
enum class SANegManufacturedFamily { POSITIVE, CROSSING };

[[nodiscard]] std::string to_string(SANegManufacturedFamily family);
[[nodiscard]] SANegManufacturedFamily parse_sa_neg_manufactured_family(const std::string& text);

struct SANegManufacturedParameters {
    SANegManufacturedFamily family = SANegManufacturedFamily::POSITIVE;
    double gamma = 1.4;
    double molecular_viscosity = 1.0e-3;
    double prandtl = 0.72;
    double turbulent_prandtl = 0.9;
    double rho_amplitude = 0.1;
    double velocity_amplitude = 0.1;
    /// nu_tilde scale nt0 (chi ~ nt0 / nu = 5 with the defaults: mu_t ~ mu).
    double nu_tilde0 = 5.0e-3;
    /// POSITIVE family amplitude a_nt in [0, 1).
    double nu_tilde_amplitude = 0.3;
    /// CROSSING family offset c_nt (nu~ = nt0 (c_nt + sin(..) cos(..))).
    double nu_tilde_offset = 0.2;
    /// d = y + wall_offset.
    double wall_offset = 0.3;
    bool include_ft2 = false;
    SANegConstants constants{};
};

/** Strong-form terms at one point (steady): forcing = flux_divergence - model_source. */
struct SANegManufacturedTerms {
    std::array<double, 5> conserved{};
    std::array<double, 5> flux_divergence{};
    std::array<double, 5> model_source{};
    std::array<double, 5> forcing{};
    double nu_tilde = 0.0;
    double mu_t = 0.0;
    double vorticity = 0.0;
};

class SANegManufacturedSolution {
public:
    explicit SANegManufacturedSolution(const SANegManufacturedParameters& parameters);

    [[nodiscard]] const SANegManufacturedParameters& parameters() const noexcept { return prm_; }
    /** Primitive {rho, u, v, p, nu_tilde}. */
    [[nodiscard]] std::array<double, 5> primitive(const Vec2& x) const;
    /** Conserved U5 = {rho, rho u, rho v, rho E, rho nu_tilde}. */
    [[nodiscard]] std::array<double, 5> conserved(const Vec2& x) const;
    /** Forcing S with div F_inv = div F_visc + S_model + S for the exact solution. */
    [[nodiscard]] std::array<double, 5> source(const Vec2& x) const;
    [[nodiscard]] SANegManufacturedTerms terms(const Vec2& x) const;
    [[nodiscard]] double wall_distance(const Vec2& x) const noexcept {
        return x[1] + prm_.wall_offset;
    }
    /** The production closure this solution is manufactured for. */
    [[nodiscard]] SANegModel model() const { return SANegModel(prm_.constants, prm_.include_ft2); }

private:
    SANegManufacturedParameters prm_;
};

/**
 * DGResidualOperator adding int phi_i S dK to the volume residual of a wrapped
 * SANegCoupledResidualOperator (same sign convention as SSTManufacturedResidualOperator); every
 * other term delegates unchanged. The *_into variants delegate to the base's allocation-free
 * kernels and add the forcing in place (OpenMP-safe if the base is).
 */
class SANegManufacturedResidualOperator final : public DGResidualOperator {
public:
    SANegManufacturedResidualOperator(std::shared_ptr<SANegCoupledResidualOperator> base,
                                      std::shared_ptr<const SANegManufacturedSolution> solution,
                                      double forcing_scale = 1.0);

    [[nodiscard]] int get_n_vars() const noexcept override { return SANegStateLayout::N_VARIABLES; }
    void prepare_residual(const std::vector<DView2>& state, const DGMesh& mesh) const override {
        base_->prepare_residual(state, mesh);
    }
    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& state,
                                         const ElementData& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override;
    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const override {
        return base_->interior_face_residual(elem_L, elem_R, state_L, state_R, face_data_L,
                                             face_data_R, std::move(dg_space), permutation);
    }
    [[nodiscard]] DView2
    boundary_face_residual(int elem_id, int face_id, const DView2& state, const FaceData& face_data,
                           std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                           std::shared_ptr<DGSpace> dg_space) const override {
        return base_->boundary_face_residual(elem_id, face_id, state, face_data,
                                             std::move(mean_boundary), std::move(dg_space));
    }

    void reserve_thread_scratch(int n_basis, int n_vol_quad) const override {
        base_->reserve_thread_scratch(n_basis, n_vol_quad);
    }
    void volume_residual_into(int elem_id, const DView2& state, const ElementData& elem_data,
                              const std::shared_ptr<DGSpace>& dg_space,
                              const DView2& out) const override;
    void interior_face_residual_into(int elem_L, int elem_R, const DView2& state_L,
                                     const DView2& state_R, const FaceData& face_data_L,
                                     const FaceData& face_data_R,
                                     const std::shared_ptr<DGSpace>& dg_space,
                                     const IView1& permutation, const DView2& out_L,
                                     const DView2& out_R) const override {
        base_->interior_face_residual_into(elem_L, elem_R, state_L, state_R, face_data_L,
                                           face_data_R, dg_space, permutation, out_L, out_R);
    }
    void boundary_face_residual_into(int elem_id, int face_id, const DView2& state,
                                     const FaceData& face_data,
                                     const std::shared_ptr<BoundaryConditionEuler>& mean_boundary,
                                     const std::shared_ptr<DGSpace>& dg_space,
                                     const DView2& out) const override {
        base_->boundary_face_residual_into(elem_id, face_id, state, face_data, mean_boundary,
                                           dg_space, out);
    }

    [[nodiscard]] const std::shared_ptr<SANegCoupledResidualOperator>& base() const noexcept {
        return base_;
    }

private:
    void add_forcing(const ElementData& elem_data, const std::shared_ptr<DGSpace>& dg_space,
                     const DView2& R) const;

    std::shared_ptr<SANegCoupledResidualOperator> base_;
    std::shared_ptr<const SANegManufacturedSolution> solution_;
    double forcing_scale_;
};

enum class SANegManufacturedSolver { PTC, EXPLICIT };

struct SANegManufacturedSteadyOptions {
    SANegManufacturedParameters solution;
    int cells_per_side = 4;
    int order = 1;
    double distortion = 0.0;
    double penalty_prefactor = 5.0;
    bool lifted_model_gradients = true;
    double cfl = 0.8;
    double residual_tolerance = 1.0e-10;
    int max_steps = 200000;
    double max_wall_seconds = 540.0;
    int check_interval = 25;
    int plateau_checks = 40;
    double plateau_factor = 0.5;
    double plateau_threshold = 1.0e-6;
    /// If non-empty: CSV history (step, wall_seconds, residual, errors) of the march.
    std::string history_file;
    /// Steady solver: PTC (default) = PseudoTransientNewtonSolver (GMRES + block ILU, MDF, as
    /// sa_flat_plate), EXPLICIT = the SSPRK3 local-time-step march.
    SANegManufacturedSolver solver = SANegManufacturedSolver::PTC;
    /// PTC only: initial CFL and maximum number of Newton steps (max_wall_seconds is the PTC
    /// time limit, residual_tolerance its relative tolerance).
    double ptc_cfl0 = 10.0;
    int ptc_max_steps = 200;
    bool ptc_verbose = false;
};

struct SANegManufacturedSteadyResult {
    int cells_per_side = 0;
    int order = 0;
    double h = 0.0;
    int n_elements = 0;
    int n_dofs = 0;
    int n_steps = 0;
    double min_dt = 0.0;
    double wall_seconds = 0.0;
    bool converged = false;
    bool plateau = false;
    double normalised_residual = 0.0;
    /// ||U_h - U||_L2 per conserved column, and of the projected exact solution (reference).
    std::array<double, 5> l2_error{};
    std::array<double, 5> l2_projection_error{};
    /// ||nu~_h - nu~||_L2 (specific nu_tilde).
    double l2_error_nu_tilde = 0.0;
    double l2_projection_error_nu_tilde = 0.0;
    /// Exact nu~ range and fraction of (over-integrated) error quadrature points with nu~ < 0.
    double nu_tilde_min = 0.0;
    double nu_tilde_max = 0.0;
    double negative_fraction = 0.0;
};

/**
 * Steady MMS solve: unit-square quad mesh, FAR_FIELD exact mean data and Dirichlet/inflow exact
 * nu~ on all sides, the coupled SA-neg operator with the analytic wall distance plus the forcing
 * wrapper; start from the L2 projection of the exact solution and march explicit SSPRK3 with local
 * time steps dt_e = cfl / SANegCoupledResidualOperator::local_stability_rate to the discrete steady
 * state (same stopping rules as run_sst_manufactured_steady) -- solver = EXPLICIT -- or solve it
 * with PseudoTransientNewtonSolver (solver = PTC; n_steps = Newton steps, plateau = false,
 * converged = PTC converged or normalised residual <= residual_tolerance).
 */
[[nodiscard]] SANegManufacturedSteadyResult
run_sa_neg_manufactured_steady(const SANegManufacturedSteadyOptions& options);

/**
 * Normalised discrete residual ||M^-1 R(Pi U)||_L2 per column of the projected exact solution
 * (no march), with (forcing_scale = 1) or without (0) the manufactured forcing. Used by the unit
 * test (the forcing must balance the residual and the imbalance must vanish with h).
 */
[[nodiscard]] std::array<double, 5>
sa_neg_manufactured_projected_residual(const SANegManufacturedParameters& parameters,
                                       int cells_per_side, int order, double forcing_scale = 1.0,
                                       double distortion = 0.0);

}  // namespace dgfem
