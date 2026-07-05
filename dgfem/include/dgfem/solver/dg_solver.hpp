/**
 * @file dg_solver.hpp
 * @brief Main DG solver classes
 */

#pragma once

#include "dgfem/core/mesh.hpp"

#include <Eigen/Dense>
#include <cstdint>
#include <filesystem>

#include <array>
#include <chrono>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "assembler.hpp"
// #include "time_stepping.hpp"
#include "weak_form.hpp"

namespace dgfem {

/**
 * @brief Base DG solver class
 */
class DGSolverBase {
public:
    enum class Stage : std::uint8_t {
        Setup = 0,
        Assembly,
        Solve,
        Projection,
        TimeStep,
        Output,
        Postprocess,
        Count
    };

    struct StageStats {
        double total_time{0.0};
        int count{0};
    };

    struct SolverTelemetry {
        std::array<StageStats, static_cast<std::size_t>(Stage::Count)> stages{};
        double wall_time{0.0};
        int steps_completed{0};
        int rhs_evaluations{0};
        int output_frames{0};
    };

    using StageObserver = std::function<void(Stage, const SolverTelemetry&)>;

    explicit DGSolverBase(std::shared_ptr<DGMesh> mesh, std::string solver_name = "DG Solver");
    virtual ~DGSolverBase() = default;

    // Delete copy, default move
    DGSolverBase(const DGSolverBase&) = delete;
    DGSolverBase& operator=(const DGSolverBase&) = delete;
    DGSolverBase(DGSolverBase&&) noexcept = default;
    DGSolverBase& operator=(DGSolverBase&&) noexcept = default;

    void set_solver_name(std::string name);
    [[nodiscard]] const std::string& solver_name() const noexcept;

    void set_verbose(bool verbose) noexcept;
    [[nodiscard]] bool verbose() const noexcept;

    void set_output_directory(std::filesystem::path directory);
    [[nodiscard]] const std::filesystem::path& output_directory() const noexcept;

    void add_stage_observer(StageObserver observer);

    void reset_telemetry();
    [[nodiscard]] const SolverTelemetry& telemetry() const noexcept;

    [[nodiscard]] std::shared_ptr<DGMesh> mesh() const noexcept { return mesh_; }
    [[nodiscard]] std::shared_ptr<DGSpace> space() const;
    [[nodiscard]] int total_dofs() const;

    [[nodiscard]] virtual const Eigen::SparseMatrix<double>& get_system_matrix() const = 0;

protected:
    void begin_stage(Stage stage) const;
    void end_stage(Stage stage) const;

    void increment_steps(int steps = 1) noexcept;
    void increment_rhs_evaluations(int rhs = 1) const noexcept;
    void increment_output_frames(int frames = 1) noexcept;

    void log(Stage stage, const std::string& message) const;
    void log(const std::string& message) const;

    [[nodiscard]] std::filesystem::path make_output_path(const std::string& stem,
                                                         const std::string& extension = "") const;

    static std::string stage_to_string(Stage stage);

    std::shared_ptr<DGMesh> mesh_;
    std::shared_ptr<DGAssembler> assembler_;

private:
    using Clock = std::chrono::steady_clock;

    void notify_observers(Stage stage) const;

    std::string solver_name_;
    std::filesystem::path output_directory_;
    bool verbose_{true};

    mutable SolverTelemetry telemetry_;
    mutable std::array<bool, static_cast<std::size_t>(Stage::Count)> active_stage_flags_{};
    mutable std::array<Clock::time_point, static_cast<std::size_t>(Stage::Count)>
        stage_start_time_{};
    std::vector<StageObserver> observers_;
};

/**
 * @brief Laplace equation DG solver
 */
class LaplaceDGSolver : public DGSolverBase {
public:
    LaplaceDGSolver(std::shared_ptr<DGMesh> mesh, double penalty_parameter = 10.0);

    // Delete copy, default move
    LaplaceDGSolver(const LaplaceDGSolver&) = delete;
    LaplaceDGSolver& operator=(const LaplaceDGSolver&) = delete;
    LaplaceDGSolver(LaplaceDGSolver&&) noexcept = default;
    LaplaceDGSolver& operator=(LaplaceDGSolver&&) noexcept = default;

    /**
     * @brief Solve Laplace equation with optional source term
     */
    [[nodiscard]] Eigen::VectorXd
    solve(std::function<double(const Eigen::Vector2d&)> source_func = nullptr);

    [[nodiscard]] const Eigen::SparseMatrix<double>& get_system_matrix() const override;

    /**
     * @brief Get assembled RHS vector
     */
    [[nodiscard]] const Eigen::VectorXd& get_rhs() const noexcept;

    /**
     * @brief Compute L2 and H1 errors against exact solution
     */
    [[nodiscard]] std::map<std::string, double> compute_error(
        std::function<double(const Eigen::Vector2d&)> exact_solution,
        std::function<Eigen::Vector2d(const Eigen::Vector2d&)> exact_gradient = nullptr) const;

private:
    std::shared_ptr<LaplaceWeakFormulation> weak_form_;
};

/**
 * @brief Advection equation DG solver
 */
class AdvectionDGSolver : public DGSolverBase {
public:
    AdvectionDGSolver(std::shared_ptr<DGMesh> mesh, const Eigen::Vector2d& advection_velocity);

    // Delete copy, default move
    AdvectionDGSolver(const AdvectionDGSolver&) = delete;
    AdvectionDGSolver& operator=(const AdvectionDGSolver&) = delete;
    AdvectionDGSolver(AdvectionDGSolver&&) noexcept = default;
    AdvectionDGSolver& operator=(AdvectionDGSolver&&) noexcept = default;

    /**
     * @brief Solve advection equation with time stepping
     */
    [[nodiscard]] std::vector<Eigen::VectorXd>
    solve(std::function<double(const Eigen::Vector2d&)> initial_condition, double T_final,
          double dt, std::shared_ptr<BoundaryCondition> boundary_condition = nullptr,
          int save_every = 1);

    [[nodiscard]] const Eigen::SparseMatrix<double>& get_system_matrix() const override;

private:
    std::shared_ptr<AdvectionWeakFormulation> weak_form_;
    Eigen::Vector2d advection_velocity_;

    // Precomputed operators for time stepping
    Eigen::SparseMatrix<double> L_operator_;     // Spatial operator
    Eigen::VectorXd F_boundary_;                 // Boundary forcing
    std::vector<Eigen::MatrixXd> M_inv_blocks_;  // Mass matrix inverse blocks per element

    /**
     * @brief Precompute mass matrix inverse blocks
     */
    void compute_mass_matrix_inverse_blocks();

    /**
     * @brief Apply inverse mass matrix M^{-1} * vec
     */
    [[nodiscard]] Eigen::VectorXd apply_mass_inv(const Eigen::VectorXd& vec) const;

    /**
     * @brief Project initial condition using L2 projection
     */
    [[nodiscard]] Eigen::VectorXd
    project_initial_condition(std::function<double(const Eigen::Vector2d&)> u0_func);

    /**
     * @brief Time stepping using SSP-RK3 (Strong Stability Preserving Runge-Kutta 3rd order)
     */
    [[nodiscard]] Eigen::VectorXd time_step_ssp_rk3(const Eigen::VectorXd& u_n, double dt) const;

    /**
     * @brief Compute RHS for time stepping: M^{-1} * (L*u + F_bc)
     */
    [[nodiscard]] Eigen::VectorXd compute_rhs(const Eigen::VectorXd& u) const;
};

/**
 * @brief Base class for compressible flow solvers (Euler, Navier-Stokes)
 */
class CompressibleDGSolverBase : public DGSolverBase {
public:
    using StateVector = std::vector<Eigen::MatrixXd>;

    [[nodiscard]] const Eigen::SparseMatrix<double>& get_system_matrix() const override;

    /**
     * @brief Enable IMEX time stepping: the (stiff, parabolic) viscous term is treated
     *        implicitly while the convective term stays explicit. This removes the
     *        dt ~ h^2 viscous stability restriction; dt is then limited only by the
     *        (much milder) convective CFL. No effect on inviscid (Euler) solves.
     */
    void set_implicit_viscous(bool enable) noexcept { use_imex_ = enable; }
    [[nodiscard]] bool implicit_viscous() const noexcept { return use_imex_; }

protected:
    CompressibleDGSolverBase(std::shared_ptr<DGMesh> mesh,
                             std::shared_ptr<EulerWeakFormulation> weak_form,
                             std::string solver_label);

    [[nodiscard]] StateVector assemble_residual(const StateVector& u_coeffs) const;
    void compute_mass_matrix_inverse_blocks();
    [[nodiscard]] StateVector apply_mass_inv(const StateVector& vec) const;
    [[nodiscard]] StateVector
    project_initial_condition(std::function<Eigen::Vector4d(const Eigen::Vector2d&)> u0_func);
    [[nodiscard]] StateVector time_step_ssp_rk3(const StateVector& u_n, double dt) const;

    /**
     * @brief One linearly-implicit IMEX-Euler step. Solves
     *        (I - dt * M^{-1} J_visc) dU = dt * M^{-1} R_full(u_n)
     *        with the viscous Jacobian J_visc applied matrix-free (directional derivative
     *        of the viscous residual) via BiCGStab. Returns u_n + dU.
     */
    [[nodiscard]] StateVector imex_euler_step(const StateVector& u_n, double dt) const;

    /**
     * @brief Lazily compute (and cache) a greedy graph coloring of the mesh elements, such
     *        that no two face-neighboring elements (including periodic pairs) share a color.
     *        Used to build a block-Jacobi preconditioner for imex_euler_step's BiCGStab solve.
     */
    void ensure_element_coloring() const;

    [[nodiscard]] double compute_max_cfl(const StateVector& u_coeffs, double dt) const;
    [[nodiscard]] std::vector<Eigen::MatrixXd>
    run_time_integration(std::function<Eigen::Vector4d(const Eigen::Vector2d&)> initial_condition,
                         double T_final, double dt, int save_every);
    [[nodiscard]] std::pair<double, double>
    compute_density_range(const StateVector& u_coeffs) const;

    std::shared_ptr<EulerWeakFormulation> weak_form_;
    double gamma_;

private:
    std::vector<Eigen::MatrixXd> M_inv_blocks_;
    std::string solver_label_;
    mutable StateVector residual_buffer_;
    bool use_imex_{false};
    // Greedy graph coloring of mesh elements (no two face-neighbors share a color), used to
    // build a block-Jacobi preconditioner for the IMEX viscous solve. Cached lazily on first
    // use since it only depends on mesh connectivity (including periodic pairing), which is
    // fixed once the mesh is fully configured.
    mutable std::vector<int> element_colors_;
    mutable int n_element_colors_{0};

    [[nodiscard]] std::vector<Eigen::MatrixXd>
    flatten_frames(const std::vector<StateVector>& frames) const;
};

/**
 * @brief Euler equations DG solver
 */
class EulerDGSolver : public CompressibleDGSolverBase {
public:
    EulerDGSolver(std::shared_ptr<DGMesh> mesh, double gamma = 1.4);
    EulerDGSolver(std::shared_ptr<DGMesh> mesh, std::shared_ptr<EulerWeakFormulation> weak_form);

    // Delete copy, default move
    EulerDGSolver(const EulerDGSolver&) = delete;
    EulerDGSolver& operator=(const EulerDGSolver&) = delete;
    EulerDGSolver(EulerDGSolver&&) noexcept = default;
    EulerDGSolver& operator=(EulerDGSolver&&) noexcept = default;

    [[nodiscard]] std::vector<Eigen::MatrixXd>
    solve(std::function<Eigen::Vector4d(const Eigen::Vector2d&)> initial_condition, double T_final,
          double dt, int save_every = 1);
};

/**
 * @brief Navier-Stokes solver with independent implementation
 */
class NavierStokesDGSolver : public CompressibleDGSolverBase {
public:
    NavierStokesDGSolver(std::shared_ptr<DGMesh> mesh, double gamma = 1.4,
                         double dynamic_viscosity = 1.0e-3, double prandtl = 0.72,
                         double penalty_prefactor = 5.0);

    // Delete copy, default move
    NavierStokesDGSolver(const NavierStokesDGSolver&) = delete;
    NavierStokesDGSolver& operator=(const NavierStokesDGSolver&) = delete;
    NavierStokesDGSolver(NavierStokesDGSolver&&) noexcept = default;
    NavierStokesDGSolver& operator=(NavierStokesDGSolver&&) noexcept = default;

    [[nodiscard]] std::vector<Eigen::MatrixXd>
    solve(std::function<Eigen::Vector4d(const Eigen::Vector2d&)> initial_condition, double T_final,
          double dt, int save_every = 1);
};

}  // namespace dgfem
