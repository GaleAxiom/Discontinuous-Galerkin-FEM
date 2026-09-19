/**
 * @file weak_formulation_base.hpp
 * @brief Base classes for weak formulations
 */

#pragma once

#include "dgfem/core/mesh_data.hpp"
#include "dgfem/kokkos_math.hpp"

#include <functional>
#include <memory>
#include <string>
#include <tuple>

namespace dgfem {

// Forward declarations
class DGMesh;
class DGSpace;
class DGAssembler;
class BoundaryCondition;

/**
 * @brief Base class for all weak formulations
 */
class WeakFormulation {
public:
    virtual ~WeakFormulation() = default;

    /**
     * @brief Get the type of weak formulation
     */
    [[nodiscard]] virtual std::string get_type() const = 0;

    /**
     * @brief Check if this is a time-dependent formulation
     */
    [[nodiscard]] virtual bool is_time_dependent() const = 0;

    /**
     * @brief Get number of variables (1 for scalar, 4 for Euler, etc.)
     */
    [[nodiscard]] virtual int get_n_vars() const = 0;

    /**
     * @brief Assemble the system for this weak formulation
     * @param assembler The assembler object providing assembly utilities
     * @param source_func Optional source function (for elliptic problems)
     * @param bc_func Optional boundary condition function (for time-dependent problems)
     */
    virtual void assemble(DGAssembler& assembler,
                          std::function<double(const Vec2&)> source_func = nullptr,
                          std::function<double(const Vec2&)> bc_func = nullptr) const = 0;
};

/**
 * @brief Base class for time-independent (elliptic) weak formulations
 */
class TimeIndependentWeakFormulation : public WeakFormulation {
public:
    [[nodiscard]] bool is_time_dependent() const override { return false; }
    [[nodiscard]] int get_n_vars() const override { return 1; }

    /**
     * @brief Assemble time-independent system
     */
    void assemble(DGAssembler& assembler, std::function<double(const Vec2&)> source_func = nullptr,
                  std::function<double(const Vec2&)> bc_func = nullptr) const override;

    /**
     * @brief Volume integral contribution - must be implemented by derived classes
     */
    [[nodiscard]] virtual DView2
    compute_volume_integral(const ElementData& elem_data,
                            std::shared_ptr<DGSpace> dg_space) const = 0;

    /**
     * @brief Interior face integral contribution - must be implemented by derived classes
     */
    [[nodiscard]] virtual std::tuple<DView2, DView2, DView2, DView2>
    compute_interior_face_integral(int elem_L, int face_L, int elem_R, int face_R,
                                   std::shared_ptr<DGMesh> mesh,
                                   const IView1& permutation = IView1()) const = 0;

    /**
     * @brief Boundary face integral contribution - must be implemented by derived classes
     */
    [[nodiscard]] virtual DView2
    compute_boundary_face_integral(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                   std::shared_ptr<BoundaryCondition> bc) const = 0;

    /**
     * @brief Boundary RHS contribution - must be implemented by derived classes
     */
    [[nodiscard]] virtual DView1
    compute_boundary_rhs_integral(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                  std::shared_ptr<BoundaryCondition> bc) const = 0;

    /**
     * @brief Source integral contribution -- no common implementation across subclasses (each
     * elem_data-consuming formulation has its own quadrature/basis-value needs), so this is
     * pure virtual, matching compute_boundary_rhs_integral above.
     */
    [[nodiscard]] virtual DView1
    compute_source_integral(int elem_id, std::function<double(const Vec2&)> source_func,
                            std::shared_ptr<DGMesh> mesh) const = 0;
};

/**
 * @brief Base class for time-dependent (hyperbolic) weak formulations
 */
class TimeDependentWeakFormulation : public WeakFormulation {
public:
    [[nodiscard]] bool is_time_dependent() const override { return true; }

    /**
     * @brief Assemble time-dependent spatial operator
     */
    void assemble(DGAssembler& assembler, std::function<double(const Vec2&)> source_func = nullptr,
                  std::function<double(const Vec2&)> bc_func = nullptr) const override;

    /**
     * @brief Common mass matrix integral for all time-dependent problems
     */
    [[nodiscard]] DView2 compute_mass_integral(const ElementData& elem_data,
                                               std::shared_ptr<DGSpace> dg_space) const;

    /**
     * @brief Volume (stiffness) integral contribution - must be implemented by derived classes
     */
    [[nodiscard]] virtual DView2
    compute_volume_integral(const ElementData& elem_data,
                            std::shared_ptr<DGSpace> dg_space) const = 0;

    /**
     * @brief Interior face integral contribution - must be implemented by derived classes
     */
    [[nodiscard]] virtual std::tuple<DView2, DView2, DView2, DView2>
    compute_interior_face_integral(int elem_L, int face_L, int elem_R, int face_R,
                                   std::shared_ptr<DGMesh> mesh,
                                   const IView1& permutation = IView1()) const = 0;

    /**
     * @brief Boundary face integral contribution - must be implemented by derived classes
     * Returns (L_bc, F_bc) - matrix and RHS contributions
     */
    [[nodiscard]] virtual std::tuple<DView2, DView1>
    compute_boundary_face_integral(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                   std::function<double(const Vec2&)> bc_func) const = 0;

    /** Optional volumetric source contribution; empty by default for homogeneous transport. */
    [[nodiscard]] virtual DView1
    compute_source_integral(int /*elem_id*/, std::function<double(const Vec2&)> /*source_func*/,
                            std::shared_ptr<DGMesh> /*mesh*/) const {
        return DView1();
    }

    /**
     * @brief Boundary integral hook with access to the mesh's scalar boundary-condition type.
     *
     * Existing formulations use the scalar callback-only API.  New formulations that need to
     * distinguish Dirichlet, Neumann, and Robin data can override this hook without changing the
     * established callback contract.
     */
    [[nodiscard]] virtual std::tuple<DView2, DView1>
    compute_boundary_face_integral_with_bc(int elem_id, int face_id, std::shared_ptr<DGMesh> mesh,
                                           std::shared_ptr<BoundaryCondition> bc,
                                           std::function<double(const Vec2&)> bc_func) const;
};

}  // namespace dgfem
