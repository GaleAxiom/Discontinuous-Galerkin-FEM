/**
 * @file colored_fd_jacobian.hpp
 * @brief Graph-coloured, feasibility-aware finite-difference Jacobian of a DG residual, stored
 * as dense element blocks (W5: shared by ImplicitEulerNewtonTimeIntegrator and the
 * pseudo-transient Newton steady solver, dgfem/solver/pseudo_transient_newton.hpp).
 *
 * DOF convention (newton_integrator_detail.hpp): global_dof = (e * n_basis + i) * n_vars + v, so
 * element e owns the contiguous local range [e * n_local, (e + 1) * n_local), n_local =
 * n_basis * n_vars.
 *
 * Cost: one residual evaluation per (basis function, variable, colour), i.e.
 * n_basis * n_vars * n_colours evaluations (plus two per DOF that needs a central difference next
 * to a realizability bound), instead of one per DOF. The colouring is a distance-2 colouring of
 * the face-adjacency graph (the fewer colours of the index-order greedy
 * newton_detail::compute_greedy_coloring and DSATUR, see make_distance2_coloring): two elements of
 * one colour share neither a face nor a face neighbour, so every changed residual row is
 * attributable to exactly one perturbed element.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"
#include "dgfem/time_integration/newton_integrator_detail.hpp"
#include "dgfem/trilinos_types.hpp"

#include <cstdint>

#include <functional>
#include <map>
#include <vector>

namespace dgfem {

/** Flattened residual F(u_flat) -> F_flat (same DOF convention on both sides). */
using FlatResidualFunction = std::function<std::vector<double>(const std::vector<double>&)>;

/** Largest alpha in [0,1] with u + alpha delta admissible (ResidualContext::max_physical_step). */
using StepFractionFunction =
    std::function<double(const std::vector<DView2>&, const std::vector<DView2>&)>;

class ElementBlockJacobian;

/** Precomputed per-color topology for fast fused FD Jacobian probes. */
struct ColorProbeTopology {
    int color_id = 0;
    std::vector<int> group;        ///< perturbed elements of this color
    std::vector<int> affected;     ///< unique elements: group U face-neighbors(group)
    std::vector<int> responsible;  ///< for each k in affected: unique elem in group
    std::vector<int>
        jacobian_slot;  ///< for each k in affected: jacobian.slot(affected[k], responsible[k])
};

/**
 * Optional fused color-probe callback: perturbs `topo.group` at `(basis_idx, var_idx)` by
 * `eps_of_elem[e]`, evaluates the localized perturbed residual on `topo.affected`, and writes
 * column `basis_idx * n_vars + var_idx` of `(F_pert - F0) / eps` directly into `jacobian`.
 * Returns true if handled; false falls back to the generic FlatResidualFunction path.
 */
using ColorProbeJacobianFunction = std::function<bool(
    const ColorProbeTopology& topo, int basis_idx, int var_idx, const std::vector<DView2>& u_state,
    bool verify_base, const std::vector<double>& eps_of_elem, const std::vector<double>& F0,
    ElementBlockJacobian& jacobian)>;

/**
 * Dense-block sparse matrix on the element face-adjacency pattern: block row e has the column
 * blocks {e} u adjacency[e] (e first), each n_local x n_local, row-major in the local DOF index
 * i * n_vars + v.
 */
class ElementBlockJacobian {
public:
    ElementBlockJacobian() = default;
    ElementBlockJacobian(const std::vector<std::vector<int>>& adjacency, int n_basis, int n_vars);

    [[nodiscard]] int n_elements() const noexcept { return static_cast<int>(columns_.size()); }
    [[nodiscard]] int n_local() const noexcept { return n_local_; }
    [[nodiscard]] int n_basis() const noexcept { return n_basis_; }
    [[nodiscard]] int n_vars() const noexcept { return n_basis_ > 0 ? n_local_ / n_basis_ : 0; }
    [[nodiscard]] int n_dofs() const noexcept { return n_elements() * n_local_; }
    /** Column elements of block row e: e itself first, then its face neighbours. */
    [[nodiscard]] const std::vector<int>& column_elements(int e) const { return columns_[e]; }
    /** Slot of column element c in block row e, or -1 if (e, c) is not in the pattern. */
    [[nodiscard]] int slot(int e, int c) const;
    /** Entry (local row r of block row e, local column k of column slot s). */
    [[nodiscard]] double& at(int e, int s, int r, int k) {
        return block_data(e, s)[static_cast<size_t>(r) * n_local_ + k];
    }
    [[nodiscard]] double at(int e, int s, int r, int k) const {
        return block_data(e, s)[static_cast<size_t>(r) * n_local_ + k];
    }
    /** Contiguous row-major n_local x n_local block pointer for (element e, column slot s). */
    [[nodiscard]] double* block_data(int e, int s) noexcept {
        return values_.data() + static_cast<size_t>(offsets_[e] + s) * block_stride_;
    }
    [[nodiscard]] const double* block_data(int e, int s) const noexcept {
        return values_.data() + static_cast<size_t>(offsets_[e] + s) * block_stride_;
    }
    void set_zero();
    /** Number of pattern entries (all stored, including exact zeros). */
    [[nodiscard]] long long n_entries() const noexcept;

    /** y = J x on flattened vectors. */
    void apply(const std::vector<double>& x, std::vector<double>& y) const;

    /**
     * y = (diag(shift) - J) x on flat arrays of n_dofs() (the operator fill_shifted_negative
     * assembles), straight from the element blocks: block-sparse, Kokkos-parallel over block
     * rows, no CRS copy. Summation order differs from the CRS SpMV (not bitwise identical).
     */
    void apply_shifted_negative(const double* x, double* y, const std::vector<double>& shift) const;

    /** Row map {row: {col: value}} of the entries with |value| > drop_tol. */
    [[nodiscard]] std::map<TpetraGlobalOrdinal, std::map<TpetraGlobalOrdinal, double>>
    to_rows(double drop_tol) const;

    /**
     * Tpetra matrix with the full block pattern (static graph, so a later fill_shifted_negative()
     * keeps the pattern and a direct/ILU factorization can reuse its symbolic phase).
     */
    [[nodiscard]] Teuchos::RCP<TpetraCrsMatrix> make_crs_pattern() const;
    /** A = diag(shift) - J, written into a matrix from make_crs_pattern() (shift per DOF). */
    void fill_shifted_negative(TpetraCrsMatrix& matrix, const std::vector<double>& shift) const;

private:
    int n_local_ = 0;
    int n_basis_ = 0;
    size_t block_stride_ = 0;
    std::vector<std::vector<int>> columns_;
    std::vector<int> offsets_;
    std::vector<double> values_;
    /// fill_shifted_negative's cached CRS value positions, keyed by a hash of the matrix graph.
    mutable std::uint64_t fill_key_ = 0;
    mutable std::vector<long long> fill_position_;
};

/**
 * The operator A = diag(shift) - J of an ElementBlockJacobian as a Tpetra::Operator (GMRES
 * operator): block-sparse SpMV straight from the element blocks (apply_shifted_negative),
 * Kokkos-parallel, no CRS copy. Holds a pointer to the Jacobian (must outlive it, and its blocks
 * are read at apply time) and a copy of the shift set by update(). Y = alpha A X + beta Y.
 */
class ShiftedBlockJacobianOperator : public TpetraOperator {
public:
    ShiftedBlockJacobianOperator(Teuchos::RCP<const TpetraMap> map,
                                 const ElementBlockJacobian& jacobian)
        : map_(std::move(map)), jacobian_(&jacobian) {}
    void update(const ElementBlockJacobian& jacobian, const std::vector<double>& shift) {
        jacobian_ = &jacobian;
        shift_ = shift;
    }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getDomainMap() const override { return map_; }
    [[nodiscard]] Teuchos::RCP<const TpetraMap> getRangeMap() const override { return map_; }
    void apply(const TpetraMultiVector& X, TpetraMultiVector& Y,
               Teuchos::ETransp mode = Teuchos::NO_TRANS,
               TpetraScalar alpha = Teuchos::ScalarTraits<TpetraScalar>::one(),
               TpetraScalar beta = Teuchos::ScalarTraits<TpetraScalar>::zero()) const override;

private:
    Teuchos::RCP<const TpetraMap> map_;
    const ElementBlockJacobian* jacobian_;
    std::vector<double> shift_;
    mutable std::vector<double> work_;
};

struct FDJacobianOptions {
    /// eps_j = fd_eps_rel * max(|u_j|, floor_v), floor_v = variable_floor[v] if given, else 1.
    double fd_eps_rel = 1.0e-8;
    /// Optional per-variable perturbation floor (size n_vars). Needed for variables whose
    /// magnitude is << 1 (e.g. rho nu_tilde ~ 1e-7): with the floor 1 the "small" probe is a
    /// large fraction of the value and the column is inaccurate (W32 jacobian_check: ~5% error,
    /// not decreasing with eps, in the rho nu_tilde columns).
    std::vector<double> variable_floor;
    /// Optional element-local feasibility predicate (opt-in fast path, see
    /// newton_detail::choose_feasible_eps): when set, probes use it on the perturbed element only
    /// instead of the full-state max_physical_step. Leave empty for full-state-only predicates
    /// (e.g. SST, whose validate_state needs the full state).
    ElementStepFractionFunction element_step_fraction;
    /// Element-local perturbation floor for small-magnitude multi-scale variables: when true,
    /// any variable whose global RMS satisfies 0 < rms < floor(v) (e.g. SST rho*k spanning
    /// k_inf ~ 1e-9 to k_bl ~ 1e-4) uses max(max_b |u(e,b,v)|, 1e-6 * rms) as its per-element
    /// floor instead of floor(v), avoiding O(1) truncation errors in low-k regions while keeping
    /// O(1e-4) boundary-layer cells well above round-off. Default false (bit-identical legacy).
    bool element_local_variable_floor = false;
    /// Optional fused color-probe evaluator (see ColorProbeJacobianFunction).
    ColorProbeJacobianFunction color_probe_jacobian;
    [[nodiscard]] double floor(int v) const {
        return variable_floor.empty() ? 1.0 : variable_floor[static_cast<size_t>(v)];
    }
};

struct FDJacobianStats {
    int residual_evaluations = 0;
    int n_colors = 0;
    /// DOFs next to a realizability bound that needed a single-element central difference.
    int central_corrections = 0;
};

/** Distance-2 colouring and the element groups per colour. */
struct ElementColoring {
    std::vector<int> color;
    std::vector<std::vector<int>> groups;
    [[nodiscard]] int n_colors() const noexcept { return static_cast<int>(groups.size()); }
};
[[nodiscard]] ElementColoring
make_distance2_coloring(const std::vector<std::vector<int>>& adjacency);

/**
 * Fills `jacobian` (pattern built on the same adjacency) with dF/du at u_flat by coloured forward
 * differences, F0 = F(u_flat) given. Every probe is feasibility-aware
 * (newton_detail::choose_feasible_eps with max_physical_step; nullptr = plain +eps): where
 * neither one-sided direction is admissible, the column is recomputed afterwards with a
 * single-element central difference across both feasible extents. `u_state` must be u_flat
 * unflattened and stay valid for the call; `scratch` provides the probe buffers.
 *
 * Bit-identical to ImplicitEulerNewtonTimeIntegrator's previous in-file implementation (same
 * perturbations, same arithmetic, same attribution), which now calls this.
 */
FDJacobianStats assemble_colored_fd_jacobian(
    const std::vector<double>& u_flat, const std::vector<DView2>& u_state,
    const std::vector<double>& F0, const FlatResidualFunction& F, const ElementColoring& coloring,
    const std::vector<std::vector<int>>& adjacency, const StepFractionFunction& max_physical_step,
    const FDJacobianOptions& options, newton_detail::NewtonScratch& scratch,
    ElementBlockJacobian& jacobian);

}  // namespace dgfem
