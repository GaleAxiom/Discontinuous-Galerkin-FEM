/**
 * @file dg_residual_operator.hpp
 * @brief State-width-independent residual interface for nonlinear DG operators.
 */

#pragma once

#include "dgfem/core/mesh_data.hpp"
#include "dgfem/kokkos_math.hpp"

#if defined(KOKKOS_ENABLE_OPENMP) && defined(_OPENMP)
#include <omp.h>
#endif

#include <cstdint>

#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace dgfem {

class BoundaryConditionEuler;
class DGMesh;
class DGSpace;

/**
 * @brief Nonlinear element/face residual interface independent of Euler's four-state hierarchy.
 *
 * The returned residual uses the same convention as the compressible DG path: callers apply the
 * ordinary element mass inverse to obtain the time derivative. The interface intentionally carries
 * the element and face ids so a residual can obtain explicit model-specific boundary data without
 * downcasting through `EulerWeakFormulation`.
 */
class DGResidualOperator {
public:
    virtual ~DGResidualOperator() = default;

    [[nodiscard]] virtual int get_n_vars() const noexcept = 0;

    /**
     * Optional pre-pass over the whole state, called by DGResidualAssembler::assemble before any
     * element or face residual (for terms that need neighbour traces inside a volume integral,
     * e.g. BR2-lifted gradients). The default does nothing.
     */
    virtual void prepare_residual(const std::vector<DView2>& /*state*/,
                                  const DGMesh& /*mesh*/) const {}

    /**
     * Optional local form of prepare_residual, used by DGResidualAssembler's localized
     * re-evaluation (coloured FD Jacobian probes). It refreshes the pre-pass data of the listed
     * elements only (ascending, unique) from `state`. Afterwards every listed element's data must
     * be bitwise what prepare_residual(state, mesh) would produce. An element's pre-pass data may
     * depend only on its own state and its face neighbours' states. Called only after a full
     * prepare_residual on the same mesh. Returns false when unsupported (the default); the
     * assembler then evaluates the full residual.
     */
    /**
     * Changes whenever a setting that alters the residual changes (operators bump it in their
     * setters). DGResidualAssembler::assemble_localized re-uses a base evaluation only while it
     * is unchanged. The default 0 suits operators without such setters.
     */
    [[nodiscard]] virtual std::uint64_t settings_generation() const noexcept { return 0; }

    [[nodiscard]] virtual bool prepare_residual_local(const std::vector<DView2>& /*state*/,
                                                      const DGMesh& /*mesh*/,
                                                      const std::vector<int>& /*elements*/) const {
        return false;
    }

    [[nodiscard]] virtual DView2 volume_residual(int elem_id, const DView2& state,
                                                 const ElementData& elem_data,
                                                 std::shared_ptr<DGSpace> dg_space) const = 0;

    [[nodiscard]] virtual std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& state_L, const DView2& state_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation = IView1()) const = 0;

    [[nodiscard]] virtual DView2
    boundary_face_residual(int elem_id, int face_id, const DView2& state, const FaceData& face_data,
                           std::shared_ptr<BoundaryConditionEuler> mean_boundary,
                           std::shared_ptr<DGSpace> dg_space) const = 0;

    // ---- Allocation-free variants used by DGResidualAssembler inside Kokkos::parallel_for ----
    // THREADING RULE: no Kokkos::View may be allocated or deallocated inside a Kokkos parallel
    // body (a labelled View allocation dispatches a nested fill kernel -> deadlock under
    // Kokkos::OpenMP). The *_into variants OVERWRITE caller-preallocated `out` buffers of shape
    // (n_basis, n_vars). The defaults below fall back to the allocating API (Serial-correct but
    // NOT OpenMP-safe: they throw inside a parallel region instead of deadlocking); operators
    // used with a threaded backend must override them and keep all
    // temporaries in scratch pre-sized by reserve_thread_scratch.

    /// SERIAL ONLY: pre-size per-thread scratch (called by DGResidualAssembler before the loops).
    virtual void reserve_thread_scratch(int /*n_basis*/, int /*n_vol_quad*/) const {}

    virtual void volume_residual_into(int elem_id, const DView2& state,
                                      const ElementData& elem_data,
                                      const std::shared_ptr<DGSpace>& dg_space,
                                      const DView2& out) const {
        require_serial_context("volume_residual_into");
        copy_into(out, volume_residual(elem_id, state, elem_data, dg_space));
    }

    virtual void interior_face_residual_into(int elem_L, int elem_R, const DView2& state_L,
                                             const DView2& state_R, const FaceData& face_data_L,
                                             const FaceData& face_data_R,
                                             const std::shared_ptr<DGSpace>& dg_space,
                                             const IView1& permutation, const DView2& out_L,
                                             const DView2& out_R) const {
        require_serial_context("interior_face_residual_into");
        const auto local = interior_face_residual(elem_L, elem_R, state_L, state_R, face_data_L,
                                                  face_data_R, dg_space, permutation);
        copy_into(out_L, std::get<0>(local));
        copy_into(out_R, std::get<1>(local));
    }

    virtual void boundary_face_residual_into(int elem_id, int face_id, const DView2& state,
                                             const FaceData& face_data,
                                             const std::shared_ptr<BoundaryConditionEuler>& bc,
                                             const std::shared_ptr<DGSpace>& dg_space,
                                             const DView2& out) const {
        require_serial_context("boundary_face_residual_into");
        copy_into(out, boundary_face_residual(elem_id, face_id, state, face_data, bc, dg_space));
    }

protected:
    /// True inside a Kokkos::OpenMP kernel body (Kokkos::Serial has no parallel region).
    static bool in_host_parallel_region() {
#if defined(KOKKOS_ENABLE_OPENMP) && defined(_OPENMP)
        return omp_in_parallel() != 0;
#else
        return false;
#endif
    }

    /// The allocating fallbacks above must not run inside a Kokkos parallel region (a View
    /// allocation there deadlocks silently under Kokkos::OpenMP): fail loudly instead.
    static void require_serial_context(const char* what) {
        if (in_host_parallel_region()) {
            throw std::logic_error(
                std::string("DGResidualOperator::") + what +
                ": the default fallback allocates Views and cannot run inside a Kokkos parallel "
                "region (it would deadlock under Kokkos::OpenMP). Override the *_into variants "
                "with allocation-free implementations.");
        }
    }

    /// out <- src element-wise (shapes must match; no allocation).
    static void copy_into(const DView2& out, const DView2& src) {
        for (int i = 0; i < static_cast<int>(out.extent(0)); ++i) {
            for (int j = 0; j < static_cast<int>(out.extent(1)); ++j) {
                out(i, j) = src(i, j);
            }
        }
    }
};

}  // namespace dgfem
