/**
 * @file compressible_solver_base.cpp
 * @brief CompressibleDGSolverBase's construction, per-element assembly/mass-inversion
 * primitives, and configuration setters -- the pieces every other CompressibleDGSolverBase
 * .cpp (compressible_solver_stepping.cpp, compressible_solver_diagnostics.cpp) builds on top
 * of. Split out of one originally-784-line file by concern, not by behavior change: every
 * function here is byte-identical to before the split, just relocated.
 */
#include "dgfem/eigensystems/euler_eigensystem.hpp"
#include "dgfem/profiling.hpp"
#include "dgfem/reconstruction/persson_peraire_indicator.hpp"
#include "dgfem/reconstruction/weno_reconstruction.hpp"
#include "dgfem/reference/mapping.hpp"
#include "dgfem/solver/dg_solver.hpp"

#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace dgfem {

using Stage = DGSolverBase::Stage;

CompressibleDGSolverBase::CompressibleDGSolverBase(std::shared_ptr<DGMesh> mesh,
                                                   std::shared_ptr<EulerWeakFormulation> weak_form,
                                                   std::string solver_label)
    : DGSolverBase(std::move(mesh), solver_label), weak_form_(std::move(weak_form)),
      gamma_(weak_form_->get_gamma()), solver_label_(std::move(solver_label)) {
    assembler_ = std::make_shared<DGAssembler>(mesh_, weak_form_);

    std::ostringstream oss;
    oss << "Gamma = " << gamma_ << ", variables = " << weak_form_->get_n_vars();
    log(Stage::Setup, oss.str());
}

Teuchos::RCP<const TpetraCrsMatrix> CompressibleDGSolverBase::get_system_matrix() const {
    return assembler_->get_system_matrix();
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::assemble_residual(const StateVector& u_coeffs) const {
    DGFEM_SCOPED_TIMER("assemble_residual");
    increment_rhs_evaluations();
    assembler_->assemble_euler_residual(u_coeffs, residual_buffer_);
    return residual_buffer_;
}

void CompressibleDGSolverBase::compute_mass_matrix_inverse_blocks() {
    int n_elem = mesh_->get_n_elements();
    // Pre-size then index-write rather than push_back inside the loop: push_back is not
    // index-safe under any real parallel backend, even though it's fine on Serial.
    M_inv_blocks_.assign(n_elem, DView2{});

    Kokkos::parallel_for("compute_mass_inv_blocks", n_elem, [&](const int elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);
        DView2 M_local = weak_form_->compute_mass_integral(elem_data, mesh_->get_dg_space());
        M_inv_blocks_[elem_id] = invert_dense(M_local);
    });
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::apply_mass_inv(const StateVector& vec) const {
    DGFEM_SCOPED_TIMER("apply_mass_inv");
    StateVector result(vec.size());
    for (size_t elem_id = 0; elem_id < vec.size(); ++elem_id) {
        const DView2& M_inv = M_inv_blocks_[elem_id];
        const DView2& v = vec[elem_id];
        result[elem_id] = DView2("mass_inv_result", v.extent(0), v.extent(1));
        gemm('N', 'N', 1.0, M_inv, v, 0.0, result[elem_id]);
    }
    return result;
}

CompressibleDGSolverBase::StateVector
CompressibleDGSolverBase::project_initial_condition(std::function<DynVec(const Vec2&)> u0_func) {
    int n_elem = mesh_->get_n_elements();
    int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    int n_vars = weak_form_->get_n_vars();

    auto dg_space = mesh_->get_dg_space();
    auto mapping = dg_space->get_mapping();

    StateVector F_proj;
    F_proj.reserve(n_elem);

    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        const auto& elem_data = mesh_->get_element_data(elem_id);

        DView2 vertices = mesh_->get_element_vertices(elem_id);

        const DView1& weights = dg_space->get_volume_quad()->weights;
        const DView2& phi = dg_space->get_volume_basis_values();
        const DView2& J_det = elem_data.J_det_vol;

        int n_quad = static_cast<int>(weights.size());
        DView2 F_local("F_local", n_basis, n_vars);

        for (int q = 0; q < n_quad; ++q) {
            Vec2 xi_q = row2(dg_space->get_volume_quad()->points, q);
            Vec2 x_q = mapping->map_to_physical(vertices, xi_q);
            DynVec U_q = u0_func(x_q);
            double w_q = weights[q] * std::abs(J_det(q, 0));

            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    F_local(i, v) += w_q * phi(q, i) * U_q[v];
                }
            }
        }

        F_proj.push_back(F_local);
    }

    return apply_mass_inv(F_proj);
}

ResidualContext CompressibleDGSolverBase::make_residual_context() const {
    ResidualContext ctx;
    ctx.rhs_func = [this](const StateVector& u) { return apply_mass_inv(assemble_residual(u)); };
    if (limiter_enabled_) {
        ctx.limiter_func = [this](const StateVector& u) {
            int n_vars = weak_form_->get_n_vars();
            auto troubled = troubled_cell_indicator_->detect_troubled_cells(
                u, neighbor_connectivity_, element_dx_, n_vars, gamma_);
            return reconstruction_technique_->apply(u, troubled, neighbor_connectivity_,
                                                    element_dx_, n_vars, gamma_);
        };
    }
    ctx.source_jacobian_diag_func = [this](const StateVector& u) {
        return compute_source_jacobian_diag(u);
    };
    ctx.max_physical_step = [this](const StateVector& u, const StateVector& delta) {
        return compute_max_physical_step(u, delta);
    };
    ctx.element_adjacency = build_element_adjacency_list();
    return ctx;
}

void CompressibleDGSolverBase::set_time_integrator(std::shared_ptr<TimeIntegrator> integrator) {
    time_integrator_ = std::move(integrator);
}

void CompressibleDGSolverBase::set_timestep_controller(
    std::shared_ptr<TimestepController> controller) {
    timestep_controller_ = std::move(controller);
}

void CompressibleDGSolverBase::set_limiter_enabled(bool enabled) {
    if (enabled) {
        auto dg_space = mesh_->get_dg_space();
        if (mesh_->get_element_type() != "quad" || dg_space->get_basis()->get_order() != 1) {
            throw std::invalid_argument(
                "set_limiter_enabled(true): the minmod limiter currently only supports "
                "order-1 quad elements; got element_type='" +
                mesh_->get_element_type() +
                "', order=" + std::to_string(dg_space->get_basis()->get_order()));
        }
        build_neighbor_connectivity();
        if (!troubled_cell_indicator_ || !reconstruction_technique_) {
            int n_vars = weak_form_->get_n_vars();
            troubled_cell_indicator_ = std::make_shared<PerssonPeraireIndicator>(
                std::make_shared<EulerXDirectionEigensystem>(n_vars));
            reconstruction_technique_ = std::make_shared<WenoReconstruction>(
                std::make_shared<EulerXDirectionEigensystem>(n_vars));
        }
    }
    limiter_enabled_ = enabled;
}

void CompressibleDGSolverBase::set_reconstruction_technique(
    std::shared_ptr<TroubledCellIndicator> indicator,
    std::shared_ptr<ReconstructionTechnique> technique) {
    troubled_cell_indicator_ = std::move(indicator);
    reconstruction_technique_ = std::move(technique);
}

void CompressibleDGSolverBase::build_neighbor_connectivity() const {
    NeighborConnectivityResult result = dgfem::build_neighbor_connectivity(mesh_);
    neighbor_connectivity_ = std::move(result.connectivity);
    element_dx_ = std::move(result.element_dx);
}

std::vector<std::vector<int>> CompressibleDGSolverBase::build_element_adjacency_list() const {
    if (neighbor_connectivity_.empty()) {
        build_neighbor_connectivity();
    }
    std::vector<std::vector<int>> adjacency(neighbor_connectivity_.size());
    for (size_t e = 0; e < neighbor_connectivity_.size(); ++e) {
        std::vector<int>& out = adjacency[e];
        for (const ElementNeighbor& n : neighbor_connectivity_[e]) {
            if (n.neighbor_id < 0 || n.neighbor_id == static_cast<int>(e)) {
                continue;
            }
            if (std::find(out.begin(), out.end(), n.neighbor_id) == out.end()) {
                out.push_back(n.neighbor_id);
            }
        }
    }
    return adjacency;
}

std::vector<DView2>
CompressibleDGSolverBase::flatten_frames(const std::vector<StateVector>& frames) const {
    std::vector<DView2> flat_frames;
    flat_frames.reserve(frames.size());

    for (const auto& frame : frames) {
        int n_elem = static_cast<int>(frame.size());
        if (n_elem == 0) {
            flat_frames.emplace_back();
            continue;
        }

        int n_basis = static_cast<int>(frame[0].extent(0));
        int n_vars = static_cast<int>(frame[0].extent(1));

        DView2 flat_frame("flat_frame", n_elem, n_basis * n_vars);
        for (int e = 0; e < n_elem; ++e) {
            for (int i = 0; i < n_basis; ++i) {
                for (int v = 0; v < n_vars; ++v) {
                    flat_frame(e, i * n_vars + v) = frame[e](i, v);
                }
            }
        }

        flat_frames.push_back(flat_frame);
    }

    return flat_frames;
}

}  // namespace dgfem
