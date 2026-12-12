/**
 * @file sst_coupled_solver.cpp
 * @brief Standalone six-state SST solver driver implementation.
 */

#include "dgfem/turbulence/sst_coupled_solver.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/element_adjacency.hpp"
#include "dgfem/time_integration/point_implicit_time_integrator.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cmath>

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace dgfem {

SSTCoupledSolver::SSTCoupledSolver(std::shared_ptr<DGMesh> mesh,
                                   std::shared_ptr<SSTCoupledResidualOperator> residual_operator)
    : mesh_(std::move(mesh)), residual_operator_(std::move(residual_operator)),
      assembler_(mesh_, residual_operator_), turb_assembler_(mesh_, residual_operator_),
      mass_inverse_blocks_(assembler_.assemble_mass_inverse_blocks()) {
    if (!mesh_ || !mesh_->get_dg_space() || !residual_operator_) {
        throw std::invalid_argument("SST coupled solver requires a mesh and residual operator");
    }
    element_adjacency_ = build_face_adjacency(*mesh_);
}

void SSTCoupledSolver::validate_state(const State& state, const char* name) const {
    if (static_cast<int>(state.size()) != mesh_->get_n_elements()) {
        throw std::invalid_argument(std::string("SST coupled ") + name +
                                    " must contain one view per mesh element");
    }
    const int n_basis = mesh_->get_dg_space()->get_basis()->get_n_basis();
    for (const DView2& element : state) {
        if (static_cast<int>(element.extent(0)) != n_basis ||
            static_cast<int>(element.extent(1)) != SSTStateLayout::N_VARIABLES) {
            throw std::invalid_argument(std::string("SST coupled ") + name +
                                        " views must have shape (n_basis, 6)");
        }
    }
}

void SSTCoupledSolver::validate_timesteps(const State& state, const std::vector<double>& dt) const {
    if (dt.size() != state.size()) {
        throw std::invalid_argument("SST coupled timestep vector size mismatch");
    }
    for (double value : dt) {
        if (!is_finite_strict(value) || value <= 0.0) {
            throw std::invalid_argument("SST coupled timesteps must be finite and positive");
        }
    }
}

namespace {
struct AssemblyPassGuard {
    const SSTCoupledResidualOperator& op;
    explicit AssemblyPassGuard(const SSTCoupledResidualOperator& o,
                               SSTCoupledResidualOperator::AssemblyPass p)
        : op(o) {
        op.set_assembly_pass(p);
    }
    ~AssemblyPassGuard() { op.set_assembly_pass(SSTCoupledResidualOperator::AssemblyPass::ALL); }
};
}  // namespace

SSTCoupledSolver::State SSTCoupledSolver::compute_rhs(const State& state) const {
    validate_state(state, "state");
    // Assemble laminar (inviscid + viscous) and turbulent residuals in separate gathers so
    // O(p_inf) hydrostatic pressure cancels across element faces before O(mu_t) turbulent
    // stresses are added (avoids 10+ digits of rounding loss in dR_{mom,E}/d(k, log_omega)).
    State r_lam;
    {
        AssemblyPassGuard guard(*residual_operator_,
                                SSTCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY);
        r_lam = assembler_.assemble(state);
    }
    State r_turb;
    {
        AssemblyPassGuard guard(*residual_operator_,
                                SSTCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY);
        r_turb = turb_assembler_.assemble(state);
    }
    // Cache the base laminar state & residual for localized probes.
    const size_t n_elem = state.size();
    const size_t nb = n_elem > 0 ? state[0].extent(0) : 0;
    const size_t nv = n_elem > 0 ? state[0].extent(1) : 0;
    base_laminar_state_.resize(n_elem);
    base_laminar_residual_.resize(n_elem);
    base_rhs_.resize(n_elem);
    for (size_t e = 0; e < n_elem; ++e) {
        if (base_laminar_state_[e].extent(0) != nb || base_laminar_state_[e].extent(1) != nv) {
            base_laminar_state_[e] = DView2("sst_base_lam_state", nb, nv);
            base_laminar_residual_[e] = DView2("sst_base_lam_res", nb, nv);
            base_rhs_[e] = DView2("sst_base_rhs", nb, nv);
        }
    }
    Kokkos::parallel_for(
        "sst_cache_base_and_sum",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, static_cast<int>(n_elem)),
        [&](const int e) {
            const DView2& s = state[static_cast<size_t>(e)];
            const DView2& rl = r_lam[static_cast<size_t>(e)];
            DView2& rt = r_turb[static_cast<size_t>(e)];
            DView2& bs = base_laminar_state_[static_cast<size_t>(e)];
            DView2& br = base_laminar_residual_[static_cast<size_t>(e)];
            for (size_t i = 0; i < nb; ++i) {
                for (size_t v = 0; v < nv; ++v) {
                    bs(i, v) = s(i, v);
                    br(i, v) = rl(i, v);
                }
                for (size_t v = 0; v < 4; ++v) {
                    rt(i, v) += rl(i, v);
                }
            }
        });
    State rhs = apply_mass_inverse(std::move(r_turb));
    base_rhs_flat_.resize(n_elem * nb * nv);
    Kokkos::parallel_for(
        "sst_cache_base_rhs",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, static_cast<int>(n_elem)),
        [&](const int e) {
            const DView2& src = rhs[static_cast<size_t>(e)];
            DView2& dst = base_rhs_[static_cast<size_t>(e)];
            const size_t base_idx = static_cast<size_t>(e) * nb * nv;
            for (size_t i = 0; i < nb; ++i) {
                for (size_t v = 0; v < nv; ++v) {
                    const double val = src(i, v);
                    dst(i, v) = val;
                    base_rhs_flat_[base_idx + i * nv + v] = val;
                }
            }
        });
    base_laminar_valid_ = true;
    base_laminar_mesh_generation_ = mesh_->generation();
    base_laminar_settings_generation_ = residual_operator_->settings_generation();
    return rhs;
}

bool SSTCoupledSolver::assemble_localized_scratch(const State& state, bool& mean_changed_out,
                                                  std::vector<int>& affected_out) const {
    const size_t n_elem = state.size();
    const bool cache_ok =
        base_laminar_valid_ && base_laminar_state_.size() == n_elem &&
        base_laminar_mesh_generation_ == mesh_->generation() &&
        base_laminar_settings_generation_ == residual_operator_->settings_generation();
    if (!cache_ok) {
        return false;
    }
    // Count elements whose mean-flow DOFs (v = 0..3) changed vs the cached base.
    size_t mean_changed = 0;
    for (size_t e = 0; e < n_elem; ++e) {
        bool diff = false;
        const size_t nb = state[e].extent(0);
        for (size_t i = 0; i < nb && !diff; ++i) {
            for (size_t v = 0; v < 4; ++v) {
                if (state[e](i, v) != base_laminar_state_[e](i, v)) {
                    diff = true;
                    break;
                }
            }
        }
        if (diff) {
            ++mean_changed;
        }
    }
    if (2 * mean_changed > n_elem) {
        return false;
    }
    bool turb_local = false;
    {
        AssemblyPassGuard guard(*residual_operator_,
                                SSTCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY);
        turb_local = turb_assembler_.assemble_localized_into(
            state, localized_turb_buf_, localized_turb_affected_, /*copy_unchanged=*/false);
    }
    if (!turb_local) {
        return false;
    }
    mean_changed_out = (mean_changed > 0);
    if (!mean_changed_out) {
        affected_out = localized_turb_affected_;
        return true;
    }
    bool lam_local = false;
    {
        AssemblyPassGuard guard(*residual_operator_,
                                SSTCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY);
        lam_local = assembler_.assemble_localized_into(
            state, localized_lam_buf_, localized_lam_affected_, /*copy_unchanged=*/false);
    }
    if (!lam_local) {
        return false;
    }
    localized_lam_mark_.assign(n_elem, 0);
    localized_union_mark_.assign(n_elem, 0);
    affected_out.clear();
    affected_out.reserve(localized_turb_affected_.size());
    for (int e : localized_turb_affected_) {
        localized_union_mark_[static_cast<size_t>(e)] = 1;
        affected_out.push_back(e);
    }
    for (int e : localized_lam_affected_) {
        localized_lam_mark_[static_cast<size_t>(e)] = 1;
        if (localized_union_mark_[static_cast<size_t>(e)] == 0) {
            localized_union_mark_[static_cast<size_t>(e)] = 1;
            affected_out.push_back(e);
        }
    }
    return true;
}

SSTCoupledSolver::State SSTCoupledSolver::compute_rhs_localized(const State& state) const {
    validate_state(state, "state");
    bool mean_changed = false;
    std::vector<int> affected;
    if (!assemble_localized_scratch(state, mean_changed, affected)) {
        return compute_rhs(state);
    }
    const size_t n_elem = state.size();
    const int n_basis = n_elem > 0 ? static_cast<int>(state[0].extent(0)) : 0;
    const int n_vars = n_elem > 0 ? static_cast<int>(state[0].extent(1)) : 0;
    // Unaffected elements share immutable base_rhs_ views; allocate fresh Views only for affected.
    State result(n_elem);
    for (size_t e = 0; e < n_elem; ++e) {
        result[e] = base_rhs_[e];
    }
    for (int e : affected) {
        result[static_cast<size_t>(e)] = DView2(
            Kokkos::view_alloc(Kokkos::WithoutInitializing, "sst_rhs_local"), n_basis, n_vars);
    }
    Kokkos::parallel_for("sst_rhs_local_mass_inv",
                         Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, affected.size()),
                         [&](const size_t k) {
                             const int e = affected[k];
                             const DView2& rt = localized_turb_buf_[static_cast<size_t>(e)];
                             const DView2& rl =
                                 (mean_changed && localized_lam_mark_[static_cast<size_t>(e)] != 0)
                                     ? localized_lam_buf_[static_cast<size_t>(e)]
                                     : base_laminar_residual_[static_cast<size_t>(e)];
                             const DView2& minv = mass_inverse_blocks_[static_cast<size_t>(e)];
                             DView2& out = result[static_cast<size_t>(e)];
                             double total[64 * 6];
                             if (n_basis <= 64 && n_vars == 6) {
                                 for (int j = 0; j < n_basis; ++j) {
                                     for (int v = 0; v < 4; ++v) {
                                         total[j * 6 + v] = rt(j, v) + rl(j, v);
                                     }
                                     total[j * 6 + 4] = rt(j, 4);
                                     total[j * 6 + 5] = rt(j, 5);
                                 }
                                 for (int i = 0; i < n_basis; ++i) {
                                     double acc[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                                     for (int j = 0; j < n_basis; ++j) {
                                         const double mij = minv(i, j);
                                         for (int v = 0; v < 6; ++v) {
                                             acc[v] += mij * total[j * 6 + v];
                                         }
                                     }
                                     for (int v = 0; v < 6; ++v) {
                                         out(i, v) = acc[v];
                                     }
                                 }
                             } else {
                                 for (int i = 0; i < n_basis; ++i) {
                                     for (int v = 0; v < n_vars; ++v) {
                                         double acc = 0.0;
                                         for (int j = 0; j < n_basis; ++j) {
                                             const double rjv =
                                                 v < 4 ? (rt(j, v) + rl(j, v)) : rt(j, v);
                                             acc += minv(i, j) * rjv;
                                         }
                                         out(i, v) = acc;
                                     }
                                 }
                             }
                         });
    return result;
}

std::vector<double> SSTCoupledSolver::compute_rhs_localized_flat(const State& state) const {
    validate_state(state, "state");
    bool mean_changed = false;
    std::vector<int> affected;
    if (!assemble_localized_scratch(state, mean_changed, affected)) {
        (void)compute_rhs(state);
        return base_rhs_flat_;
    }
    const size_t n_elem = state.size();
    const int n_basis = n_elem > 0 ? static_cast<int>(state[0].extent(0)) : 0;
    const int n_vars = n_elem > 0 ? static_cast<int>(state[0].extent(1)) : 0;
    std::vector<double> out_flat = base_rhs_flat_;
    const size_t stride = static_cast<size_t>(n_basis) * n_vars;
    Kokkos::parallel_for("sst_rhs_local_flat_mass_inv",
                         Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, affected.size()),
                         [&](const size_t k) {
                             const int e = affected[k];
                             const DView2& rt = localized_turb_buf_[static_cast<size_t>(e)];
                             const DView2& rl =
                                 (mean_changed && localized_lam_mark_[static_cast<size_t>(e)] != 0)
                                     ? localized_lam_buf_[static_cast<size_t>(e)]
                                     : base_laminar_residual_[static_cast<size_t>(e)];
                             const DView2& minv = mass_inverse_blocks_[static_cast<size_t>(e)];
                             double* out = out_flat.data() + static_cast<size_t>(e) * stride;
                             double total[64 * 6];
                             if (n_basis <= 64 && n_vars == 6) {
                                 for (int j = 0; j < n_basis; ++j) {
                                     for (int v = 0; v < 4; ++v) {
                                         total[j * 6 + v] = rt(j, v) + rl(j, v);
                                     }
                                     total[j * 6 + 4] = rt(j, 4);
                                     total[j * 6 + 5] = rt(j, 5);
                                 }
                                 for (int i = 0; i < n_basis; ++i) {
                                     double acc[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                                     for (int j = 0; j < n_basis; ++j) {
                                         const double mij = minv(i, j);
                                         for (int v = 0; v < 6; ++v) {
                                             acc[v] += mij * total[j * 6 + v];
                                         }
                                     }
                                     for (int v = 0; v < 6; ++v) {
                                         out[static_cast<size_t>(i) * 6 + v] = acc[v];
                                     }
                                 }
                             } else {
                                 for (int i = 0; i < n_basis; ++i) {
                                     for (int v = 0; v < n_vars; ++v) {
                                         double acc = 0.0;
                                         for (int j = 0; j < n_basis; ++j) {
                                             const double rjv =
                                                 v < 4 ? (rt(j, v) + rl(j, v)) : rt(j, v);
                                             acc += minv(i, j) * rjv;
                                         }
                                         out[static_cast<size_t>(i) * n_vars + v] = acc;
                                     }
                                 }
                             }
                         });
    return out_flat;
}

SSTCoupledSolver::State SSTCoupledSolver::apply_mass_inverse(State residual) const {
    // Kokkos-parallel direct M_e^{-1} R_e per element (same summation order as the localized
    // mass-inverse path so full and localized RHS are bitwise identical, with zero OpenBLAS lock).
    const int n_elem = static_cast<int>(residual.size());
    if (n_elem == 0) {
        return residual;
    }
    const int n_basis = static_cast<int>(residual[0].extent(0));
    const int n_vars = static_cast<int>(residual[0].extent(1));
    Kokkos::parallel_for(
        "sst_apply_mass_inverse", Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, n_elem),
        [&](const int e) {
            const DView2& minv = mass_inverse_blocks_[static_cast<size_t>(e)];
            DView2& r = residual[static_cast<size_t>(e)];
            if (n_basis <= 64 && n_vars == 6) {
                double src[64 * 6];
                for (int j = 0; j < n_basis; ++j) {
                    for (int v = 0; v < 6; ++v) {
                        src[j * 6 + v] = r(j, v);
                    }
                }
                for (int i = 0; i < n_basis; ++i) {
                    double acc[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
                    for (int j = 0; j < n_basis; ++j) {
                        const double mij = minv(i, j);
                        for (int v = 0; v < 6; ++v) {
                            acc[v] += mij * src[j * 6 + v];
                        }
                    }
                    for (int v = 0; v < 6; ++v) {
                        r(i, v) = acc[v];
                    }
                }
            } else {
                std::vector<double> src(static_cast<size_t>(n_basis) * n_vars);
                for (int j = 0; j < n_basis; ++j) {
                    for (int v = 0; v < n_vars; ++v) {
                        src[static_cast<size_t>(j) * n_vars + v] = r(j, v);
                    }
                }
                for (int i = 0; i < n_basis; ++i) {
                    for (int v = 0; v < n_vars; ++v) {
                        double acc = 0.0;
                        for (int j = 0; j < n_basis; ++j) {
                            acc += minv(i, j) * src[static_cast<size_t>(j) * n_vars + v];
                        }
                        r(i, v) = acc;
                    }
                }
            }
        });
    return residual;
}

std::vector<DynVec> SSTCoupledSolver::source_jacobian_diag(const State& state) const {
    validate_state(state, "state");
    // The model velocity gradient (and the log-omega BR2 gradient) are lifted: prepare them.
    residual_operator_->prepare_residual(state, *mesh_);
    std::vector<DynVec> jacobian;
    jacobian.reserve(state.size());
    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        jacobian.push_back(residual_operator_->source_jacobian_diag(
            elem_id, state[elem_id], mesh_->get_element_data(elem_id), mesh_->get_dg_space()));
    }
    return jacobian;
}

double SSTCoupledSolver::max_admissible_step(const State& state, const State& delta) const {
    validate_state(state, "state");
    validate_state(delta, "delta");
    SSTAdmissibilityOptions options;
    options.gamma = residual_operator_->gamma();
    options.omega_variable = residual_operator_->omega_variable();
    options.omega_ref = residual_operator_->omega_ref();
    const auto report = SSTAdmissibility::inspect(state, mesh_->get_dg_space(), options);
    if (!report.admissible) {
        throw std::invalid_argument("SST coupled base state is not admissible");
    }
    return SSTAdmissibility::max_admissible_step(state, delta, mesh_->get_dg_space(), options);
}

double SSTCoupledSolver::fd_admissible_step(const State& state, const State& delta) const {
    validate_state(state, "state");
    validate_state(delta, "delta");
    SSTAdmissibilityOptions options;
    options.gamma = residual_operator_->gamma();
    options.omega_variable = residual_operator_->omega_variable();
    options.omega_ref = residual_operator_->omega_ref();
    const auto space = mesh_->get_dg_space();
    double alpha = 1.0;
    for (size_t e = 0; e < delta.size(); ++e) {
        const DView2& d = delta[e];
        bool nonzero = false;
        for (size_t i = 0; i < d.extent(0) && !nonzero; ++i) {
            for (size_t v = 0; v < d.extent(1); ++v) {
                if (d(i, v) != 0.0) {
                    nonzero = true;
                    break;
                }
            }
        }
        if (nonzero) {
            alpha = std::min(
                alpha, SSTAdmissibility::max_admissible_step({state[e]}, {d}, space, options));
        }
    }
    return alpha;
}

double SSTCoupledSolver::fd_element_admissible_step(const DView2& state_e,
                                                    const DView2& delta_e) const {
    // Mirrors fd_admissible_step restricted to one element: alpha = 1 for a zero delta, else
    // min(1, max_admissible_step on that element) -- bit-identical to the full-state form.
    bool nonzero = false;
    for (size_t i = 0; i < delta_e.extent(0) && !nonzero; ++i) {
        for (size_t v = 0; v < delta_e.extent(1); ++v) {
            if (delta_e(i, v) != 0.0) {
                nonzero = true;
                break;
            }
        }
    }
    if (!nonzero) {
        return 1.0;
    }
    SSTAdmissibilityOptions options;
    options.gamma = residual_operator_->gamma();
    options.omega_variable = residual_operator_->omega_variable();
    options.omega_ref = residual_operator_->omega_ref();
    return std::min(1.0, SSTAdmissibility::max_admissible_step({state_e}, {delta_e},
                                                               mesh_->get_dg_space(), options));
}

double SSTCoupledSolver::max_newton_admissible_step(const State& state, const State& delta) const {
    validate_state(state, "state");
    validate_state(delta, "delta");
    SSTAdmissibilityOptions options;
    options.gamma = residual_operator_->gamma();
    options.omega_variable = residual_operator_->omega_variable();
    options.omega_ref = residual_operator_->omega_ref();
    if (options.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA) {
        options.log_omega_step_limit = std::log(10.0);
    }
    return SSTAdmissibility::max_admissible_step(state, delta, mesh_->get_dg_space(), options);
}

std::vector<double> SSTCoupledSolver::local_stability_rates(const State& state) const {
    validate_state(state, "state");
    residual_operator_->prepare_residual(state, *mesh_);  // lifted model velocity gradient
    const auto dg_space = mesh_->get_dg_space();
    std::vector<double> rates(state.size());
    for (int elem_id = 0; elem_id < mesh_->get_n_elements(); ++elem_id) {
        const DView2 vertices = mesh_->get_element_vertices(elem_id);
        const int n_vertices = static_cast<int>(vertices.extent(0));
        double h_elem = std::numeric_limits<double>::max();
        for (int i = 0; i < n_vertices; ++i) {
            for (int j = i + 1; j < n_vertices; ++j) {
                h_elem = std::min(h_elem, norm(row2(vertices, i) - row2(vertices, j)));
            }
        }
        rates[elem_id] = residual_operator_->local_stability_rate(
            elem_id, state[elem_id], mesh_->get_element_data(elem_id), dg_space, h_elem);
    }
    return rates;
}

std::vector<double> SSTCoupledSolver::local_max_stable_dt(const State& state, double cfl) const {
    if (!is_finite_strict(cfl) || cfl <= 0.0) {
        throw std::invalid_argument("SST coupled stable-step CFL must be finite and positive");
    }
    std::vector<double> dt = local_stability_rates(state);
    for (double& value : dt) {
        value = cfl / value;
    }
    return dt;
}

double SSTCoupledSolver::max_stable_dt(const State& state, double cfl) const {
    const std::vector<double> dt = local_max_stable_dt(state, cfl);
    return *std::min_element(dt.begin(), dt.end());
}

SSTCoupledSolver::State SSTCoupledSolver::advance(const State& state,
                                                  const std::vector<double>& dt) const {
    validate_state(state, "state");
    validate_timesteps(state, dt);
    SSPRK3TimeIntegrator integrator;
    ResidualContext context;
    context.rhs_func = [this](const State& current) { return compute_rhs(current); };
    context.rhs_at_u_n = compute_rhs(state);
    context.max_physical_step = [this](const State& current, const State& delta) {
        const double alpha = max_admissible_step(current, delta);
        stats_.record_step_fraction(alpha);
        return alpha;
    };
    State next = integrator.step(state, dt, context);
    ++stats_.steps;
    stats_.set_closure_counts(residual_operator_->model().activation_counts());
    return next;
}

SSTCoupledSolver::State
SSTCoupledSolver::advance_point_implicit(const State& state, const std::vector<double>& dt) const {
    validate_state(state, "state");
    validate_timesteps(state, dt);
    PointImplicitTimeIntegrator integrator;
    ResidualContext context;
    context.rhs_func = [this](const State& current) { return compute_rhs(current); };
    context.rhs_at_u_n = compute_rhs(state);
    context.source_jacobian_diag_func = [this](const State& current) {
        return source_jacobian_diag(current);
    };
    context.max_physical_step = [this](const State& current, const State& delta) {
        const double alpha = max_admissible_step(current, delta);
        stats_.record_step_fraction(alpha);
        return alpha;
    };
    State next = integrator.step(state, dt, context);
    ++stats_.steps;
    stats_.set_closure_counts(residual_operator_->model().activation_counts());
    return next;
}

SSTCoupledSolver::State SSTCoupledSolver::advance_implicit(const State& state,
                                                           const std::vector<double>& dt,
                                                           ImplicitEulerNewtonConfig config) const {
    validate_state(state, "state");
    validate_timesteps(state, dt);

    ResidualContext context;
    context.rhs_func = [this](const State& current) { return compute_rhs(current); };
    context.rhs_at_u_n = compute_rhs(state);
    context.max_physical_step = [this](const State& current, const State& delta) {
        return max_newton_admissible_step(current, delta);
    };
    context.element_adjacency = element_adjacency_;

    constexpr int kMaxStepRetries = 10;
    std::vector<double> dt_try = dt;
    ImplicitEulerNewtonTimeIntegrator integrator(std::move(config));
    for (int attempt = 0; attempt <= kMaxStepRetries; ++attempt) {
        State next;
        std::optional<StepDiagnostics> diagnostics;
        try {
            next = integrator.step(state, dt_try, context);
            diagnostics = integrator.last_step_diagnostics();
        } catch (const std::runtime_error&) {
            if (attempt == kMaxStepRetries) {
                throw;
            }
            ++stats_.rejected_steps;
            for (double& value : dt_try) {
                value *= 0.5;
            }
            continue;
        }
        if (!diagnostics || diagnostics->converged) {
            ++stats_.steps;
            stats_.set_closure_counts(residual_operator_->model().activation_counts());
            return next;
        }
        ++stats_.rejected_steps;
        if (attempt == kMaxStepRetries) {
            throw std::runtime_error(
                "SST coupled implicit step did not converge after bounded retries");
        }
        for (double& value : dt_try) {
            value *= 0.5;
        }
    }
    throw std::runtime_error("SST coupled implicit step retry loop failed");
}

std::vector<double> SSTCoupledSolver::element_newton_admissible_steps(const State& state,
                                                                      const State& delta) const {
    validate_state(state, "state");
    validate_state(delta, "delta");
    SSTAdmissibilityOptions options;
    options.gamma = residual_operator_->gamma();
    options.omega_variable = residual_operator_->omega_variable();
    options.omega_ref = residual_operator_->omega_ref();
    if (options.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA) {
        options.log_omega_step_limit = std::log(10.0);
    }
    std::vector<double> fractions(state.size(), 1.0);
    const auto space = mesh_->get_dg_space();
    for (size_t e = 0; e < state.size(); ++e) {
        fractions[e] =
            SSTAdmissibility::max_admissible_step({state[e]}, {delta[e]}, space, options);
    }
    return fractions;
}

std::vector<double> floor_turbulent_kinetic_energy_scale(std::vector<double> scales,
                                                         double fraction) {
    // W17: in external flows the free-stream k is tiny (TMR: 9e-9 a^2), so ||rho k|| is ~0 at a
    // uniform start and any physical growth of k in the boundary layer looks like a 100x
    // residual increase to the PTC growth test and CFL law. Floor the rho k scale at a fraction
    // of the mean kinetic-energy density ||rho u||^2/||rho|| (same units as rho k). Wall-bounded
    // internal flows (k ~ u_tau^2 everywhere) are unaffected by the default 1e-3.
    const double rho = scales.at(SSTStateLayout::DENSITY);
    const double momentum = scales.at(SSTStateLayout::MOMENTUM_X);
    if (rho > 0.0 && momentum > 0.0) {
        const double floor = fraction * momentum * momentum / rho;
        double& k = scales.at(SSTStateLayout::DENSITY_K);
        k = std::max(k, floor);
    }
    return scales;
}

PseudoTransientProblem SSTCoupledSolver::make_pseudo_transient_problem() const {
    PseudoTransientProblem problem;
    // Localized re-evaluation (bitwise the full residual): the coloured FD Jacobian probes perturb
    // one colour's elements of the last fully evaluated state, so only their neighbourhood is
    // recomputed. The base is reset here: operator/mesh settings may have changed since.
    assembler_.invalidate_base();
    turb_assembler_.invalidate_base();
    base_laminar_valid_ = false;
    problem.rhs = [this](const State& current) { return compute_rhs_localized(current); };
    problem.rhs_flat = [this](const State& current) { return compute_rhs_localized_flat(current); };
    problem.stability_rates = [this](const State& current) {
        return local_stability_rates(current);
    };
    problem.max_step = [this](const State& current, const State& delta) {
        const double alpha = max_newton_admissible_step(current, delta);
        stats_.record_step_fraction(alpha);
        return alpha;
    };
    problem.element_max_step = [this](const State& current, const State& delta) {
        return element_newton_admissible_steps(current, delta);
    };
    // Finite-difference probes only need rho > 0, p > 0 (no trust region for a 1e-8 probe).
    problem.fd_feasibility = [this](const State& current, const State& delta) {
        return fd_admissible_step(current, delta);
    };
    // Element-local form of fd_admissible_step (W41): a single-DOF FD probe inspects only the
    // perturbed element instead of scanning all n elements for a nonzero delta (the scan made the
    // coloured FD Jacobian O(N^2) and was the largest serial cost left once the residual
    // assembly runs threaded). Same value as fd_admissible_step on a one-element delta.
    // Thread-safe (SSTAdmissibility on DynVec point states; no View allocation or dispatch), so
    // the coloured FD Jacobian may evaluate a colour group's probes in parallel.
    problem.fd_element_feasibility =
        thread_safe_element_step_fraction([this](const DView2& u_e, const DView2& du_e) {
            return fd_element_admissible_step(u_e, du_e);
        });
    problem.adjacency = element_adjacency_;
    // Physical L2 residual norms; conserved-variable scales with shared momentum scale and, on
    // the log path, ||rho|| for rho ln(omega/omega_ref) (pseudo_transient_newton.hpp).
    problem.mass_matrices = mass_matrices_from_inverse(mass_inverse_blocks_);
    const bool log_path = residual_operator_->omega_variable() == SSTOmegaVariable::RHO_LOG_OMEGA;
    problem.equation_scales = [mass = problem.mass_matrices, log_path](const State& u) {
        std::vector<double> scales = conserved_equation_scales(
            u, mass, {SSTStateLayout::MOMENTUM_X, SSTStateLayout::MOMENTUM_Y},
            log_path ? std::vector<int>{SSTStateLayout::DENSITY_LOG_OMEGA} : std::vector<int>{});
        return floor_turbulent_kinetic_energy_scale(scales);
    };
    return problem;
}

PseudoTransientResult SSTCoupledSolver::solve_steady(const State& initial,
                                                     const PseudoTransientConfig& config) const {
    validate_state(initial, "initial state");
    const PseudoTransientNewtonSolver solver(config);
    PseudoTransientResult result = solver.solve(make_pseudo_transient_problem(), initial);
    stats_.steps += result.steps;
    stats_.rejected_steps += result.rejected_steps;
    stats_.set_closure_counts(residual_operator_->model().activation_counts());
    return result;
}

void SSTCoupledSolver::reset_step_control_stats() const {
    stats_ = SSTStepControlStats{};
    residual_operator_->model().reset_activation_counts();
}

}  // namespace dgfem
