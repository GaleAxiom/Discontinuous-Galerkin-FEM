/**
 * @file sst_coupled_solver.cpp
 * @brief Standalone six-state SST solver driver implementation.
 */

#include "dgfem/turbulence/sst_coupled_solver.hpp"

#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/solver/element_adjacency.hpp"
#include "dgfem/solver/first_error.hpp"
#include "dgfem/time_integration/point_implicit_time_integrator.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cmath>
#include <cstring>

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
    const int n_elem = mesh_->get_n_elements();
    element_h_.resize(static_cast<size_t>(n_elem), 0.0);
    for (int elem_id = 0; elem_id < n_elem; ++elem_id) {
        const DView2 vertices = mesh_->get_element_vertices(elem_id);
        const int n_vertices = static_cast<int>(vertices.extent(0));
        double h_elem = std::numeric_limits<double>::max();
        for (int i = 0; i < n_vertices; ++i) {
            for (int j = i + 1; j < n_vertices; ++j) {
                h_elem = std::min(h_elem, norm(row2(vertices, i) - row2(vertices, j)));
            }
        }
        element_h_[static_cast<size_t>(elem_id)] = h_elem;
    }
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
    // Cache the base laminar/turbulent state & residuals for localized probes.
    const size_t n_elem = state.size();
    const size_t nb = n_elem > 0 ? state[0].extent(0) : 0;
    const size_t nv = n_elem > 0 ? state[0].extent(1) : 0;
    base_laminar_state_.resize(n_elem);
    probe_state_.resize(n_elem);
    base_laminar_residual_.resize(n_elem);
    base_turb_residual_.resize(n_elem);
    base_rhs_.resize(n_elem);
    for (size_t e = 0; e < n_elem; ++e) {
        if (base_laminar_state_[e].extent(0) != nb || base_laminar_state_[e].extent(1) != nv) {
            base_laminar_state_[e] = DView2("sst_base_lam_state", nb, nv);
            probe_state_[e] = DView2("sst_probe_state", nb, nv);
            base_laminar_residual_[e] = DView2("sst_base_lam_res", nb, nv);
            base_turb_residual_[e] = DView2("sst_base_turb_res", nb, nv);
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
            DView2& ps = probe_state_[static_cast<size_t>(e)];
            DView2& br = base_laminar_residual_[static_cast<size_t>(e)];
            DView2& bt = base_turb_residual_[static_cast<size_t>(e)];
            for (size_t i = 0; i < nb; ++i) {
                for (size_t v = 0; v < nv; ++v) {
                    const double sv = s(i, v);
                    bs(i, v) = sv;
                    ps(i, v) = sv;
                    br(i, v) = rl(i, v);
                    bt(i, v) = rt(i, v);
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
    localized_turb_mark_.assign(n_elem, 0);
    localized_lam_mark_.assign(n_elem, 0);
    localized_union_mark_.assign(n_elem, 0);
    affected_out.clear();
    affected_out.reserve(localized_turb_affected_.size());
    for (int e : localized_turb_affected_) {
        localized_turb_mark_[static_cast<size_t>(e)] = 1;
        localized_union_mark_[static_cast<size_t>(e)] = 1;
        affected_out.push_back(e);
    }
    if (!mean_changed_out) {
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
    // Allocate owned Views for every element so callers mutating the returned State (e.g.
    // freeze_mean_flow/freeze_turbulence) never alias base_rhs_, and later compute_rhs() calls
    // never overwrite previously returned localized States.
    State result(n_elem);
    for (size_t e = 0; e < n_elem; ++e) {
        result[e] = DView2(Kokkos::view_alloc(Kokkos::WithoutInitializing, "sst_rhs_local"),
                           n_basis, n_vars);
    }
    Kokkos::parallel_for(
        "sst_rhs_local_mass_inv",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, static_cast<int>(n_elem)),
        [&](const int e) {
            const size_t ue = static_cast<size_t>(e);
            DView2& out = result[ue];
            if (localized_union_mark_[ue] == 0) {
                const DView2& base = base_rhs_[ue];
                for (int i = 0; i < n_basis; ++i) {
                    for (int v = 0; v < n_vars; ++v) {
                        out(i, v) = base(i, v);
                    }
                }
                return;
            }
            const DView2& rt =
                localized_turb_mark_[ue] != 0 ? localized_turb_buf_[ue] : base_turb_residual_[ue];
            const DView2& rl = (mean_changed && localized_lam_mark_[ue] != 0)
                                   ? localized_lam_buf_[ue]
                                   : base_laminar_residual_[ue];
            const DView2& minv = mass_inverse_blocks_[ue];
            if (n_basis <= 64 && n_vars == 6) {
                double total[64 * 6];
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
                            const double rjv = v < 4 ? (rt(j, v) + rl(j, v)) : rt(j, v);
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
                             const size_t ue = static_cast<size_t>(affected[k]);
                             const DView2& rt = localized_turb_mark_[ue] != 0
                                                    ? localized_turb_buf_[ue]
                                                    : base_turb_residual_[ue];
                             const DView2& rl = (mean_changed && localized_lam_mark_[ue] != 0)
                                                    ? localized_lam_buf_[ue]
                                                    : base_laminar_residual_[ue];
                             const DView2& minv = mass_inverse_blocks_[ue];
                             double* out = out_flat.data() + ue * stride;
                             if (n_basis <= 64 && n_vars == 6) {
                                 double total[64 * 6];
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
    const int n_basis = static_cast<int>(delta_e.extent(0));
    const int n_vars = static_cast<int>(delta_e.extent(1));
    std::uint8_t nz_mask = 0;
    for (int i = 0; i < n_basis; ++i) {
        for (int v = 0; v < n_vars; ++v) {
            if (delta_e(i, v) != 0.0) {
                nz_mask |= static_cast<std::uint8_t>(1u << v);
            }
        }
    }
    if (nz_mask == 0) {
        return 1.0;
    }
    // Fast path for passive v = 4 (rho*k): D7 imposes no floor or fraction-to-boundary on k; only
    // finiteness is required, so any finite perturbation on an admissible base state has alpha = 1.
    if (nz_mask == static_cast<std::uint8_t>(1u << SSTStateLayout::DENSITY_K)) {
        bool finite_k = true;
        for (int i = 0; i < n_basis; ++i) {
            const double dk = delta_e(i, SSTStateLayout::DENSITY_K);
            const double sk = state_e(i, SSTStateLayout::DENSITY_K);
            if (!is_finite_strict(dk) || !is_finite_strict(sk + dk)) {
                finite_k = false;
                break;
            }
        }
        if (finite_k) {
            return 1.0;
        }
    }
    // Fast path for v = 5 (rho*log_omega) on the log-omega path: no floor or trust-region step
    // limit on FD probes; only finite log_omega <= log_omega_max(omega_ref) can fail.
    if (nz_mask == static_cast<std::uint8_t>(1u << SSTStateLayout::DENSITY_OMEGA) &&
        residual_operator_->omega_variable() == SSTOmegaVariable::RHO_LOG_OMEGA) {
        const double omega_ref = residual_operator_->omega_ref();
        const double lw_max = SSTStateLayout::log_omega_max(omega_ref);
        const DGSpace& space = *mesh_->get_dg_space();
        auto check_lw_table = [&](const DView2& phi) -> bool {
            const int n_q = static_cast<int>(phi.extent(0));
            for (int q = 0; q < n_q; ++q) {
                double rho_q = 0.0;
                double rl_q = 0.0;
                for (int b = 0; b < n_basis; ++b) {
                    const double p = phi(q, b);
                    rho_q += p * state_e(b, SSTStateLayout::DENSITY);
                    rl_q += p * (state_e(b, SSTStateLayout::DENSITY_OMEGA) +
                                 delta_e(b, SSTStateLayout::DENSITY_OMEGA));
                }
                const double lw = rl_q / rho_q;
                if (!is_finite_strict(rho_q) || !(rho_q > 0.0) || !is_finite_strict(lw) ||
                    lw > lw_max) {
                    return false;
                }
            }
            return true;
        };
        bool ok = check_lw_table(space.get_volume_basis_values());
        for (const DView2& fphi : space.get_face_basis_values()) {
            if (!ok) {
                break;
            }
            ok = check_lw_table(fphi);
        }
        if (ok) {
            return 1.0;
        }
    }
    // Fast stack-only path for mean-flow probes (v = 0..3) on RHO_LOG_OMEGA: checks density,
    // pressure (with 0.5 fraction-to-boundary), and log_omega <= lw_max without calling std::exp
    // or constructing DynVecs. Falls through to exact bisection / validation if any point fails.
    if ((nz_mask & 0x30u) == 0 &&
        residual_operator_->omega_variable() == SSTOmegaVariable::RHO_LOG_OMEGA) {
        const double gamma = residual_operator_->gamma();
        const double gm1 = gamma - 1.0;
        const double omega_ref = residual_operator_->omega_ref();
        const double lw_max = SSTStateLayout::log_omega_max(omega_ref);
        constexpr double kFloor = 1.0e-12;
        constexpr double kFrac = 0.5;
        const bool rho_changed = (nz_mask & 1u) != 0;
        const DGSpace& space = *mesh_->get_dg_space();
        auto check_mean_table = [&](const DView2& phi) -> bool {
            const int n_q = static_cast<int>(phi.extent(0));
            for (int q = 0; q < n_q; ++q) {
                double sb0 = 0.0, sb1 = 0.0, sb2 = 0.0, sb3 = 0.0, sb4 = 0.0, sb5 = 0.0;
                double sc0 = 0.0, sc1 = 0.0, sc2 = 0.0, sc3 = 0.0;
                for (int b = 0; b < n_basis; ++b) {
                    const double p = phi(q, b);
                    const double u0 = state_e(b, 0);
                    const double u1 = state_e(b, 1);
                    const double u2 = state_e(b, 2);
                    const double u3 = state_e(b, 3);
                    sb0 += p * u0;
                    sb1 += p * u1;
                    sb2 += p * u2;
                    sb3 += p * u3;
                    sb4 += p * state_e(b, 4);
                    sb5 += p * state_e(b, 5);
                    sc0 += p * (u0 + delta_e(b, 0));
                    sc1 += p * (u1 + delta_e(b, 1));
                    sc2 += p * (u2 + delta_e(b, 2));
                    sc3 += p * (u3 + delta_e(b, 3));
                }
                if (!is_finite_strict(sb0) || !(sb0 > kFloor) || !is_finite_strict(sc0) ||
                    !(sc0 > kFloor) || sc0 < kFrac * sb0) {
                    return false;
                }
                const double pb = gm1 * (sb3 - 0.5 * (sb1 * sb1 + sb2 * sb2) / sb0);
                const double pc = gm1 * (sc3 - 0.5 * (sc1 * sc1 + sc2 * sc2) / sc0);
                if (!is_finite_strict(pb) || !(pb > kFloor) || !is_finite_strict(pc) ||
                    !(pc > kFloor) || pc < kFrac * pb) {
                    return false;
                }
                if (!is_finite_strict(sb4 / sb0)) {
                    return false;
                }
                const double lwb = sb5 / sb0;
                if (!is_finite_strict(lwb) || lwb > lw_max) {
                    return false;
                }
                if (rho_changed) {
                    const double lwc = sb5 / sc0;
                    if (!is_finite_strict(sb4 / sc0) || !is_finite_strict(lwc) || lwc > lw_max) {
                        return false;
                    }
                }
            }
            return true;
        };
        bool ok = check_mean_table(space.get_volume_basis_values());
        for (const DView2& fphi : space.get_face_basis_values()) {
            if (!ok) {
                break;
            }
            ok = check_mean_table(fphi);
        }
        if (ok) {
            return 1.0;
        }
    }
    SSTAdmissibilityOptions options;
    options.gamma = residual_operator_->gamma();
    options.omega_variable = residual_operator_->omega_variable();
    options.omega_ref = residual_operator_->omega_ref();
    return std::min(1.0, SSTAdmissibility::max_admissible_step_element(
                             state_e, delta_e, *mesh_->get_dg_space(), options));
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
    const int n_elem = mesh_->get_n_elements();
    std::vector<double> rates(static_cast<size_t>(n_elem));
    FirstError error;
    Kokkos::parallel_for(
        "sst_local_stability_rates",
        Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(0, n_elem), [&](const int elem_id) {
            try {
                rates[static_cast<size_t>(elem_id)] = residual_operator_->local_stability_rate(
                    elem_id, state[static_cast<size_t>(elem_id)], mesh_->get_element_data(elem_id),
                    dg_space, element_h_[static_cast<size_t>(elem_id)]);
            } catch (...) {
                error.capture(static_cast<std::size_t>(elem_id));
            }
        });
    error.rethrow();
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
            SSTAdmissibility::max_admissible_step_element(state[e], delta[e], *space, options);
    }
    return fractions;
}

bool SSTCoupledSolver::probe_color_jacobian(const ColorProbeTopology& topo, int basis_idx,
                                            int var_idx, const State& u_state, bool verify_base,
                                            const std::vector<double>& eps_of_elem,
                                            const std::vector<double>& F0,
                                            ElementBlockJacobian& jacobian) const {
    const int n_elem = mesh_->get_n_elements();
    if (n_elem == 0 || topo.group.empty() || static_cast<int>(u_state.size()) != n_elem) {
        return false;
    }
    const std::uint64_t mesh_gen = mesh_->generation();
    const std::uint64_t settings_gen = residual_operator_->settings_generation();
    auto base_ready = [&]() {
        return base_laminar_valid_ && static_cast<int>(base_laminar_state_.size()) == n_elem &&
               static_cast<int>(probe_state_.size()) == n_elem &&
               base_laminar_mesh_generation_ == mesh_gen &&
               base_laminar_settings_generation_ == settings_gen && assembler_.has_valid_base() &&
               turb_assembler_.has_valid_base() &&
               residual_operator_->can_prepare_local(probe_state_, *mesh_);
    };
    if (verify_base) {
        bool matches = base_ready();
        if (matches) {
            for (int e = 0; e < n_elem && matches; ++e) {
                const DView2& a = u_state[static_cast<size_t>(e)];
                const DView2& b = base_laminar_state_[static_cast<size_t>(e)];
                if (a.extent(0) != b.extent(0) || a.extent(1) != b.extent(1)) {
                    matches = false;
                    break;
                }
                if (a.span_is_contiguous() && b.span_is_contiguous()) {
                    if (std::memcmp(a.data(), b.data(), a.span() * sizeof(double)) != 0) {
                        matches = false;
                        break;
                    }
                } else {
                    for (size_t i = 0; i < a.extent(0) && matches; ++i) {
                        for (size_t v = 0; v < a.extent(1); ++v) {
                            const double av = a(i, v);
                            const double bv = b(i, v);
                            if (std::memcmp(&av, &bv, sizeof(double)) != 0) {
                                matches = false;
                                break;
                            }
                        }
                    }
                }
            }
        }
        if (!matches) {
            (void)compute_rhs(u_state);
        }
    }
    if (!base_ready()) {
        return false;
    }

    const auto dg_space = mesh_->get_dg_space();
    const int n_basis = dg_space->get_basis()->get_n_basis();
    constexpr int n_vars = SSTStateLayout::N_VARIABLES;
    const int n_local = n_basis * n_vars;
    const int n_vq = static_cast<int>(dg_space->get_volume_quad()->weights.extent(0));
    const auto& interior_faces = mesh_->get_interior_faces();
    const auto& boundary_faces = mesh_->get_boundary_faces();
    const size_t n_if = interior_faces.size();
    const size_t n_bf = boundary_faces.size();
    const auto& elem_ifaces = turb_assembler_.element_interior_faces();
    const auto& elem_bfaces = turb_assembler_.element_boundary_faces();

    // Precompute and cache per-color face topology once per mesh/coloring.
    std::uint64_t ghash = 14695981039346656037ULL;
    for (int e : topo.group) {
        ghash ^= static_cast<std::uint64_t>(e) + 0x9e3779b97f4a7c15ULL;
        ghash *= 1099511628211ULL;
    }
    if (color_face_cache_generation_ != mesh_gen) {
        color_face_cache_.clear();
        color_face_cache_generation_ = mesh_gen;
    }
    if (static_cast<size_t>(topo.color_id) >= color_face_cache_.size()) {
        color_face_cache_.resize(static_cast<size_t>(topo.color_id) + 1);
    }
    ColorFaceTopology& ccache = color_face_cache_[static_cast<size_t>(topo.color_id)];
    if (ccache.group_size != topo.group.size() || ccache.group_hash != ghash) {
        ccache.group_size = topo.group.size();
        ccache.group_hash = ghash;
        ccache.iface_changed_slot.assign(n_if, -1);
        ccache.bface_changed_slot.assign(n_bf, -1);
        ccache.changed_ifaces.clear();
        ccache.changed_bfaces.clear();
        for (int e : topo.group) {
            for (int f : elem_ifaces[static_cast<size_t>(e)]) {
                if (ccache.iface_changed_slot[static_cast<size_t>(f)] < 0) {
                    ccache.iface_changed_slot[static_cast<size_t>(f)] = 0;
                    ccache.changed_ifaces.push_back(f);
                }
            }
            for (int b : elem_bfaces[static_cast<size_t>(e)]) {
                if (ccache.bface_changed_slot[static_cast<size_t>(b)] < 0) {
                    ccache.bface_changed_slot[static_cast<size_t>(b)] = 0;
                    ccache.changed_bfaces.push_back(b);
                }
            }
        }
        std::sort(ccache.changed_ifaces.begin(), ccache.changed_ifaces.end());
        std::sort(ccache.changed_bfaces.begin(), ccache.changed_bfaces.end());
        for (size_t k = 0; k < ccache.changed_ifaces.size(); ++k) {
            ccache.iface_changed_slot[static_cast<size_t>(ccache.changed_ifaces[k])] =
                static_cast<int>(k);
        }
        for (size_t k = 0; k < ccache.changed_bfaces.size(); ++k) {
            ccache.bface_changed_slot[static_cast<size_t>(ccache.changed_bfaces[k])] =
                static_cast<int>(k);
        }

        const auto& coupled_vel = residual_operator_->elem_has_coupled_vel_bface(*mesh_);
        const auto& noslip_bf = residual_operator_->elem_has_noslip_bface(*mesh_);
        ccache.changed_iface_flags.resize(ccache.changed_ifaces.size());
        for (size_t k = 0; k < ccache.changed_ifaces.size(); ++k) {
            const auto& face = interior_faces[static_cast<size_t>(ccache.changed_ifaces[k])];
            const size_t eL = static_cast<size_t>(face.elem_L);
            const size_t eR = static_cast<size_t>(face.elem_R);
            const std::uint8_t fl = ((coupled_vel[eL] != 0 || coupled_vel[eR] != 0) ? 1u : 0u) |
                                    ((noslip_bf[eL] != 0 || noslip_bf[eR] != 0) ? 2u : 0u);
            ccache.changed_iface_flags[k] = fl;
        }
        std::vector<int> elem_group_slot(static_cast<size_t>(n_elem), -1);
        for (size_t g = 0; g < topo.group.size(); ++g) {
            elem_group_slot[static_cast<size_t>(topo.group[g])] = static_cast<int>(g);
        }
        ccache.affected_group_slot.resize(topo.affected.size());
        for (size_t k = 0; k < topo.affected.size(); ++k) {
            ccache.affected_group_slot[k] = elem_group_slot[static_cast<size_t>(topo.affected[k])];
        }
    }

    // SERIAL: size compact contiguous flat buffers + pre-sliced unmanaged views outside TeamPolicy.
    auto size_flat_views = [&](std::vector<double>& flat, State& views, size_t count) {
        const size_t needed = count * static_cast<size_t>(n_local);
        const double* old_ptr = flat.data();
        if (flat.size() < needed) {
            flat.resize(needed);
        }
        const bool ptr_changed = (flat.data() != old_ptr);
        if (ptr_changed || views.size() < count ||
            (count > 0 && (static_cast<int>(views[0].extent(0)) != n_basis ||
                           static_cast<int>(views[0].extent(1)) != n_vars))) {
            views.resize(count);
            for (size_t idx = 0; idx < count; ++idx) {
                views[idx] = DView2(flat.data() + idx * static_cast<size_t>(n_local),
                                    static_cast<size_t>(n_basis), static_cast<size_t>(n_vars));
            }
        }
    };
    const auto& op = *residual_operator_;
    const bool any_lift = op.any_lift_enabled();
    const std::uint8_t var_mask = static_cast<std::uint8_t>(1u << var_idx);
    const std::uint8_t base_lift_bits = op.active_lift_bits_for_var(var_mask, false, false);
    const bool do_laminar = var_idx < 4;
    // When base_lift_bits == 0 (e.g., v == 3 rho*E, or v == 4 rho*k with BROKEN cross-diffusion,
    // or no lifted gradients), NO interior-face lift jump changes on any face -> non-group
    // elements have bit-identical state AND lifts, so turbulent volume & lift run ONLY on group!
    const bool turb_vol_group_only = (base_lift_bits == 0);
    const size_t n_grp = topo.group.size();
    const size_t n_aff = topo.affected.size();
    const size_t n_chg_if = ccache.changed_ifaces.size();
    const size_t n_chg_bf = ccache.changed_bfaces.size();
    const int n_fq = static_cast<int>(dg_space->get_face_quad()->weights.extent(0));
    residual_operator_->reserve_thread_scratch(n_basis, n_vq);
    residual_operator_->prepare_selective_lift_buffers(*mesh_);
    if (any_lift && base_lift_bits != 0) {
        const size_t jump_needed = n_chg_if * static_cast<size_t>(n_fq) * 6;
        if (probe_lift_face_jumps_.size() < jump_needed) {
            probe_lift_face_jumps_.resize(jump_needed);
        }
    }
    size_flat_views(probe_vol_turb_flat_, probe_vol_turb_views_,
                    turb_vol_group_only ? n_grp : n_aff);
    size_flat_views(probe_face_turb_L_flat_, probe_face_turb_L_views_, n_chg_if);
    size_flat_views(probe_face_turb_R_flat_, probe_face_turb_R_views_, n_chg_if);
    size_flat_views(probe_bface_turb_flat_, probe_bface_turb_views_, n_chg_bf);
    if (do_laminar) {
        // Laminar volume residual has zero neighbor/lift coupling -> compute ONLY on topo.group!
        size_flat_views(probe_vol_lam_flat_, probe_vol_lam_views_, n_grp);
        size_flat_views(probe_face_lam_L_flat_, probe_face_lam_L_views_, n_chg_if);
        size_flat_views(probe_face_lam_R_flat_, probe_face_lam_R_views_, n_chg_if);
        size_flat_views(probe_bface_lam_flat_, probe_bface_lam_views_, n_chg_bf);
    }

    // Perturb only topo.group in place and guarantee restoration on scope exit.
    for (int e : topo.group) {
        probe_state_[static_cast<size_t>(e)](basis_idx, var_idx) =
            base_laminar_state_[static_cast<size_t>(e)](basis_idx, var_idx) +
            eps_of_elem[static_cast<size_t>(e)];
    }
    struct RestoreGuard {
        const std::vector<int>& group;
        const State& base;
        State& probe;
        int i;
        int v;
        ~RestoreGuard() {
            for (int e : group) {
                probe[static_cast<size_t>(e)](i, v) = base[static_cast<size_t>(e)](i, v);
            }
        }
    } restore_guard{topo.group, base_laminar_state_, probe_state_, basis_idx, var_idx};

    const auto& turb_base_vol = turb_assembler_.base_volume();
    const auto& turb_base_fL = turb_assembler_.base_face_L();
    const auto& turb_base_fR = turb_assembler_.base_face_R();
    const auto& turb_base_bf = turb_assembler_.base_bface();
    const auto& lam_base_vol = assembler_.base_volume();
    const auto& lam_base_fL = assembler_.base_face_L();
    const auto& lam_base_fR = assembler_.base_face_R();
    const auto& lam_base_bf = assembler_.base_bface();
    const int local_col = basis_idx * n_vars + var_idx;
    const int* __restrict__ if_slot = ccache.iface_changed_slot.data();
    const int* __restrict__ bf_slot = ccache.bface_changed_slot.data();
    const int* __restrict__ aff_grp = ccache.affected_group_slot.data();
    double* __restrict__ probe_jumps = probe_lift_face_jumps_.data();

    const int team_size = std::max(
        1, std::min(static_cast<int>(Kokkos::DefaultHostExecutionSpace().concurrency()), 64));
    using TeamPolicy = Kokkos::TeamPolicy<Kokkos::DefaultHostExecutionSpace>;
    using MemberType = typename TeamPolicy::member_type;
    FirstError error;
    std::atomic<bool> failed{false};

    Kokkos::parallel_for(
        "sst_fused_color_probe", TeamPolicy(1, team_size), [&](const MemberType& team) {
            // Stage 1: Variable-selective, face-centric, topologically pruned BR2 lift.
            if (any_lift) {
                if (base_lift_bits != 0) {
                    Kokkos::parallel_for(
                        Kokkos::TeamThreadRange(team, n_chg_if), [&](const std::size_t k) {
                            const int f = ccache.changed_ifaces[k];
                            const std::uint8_t fl = ccache.changed_iface_flags[k];
                            const std::uint8_t bits = op.active_lift_bits_for_var(
                                var_mask, (fl & 1u) != 0, (fl & 2u) != 0);
                            try {
                                op.compute_interior_face_lift_jump_into(
                                    probe_state_, *mesh_, f, bits,
                                    probe_jumps + k * static_cast<size_t>(n_fq) * 6);
                            } catch (...) {
                                failed.store(true, std::memory_order_relaxed);
                                error.capture(static_cast<std::size_t>(f));
                            }
                        });
                    team.team_barrier();

                    if (!failed.load(std::memory_order_relaxed)) {
                        Kokkos::parallel_for(
                            Kokkos::TeamThreadRange(team, n_aff), [&](const std::size_t k) {
                                const int e = topo.affected[k];
                                try {
                                    op.gather_and_solve_element_lift_selective(
                                        probe_state_, *mesh_, e, var_mask, if_slot, probe_jumps,
                                        /*use_base_jumps=*/true);
                                } catch (...) {
                                    failed.store(true, std::memory_order_relaxed);
                                    error.capture(static_cast<std::size_t>(e));
                                }
                            });
                    }
                } else {
                    // No interior-face jump depends on var_idx -> refresh lift/snapshot ONLY on
                    // topo.group using base_lift_face_jumps_ (non-group volume uses base_volume_).
                    Kokkos::parallel_for(
                        Kokkos::TeamThreadRange(team, n_grp), [&](const std::size_t g) {
                            const int e = topo.group[g];
                            try {
                                op.gather_and_solve_element_lift_selective(
                                    probe_state_, *mesh_, e, var_mask, nullptr, nullptr,
                                    /*use_base_jumps=*/true);
                            } catch (...) {
                                failed.store(true, std::memory_order_relaxed);
                                error.capture(static_cast<std::size_t>(e));
                            }
                        });
                }
                team.team_barrier();
            }

            if (failed.load(std::memory_order_relaxed)) {
                return;
            }

            // Stage 2: Volume + interior face + boundary face residuals (topologically pruned:
            // laminar volume ALWAYS runs on topo.group only; turbulent volume runs on topo.group
            // only whenever base_lift_bits == 0). All write to disjoint compact slots -> no
            // barrier needed between sub-loops.
            if (turb_vol_group_only) {
                Kokkos::parallel_for(
                    Kokkos::TeamThreadRange(team, n_grp), [&](const std::size_t g) {
                        const int e = topo.group[g];
                        const size_t ue = static_cast<size_t>(e);
                        try {
                            op.volume_residual_pass_into(
                                e, probe_state_[ue], mesh_->get_element_data(e), dg_space,
                                probe_vol_turb_views_[g],
                                SSTCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY,
                                /*record_diagnostics=*/false);
                            if (do_laminar) {
                                op.volume_residual_pass_into(
                                    e, probe_state_[ue], mesh_->get_element_data(e), dg_space,
                                    probe_vol_lam_views_[g],
                                    SSTCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY,
                                    /*record_diagnostics=*/false);
                            }
                        } catch (...) {
                            failed.store(true, std::memory_order_relaxed);
                            error.capture(ue);
                        }
                    });
            } else {
                Kokkos::parallel_for(
                    Kokkos::TeamThreadRange(team, n_aff), [&](const std::size_t k) {
                        const int e = topo.affected[k];
                        const size_t ue = static_cast<size_t>(e);
                        const int gslot = aff_grp[k];
                        try {
                            op.volume_residual_pass_into(
                                e, probe_state_[ue], mesh_->get_element_data(e), dg_space,
                                probe_vol_turb_views_[k],
                                SSTCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY,
                                /*record_diagnostics=*/false);
                            if (do_laminar && gslot >= 0) {
                                op.volume_residual_pass_into(
                                    e, probe_state_[ue], mesh_->get_element_data(e), dg_space,
                                    probe_vol_lam_views_[static_cast<size_t>(gslot)],
                                    SSTCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY,
                                    /*record_diagnostics=*/false);
                            }
                        } catch (...) {
                            failed.store(true, std::memory_order_relaxed);
                            error.capture(ue);
                        }
                    });
            }

            Kokkos::parallel_for(
                Kokkos::TeamThreadRange(team, ccache.changed_ifaces.size()),
                [&](const std::size_t k) {
                    const int f = ccache.changed_ifaces[k];
                    const size_t uf = static_cast<size_t>(f);
                    const auto& face = interior_faces[uf];
                    try {
                        op.interior_face_residual_pass_into(
                            face.elem_L, face.elem_R, probe_state_[face.elem_L],
                            probe_state_[face.elem_R],
                            mesh_->get_element_face_data(face.elem_L, face.face_L),
                            mesh_->get_element_face_data(face.elem_R, face.face_R), dg_space,
                            face.permutation, probe_face_turb_L_views_[k],
                            probe_face_turb_R_views_[k],
                            SSTCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY, face.face_L,
                            face.face_R, /*record_diagnostics=*/false);
                        if (do_laminar) {
                            op.interior_face_residual_pass_into(
                                face.elem_L, face.elem_R, probe_state_[face.elem_L],
                                probe_state_[face.elem_R],
                                mesh_->get_element_face_data(face.elem_L, face.face_L),
                                mesh_->get_element_face_data(face.elem_R, face.face_R), dg_space,
                                face.permutation, probe_face_lam_L_views_[k],
                                probe_face_lam_R_views_[k],
                                SSTCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY, face.face_L,
                                face.face_R, /*record_diagnostics=*/false);
                        }
                    } catch (...) {
                        failed.store(true, std::memory_order_relaxed);
                        error.capture(uf);
                    }
                });

            Kokkos::parallel_for(
                Kokkos::TeamThreadRange(team, ccache.changed_bfaces.size()),
                [&](const std::size_t k) {
                    const int b = ccache.changed_bfaces[k];
                    const size_t ub = static_cast<size_t>(b);
                    const int elem_id = boundary_faces[ub].first;
                    const int face_id = boundary_faces[ub].second;
                    try {
                        op.boundary_face_residual_pass_into(
                            elem_id, face_id, probe_state_[elem_id],
                            mesh_->get_element_face_data(elem_id, face_id),
                            mesh_->get_boundary_condition_euler(elem_id, face_id), dg_space,
                            probe_bface_turb_views_[k],
                            SSTCoupledResidualOperator::AssemblyPass::TURBULENT_ONLY,
                            /*record_diagnostics=*/false);
                        if (do_laminar) {
                            op.boundary_face_residual_pass_into(
                                elem_id, face_id, probe_state_[elem_id],
                                mesh_->get_element_face_data(elem_id, face_id),
                                mesh_->get_boundary_condition_euler(elem_id, face_id), dg_space,
                                probe_bface_lam_views_[k],
                                SSTCoupledResidualOperator::AssemblyPass::LAMINAR_ONLY,
                                /*record_diagnostics=*/false);
                        }
                    } catch (...) {
                        failed.store(true, std::memory_order_relaxed);
                        error.capture(ub);
                    }
                });

            team.team_barrier();
            if (failed.load(std::memory_order_relaxed)) {
                return;
            }

            // Stage 3: Fused gather (exact ascending face order, contiguous raw pointers) + M^{-1}
            // + direct Jacobian column write.
            const double* __restrict__ vt_base = probe_vol_turb_flat_.data();
            const double* __restrict__ ftL_base = probe_face_turb_L_flat_.data();
            const double* __restrict__ ftR_base = probe_face_turb_R_flat_.data();
            const double* __restrict__ bft_base = probe_bface_turb_flat_.data();
            const double* __restrict__ vl_base = probe_vol_lam_flat_.data();
            const double* __restrict__ flL_base = probe_face_lam_L_flat_.data();
            const double* __restrict__ flR_base = probe_face_lam_R_flat_.data();
            const double* __restrict__ bfl_base = probe_bface_lam_flat_.data();

            Kokkos::parallel_for(
                Kokkos::TeamThreadRange(team, topo.affected.size()), [&](const std::size_t k) {
                    const int slot = topo.jacobian_slot[k];
                    if (slot < 0) {
                        return;
                    }
                    const int e = topo.affected[k];
                    const size_t ue = static_cast<size_t>(e);
                    const int gslot = aff_grp[k];
                    const double eps = eps_of_elem[static_cast<size_t>(topo.responsible[k])];
                    const double* __restrict__ f0_e = F0.data() + ue * static_cast<size_t>(n_local);
                    const DView2& minv = mass_inverse_blocks_[ue];
                    double* __restrict__ jac_blk = jacobian.block_data(e, slot);

                    double stack_rt[64 * 6];
                    double stack_rl[64 * 4];
                    std::vector<double> heap_rt;
                    std::vector<double> heap_rl;
                    double* __restrict__ rt = stack_rt;
                    double* __restrict__ rl = stack_rl;
                    if (n_basis > 64) {
                        heap_rt.resize(static_cast<size_t>(n_basis) * 6);
                        heap_rl.resize(static_cast<size_t>(n_basis) * 4);
                        rt = heap_rt.data();
                        rl = heap_rl.data();
                    }

                    // Gather turbulent residual in ascending face order (bitwise identical).
                    const double* __restrict__ vt =
                        turb_vol_group_only
                            ? (gslot >= 0 ? (vt_base + static_cast<size_t>(gslot) * n_local)
                                          : turb_base_vol[ue].data())
                            : (vt_base + k * static_cast<size_t>(n_local));
                    for (int m = 0; m < n_local; ++m) {
                        rt[m] = vt[m];
                    }
                    for (const int f : elem_ifaces[ue]) {
                        const size_t uf = static_cast<size_t>(f);
                        const int s_f = if_slot[uf];
                        if (interior_faces[uf].elem_L == e) {
                            const double* __restrict__ src =
                                s_f >= 0 ? (ftL_base + static_cast<size_t>(s_f) * n_local)
                                         : turb_base_fL[uf].data();
                            for (int m = 0; m < n_local; ++m) {
                                rt[m] += src[m];
                            }
                        }
                        if (interior_faces[uf].elem_R == e) {
                            const double* __restrict__ src =
                                s_f >= 0 ? (ftR_base + static_cast<size_t>(s_f) * n_local)
                                         : turb_base_fR[uf].data();
                            for (int m = 0; m < n_local; ++m) {
                                rt[m] += src[m];
                            }
                        }
                    }
                    for (const int b : elem_bfaces[ue]) {
                        const size_t ub = static_cast<size_t>(b);
                        const int s_b = bf_slot[ub];
                        const double* __restrict__ src =
                            s_b >= 0 ? (bft_base + static_cast<size_t>(s_b) * n_local)
                                     : turb_base_bf[ub].data();
                        for (int m = 0; m < n_local; ++m) {
                            rt[m] += src[m];
                        }
                    }

                    // Gather or load laminar residual (first 4 variables) and add into rt.
                    if (do_laminar) {
                        const double* __restrict__ vl =
                            gslot >= 0 ? (vl_base + static_cast<size_t>(gslot) * n_local)
                                       : lam_base_vol[ue].data();
                        for (int i = 0; i < n_basis; ++i) {
                            rl[i * 4 + 0] = vl[i * 6 + 0];
                            rl[i * 4 + 1] = vl[i * 6 + 1];
                            rl[i * 4 + 2] = vl[i * 6 + 2];
                            rl[i * 4 + 3] = vl[i * 6 + 3];
                        }
                        for (const int f : elem_ifaces[ue]) {
                            const size_t uf = static_cast<size_t>(f);
                            const int s_f = if_slot[uf];
                            if (interior_faces[uf].elem_L == e) {
                                const double* __restrict__ src =
                                    s_f >= 0 ? (flL_base + static_cast<size_t>(s_f) * n_local)
                                             : lam_base_fL[uf].data();
                                for (int i = 0; i < n_basis; ++i) {
                                    rl[i * 4 + 0] += src[i * 6 + 0];
                                    rl[i * 4 + 1] += src[i * 6 + 1];
                                    rl[i * 4 + 2] += src[i * 6 + 2];
                                    rl[i * 4 + 3] += src[i * 6 + 3];
                                }
                            }
                            if (interior_faces[uf].elem_R == e) {
                                const double* __restrict__ src =
                                    s_f >= 0 ? (flR_base + static_cast<size_t>(s_f) * n_local)
                                             : lam_base_fR[uf].data();
                                for (int i = 0; i < n_basis; ++i) {
                                    rl[i * 4 + 0] += src[i * 6 + 0];
                                    rl[i * 4 + 1] += src[i * 6 + 1];
                                    rl[i * 4 + 2] += src[i * 6 + 2];
                                    rl[i * 4 + 3] += src[i * 6 + 3];
                                }
                            }
                        }
                        for (const int b : elem_bfaces[ue]) {
                            const size_t ub = static_cast<size_t>(b);
                            const int s_b = bf_slot[ub];
                            const double* __restrict__ src =
                                s_b >= 0 ? (bfl_base + static_cast<size_t>(s_b) * n_local)
                                         : lam_base_bf[ub].data();
                            for (int i = 0; i < n_basis; ++i) {
                                rl[i * 4 + 0] += src[i * 6 + 0];
                                rl[i * 4 + 1] += src[i * 6 + 1];
                                rl[i * 4 + 2] += src[i * 6 + 2];
                                rl[i * 4 + 3] += src[i * 6 + 3];
                            }
                        }
                        for (int i = 0; i < n_basis; ++i) {
                            rt[i * 6 + 0] += rl[i * 4 + 0];
                            rt[i * 6 + 1] += rl[i * 4 + 1];
                            rt[i * 6 + 2] += rl[i * 4 + 2];
                            rt[i * 6 + 3] += rl[i * 4 + 3];
                        }
                    } else {
                        const double* __restrict__ base_rl = base_laminar_residual_[ue].data();
                        for (int i = 0; i < n_basis; ++i) {
                            rt[i * 6 + 0] += base_rl[i * 6 + 0];
                            rt[i * 6 + 1] += base_rl[i * 6 + 1];
                            rt[i * 6 + 2] += base_rl[i * 6 + 2];
                            rt[i * 6 + 3] += base_rl[i * 6 + 3];
                        }
                    }

                    // M^{-1} * total -> write Jacobian column directly.
                    const double* __restrict__ minv_ptr = minv.data();
                    for (int i = 0; i < n_basis; ++i) {
                        const double* __restrict__ mi = minv_ptr + static_cast<size_t>(i) * n_basis;
                        double acc0 = 0.0, acc1 = 0.0, acc2 = 0.0;
                        double acc3 = 0.0, acc4 = 0.0, acc5 = 0.0;
                        for (int j = 0; j < n_basis; ++j) {
                            const double mij = mi[j];
                            const double* __restrict__ rj = rt + j * 6;
                            acc0 += mij * rj[0];
                            acc1 += mij * rj[1];
                            acc2 += mij * rj[2];
                            acc3 += mij * rj[3];
                            acc4 += mij * rj[4];
                            acc5 += mij * rj[5];
                        }
                        const int r0 = i * 6;
                        jac_blk[static_cast<size_t>(r0 + 0) * n_local + local_col] =
                            (acc0 - f0_e[r0 + 0]) / eps;
                        jac_blk[static_cast<size_t>(r0 + 1) * n_local + local_col] =
                            (acc1 - f0_e[r0 + 1]) / eps;
                        jac_blk[static_cast<size_t>(r0 + 2) * n_local + local_col] =
                            (acc2 - f0_e[r0 + 2]) / eps;
                        jac_blk[static_cast<size_t>(r0 + 3) * n_local + local_col] =
                            (acc3 - f0_e[r0 + 3]) / eps;
                        jac_blk[static_cast<size_t>(r0 + 4) * n_local + local_col] =
                            (acc4 - f0_e[r0 + 4]) / eps;
                        jac_blk[static_cast<size_t>(r0 + 5) * n_local + local_col] =
                            (acc5 - f0_e[r0 + 5]) / eps;
                    }
                });
        });
    error.rethrow();

    turb_assembler_.record_localized_evaluation();
    if (do_laminar) {
        assembler_.record_localized_evaluation();
    }
    return true;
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
    problem.color_probe_jacobian =
        [this](const ColorProbeTopology& topo, int basis_idx, int var_idx, const State& u_state,
               bool verify_base, const std::vector<double>& eps_of_elem,
               const std::vector<double>& F0, ElementBlockJacobian& jacobian) {
            return probe_color_jacobian(topo, basis_idx, var_idx, u_state, verify_base, eps_of_elem,
                                        F0, jacobian);
        };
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
