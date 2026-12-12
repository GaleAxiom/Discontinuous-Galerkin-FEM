/**
 * @file sst_admissibility.cpp
 * @brief Quadrature-point (volume and face-trace) admissibility checks for the six-variable SST
 * state.
 */

#include "dgfem/turbulence/sst_admissibility.hpp"

#include "dgfem/core/space.hpp"

#include <cmath>

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

namespace dgfem {
namespace {

struct PointMetrics {
    bool admissible = false;
    SSTAdmissibilityFailure failure = SSTAdmissibilityFailure::NONE;
    double density = std::numeric_limits<double>::quiet_NaN();
    double pressure = std::numeric_limits<double>::quiet_NaN();
    double turbulent_kinetic_energy = std::numeric_limits<double>::quiet_NaN();
    double specific_dissipation_rate = std::numeric_limits<double>::quiet_NaN();
    double log_omega = std::numeric_limits<double>::quiet_NaN();
};

void validate_options(const SSTAdmissibilityOptions& options) {
    if (!is_finite_strict(options.gamma) || options.gamma <= 1.0) {
        throw std::invalid_argument("SST gamma must be finite and greater than one");
    }
    for (const double floor :
         {options.density_floor, options.pressure_floor, options.turbulent_kinetic_energy_floor,
          options.specific_dissipation_rate_floor}) {
        if (!is_finite_strict(floor) || floor <= 0.0) {
            throw std::invalid_argument("SST admissibility floors must be finite and positive");
        }
    }
    if (!is_finite_strict(options.omega_ref) || options.omega_ref <= 0.0) {
        throw std::invalid_argument("SST admissibility omega_ref must be finite and positive");
    }
    if (std::isnan(options.log_omega_step_limit) || options.log_omega_step_limit <= 0.0) {
        throw std::invalid_argument(
            "SST log-omega step limit must be positive or positive infinity");
    }
    if (!is_finite_strict(options.fraction_to_boundary) || options.fraction_to_boundary < 0.0 ||
        options.fraction_to_boundary >= 1.0) {
        throw std::invalid_argument(
            "SST fraction_to_boundary must be finite and in the interval [0, 1)");
    }
}

void validate_dimensions(const std::vector<DView2>& coefficients,
                         const std::shared_ptr<DGSpace>& dg_space, const char* name) {
    if (!dg_space || !dg_space->get_basis()) {
        throw std::invalid_argument(std::string("SST ") + name + " requires a DG space");
    }
    if (coefficients.empty()) {
        throw std::invalid_argument(std::string("SST ") + name + " must contain elements");
    }

    const int n_basis = dg_space->get_basis()->get_n_basis();
    if (n_basis <= 0) {
        throw std::invalid_argument("SST DG space must contain at least one basis function");
    }
    const DView2& phi = dg_space->get_volume_basis_values();
    if (static_cast<int>(phi.extent(0)) <= 0 || static_cast<int>(phi.extent(1)) != n_basis) {
        throw std::invalid_argument("SST DG space has an invalid volume basis table");
    }

    for (const DView2& phi_face : dg_space->get_face_basis_values()) {
        if (static_cast<int>(phi_face.extent(1)) != n_basis) {
            throw std::invalid_argument("SST DG space has an invalid face basis table");
        }
    }

    for (size_t element = 0; element < coefficients.size(); ++element) {
        const DView2& element_coefficients = coefficients[element];
        if (static_cast<int>(element_coefficients.extent(0)) != n_basis ||
            static_cast<int>(element_coefficients.extent(1)) != SSTStateLayout::N_VARIABLES) {
            throw std::invalid_argument(std::string("SST ") + name +
                                        " element has shape (n_basis, 6) mismatch at element " +
                                        std::to_string(element));
        }
    }
}

DynVec reconstruct(const DView2& coefficients, const DView2* delta, double alpha, const DView2& phi,
                   int quadrature_point) {
    const int n_basis = static_cast<int>(coefficients.extent(0));
    DynVec conserved(SSTStateLayout::N_VARIABLES);
    for (int variable = 0; variable < SSTStateLayout::N_VARIABLES; ++variable) {
        double value = 0.0;
        for (int basis = 0; basis < n_basis; ++basis) {
            const double coefficient = coefficients(basis, variable) +
                                       (delta == nullptr ? 0.0 : alpha * (*delta)(basis, variable));
            value += phi(quadrature_point, basis) * coefficient;
        }
        conserved[variable] = value;
    }
    return conserved;
}

PointMetrics evaluate_point(const SSTConservativeState& state,
                            const SSTAdmissibilityOptions& options) {
    PointMetrics metrics;
    metrics.density = state.density;

    for (const double value :
         {state.density, state.momentum_x, state.momentum_y, state.mean_total_energy,
          state.density_turbulent_kinetic_energy, state.density_specific_dissipation_rate}) {
        if (!is_finite_strict(value)) {
            metrics.failure = SSTAdmissibilityFailure::NONFINITE_STATE;
            return metrics;
        }
    }

    if (state.density <= options.density_floor) {
        metrics.failure = SSTAdmissibilityFailure::DENSITY;
        return metrics;
    }

    metrics.pressure = SSTStateLayout::pressure(state, options.gamma);
    metrics.turbulent_kinetic_energy = SSTStateLayout::turbulent_kinetic_energy(state);
    const bool log_path = options.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA;
    if (log_path) {
        metrics.log_omega = SSTStateLayout::log_specific_dissipation_rate(state);
        metrics.specific_dissipation_rate = options.omega_ref * std::exp(metrics.log_omega);
    } else {
        metrics.specific_dissipation_rate = SSTStateLayout::specific_dissipation_rate(state);
        metrics.log_omega = metrics.specific_dissipation_rate > 0.0
                                ? std::log(metrics.specific_dissipation_rate / options.omega_ref)
                                : std::numeric_limits<double>::quiet_NaN();
    }

    if (!is_finite_strict(metrics.pressure)) {
        metrics.failure = SSTAdmissibilityFailure::PRESSURE;
        return metrics;
    }
    if (!is_finite_strict(metrics.turbulent_kinetic_energy)) {
        metrics.failure = SSTAdmissibilityFailure::TURBULENT_KINETIC_ENERGY;
        return metrics;
    }
    if (log_path) {
        if (!is_finite_strict(metrics.log_omega) ||
            metrics.log_omega > SSTStateLayout::log_omega_max(options.omega_ref)) {
            metrics.failure = SSTAdmissibilityFailure::LOG_OMEGA;
            return metrics;
        }
    } else if (!is_finite_strict(metrics.specific_dissipation_rate)) {
        metrics.failure = SSTAdmissibilityFailure::SPECIFIC_DISSIPATION_RATE;
        return metrics;
    }
    if (metrics.pressure <= options.pressure_floor) {
        metrics.failure = SSTAdmissibilityFailure::PRESSURE;
        return metrics;
    }
    // D7 (Bassi, spec L7): k only has to be finite (checked above); its sign is handled inside
    // the closure by k_bar = max(k, 0), so there is no k floor. On the log path omega > 0 holds
    // by construction and there is no omega floor either.
    if (!log_path && metrics.specific_dissipation_rate <= options.specific_dissipation_rate_floor) {
        metrics.failure = SSTAdmissibilityFailure::SPECIFIC_DISSIPATION_RATE;
        return metrics;
    }

    // Keep the canonical state-layout contract in the check as well as the primitive floors
    // above. The smaller floor is used here because the separate density/pressure floors have
    // already been enforced explicitly.
    const double layout_floor = std::min(options.density_floor, options.pressure_floor);
    if (!SSTStateLayout::is_admissible(state, options.omega_variable, options.omega_ref,
                                       options.gamma, layout_floor)) {
        metrics.failure = SSTAdmissibilityFailure::STATE_LAYOUT;
        return metrics;
    }

    metrics.admissible = true;
    return metrics;
}

void update_minimum(double value, double& minimum) {
    if (is_finite_strict(value)) {
        minimum = std::min(minimum, value);
    }
}

void update_report(SSTAdmissibilityReport& report, const PointMetrics& metrics, int element,
                   int face, int quadrature_point) {
    update_minimum(metrics.density, report.min_density);
    update_minimum(metrics.pressure, report.min_pressure);
    update_minimum(metrics.turbulent_kinetic_energy, report.min_turbulent_kinetic_energy);
    update_minimum(metrics.specific_dissipation_rate, report.min_specific_dissipation_rate);
    update_minimum(metrics.log_omega, report.min_log_omega);

    if (!metrics.admissible) {
        report.admissible = false;
        if (report.first_invalid_element < 0) {
            report.first_invalid_element = element;
            report.first_invalid_face = face;
            report.first_invalid_quadrature_point = quadrature_point;
            report.first_failure = metrics.failure;
        }
    }
}

/**
 * Every point at which the coupled residual reconstructs the state: the volume quadrature points
 * (face = -1) and the quadrature traces of every local reference face (face = 0..n_faces-1).
 * The residual evaluates k and omega at face traces and rejects non-positive values there, so an
 * admissibility check restricted to volume points can accept a state the residual then throws on.
 */
struct TraceTable {
    int face;
    const DView2* phi;
};

std::vector<TraceTable> trace_tables(const std::shared_ptr<DGSpace>& dg_space) {
    std::vector<TraceTable> tables;
    tables.push_back({-1, &dg_space->get_volume_basis_values()});
    const auto& face_tables = dg_space->get_face_basis_values();
    for (size_t face = 0; face < face_tables.size(); ++face) {
        tables.push_back({static_cast<int>(face), &face_tables[face]});
    }
    return tables;
}

bool trial_is_feasible(const std::vector<DView2>& state, const std::vector<DView2>& delta,
                       std::shared_ptr<DGSpace> dg_space, const SSTAdmissibilityOptions& options,
                       double alpha) {
    const std::vector<TraceTable> tables = trace_tables(dg_space);
    for (size_t element = 0; element < state.size(); ++element) {
        for (const TraceTable& table : tables) {
            const DView2& phi = *table.phi;
            for (int quadrature_point = 0; quadrature_point < static_cast<int>(phi.extent(0));
                 ++quadrature_point) {
                const SSTConservativeState base = SSTStateLayout::unpack(
                    reconstruct(state[element], nullptr, 0.0, phi, quadrature_point));
                const SSTConservativeState candidate = SSTStateLayout::unpack(
                    reconstruct(state[element], &delta[element], alpha, phi, quadrature_point));
                const PointMetrics base_metrics = evaluate_point(base, options);
                const PointMetrics candidate_metrics = evaluate_point(candidate, options);
                if (!base_metrics.admissible || !candidate_metrics.admissible) {
                    return false;
                }

                const double fraction = options.fraction_to_boundary;
                // No fraction-to-boundary on k (D7): k may change sign; none on omega on the log
                // path (spec L7; the |d log_omega| trust region is W5, decision O5).
                const bool omega_margin = options.omega_variable == SSTOmegaVariable::RHO_OMEGA &&
                                          candidate_metrics.specific_dissipation_rate <
                                              fraction * base_metrics.specific_dissipation_rate;
                const bool log_omega_trust_region =
                    options.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA &&
                    std::isfinite(options.log_omega_step_limit) &&
                    std::abs(candidate_metrics.log_omega - base_metrics.log_omega) >
                        options.log_omega_step_limit;
                if (candidate_metrics.density < fraction * base_metrics.density ||
                    candidate_metrics.pressure < fraction * base_metrics.pressure || omega_margin ||
                    log_omega_trust_region) {
                    return false;
                }
            }
        }
    }
    return true;
}

}  // namespace

SSTAdmissibilityReport SSTAdmissibility::inspect(const std::vector<DView2>& coefficients,
                                                 std::shared_ptr<DGSpace> dg_space,
                                                 const SSTAdmissibilityOptions& options) {
    validate_options(options);
    validate_dimensions(coefficients, dg_space, "coefficient state");

    SSTAdmissibilityReport report;
    report.admissible = true;
    const std::vector<TraceTable> tables = trace_tables(dg_space);
    for (size_t element = 0; element < coefficients.size(); ++element) {
        for (const TraceTable& table : tables) {
            const DView2& phi = *table.phi;
            for (int quadrature_point = 0; quadrature_point < static_cast<int>(phi.extent(0));
                 ++quadrature_point) {
                const DynVec conserved =
                    reconstruct(coefficients[element], nullptr, 0.0, phi, quadrature_point);
                const PointMetrics metrics =
                    evaluate_point(SSTStateLayout::unpack(conserved), options);
                update_report(report, metrics, static_cast<int>(element), table.face,
                              quadrature_point);
            }
        }
    }
    return report;
}

double SSTAdmissibility::max_admissible_step(const std::vector<DView2>& state,
                                             const std::vector<DView2>& delta,
                                             std::shared_ptr<DGSpace> dg_space,
                                             const SSTAdmissibilityOptions& options) {
    validate_options(options);
    validate_dimensions(state, dg_space, "state");
    validate_dimensions(delta, dg_space, "delta");
    if (state.size() != delta.size()) {
        throw std::invalid_argument("SST state and delta must contain the same number of elements");
    }

    const SSTAdmissibilityReport base_report = inspect(state, dg_space, options);
    if (!base_report.admissible) {
        throw std::invalid_argument("SST max_admissible_step requires an admissible base state");
    }

    if (trial_is_feasible(state, delta, dg_space, options, 1.0)) {
        return 1.0;
    }

    double lower = 0.0;
    double upper = 1.0;
    constexpr int kMaxBisections = 60;
    for (int iteration = 0; iteration < kMaxBisections; ++iteration) {
        const double midpoint = 0.5 * (lower + upper);
        if (trial_is_feasible(state, delta, dg_space, options, midpoint)) {
            lower = midpoint;
        } else {
            upper = midpoint;
        }
    }
    return lower;
}

double SSTAdmissibility::max_admissible_step_element(const DView2& state_e, const DView2& delta_e,
                                                     const DGSpace& dg_space,
                                                     const SSTAdmissibilityOptions& options) {
    validate_options(options);
    if (!dg_space.get_basis()) {
        throw std::invalid_argument("SST max_admissible_step_element requires a DG space");
    }
    const int n_basis = dg_space.get_basis()->get_n_basis();
    if (static_cast<int>(state_e.extent(0)) != n_basis ||
        static_cast<int>(state_e.extent(1)) != SSTStateLayout::N_VARIABLES ||
        static_cast<int>(delta_e.extent(0)) != n_basis ||
        static_cast<int>(delta_e.extent(1)) != SSTStateLayout::N_VARIABLES) {
        throw std::invalid_argument(
            "SST max_admissible_step_element requires (n_basis, 6) state and delta views");
    }

    const DView2& vol_phi = dg_space.get_volume_basis_values();
    const auto& face_phis = dg_space.get_face_basis_values();
    const double fraction = options.fraction_to_boundary;
    const bool log_path = options.omega_variable == SSTOmegaVariable::RHO_LOG_OMEGA;
    const bool check_step_limit = log_path && is_finite_strict(options.log_omega_step_limit);

    // Check one (base, candidate) quadrature point pair.
    auto check_table = [&](const DView2& phi, double alpha, bool check_base,
                           bool& base_ok) -> bool {
        const int n_q = static_cast<int>(phi.extent(0));
        for (int q = 0; q < n_q; ++q) {
            DynVec u_q(SSTStateLayout::N_VARIABLES);
            DynVec c_q(SSTStateLayout::N_VARIABLES);
            for (int v = 0; v < SSTStateLayout::N_VARIABLES; ++v) {
                double ub = 0.0;
                double uc = 0.0;
                for (int b = 0; b < n_basis; ++b) {
                    const double p = phi(q, b);
                    const double s = state_e(b, v);
                    ub += p * s;
                    uc += p * (s + alpha * delta_e(b, v));
                }
                u_q[v] = ub;
                c_q[v] = uc;
            }
            const PointMetrics bm = evaluate_point(SSTStateLayout::unpack(u_q), options);
            if (!bm.admissible) {
                base_ok = false;
                return false;
            }
            const PointMetrics cm = evaluate_point(SSTStateLayout::unpack(c_q), options);
            if (!cm.admissible) {
                if (check_base) {
                    // Finish validating base on remaining points only if caller needs base check.
                    return false;
                }
                return false;
            }
            const bool omega_margin =
                !log_path && cm.specific_dissipation_rate < fraction * bm.specific_dissipation_rate;
            const bool log_omega_trust_region =
                check_step_limit &&
                std::abs(cm.log_omega - bm.log_omega) > options.log_omega_step_limit;
            if (cm.density < fraction * bm.density || cm.pressure < fraction * bm.pressure ||
                omega_margin || log_omega_trust_region) {
                return false;
            }
        }
        return true;
    };

    // Fast path: check base admissibility and alpha = 1.0 in one single pass (99.9%+ of probes).
    bool base_ok = true;
    bool alpha1_ok = check_table(vol_phi, 1.0, true, base_ok);
    for (size_t f = 0; alpha1_ok && f < face_phis.size(); ++f) {
        alpha1_ok = check_table(face_phis[f], 1.0, true, base_ok);
    }
    if (!base_ok) {
        throw std::invalid_argument("SST max_admissible_step requires an admissible base state");
    }
    if (alpha1_ok) {
        return 1.0;
    }

    // Verify remaining base points before bisecting (matches max_admissible_step contract).
    auto verify_base_table = [&](const DView2& phi) {
        const int n_q = static_cast<int>(phi.extent(0));
        for (int q = 0; q < n_q; ++q) {
            const PointMetrics bm = evaluate_point(
                SSTStateLayout::unpack(reconstruct(state_e, nullptr, 0.0, phi, q)), options);
            if (!bm.admissible) {
                throw std::invalid_argument(
                    "SST max_admissible_step requires an admissible base state");
            }
        }
    };
    verify_base_table(vol_phi);
    for (const DView2& fphi : face_phis) {
        verify_base_table(fphi);
    }

    double lower = 0.0;
    double upper = 1.0;
    constexpr int kMaxBisections = 60;
    for (int iteration = 0; iteration < kMaxBisections; ++iteration) {
        const double midpoint = 0.5 * (lower + upper);
        bool ok = check_table(vol_phi, midpoint, false, base_ok);
        for (size_t f = 0; ok && f < face_phis.size(); ++f) {
            ok = check_table(face_phis[f], midpoint, false, base_ok);
        }
        if (ok) {
            lower = midpoint;
        } else {
            upper = midpoint;
        }
    }
    return lower;
}

}  // namespace dgfem
