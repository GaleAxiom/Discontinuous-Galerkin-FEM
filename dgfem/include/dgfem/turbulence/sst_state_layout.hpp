/**
 * @file sst_state_layout.hpp
 * @brief Explicit six-variable conservative state contract for SST coupling.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

namespace dgfem {

/**
 * Meaning of column 5 of the coupled SST state (W4, spec L1/L10): rho*omega, or
 * rho*log_omega with log_omega = ln(omega/omega_ref) (decision D4, Bassi et al.).
 */
enum class SSTOmegaVariable { RHO_OMEGA, RHO_LOG_OMEGA };

/**
 * Default column-5 variable of the coupled SST path (SSTCoupledResidualOperator,
 * SSTAdmissibilityOptions and the verification cases): the log path since W4 (T2/T3 passed,
 * spec L10). The rho*omega path is kept for comparison until the user approves its removal.
 */
inline constexpr SSTOmegaVariable kDefaultSSTOmegaVariable = SSTOmegaVariable::RHO_LOG_OMEGA;

/** Name reported in outputs: "rho*omega" or "rho*ln(omega/omega_ref)". */
[[nodiscard]] constexpr const char* sst_omega_variable_name(SSTOmegaVariable variable) noexcept {
    return variable == SSTOmegaVariable::RHO_LOG_OMEGA ? "rho*ln(omega/omega_ref)" : "rho*omega";
}

/**
 * Meaning of column 4 of the coupled SST state (W21, spec "Log-k formulation"): rho*k (default),
 * or rho*ln(k/k_ref) so that k = k_ref e^{k~} > 0 always (D7 clip inactive).
 */
enum class SSTKVariable { RHO_K, RHO_LOG_K };

/**
 * Wall treatment of k~ on the RHO_LOG_K path (sst.log_k_wall, W21) at NO_SLIP_WALL faces:
 *  - SMALL_VALUE: weak SIPG Dirichlet k~_w = ln(k_wall/k_ref);
 *  - ASYMPTOTIC: weak SIPG Dirichlet k~_w = ln(A dd1^2/k_ref), A = k_mean/(h_perp/2)^2 from the
 *    element mean of k (near-wall k ~ A y^2), dd1 the D6 omega wall offset;
 *  - FLUX: natural condition, zero diffusive k~ flux (no SIPG term).
 */
enum class SSTLogKWall { SMALL_VALUE, ASYMPTOTIC, FLUX };

struct SSTConservativeState {
    double density = 0.0;
    double momentum_x = 0.0;
    double momentum_y = 0.0;
    double mean_total_energy = 0.0;
    double density_turbulent_kinetic_energy = 0.0;
    double density_specific_dissipation_rate = 0.0;
};

/**
 * @brief Semantic indices and conversions for U6=(rho,rho*u,rho*v,rho*E,rho*k,rho*omega).
 *
 * The mean-flow energy deliberately excludes rho*k. This is an explicit contract for future
 * coupling; it prevents the turbulence variables from being passed through the existing
 * four-variable primitive conversion by undocumented vector indices.
 */
class SSTStateLayout {
public:
    enum Index : int {
        DENSITY = 0,
        MOMENTUM_X = 1,
        MOMENTUM_Y = 2,
        MEAN_TOTAL_ENERGY = 3,
        DENSITY_K = 4,
        DENSITY_OMEGA = 5,
        /// Same column as DENSITY_OMEGA; its meaning is set by SSTOmegaVariable.
        DENSITY_LOG_OMEGA = 5,
        N_VARIABLES = 6,
    };

    [[nodiscard]] static SSTConservativeState unpack(const DynVec& conserved);
    [[nodiscard]] static DynVec pack(const SSTConservativeState& conserved);

    [[nodiscard]] static double turbulent_kinetic_energy(const SSTConservativeState& state);
    /** Column 5 divided by rho: omega on the rho*omega path. */
    [[nodiscard]] static double specific_dissipation_rate(const SSTConservativeState& state);
    /** Column 5 divided by rho: log_omega on the rho*log_omega path. */
    [[nodiscard]] static double log_specific_dissipation_rate(const SSTConservativeState& state);
    /** Physical omega for either variable (omega_ref e^{log_omega} on the log path). */
    [[nodiscard]] static double specific_dissipation_rate(const SSTConservativeState& state,
                                                          SSTOmegaVariable variable,
                                                          double omega_ref);
    [[nodiscard]] static double pressure(const SSTConservativeState& state, double gamma = 1.4);

    /** Largest admissible log_omega, ln(DBL_MAX/omega_ref) - 10 (spec L7): e^{log_omega} and
     *  beta rho omega_r cannot overflow. */
    [[nodiscard]] static double log_omega_max(double omega_ref) noexcept;

    /** rho*omega path: finite state, rho > floor, p > floor, rho*omega > 0 (rho k only finite,
     *  D7). */
    [[nodiscard]] static bool is_admissible(const SSTConservativeState& state, double gamma = 1.4,
                                            double positive_floor = 1.0e-14) noexcept;
    static void validate(const SSTConservativeState& state, double gamma = 1.4,
                         double positive_floor = 1.0e-14);
    /** Spec L7 for either variable: on the log path log_omega only has to be finite and at most
     *  log_omega_max(omega_ref). */
    [[nodiscard]] static bool is_admissible(const SSTConservativeState& state,
                                            SSTOmegaVariable variable, double omega_ref,
                                            double gamma = 1.4,
                                            double positive_floor = 1.0e-14) noexcept;
    static void validate(const SSTConservativeState& state, SSTOmegaVariable variable,
                         double omega_ref, double gamma = 1.4, double positive_floor = 1.0e-14);

    [[nodiscard]] static SSTConservativeState from_mean_state(const Vec4& mean_conserved,
                                                              double turbulent_kinetic_energy,
                                                              double specific_dissipation_rate);
    /** Stores rho ln(omega/omega_ref) in column 5 on the log path. */
    [[nodiscard]] static SSTConservativeState
    from_mean_state(const Vec4& mean_conserved, double turbulent_kinetic_energy,
                    double specific_dissipation_rate, SSTOmegaVariable variable, double omega_ref);
};

}  // namespace dgfem
