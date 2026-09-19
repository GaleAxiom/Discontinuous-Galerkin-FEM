/**
 * @file sst_state_layout.hpp
 * @brief Explicit six-variable conservative state contract for SST coupling.
 */

#pragma once

#include "dgfem/kokkos_math.hpp"

namespace dgfem {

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
        N_VARIABLES = 6,
    };

    [[nodiscard]] static SSTConservativeState unpack(const DynVec& conserved);
    [[nodiscard]] static DynVec pack(const SSTConservativeState& conserved);

    [[nodiscard]] static double turbulent_kinetic_energy(const SSTConservativeState& state);
    [[nodiscard]] static double specific_dissipation_rate(const SSTConservativeState& state);
    [[nodiscard]] static double pressure(const SSTConservativeState& state, double gamma = 1.4);

    [[nodiscard]] static bool is_admissible(const SSTConservativeState& state, double gamma = 1.4,
                                            double positive_floor = 1.0e-14) noexcept;
    static void validate(const SSTConservativeState& state, double gamma = 1.4,
                         double positive_floor = 1.0e-14);

    [[nodiscard]] static SSTConservativeState from_mean_state(const Vec4& mean_conserved,
                                                              double turbulent_kinetic_energy,
                                                              double specific_dissipation_rate);
};

}  // namespace dgfem
