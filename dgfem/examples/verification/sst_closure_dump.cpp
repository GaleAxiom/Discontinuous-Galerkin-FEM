/**
 * @file sst_closure_dump.cpp
 * @brief Pointwise dump of the C++ SST closure (SSTFrozenMeanModel) on a set of 1D shear-flow
 * states, for the cross-check against the Python 1D channel reference (tools/sst_channel_1d.py).
 *
 * Usage:
 *   sst_closure_dump <out.csv>
 *
 * A 1D state is (rho, k, omega, mu, d, du/dy, dk/dy, domega/dy) with v = 0 and x-independent
 * fields, so div(u) = 0, vorticity = |du/dy| and sqrt(S_ij S_ij) = |du/dy|/sqrt(2). The states
 * are a fixed, deterministic set: hand-picked points that force each branch of the closure
 * (viscous sublayer F1 = F2 = 1, F1 -> 0, transitional F1 at arg1 = 0.5..1.2, mu_t limiter
 * inactive/at/just over/far over the switch, the k-production limiter with and without the
 * mu_t limiter, k < 0 and k = 0 (D7 Bassi clip), CD_kw floor and dk/dy = 0, du/dy = 0) plus
 * log-uniform pseudo-random states (splitmix64, platform independent). Every input is written
 * with 17 significant digits, so a reader re-evaluates exactly the same doubles.
 *
 * Columns (per row): id, case, the 8 inputs, then the SST-Vm (VORTICITY form) evaluation:
 * k_bar, F1, F2, sigma_k, sigma_w, beta, gamma, mu_t, P_raw, P_k (limited), D_k, P_w, D_w,
 * CD_w (the cross-diffusion source), CD_kw (as used in F1), limiter_active (Omega F2 > a1 omega,
 * recomputed here from F2), production_limited, k_clipped; then the SST (STRESS form)
 * P_raw_stress, P_k_stress, P_w_stress (identical to the SST-Vm ones up to rounding in 1D).
 *
 * The committed snapshot tools/tests/data/sst_closure_1d_cpp.csv is written by this driver;
 * dgfem_tests (SSTClosureSnapshotTest) fails when the C++ closure no longer reproduces it, and
 * tools/tests/test_sst_channel_1d.py compares the Python closure against it.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>

#include <exception>
#include <iostream>
#include <string>
#include <vector>

using namespace dgfem;

namespace {

struct State1D {
    std::string label;
    double rho = 1.0;
    double k = 0.0;
    double omega = 1.0;
    double mu = 1.0e-3;
    double d = 0.1;
    double dudy = 0.0;
    double dkdy = 0.0;
    double dwdy = 0.0;
};

/** splitmix64: exact integer arithmetic, identical on every platform. */
struct SplitMix64 {
    std::uint64_t s;
    std::uint64_t next() {
        std::uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    /** Uniform in [0, 1) with 53 random bits. */
    double uniform() { return static_cast<double>(next() >> 11) * 0x1.0p-53; }
    double log_uniform(double lo_exp, double hi_exp) {
        return std::pow(10.0, lo_exp + (hi_exp - lo_exp) * uniform());
    }
    double sign() { return uniform() < 0.5 ? -1.0 : 1.0; }
};

constexpr double kBetaStar = 0.09;
constexpr double kBeta1 = 0.075;
constexpr double kA1 = 0.31;

SSTFrozenMeanState to_state(const State1D& s, bool stress_form) {
    SSTFrozenMeanState st;
    st.density = s.rho;
    st.turbulent_kinetic_energy = s.k;
    st.specific_dissipation_rate = s.omega;
    st.molecular_viscosity = s.mu;
    st.wall_distance = s.d;
    st.vorticity = std::abs(s.dudy);
    st.strain_rate = stress_form ? std::abs(s.dudy) / std::sqrt(2.0) : 0.0;
    st.velocity_divergence = 0.0;
    st.grad_turbulent_kinetic_energy = Vec2{0.0, s.dkdy};
    st.grad_specific_dissipation_rate = Vec2{0.0, s.dwdy};
    return st;
}

std::vector<State1D> make_states() {
    std::vector<State1D> out;
    for (const double rho : {1.0, 0.7}) {
        const double mu = 1.0 / 550.0;
        const double nu = mu / rho;
        // viscous sublayer: omega = 6 nu/(beta1 d^2), small k -> F1 = F2 = 1
        for (const double d : {1.0e-5, 1.0e-4, 1.0e-3}) {
            const double w = 6.0 * nu / (kBeta1 * d * d);
            out.push_back({"sublayer", rho, 1.0e-3 * (d * 550.0) * (d * 550.0), w, mu, d,
                           rho * 0.5 / nu, 2.0e-3 * 550.0 * 550.0 * d, -2.0 * w / d});
        }
        // log layer: k = 1/sqrt(beta*), omega = 1/(sqrt(beta*) kappa d), du/dy = 1/(kappa d)
        for (const double d : {0.02, 0.1}) {
            out.push_back({"log_layer", rho, 1.0 / 0.3, 1.0 / (0.3 * 0.41 * d), mu, d,
                           1.0 / (0.41 * d), -0.5, -1.0 / (0.3 * 0.41 * d * d)});
        }
        // F1 -> 0: far from the wall, strong positive grad k . grad omega
        out.push_back({"F1_zero", rho, 0.3, 5.0, 1.0e-5, 0.8, 0.5, 0.5, 2.0});
        out.push_back({"F1_zero", rho, 0.05, 2.0, 1.0e-5, 0.9, 0.1, 0.2, 3.0});
        // transitional F1: arg1 = sqrt(k)/(beta* omega d) set to a, viscous term negligible,
        // CD_kw floored (grad k . grad omega < 0) so the third argument is huge
        for (const double a : {0.5, 0.8, 1.0, 1.2}) {
            const double k = 0.01;
            const double d = 0.3;
            const double w = std::sqrt(k) / (kBetaStar * d * a);
            out.push_back({"F1_transitional", rho, k, w, 1.0e-6, d, 2.0, 0.1, -0.3});
        }
        // transitional F1 limited by the CD_kw argument (positive cross product)
        out.push_back({"F1_cd_branch", rho, 0.01, 1.0, 1.0e-6, 0.3, 2.0, 0.08, 0.5});
        // mu_t limiter: |du/dy| F2 = c a1 omega (F2 = 1 near the wall)
        for (const double c : {0.5, 0.99, 1.01, 2.0, 10.0, 30.0, 100.0}) {
            const double d = 0.01;
            const double k = 0.5;
            const double w = 50.0;
            out.push_back({"mut_limiter", rho, k, w, mu, d, -c * kA1 * w, 1.0, -10.0});
        }
        // k-production limiter without the mu_t limiter (F2 small, outer region)
        out.push_back({"prod_limiter_outer", rho, 1.0e-2, 1.0, 1.0e-6, 0.9, 1.5, 0.01, 0.02});
        // D7: k <= 0
        for (const double k : {-1.0e-3, -1.0e-12, 0.0}) {
            out.push_back({"k_clip", rho, k, 100.0, mu, 0.01, 30.0, 0.2, -50.0});
        }
        out.push_back({"k_tiny", rho, 1.0e-300, 100.0, mu, 0.01, 30.0, 0.2, -50.0});
        // CD_kw floor and zero cross product, zero shear
        out.push_back({"cd_zero", rho, 0.02, 30.0, mu, 0.05, 20.0, 0.0, -100.0});
        out.push_back({"cd_floor", rho, 0.02, 30.0, mu, 0.05, 20.0, 0.3, -100.0});
        out.push_back({"no_shear", rho, 0.02, 30.0, mu, 0.05, 0.0, 0.3, 100.0});
    }
    SplitMix64 rng{0x5357u};
    for (int i = 0; i < 600; ++i) {
        State1D s;
        s.label = "random";
        s.rho = 0.5 + 1.5 * rng.uniform();
        const double r = rng.uniform();
        if (r < 0.08) {
            s.k = -rng.log_uniform(-12.0, -2.0);
        } else if (r < 0.10) {
            s.k = 0.0;
        } else {
            s.k = rng.log_uniform(-12.0, 1.0);
        }
        s.omega = rng.log_uniform(-1.0, 9.0);
        s.mu = rng.log_uniform(-6.0, -2.0);
        s.d = rng.log_uniform(-6.0, 0.0);
        s.dudy = rng.sign() * rng.log_uniform(-3.0, 7.0);
        s.dkdy = rng.sign() * rng.log_uniform(-6.0, 4.0);
        s.dwdy = rng.sign() * rng.log_uniform(-3.0, 12.0);
        out.push_back(s);
    }
    return out;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos(argc, argv);
    try {
        if (argc < 2) {
            std::cerr << "usage: sst_closure_dump <out.csv>\n";
            return 2;
        }
        const std::string path = argv[1];
        std::FILE* fh = std::fopen(path.c_str(), "w");
        if (fh == nullptr) {
            std::cerr << "cannot open " << path << "\n";
            return 1;
        }
        const SSTFrozenMeanModel vm(SSTProductionForm::VORTICITY);
        const SSTFrozenMeanModel stress(SSTProductionForm::STRESS);
        std::fprintf(fh, "# sst_closure_dump: C++ SSTFrozenMeanModel on 1D shear states "
                         "(dgfem/examples/verification/sst_closure_dump.cpp)\n");
        std::fprintf(fh, "id,case,rho,k,omega,mu,d,dudy,dkdy,dwdy,k_bar,F1,F2,sigma_k,sigma_w,beta,"
                         "gamma,mu_t,P_raw,P_k,D_k,P_w,D_w,CD_w,CD_kw,limiter_active,"
                         "production_limited,k_clipped,P_raw_stress,P_k_stress,P_w_stress\n");
        const auto states = make_states();
        int n_limiter = 0;
        int n_prod = 0;
        int n_clip = 0;
        int n_f1_lo = 0;
        int n_f1_hi = 0;
        int n_f1_mid = 0;
        for (std::size_t i = 0; i < states.size(); ++i) {
            const State1D& s = states[i];
            const auto e = vm.evaluate(to_state(s, false));
            const auto es = stress.evaluate(to_state(s, true));
            const auto& c = e.coefficients;
            const bool limiter = std::abs(s.dudy) * c.F2 > kA1 * s.omega;
            n_limiter += limiter ? 1 : 0;
            n_prod += e.production_limited ? 1 : 0;
            n_clip += e.k_clipped ? 1 : 0;
            n_f1_lo += c.F1 < 0.01 ? 1 : 0;
            n_f1_hi += c.F1 > 0.99 ? 1 : 0;
            n_f1_mid += (c.F1 >= 0.01 && c.F1 <= 0.99) ? 1 : 0;
            std::fprintf(fh, "%zu,%s", i, s.label.c_str());
            for (const double v : {s.rho,
                                   s.k,
                                   s.omega,
                                   s.mu,
                                   s.d,
                                   s.dudy,
                                   s.dkdy,
                                   s.dwdy,
                                   e.k_closure,
                                   c.F1,
                                   c.F2,
                                   c.sigma_k,
                                   c.sigma_omega,
                                   c.beta,
                                   c.gamma,
                                   c.turbulent_viscosity,
                                   e.production_k_raw,
                                   e.sources.production_k,
                                   e.sources.destruction_k,
                                   e.sources.production_omega,
                                   e.sources.destruction_omega,
                                   e.sources.cross_diffusion_omega,
                                   e.cross_diffusion_kw}) {
                std::fprintf(fh, ",%.17g", v);
            }
            std::fprintf(fh, ",%d,%d,%d", limiter ? 1 : 0, e.production_limited ? 1 : 0,
                         e.k_clipped ? 1 : 0);
            for (const double v :
                 {es.production_k_raw, es.sources.production_k, es.sources.production_omega}) {
                std::fprintf(fh, ",%.17g", v);
            }
            std::fprintf(fh, "\n");
        }
        std::fclose(fh);
        std::cout << "wrote " << states.size() << " states to " << path << "\n"
                  << "coverage: mu_t limiter active " << n_limiter << ", k-production limited "
                  << n_prod << ", k clipped (k < 0) " << n_clip << ", F1 < 0.01 " << n_f1_lo
                  << ", F1 > 0.99 " << n_f1_hi << ", 0.01 <= F1 <= 0.99 " << n_f1_mid << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
