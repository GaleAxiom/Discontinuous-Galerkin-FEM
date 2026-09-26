/**
 * @file sst_tmr_alignment.cpp
 * @brief Pointwise frozen-mean SST closure on a prescribed 2D shear field, for visually checking
 * the TMR SST (Menter 1994) alignment: gamma, the production limiter and the production form.
 *
 * Usage:
 *   sst_tmr_alignment <out_dir> [SST|SST-Vm]   (default SST)
 *
 * The closure is evaluated on a rectilinear (x, y) grid over [0,1]^2 with a wall at y = 0
 * (d = y) and a prescribed mean field:
 *   du/dy = a(x) U/delta sech^2((y - 0.5)/delta),  a(x) = 0.25 + 2 x  (shear layer at y = 0.5)
 *   du/dx = dv/dy = D(x)/2,                         D(x) = 2 (x - 0.5)  (dilatation)
 *   k(y)  = 1e-4 + 0.01 exp(-((y - 0.5)/0.15)^2)
 *   omega = 6 nu/(beta_1 (y + y0)^2) + omega_inf
 * so that F1 -> 1 near the wall, F1 -> 0 in the shear layer, and the ratio
 * P/(beta* rho k omega) sweeps through both 10 and 20 along x. The same inputs are used before
 * and after the alignment; the dilatation D only enters the "after" SST production.
 *
 * Output: <out_dir>/sst_tmr_alignment[_variant].vtk (legacy rectilinear grid, point data) and
 * a .csv with the same fields.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <dgfem/turbulence/sst_frozen_mean_model.hpp>
#include <filesystem>

#include <array>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using namespace dgfem;

namespace {

constexpr int kNx = 81;
constexpr int kNy = 201;
constexpr double kRho = 1.0;
constexpr double kMu = 1.0e-3;
constexpr double kU = 1.0;
constexpr double kDelta = 0.05;
constexpr double kOmegaInf = 20.0;
constexpr double kY0 = 2.0e-3;

struct Inputs {
    double k = 0.0;
    double omega = 0.0;
    double d = 0.0;
    double shear = 0.0;       // du/dy
    double divergence = 0.0;  // du/dx + dv/dy
    Vec2 grad_k{0.0, 0.0};
    Vec2 grad_omega{0.0, 0.0};
};

Inputs inputs_at(double x, double y) {
    Inputs in;
    const double a = 0.25 + 2.0 * x;
    const double eta = (y - 0.5) / kDelta;
    const double sech = 1.0 / std::cosh(eta);
    in.shear = a * kU / kDelta * sech * sech;
    in.divergence = 2.0 * (x - 0.5);
    const double gk = std::exp(-std::pow((y - 0.5) / 0.15, 2));
    in.k = 1.0e-4 + 0.01 * gk;
    in.grad_k = Vec2{0.0, 0.01 * gk * (-2.0 * (y - 0.5) / (0.15 * 0.15))};
    const double nu = kMu / kRho;
    const double beta1 = SSTFrozenMeanModel::beta_inner();
    in.omega = 6.0 * nu / (beta1 * (y + kY0) * (y + kY0)) + kOmegaInf;
    in.grad_omega = Vec2{0.0, -12.0 * nu / (beta1 * std::pow(y + kY0, 3))};
    in.d = y;
    return in;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos(argc, argv);
    try {
        if (argc < 2) {
            std::cerr << "usage: sst_tmr_alignment <out_dir> [variant]\n";
            return 2;
        }
        const std::string out_dir = argv[1];
        const std::string variant = argc > 2 ? argv[2] : "";
        std::filesystem::create_directories(out_dir);
        const std::string stem =
            out_dir + "/sst_tmr_alignment" + (variant.empty() ? "" : "_" + variant);

        SSTProductionForm form = SSTProductionForm::STRESS;
        if (variant == "SST-Vm") {
            form = SSTProductionForm::VORTICITY;
        } else if (!variant.empty() && variant != "SST") {
            std::cerr << "unknown variant '" << variant << "' (use SST or SST-Vm)\n";
            return 2;
        }
        const SSTFrozenMeanModel model(form);
        const std::string model_name = model.variant_name();

        std::vector<double> xs(kNx);
        std::vector<double> ys(kNy);
        for (int i = 0; i < kNx; ++i) {
            xs[i] = static_cast<double>(i) / (kNx - 1);
        }
        for (int j = 0; j < kNy; ++j) {
            ys[j] = 1.0e-3 + (1.0 - 1.0e-3) * static_cast<double>(j) / (kNy - 1);
        }

        const std::vector<std::string> names = {
            "F1",      "F2",      "mu_t",  "mu_t_over_mu", "P_raw",     "P_k", "limiter_active",
            "P_ratio", "P_omega", "D_k",   "D_omega",      "CD_omega",  "S_k", "S_omega",
            "gamma",   "k",       "omega", "shear",        "divergence"};
        std::vector<std::vector<double>> fields(names.size(), std::vector<double>(kNx * kNy, 0.0));
        int limited = 0;
        for (int j = 0; j < kNy; ++j) {
            for (int i = 0; i < kNx; ++i) {
                const Inputs in = inputs_at(xs[i], ys[j]);
                SSTFrozenMeanState s;
                s.density = kRho;
                s.turbulent_kinetic_energy = in.k;
                s.specific_dissipation_rate = in.omega;
                s.molecular_viscosity = kMu;
                s.wall_distance = in.d;
                // S_ij S_ij = (du/dx)^2 + (dv/dy)^2 + 0.5 (du/dy)^2 with du/dx = dv/dy = D/2;
                // the evaluator's strain_rate is sqrt(S_ij S_ij), its vorticity |dv/dx - du/dy|.
                s.strain_rate =
                    std::sqrt(0.5 * in.divergence * in.divergence + 0.5 * in.shear * in.shear);
                s.vorticity = std::abs(in.shear);
                s.velocity_divergence = in.divergence;
                s.grad_turbulent_kinetic_energy = in.grad_k;
                s.grad_specific_dissipation_rate = in.grad_omega;
                const auto e = model.evaluate(s);
                const int n = j * kNx + i;
                const double bk = SSTFrozenMeanModel::beta_star() * kRho * in.k * in.omega;
                const bool active = e.production_limited;
                limited += active ? 1 : 0;
                const std::array<double, 19> values = {e.coefficients.F1,
                                                       e.coefficients.F2,
                                                       e.coefficients.turbulent_viscosity,
                                                       e.coefficients.turbulent_viscosity / kMu,
                                                       e.production_k_raw,
                                                       e.sources.production_k,
                                                       active ? 1.0 : 0.0,
                                                       e.production_k_raw / bk,
                                                       e.sources.production_omega,
                                                       e.sources.destruction_k,
                                                       e.sources.destruction_omega,
                                                       e.sources.cross_diffusion_omega,
                                                       e.sources.source_k(),
                                                       e.sources.source_omega(),
                                                       e.coefficients.gamma,
                                                       in.k,
                                                       in.omega,
                                                       in.shear,
                                                       in.divergence};
                for (size_t f = 0; f < values.size(); ++f) {
                    fields[f][n] = values[f];
                }
            }
        }

        std::ofstream vtk(stem + ".vtk");
        vtk << "# vtk DataFile Version 3.0\nSST TMR alignment (" << model_name
            << ")\nASCII\nDATASET RECTILINEAR_GRID\n";
        vtk << "DIMENSIONS " << kNx << ' ' << kNy << " 1\n";
        vtk.precision(17);
        vtk << "X_COORDINATES " << kNx << " double\n";
        for (double x : xs) {
            vtk << x << '\n';
        }
        vtk << "Y_COORDINATES " << kNy << " double\n";
        for (double y : ys) {
            vtk << y << '\n';
        }
        vtk << "Z_COORDINATES 1 double\n0\n";
        vtk << "POINT_DATA " << kNx * kNy << '\n';
        for (size_t f = 0; f < names.size(); ++f) {
            vtk << "SCALARS " << names[f] << " double 1\nLOOKUP_TABLE default\n";
            for (double v : fields[f]) {
                vtk << v << '\n';
            }
        }

        std::ofstream csv(stem + ".csv");
        csv.precision(17);
        csv << "x,y";
        for (const auto& name : names) {
            csv << ',' << name;
        }
        csv << '\n';
        for (int j = 0; j < kNy; ++j) {
            for (int i = 0; i < kNx; ++i) {
                csv << xs[i] << ',' << ys[j];
                for (const auto& field : fields) {
                    csv << ',' << field[j * kNx + i];
                }
                csv << '\n';
            }
        }
        const auto counts = model.activation_counts();
        std::printf("model=%s gamma_inner=%.10f gamma_outer=%.10f limiter=%g*beta* "
                    "limited_points=%d/%d (counter %lld) k_clipped=%lld\n",
                    model_name.c_str(), SSTFrozenMeanModel::gamma_inner(),
                    SSTFrozenMeanModel::gamma_outer(),
                    SSTFrozenMeanModel::production_limiter_factor(), limited, kNx * kNy,
                    static_cast<long long>(counts.production_limited),
                    static_cast<long long>(counts.k_clipped));
        std::ofstream meta(stem + ".txt");
        meta << "variant " << model_name << "\ngamma_inner " << SSTFrozenMeanModel::gamma_inner()
             << "\ngamma_outer " << SSTFrozenMeanModel::gamma_outer() << "\nlimiter_factor "
             << SSTFrozenMeanModel::production_limiter_factor() << "\nlimited_points " << limited
             << " of " << kNx * kNy << '\n';
        std::printf("wrote %s.{vtk,csv}\n", stem.c_str());
    } catch (const std::exception& error) {
        std::cerr << "sst_tmr_alignment failed: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
