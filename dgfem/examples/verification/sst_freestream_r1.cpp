/**
 * @file sst_freestream_r1.cpp
 * @brief R1 (spec L11/L12) before/after driver: specific-scalar rates with a varying density.
 *
 * rho(x, y) = 1 + 0.2 sin(2 pi x) sin(2 pi y) (L2-projected, p = 2, 4x4 quads), uniform
 * (u, v) = (0.3, 0.1), p, k = 0.04 and omega = 2 (or log omega, see below), on a fully periodic
 * and on a far-field unit square. The exact specific rates are uniform (dk/dt = -beta* k omega,
 * d omega/dt = -beta2 omega^2); a scalar advective flux that is
 * not the continuity mass flux times the specific scalar makes them vary with the density jumps.
 *
 * Usage: sst_freestream_r1 out_dir
 * Writes out_dir/{periodic,far_field}_points.csv (x, y, rho, drho/dt, dk/dt, dphi5/dt) and
 * out_dir/summary.csv. Plot: plot_sst_freestream_r1.py <before_dir> <after_dir> <out.png>.
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/sst_consistency_checks.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <filesystem>

#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include <gmsh.h>

using namespace dgfem;

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos_guard(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 0;
    try {
        if (argc < 2) {
            throw std::invalid_argument("usage: sst_freestream_r1 out_dir");
        }
        const std::string out_dir = argv[1];
        std::filesystem::create_directories(out_dir);
        constexpr double k = 0.04;
        constexpr double omega = 2.0;
        SSTVaryingDensityState prm;
        prm.k = k;
        prm.column5_specific = omega;
        const double exact_k_rate = -SSTFrozenMeanModel::beta_star() * k * omega;
        const double exact_phi5_rate = -SSTFrozenMeanModel::beta_outer() * omega * omega;

        std::ofstream summary(out_dir + "/summary.csv");
        summary.precision(17);
        summary << "case,column5,max_abs_rho_rate,k_rate_min,k_rate_max,k_spread,k_rel_spread,"
                   "phi5_rate_min,phi5_rate_max,phi5_spread,phi5_rel_spread\n";
        for (const bool periodic : {true, false}) {
            const std::string name = periodic ? "periodic" : "far_field";
            gmsh::clear();
            auto mesh = MeshCreator::create_rectangular_mesh(0.25, false, 0.0, 1.0, 0.0, 1.0);
            mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 2),
                                      SSTStateLayout::N_VARIABLES);
            if (periodic) {
                mesh->set_periodic_boundaries("Left", "Right");
                mesh->set_periodic_boundaries("Bottom", "Top");
            } else {
                const auto bc = std::make_shared<BoundaryConditionEuler>(
                    BCTypeEuler::FAR_FIELD,
                    Vec4{prm.density_mean, prm.velocity_x, prm.velocity_y, prm.pressure});
                for (const auto& [tag, unused] : mesh->get_boundary_tags()) {
                    (void)unused;
                    mesh->set_boundary_condition_euler(tag, bc);
                }
            }
            SSTBoundaryProvider boundaries = [](int, int) {
                SSTTurbulenceBoundaryData data;
                data.k_value = [](const Vec2&) { return k; };
                data.omega_value = [](const Vec2&) { return omega; };
                return data;
            };
            auto op = std::make_shared<SSTCoupledResidualOperator>(
                1.4, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 1.0e3; },
                std::move(boundaries), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
                SSTOmegaVariable::RHO_OMEGA);  // the R1 before/after comparison is on rho*omega
            SSTCoupledSolver solver(mesh, op);
            const auto state = sst_varying_density_state(*mesh, prm);
            std::vector<SSTSpecificRatePoint> points;
            const auto spread = sst_specific_rate_spread(solver, state, &points);
            std::ofstream csv(out_dir + "/" + name + "_points.csv");
            csv.precision(17);
            csv << "x,y,rho,rho_rate,k_rate,phi5_rate,k_rate_exact,phi5_rate_exact\n";
            for (const auto& p : points) {
                csv << p.x[0] << ',' << p.x[1] << ',' << p.density << ',' << p.density_rate << ','
                    << p.k_rate << ',' << p.column5_rate << ',' << exact_k_rate << ','
                    << exact_phi5_rate << '\n';
            }
            summary << name << ",omega," << spread.max_abs_density_rate << ',' << spread.k_rate_min
                    << ',' << spread.k_rate_max << ',' << spread.k_spread() << ','
                    << spread.k_spread() / std::abs(exact_k_rate) << ',' << spread.column5_rate_min
                    << ',' << spread.column5_rate_max << ',' << spread.column5_spread() << ','
                    << spread.column5_spread() / std::abs(exact_phi5_rate) << '\n';
            std::printf("[%s] max|drho/dt| %.3e  dk/dt in [%.10e, %.10e] rel spread %.3e;  "
                        "domega/dt in [%.10e, %.10e] rel spread %.3e\n",
                        name.c_str(), spread.max_abs_density_rate, spread.k_rate_min,
                        spread.k_rate_max, spread.k_spread() / std::abs(exact_k_rate),
                        spread.column5_rate_min, spread.column5_rate_max,
                        spread.column5_spread() / std::abs(exact_phi5_rate));
        }
    } catch (const std::exception& error) {
        std::cerr << "sst_freestream_r1 failed: " << error.what() << "\n";
        status = 1;
    }
    gmsh::finalize();
    return status;
}
