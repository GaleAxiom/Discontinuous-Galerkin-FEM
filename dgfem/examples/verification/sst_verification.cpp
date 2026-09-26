/**
 * @file sst_verification.cpp
 * @brief Small VTK drivers for visually checking the SST wall-distance and boundary fixes.
 *
 * Usage:
 *   sst_verification wall_distance <out_dir>
 *       Channel [0,2]x[0,1], no-slip walls at y=0 and y=1. Writes the brute-force wall distance
 *       d_h, the analytic d = min(y, 1-y) and their difference (all L2-projected onto P1 for
 *       display) and prints the max pointwise error at every volume and face quadrature point.
 *   sst_verification outflow <out_dir> [steps] [omega_flux_datum]
 *       Short coupled SST SSPRK3 run on the channel [0,2]x[0,0.5] (20x5 P1 quads): linear shear
 *       inflow u(y) = 0.25..0.75 with prescribed k and omega on the left, zero-gradient
 *       (Neumann) k and omega on the right outflow and on the top/bottom slip walls, and a
 *       uniform u = 0.5 far field at the outflow. omega_flux_datum is the Neumann omega datum
 *       (default 1e-12: the pre-fix code rejected an exact zero omega flux, so the same tiny
 *       datum is used for the before and after runs to keep their inputs identical).
 */

#include <Kokkos_Core.hpp>
#include <cmath>
#include <cstdio>
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/diagnostics/wall_distance.hpp>
#include <dgfem/turbulence/sst_admissibility.hpp>
#include <dgfem/turbulence/sst_coupled_residual.hpp>
#include <dgfem/turbulence/sst_coupled_solver.hpp>
#include <dgfem/turbulence/sst_state_layout.hpp>
#include <dgfem/utils/mesh_creation.hpp>
#include <dgfem/utils/vtk_writer.hpp>
#include <filesystem>

#include <algorithm>
#include <exception>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <gmsh.h>

using namespace dgfem;

namespace {

// L2 projection of pointwise fields onto one element's DG basis (small dense solve).
DView2 project(const std::shared_ptr<DGMesh>& mesh, int elem_id,
               const std::function<std::vector<double>(const Vec2&)>& fields, int n_fields) {
    const auto space = mesh->get_dg_space();
    const int n_basis = space->get_basis()->get_n_basis();
    const auto& elem = mesh->get_element_data(elem_id);
    const auto& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    std::vector<double> mass(n_basis * n_basis, 0.0);
    std::vector<double> rhs(n_basis * n_fields, 0.0);
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const double w = weights[q] * std::abs(elem.J_det_vol(q, 0));
        const std::vector<double> values = fields(row2(elem.quad_points_vol, q));
        for (int i = 0; i < n_basis; ++i) {
            for (int j = 0; j < n_basis; ++j) {
                mass[i * n_basis + j] += w * phi(q, i) * phi(q, j);
            }
            for (int f = 0; f < n_fields; ++f) {
                rhs[i * n_fields + f] += w * phi(q, i) * values[f];
            }
        }
    }
    // Gaussian elimination (SPD, tiny).
    for (int c = 0; c < n_basis; ++c) {
        for (int r = c + 1; r < n_basis; ++r) {
            const double factor = mass[r * n_basis + c] / mass[c * n_basis + c];
            for (int k = c; k < n_basis; ++k) {
                mass[r * n_basis + k] -= factor * mass[c * n_basis + k];
            }
            for (int f = 0; f < n_fields; ++f) {
                rhs[r * n_fields + f] -= factor * rhs[c * n_fields + f];
            }
        }
    }
    DView2 coefficients("projected", n_basis, n_fields);
    for (int r = n_basis - 1; r >= 0; --r) {
        for (int f = 0; f < n_fields; ++f) {
            double value = rhs[r * n_fields + f];
            for (int k = r + 1; k < n_basis; ++k) {
                value -= mass[r * n_basis + k] * coefficients(k, f);
            }
            coefficients(r, f) = value / mass[r * n_basis + r];
        }
    }
    return coefficients;
}

void write_fields(const std::shared_ptr<DGMesh>& mesh, const std::vector<DView2>& per_element,
                  const std::vector<std::string>& names, const std::string& filename) {
    const int n_basis = mesh->get_dg_space()->get_basis()->get_n_basis();
    const int n_vars = static_cast<int>(names.size());
    DView2 flat("flat", mesh->get_n_elements(), n_basis * n_vars);
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < n_vars; ++v) {
                flat(e, i * n_vars + v) = per_element[e](i, v);
            }
        }
    }
    VTKWriter::write_flat_matrix_solution(mesh, flat, names, filename, 3);
}

int run_wall_distance(const std::string& out_dir) {
    auto mesh = MeshCreator::create_rectangular_mesh(0.05, false, 0.0, 2.0, 0.0, 1.0);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 1);
    const auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                               Vec4{1.0, 0.0, 0.0, 1.0});
    const auto far =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, Vec4{1.0, 0.0, 0.0, 1.0});
    mesh->set_boundary_condition_euler("Bottom", wall);
    mesh->set_boundary_condition_euler("Top", wall);
    mesh->set_boundary_condition_euler("Left", far);
    mesh->set_boundary_condition_euler("Right", far);
    const auto d = make_wall_distance_field(mesh);
    const auto exact = [](const Vec2& x) { return std::min(x[1], 1.0 - x[1]); };

    double max_error = 0.0;
    long n_points = 0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const auto& points = mesh->get_element_data(e).quad_points_vol;
        for (int q = 0; q < static_cast<int>(points.extent(0)); ++q, ++n_points) {
            const Vec2 x = row2(points, q);
            max_error = std::max(max_error, std::abs(d(x) - exact(x)));
        }
        for (int f = 0; f < static_cast<int>(mesh->get_element_neighbors(e).size()); ++f) {
            const auto& fp = mesh->get_element_face_data(e, f).quad_points;
            for (int q = 0; q < static_cast<int>(fp.extent(0)); ++q, ++n_points) {
                const Vec2 x = row2(fp, q);
                max_error = std::max(max_error, std::abs(d(x) - exact(x)));
            }
        }
    }
    std::vector<DView2> fields;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        fields.push_back(project(
            mesh, e,
            [&](const Vec2& x) {
                return std::vector<double>{d(x), exact(x), d(x) - exact(x)};
            },
            3));
    }
    std::filesystem::create_directories(out_dir);
    write_fields(mesh, fields, {"wall_distance", "wall_distance_analytic", "difference"},
                 out_dir + "/sst_wall_distance");
    std::printf("wall_distance: %d elements, %ld quadrature points (volume+face), max |d_h - "
                "d_exact| = %.3e\n",
                mesh->get_n_elements(), n_points, max_error);
    return 0;
}

constexpr double kGamma = 1.4;
constexpr double kRho = 1.0;
constexpr double kPressure = 1.0 / kGamma;  // sound speed 1
constexpr double kHeight = 0.5;
constexpr double kKIn = 0.01;
constexpr double kOmegaIn = 1.0;

double shear_u(const Vec2& x) {
    return 0.25 + 0.5 * x[1] / kHeight;
}

std::vector<double> initial_fields(const Vec2& x) {
    const double u = shear_u(x);
    const Vec4 mean = primitive_to_conserved(Vec4{kRho, u, 0.0, kPressure}, kGamma);
    return {mean[0], mean[1], mean[2], mean[3], kRho * kKIn, kRho * kOmegaIn};
}

void write_state(const std::shared_ptr<DGMesh>& mesh, const SSTCoupledSolver::State& state,
                 const std::string& filename) {
    const auto space = mesh->get_dg_space();
    const DView2& phi = space->get_volume_basis_values();
    const int n_basis = space->get_basis()->get_n_basis();
    std::vector<DView2> fields;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const DView2& coefficients = state[e];
        const auto& elem = mesh->get_element_data(e);
        // Primitive k, omega and u sampled pointwise then projected (display only).
        auto sample = [&](const Vec2& x) {
            // Evaluate the DG state at x by locating the quadrature point (x is one of them).
            for (int q = 0; q < static_cast<int>(phi.extent(0)); ++q) {
                const Vec2 xq = row2(elem.quad_points_vol, q);
                if (std::abs(xq[0] - x[0]) + std::abs(xq[1] - x[1]) < 1e-14) {
                    std::vector<double> s(6, 0.0);
                    for (int i = 0; i < n_basis; ++i) {
                        for (int v = 0; v < 6; ++v) {
                            s[v] += phi(q, i) * coefficients(i, v);
                        }
                    }
                    return std::vector<double>{s[4] / s[0], s[5] / s[0], s[1] / s[0], s[4], s[5]};
                }
            }
            return std::vector<double>(5, 0.0);
        };
        fields.push_back(project(mesh, e, sample, 5));
    }
    write_fields(mesh, fields, {"k", "omega", "u", "rho_k", "rho_omega"}, filename);
}

int run_outflow(const std::string& out_dir, int steps, double omega_flux_datum) {
    auto mesh = MeshCreator::create_rectangular_mesh(0.1, false, 0.0, 2.0, 0.0, kHeight);
    mesh->initialize_dg_space(std::make_shared<DGSpace>("quad", 1), 6);
    const auto inflow =
        std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD, [](const Vec2& x) {
            return DynVec{kRho, shear_u(x), 0.0, kPressure};
        });
    const auto outflow = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::FAR_FIELD,
                                                                  Vec4{kRho, 0.5, 0.0, kPressure});
    const auto slip = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::SLIP_WALL,
                                                               Vec4{kRho, 0.5, 0.0, kPressure});
    mesh->set_boundary_condition_euler("Left", inflow);
    mesh->set_boundary_condition_euler("Right", outflow);
    mesh->set_boundary_condition_euler("Top", slip);
    mesh->set_boundary_condition_euler("Bottom", slip);

    SSTBoundaryProvider provider = [mesh, omega_flux_datum](int elem_id, int face_id) {
        SSTTurbulenceBoundaryData data;
        if (mesh->get_face_boundary_tag(elem_id, face_id) == "Left") {
            data.k_value = [](const Vec2&) { return kKIn; };
            data.omega_value = [](const Vec2&) { return kOmegaIn; };
        } else {
            data.k_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.omega_diffusion_type = ScalarDiffusionBoundaryType::NEUMANN;
            data.k_value = [](const Vec2&) { return 0.0; };
            data.omega_value = [omega_flux_datum](const Vec2&) { return omega_flux_datum; };
        }
        return data;
    };
    // No no-slip walls in this case (slip walls only), so the blending uses a constant
    // wall distance equal to the channel half-height.
    auto op = std::make_shared<SSTCoupledResidualOperator>(
        kGamma, 1.0e-3, 0.72, 0.9, 5.0, [](const Vec2&) { return 0.5 * kHeight; },
        std::move(provider), 1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
        SSTOmegaVariable::RHO_OMEGA);  // K2 driver: its projected state stores rho*omega
    SSTCoupledSolver solver(mesh, op);

    SSTCoupledSolver::State state;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        state.push_back(project(mesh, e, initial_fields, 6));
    }
    std::filesystem::create_directories(out_dir);
    write_state(mesh, state, out_dir + "/sst_outflow_k_initial");

    const double dt = 0.005;
    const std::vector<double> dts(mesh->get_n_elements(), dt);
    int completed = 0;
    std::string failure;
    try {
        for (; completed < steps; ++completed) {
            state = solver.advance(state, dts);
        }
    } catch (const std::exception& error) {
        failure = error.what();
    }
    write_state(mesh, state, out_dir + "/sst_outflow_k_final");

    // Summaries: outlet-column k (elements adjacent to x = 2) and global minima/means.
    const auto report = SSTAdmissibility::inspect(state, mesh->get_dg_space());
    double k_sum = 0.0;
    double outlet_k_sum = 0.0;
    int outlet_count = 0;
    double outlet_upper = 0.0;
    double outlet_lower = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const double k_mean = state[e](0, SSTStateLayout::DENSITY_K) / state[e](0, 0);
        k_sum += k_mean;
        const DView2 v = mesh->get_element_vertices(e);
        double xc = 0.0;
        double yc = 0.0;
        for (int i = 0; i < static_cast<int>(v.extent(0)); ++i) {
            xc += v(i, 0) / v.extent(0);
            yc += v(i, 1) / v.extent(0);
        }
        if (xc > 1.9) {
            outlet_k_sum += k_mean;
            ++outlet_count;
            if (yc > 0.4) {
                outlet_upper = k_mean;
            }
            if (yc < 0.1) {
                outlet_lower = k_mean;
            }
        }
    }
    std::printf("outflow: steps completed %d/%d (t = %.3f), dt = %.4f, omega flux datum %.1e\n",
                completed, steps, completed * dt, dt, omega_flux_datum);
    if (!failure.empty()) {
        std::printf("outflow: stopped by exception: %s\n", failure.c_str());
    }
    std::printf("outflow: mean(k cell means) = %.6e, outlet column mean k = %.6e, outlet "
                "top-cell k = %.6e, outlet bottom-cell k = %.6e\n",
                k_sum / mesh->get_n_elements(), outlet_k_sum / std::max(outlet_count, 1),
                outlet_upper, outlet_lower);
    std::printf("outflow: min k = %.6e, min omega = %.6e (volume+face traces), admissible = %d\n",
                report.min_turbulent_kinetic_energy, report.min_specific_dissipation_rate,
                report.admissible ? 1 : 0);
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    Kokkos::ScopeGuard kokkos(argc, argv);
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);
    int status = 1;
    try {
        const std::string mode = argc > 1 ? argv[1] : "";
        const std::string out_dir = argc > 2 ? argv[2] : "output/verification";
        if (mode == "wall_distance") {
            status = run_wall_distance(out_dir);
        } else if (mode == "outflow") {
            const int steps = argc > 3 ? std::stoi(argv[3]) : 300;
            const double datum = argc > 4 ? std::stod(argv[4]) : 1.0e-12;
            status = run_outflow(out_dir, steps, datum);
        } else {
            std::cerr << "usage: sst_verification {wall_distance|outflow} <out_dir> [steps] "
                         "[omega_flux_datum]\n";
        }
    } catch (const std::exception& error) {
        std::cerr << "sst_verification failed: " << error.what() << "\n";
        status = 1;
    }
    gmsh::finalize();
    return status;
}
