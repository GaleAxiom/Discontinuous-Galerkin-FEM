/**
 * @file ns_manufactured_solution.cpp
 * @brief Steady manufactured-solution convergence case for laminar compressible Navier--Stokes.
 */

#include "dgfem/diagnostics/ns_manufactured_solution.hpp"

#include "dgfem/boundary/conditions.hpp"
#include "dgfem/core/mesh.hpp"
#include "dgfem/core/space.hpp"
#include "dgfem/quadrature/factory.hpp"
#include "dgfem/reference/mapping.hpp"
#include "dgfem/solver/dg_solver.hpp"
#include "dgfem/time_integration/implicit_euler_newton_time_integrator.hpp"
#include "dgfem/turbulence/sst_coupled_residual.hpp"
#include "dgfem/turbulence/sst_state_layout.hpp"

#include <cmath>

#include <algorithm>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace dgfem {
namespace {

// Minimal forward-mode dual number; nesting Dual<Dual<double>> gives the second derivatives the
// viscous-flux divergence needs.
template <class S>
struct Dual {
    S v{};
    S d{};
    Dual() = default;
    Dual(double c) : v(S(c)), d(S(0.0)) {}  // NOLINT(google-explicit-constructor)
    Dual(S value, S derivative) : v(value), d(derivative) {}
};

template <class S>
Dual<S> operator+(const Dual<S>& a, const Dual<S>& b) {
    return {a.v + b.v, a.d + b.d};
}
template <class S>
Dual<S> operator-(const Dual<S>& a, const Dual<S>& b) {
    return {a.v - b.v, a.d - b.d};
}
template <class S>
Dual<S> operator-(const Dual<S>& a) {
    return {-a.v, -a.d};
}
template <class S>
Dual<S> operator*(const Dual<S>& a, const Dual<S>& b) {
    return {a.v * b.v, a.d * b.v + a.v * b.d};
}
template <class S>
Dual<S> operator/(const Dual<S>& a, const Dual<S>& b) {
    return {a.v / b.v, (a.d * b.v - a.v * b.d) / (b.v * b.v)};
}
template <class S>
Dual<S> operator+(const Dual<S>& a, double b) {
    return {a.v + b, a.d};
}
template <class S>
Dual<S> operator+(double a, const Dual<S>& b) {
    return {a + b.v, b.d};
}
template <class S>
Dual<S> operator-(const Dual<S>& a, double b) {
    return {a.v - b, a.d};
}
template <class S>
Dual<S> operator-(double a, const Dual<S>& b) {
    return {a - b.v, -b.d};
}
template <class S>
Dual<S> operator*(const Dual<S>& a, double b) {
    return {a.v * b, a.d * b};
}
template <class S>
Dual<S> operator*(double a, const Dual<S>& b) {
    return {a * b.v, a * b.d};
}
template <class S>
Dual<S> operator/(const Dual<S>& a, double b) {
    return {a.v / b, a.d / b};
}
template <class S>
Dual<S> sin(const Dual<S>& a) {
    using std::cos;
    using std::sin;
    return {sin(a.v), cos(a.v) * a.d};
}
template <class S>
Dual<S> cos(const Dual<S>& a) {
    using std::cos;
    using std::sin;
    return {cos(a.v), -(sin(a.v) * a.d)};
}

double value_of(double a) {
    return a;
}
template <class S>
double value_of(const Dual<S>& a) {
    return value_of(a.v);
}

/** Primitive manufactured fields {rho, u, v, T} (T = p / rho, R = 1). */
template <class T>
std::array<T, 4> fields(NSManufacturedFamily family, double gamma, const T& x, const T& y) {
    using std::cos;
    using std::sin;
    const double pi = M_PI;
    const double T0 = 1.0 / gamma;  // sound speed ~ 1 with rho ~ 1
    const T rho = 1.0 + 0.1 * sin(pi * x + 0.5) * cos(pi * y + 0.25);
    switch (family) {
    case NSManufacturedFamily::Box: {
        // Mean flow at Mach ~0.55 (c ~ 1) with O(0.1) perturbations.
        const T u = 0.5 + 0.1 * cos(pi * x) * sin(pi * y + 0.3);
        const T v = 0.5 / 3.0 + 0.1 * sin(pi * x + 0.2) * cos(pi * y);
        const T temperature = T0 * (1.0 + 0.1 * cos(pi * x + 0.1) * sin(pi * y + 0.7));
        return {rho, u, v, temperature};
    }
    case NSManufacturedFamily::HeatConduction: {
        // Fluid at rest, uniform density: the energy equation is pure heat conduction (the
        // forced momentum equation only balances grad p).
        const T one = 1.0 + 0.0 * x;
        const T zero = 0.0 * x;
        const T temperature = T0 * (1.0 + 0.1 * cos(pi * x + 0.1) * sin(pi * y + 0.7));
        return {one, zero, zero, temperature};
    }
    case NSManufacturedFamily::IsothermalWall:
    case NSManufacturedFamily::AdiabaticWall: {
        const T s = sin(0.5 * pi * y);  // vanishes on the wall y = 0
        const T u = s * (0.5 + 0.1 * cos(pi * x));
        const T v = 0.1 * sin(pi * x) * s * s;
        const T temperature =
            family == NSManufacturedFamily::IsothermalWall
                ? T0 * (1.0 + 0.2 * s * cos(pi * x))                     // T(x, 0) = T0
                : T0 * (1.0 + 0.1 * cos(pi * x) * (1.0 - cos(pi * y)));  // dT/dy(x, 0) = 0
        return {rho, u, v, temperature};
    }
    }
    throw std::invalid_argument("unknown manufactured family");
}

/** Total flux H = F_inv - F_visc at (x, y): {Hx[0..3], Hy[0..3]}. */
template <class T>
std::array<T, 8> total_flux(NSManufacturedFamily family, double gamma, double mu, double prandtl,
                            const T& x, const T& y) {
    using D = Dual<T>;
    const T zero(0.0);
    const T one(1.0);
    const auto fx = fields<D>(family, gamma, D(x, one), D(y, zero));
    const auto fy = fields<D>(family, gamma, D(x, zero), D(y, one));
    const T rho = fx[0].v;
    const T u = fx[1].v;
    const T v = fx[2].v;
    const T temperature = fx[3].v;
    const T ux = fx[1].d, uy = fy[1].d;
    const T vx = fx[2].d, vy = fy[2].d;
    const T Tx = fx[3].d, Ty = fy[3].d;

    const T p = rho * temperature;
    const T E = p / (gamma - 1.0) + 0.5 * rho * (u * u + v * v);
    const T div = ux + vy;
    const T tau_xx = 2.0 * mu * ux - (2.0 / 3.0) * mu * div;
    const T tau_yy = 2.0 * mu * vy - (2.0 / 3.0) * mu * div;
    const T tau_xy = mu * (uy + vx);
    const double kappa = mu * gamma / (prandtl * (gamma - 1.0));
    const T qx = -kappa * Tx;
    const T qy = -kappa * Ty;

    std::array<T, 8> H;
    H[0] = rho * u;
    H[1] = rho * u * u + p - tau_xx;
    H[2] = rho * u * v - tau_xy;
    H[3] = u * (E + p) - (u * tau_xx + v * tau_xy - qx);
    H[4] = rho * v;
    H[5] = rho * u * v - tau_xy;
    H[6] = rho * v * v + p - tau_yy;
    H[7] = v * (E + p) - (u * tau_xy + v * tau_yy - qy);
    return H;
}

/** Adds the manufactured forcing int phi_i S dK to R (four columns). */
void add_manufactured_source(DView2& R, const NSManufacturedSolution& solution,
                             const ElementData& elem_data, const std::shared_ptr<DGSpace>& space) {
    const int n_basis = space->get_basis()->get_n_basis();
    const DView1& weights = space->get_volume_quad()->weights;
    const DView2& phi = space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec4 S = solution.source(row2(elem_data.quad_points_vol, q));
        const double w = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                R(i, v) += w * phi(q, i) * S[v];
            }
        }
    }
}

/**
 * Four-state mean-flow form whose whole residual (inviscid + laminar + turbulent viscous) is the
 * SST coupled residual's mean-flow rows at a frozen uniform eddy viscosity (see
 * NSManufacturedOptions::frozen_turbulent_viscosity), plus the manufactured forcing.
 */
class FrozenEddyViscositySSTForm : public NSManufacturedWeakFormulation {
public:
    FrozenEddyViscositySSTForm(std::shared_ptr<const NSManufacturedSolution> effective_solution,
                               double penalty_prefactor, double gamma, double mu, double prandtl,
                               double turbulent_prandtl, double mu_t0, double omega0)
        : NSManufacturedWeakFormulation(effective_solution, penalty_prefactor),
          solution_(std::move(effective_solution)), mu_t0_(mu_t0), omega0_(omega0),
          sst_(
              gamma, mu, prandtl, turbulent_prandtl, penalty_prefactor,
              [](const Vec2&) { return 1.0e3; },
              [omega0, mu_t0](int, int) {
                  SSTTurbulenceBoundaryData data;
                  data.k_value = [mu_t0, omega0](const Vec2&) { return mu_t0 * omega0; };
                  data.omega_value = [omega0](const Vec2&) { return omega0; };
                  return data;
              },
              // rho*omega state (six() below stores omega0 rho), mean-flow rows only.
              1.0, SSTCoupledResidualOperator::kDefaultWallDistanceFloor,
              SSTOmegaVariable::RHO_OMEGA) {
        // This four-state form has no prepare_residual hook (no neighbour data for the lifted
        // model velocity gradient), and mu_t = mu_t0 does not depend on the strain here (F2 = 0
        // at d = 1e3), so the broken model gradient gives the same residual.
        sst_.set_model_velocity_gradient(SSTModelVelocityGradient::BROKEN);
    }

    [[nodiscard]] std::string get_type() const override { return "NSManufacturedFrozenSST"; }
    [[nodiscard]] bool has_viscous_terms() const noexcept override { return false; }

    // THREADING: these overrides run inside Kokkos::parallel_for (DGAssembler), where no View may
    // be allocated or freed. All six-state / six-row temporaries live in per-thread scratch
    // pre-sized by reserve_thread_scratch (serial), and the SST operator's allocation-free *_into
    // kernels are used. As for every weak form, the returned View is the calling thread's scratch
    // (valid until its next call on this instance).
    void reserve_thread_scratch(int n_basis, int n_vars, int n_vol_quad) const override {
        NSManufacturedWeakFormulation::reserve_thread_scratch(n_basis, n_vars, n_vol_quad);
        sst_.reserve_thread_scratch(n_basis, n_vol_quad);
        scratch_.for_each_slot([&](Scratch& s) {
            for (DView2* v : {&s.state_l, &s.state_r, &s.r6_l, &s.r6_r}) {
                reserve_view(*v, n_basis, SSTStateLayout::N_VARIABLES);
            }
            for (DView2* v : {&s.mean_l, &s.mean_r}) {
                reserve_view(*v, n_basis, 4);
            }
        });
    }

    [[nodiscard]] DView2 volume_residual(int elem_id, const DView2& u, const ElementData& elem_data,
                                         std::shared_ptr<DGSpace> dg_space) const override {
        Scratch& s = scratch_.local();
        six_into(u, s.state_l);
        reserve_view(s.r6_l, static_cast<int>(u.extent(0)), SSTStateLayout::N_VARIABLES);
        sst_.volume_residual_into(elem_id, s.state_l, elem_data, dg_space, s.r6_l);
        mean_rows_into(s.r6_l, s.mean_l);
        add_manufactured_source(s.mean_l, *solution_, elem_data, dg_space);
        return s.mean_l;
    }

    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int elem_L, int elem_R, const DView2& u_L, const DView2& u_R,
                           const FaceData& face_data_L, const FaceData& face_data_R,
                           std::shared_ptr<DGSpace> dg_space,
                           const IView1& permutation) const override {
        Scratch& s = scratch_.local();
        six_into(u_L, s.state_l);
        six_into(u_R, s.state_r);
        reserve_view(s.r6_l, static_cast<int>(u_L.extent(0)), SSTStateLayout::N_VARIABLES);
        reserve_view(s.r6_r, static_cast<int>(u_R.extent(0)), SSTStateLayout::N_VARIABLES);
        sst_.interior_face_residual_into(elem_L, elem_R, s.state_l, s.state_r, face_data_L,
                                         face_data_R, dg_space, permutation, s.r6_l, s.r6_r);
        mean_rows_into(s.r6_l, s.mean_l);
        mean_rows_into(s.r6_r, s.mean_r);
        return {s.mean_l, s.mean_r};
    }

    [[nodiscard]] DView2 boundary_face_residual(int elem_id, const DView2& u,
                                                const FaceData& face_data,
                                                std::shared_ptr<BoundaryConditionEuler> bc,
                                                std::shared_ptr<DGSpace> dg_space) const override {
        Scratch& s = scratch_.local();
        six_into(u, s.state_l);
        reserve_view(s.r6_l, static_cast<int>(u.extent(0)), SSTStateLayout::N_VARIABLES);
        // face_id only selects the (constant) turbulence boundary data.
        sst_.boundary_face_residual_into(elem_id, 0, s.state_l, face_data, bc, dg_space, s.r6_l);
        mean_rows_into(s.r6_l, s.mean_l);
        return s.mean_l;
    }

private:
    /// Per-thread six-state inputs, six-row SST residual outputs and four-row mean outputs.
    struct Scratch {
        DView2 state_l, state_r, r6_l, r6_r, mean_l, mean_r;
    };

    /** rho k = mu_t0 omega0 (mode 0 of the quad Legendre basis is the constant 1), rho omega =
     *  omega0 rho: mu_t = rho k / omega = mu_t0 for every mean state. Writes into `state`
     *  (pre-sized by reserve_thread_scratch; reallocated only if the shape differs, i.e. never
     *  inside a kernel after reservation). */
    void six_into(const DView2& u, DView2& state) const {
        const int n_basis = static_cast<int>(u.extent(0));
        reserve_view(state, n_basis, SSTStateLayout::N_VARIABLES);
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                state(i, v) = u(i, v);
            }
            state(i, SSTStateLayout::DENSITY_K) = 0.0;
            state(i, SSTStateLayout::DENSITY_OMEGA) = omega0_ * u(i, 0);
        }
        state(0, SSTStateLayout::DENSITY_K) = mu_t0_ * omega0_;
    }
    static void mean_rows_into(const DView2& R6, DView2& R) {
        reserve_view(R, static_cast<int>(R6.extent(0)), 4);
        for (int i = 0; i < static_cast<int>(R6.extent(0)); ++i) {
            for (int v = 0; v < 4; ++v) {
                R(i, v) = R6(i, v);
            }
        }
    }

    std::shared_ptr<const NSManufacturedSolution> solution_;
    double mu_t0_;
    double omega0_;
    SSTCoupledResidualOperator sst_;
    mutable PerThreadScratch<Scratch> scratch_;
};

}  // namespace

std::string to_string(NSManufacturedFamily family) {
    switch (family) {
    case NSManufacturedFamily::Box:
        return "box";
    case NSManufacturedFamily::HeatConduction:
        return "heat_conduction";
    case NSManufacturedFamily::IsothermalWall:
        return "isothermal_wall";
    case NSManufacturedFamily::AdiabaticWall:
        return "adiabatic_wall";
    }
    return "unknown";
}

NSManufacturedSolution::NSManufacturedSolution(NSManufacturedFamily family, double gamma, double mu,
                                               double prandtl)
    : family_(family), gamma_(gamma), mu_(mu), prandtl_(prandtl) {}

Vec4 NSManufacturedSolution::primitive(const Vec2& x) const {
    const auto f = fields<double>(family_, gamma_, x[0], x[1]);
    return Vec4{f[0], f[1], f[2], f[0] * f[3]};
}

Vec4 NSManufacturedSolution::conserved(const Vec2& x) const {
    return primitive_to_conserved(primitive(x), gamma_);
}

Vec4 NSManufacturedSolution::source(const Vec2& x) const {
    using D = Dual<double>;
    const auto Hx = total_flux<D>(family_, gamma_, mu_, prandtl_, D(x[0], 1.0), D(x[1], 0.0));
    const auto Hy = total_flux<D>(family_, gamma_, mu_, prandtl_, D(x[0], 0.0), D(x[1], 1.0));
    Vec4 S{};
    for (int c = 0; c < 4; ++c) {
        S[c] = Hx[c].d + Hy[4 + c].d;
    }
    return S;
}

double NSManufacturedSolution::wall_temperature() const noexcept {
    return value_of(fields<double>(family_, gamma_, 0.0, 0.0)[3]);
}

NSManufacturedWeakFormulation::NSManufacturedWeakFormulation(
    std::shared_ptr<const NSManufacturedSolution> solution, double penalty_prefactor)
    : NavierStokesWeakFormulation(solution->gamma(), solution->mu(), solution->prandtl(),
                                  penalty_prefactor),
      solution_(std::move(solution)) {}

DView2 NSManufacturedWeakFormulation::volume_residual(int elem_id, const DView2& u_coeffs_elem,
                                                      const ElementData& elem_data,
                                                      std::shared_ptr<DGSpace> dg_space) const {
    DView2 R =
        NavierStokesWeakFormulation::volume_residual(elem_id, u_coeffs_elem, elem_data, dg_space);
    const int n_basis = dg_space->get_basis()->get_n_basis();
    const DView1& weights = dg_space->get_volume_quad()->weights;
    const DView2& phi = dg_space->get_volume_basis_values();
    for (int q = 0; q < static_cast<int>(weights.extent(0)); ++q) {
        const Vec4 S = solution_->source(row2(elem_data.quad_points_vol, q));
        const double w = weights[q] * std::abs(elem_data.J_det_vol(q, 0));
        for (int i = 0; i < n_basis; ++i) {
            for (int v = 0; v < 4; ++v) {
                R(i, v) += w * phi(q, i) * S[v];
            }
        }
    }
    return R;
}

std::shared_ptr<DGMesh> make_unit_square_quad_mesh(int n, double distortion, double y_stretch,
                                                   int y_cells_factor) {
    if (n < 1 || y_cells_factor < 1) {
        throw std::invalid_argument(
            "make_unit_square_quad_mesh: n and y_cells_factor must be positive");
    }
    const int nx = n;
    const int ny = n * y_cells_factor;
    DView2 vertices("vertices", (nx + 1) * (ny + 1), 2);
    auto vid = [nx](int i, int j) { return j * (nx + 1) + i; };
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            const double x = static_cast<double>(i) / nx;
            const double y = static_cast<double>(j) / ny;
            const double shift =
                distortion / n * std::sin(2.0 * M_PI * x) * std::sin(2.0 * M_PI * y);
            double y_mapped = y + shift;
            if (y_stretch > 0.0) {
                y_mapped = std::expm1(y_stretch * y_mapped) / std::expm1(y_stretch);
            }
            set_row2(vertices, vid(i, j), Vec2{x + shift, y_mapped});
        }
    }
    IView2 elements("elements", nx * ny, 4);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const int ids[4] = {vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)};
            for (int k = 0; k < 4; ++k) {
                elements(j * nx + i, k) = ids[k];
            }
        }
    }
    std::map<std::string, int> tags = {{"Bottom", 1}, {"Right", 2}, {"Top", 3}, {"Left", 4}};
    std::map<int, std::vector<std::pair<int, int>>> edges;
    for (int i = 0; i < nx; ++i) {
        edges[1].push_back({vid(i, 0), vid(i + 1, 0)});
        edges[3].push_back({vid(i, ny), vid(i + 1, ny)});
    }
    for (int j = 0; j < ny; ++j) {
        edges[2].push_back({vid(nx, j), vid(nx, j + 1)});
        edges[4].push_back({vid(0, j), vid(0, j + 1)});
    }
    IView1 element_tags("element_tags", nx * ny);
    return std::make_shared<DGMesh>(vertices, elements, element_tags, tags, edges);
}

namespace {
NSManufacturedResult measure_errors(const NSManufacturedOptions& opts,
                                    const NSManufacturedSolution& exact,
                                    const std::shared_ptr<DGMesh>& mesh,
                                    const std::shared_ptr<DGSpace>& space,
                                    NSManufacturedResult result);
}  // namespace

NSManufacturedResult run_ns_manufactured_solution(const NSManufacturedOptions& opts) {
    const double mu_t0 = opts.frozen_turbulent_viscosity;
    const bool frozen_sst = mu_t0 > 0.0;
    // With a frozen eddy viscosity the exact solution solves the mean flow with mu + mu_t0 and
    // the conductivity kappa + kappa_t.
    const double mu_eff = opts.mu + mu_t0;
    const double prandtl_eff =
        frozen_sst ? mu_eff / (opts.mu / opts.prandtl + mu_t0 / opts.turbulent_prandtl)
                   : opts.prandtl;
    auto solution =
        std::make_shared<NSManufacturedSolution>(opts.family, opts.gamma, mu_eff, prandtl_eff);
    auto mesh = make_unit_square_quad_mesh(opts.cells_per_side, opts.distortion, opts.y_stretch,
                                           opts.y_cells_factor);
    auto space = std::make_shared<DGSpace>("quad", opts.order);
    mesh->initialize_dg_space(space, 4);

    auto far_field = std::make_shared<BoundaryConditionEuler>(
        BCTypeEuler::FAR_FIELD, [solution](const Vec2& x) -> DynVec {
            const Vec4 w = solution->primitive(x);
            return DynVec{w[0], w[1], w[2], w[3]};
        });
    for (const auto& [name, _] : mesh->get_boundary_tags()) {
        mesh->set_boundary_condition_euler(name, far_field);
    }
    // Only the wall families have a wall; Box and HeatConduction are FAR_FIELD on all sides
    // (HeatConduction's exact dT/dy(x, 0) is nonzero, so an adiabatic wall there is
    // inconsistent with the manufactured field).
    if (opts.family == NSManufacturedFamily::IsothermalWall ||
        opts.family == NSManufacturedFamily::AdiabaticWall) {
        auto wall = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                             DynVec{1.0, 0.0, 0.0, 1.0});
        if (opts.family == NSManufacturedFamily::IsothermalWall) {
            wall->set_isothermal_wall_temperature(solution->wall_temperature());
        }
        mesh->set_boundary_condition_euler("Bottom", wall);
    }

    std::shared_ptr<NSManufacturedWeakFormulation> weak_form;
    if (frozen_sst) {
        if (opts.symmetry != 1.0) {
            throw std::invalid_argument("frozen-mu_t SST manufactured solution supports SIPG only");
        }
        weak_form = std::make_shared<FrozenEddyViscositySSTForm>(
            solution, opts.penalty_prefactor, opts.gamma, opts.mu, opts.prandtl,
            opts.turbulent_prandtl, mu_t0, opts.frozen_omega);
    } else {
        weak_form =
            std::make_shared<NSManufacturedWeakFormulation>(solution, opts.penalty_prefactor);
    }
    weak_form->set_symmetry_parameter(opts.symmetry);
    NavierStokesDGSolver solver(mesh, weak_form);
    solver.set_verbose(false);
    ImplicitEulerNewtonConfig newton;
    // Each pseudo-step (dt ~ infinite at target_cfl = 1e8) is a full steady Newton solve. The
    // default noise floor (1e-7 x the largest initial Newton residual seen) would stop later
    // solves above residual_tol; the MMS needs the algebraic error far below the discretisation
    // error, so the floor is lowered to just above FD-Jacobian round-off.
    newton.newton_tol_rel = 1.0e-8;
    newton.newton_tol_abs = 1.0e-14;
    newton.jacobian_noise_floor_rel = 1.0e-9;
    newton.max_newton_iters = 20;
    solver.set_time_integrator(std::make_shared<ImplicitEulerNewtonTimeIntegrator>(newton));

    NSManufacturedResult result;
    result.h = 1.0 / opts.cells_per_side;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const DView2 vertices = mesh->get_element_vertices(e);
        const int n_vertices = static_cast<int>(vertices.extent(0));
        double shortest = std::numeric_limits<double>::infinity();
        double longest = 0.0;
        for (int k = 0; k < n_vertices; ++k) {
            const double length = norm(row2(vertices, (k + 1) % n_vertices) - row2(vertices, k));
            shortest = std::min(shortest, length);
            longest = std::max(longest, length);
        }
        result.max_aspect_ratio = std::max(result.max_aspect_ratio, longest / shortest);
    }
    result.mesh = mesh;
    solver.set_residual_callback([&result](int step, double norm, const std::vector<double>&) {
        if (step == 0) {
            result.initial_residual = norm;
        }
        result.pseudo_steps = step + 1;
        result.final_residual = norm;
    });
    auto ic = [solution](const Vec2& x) -> DynVec {
        const Vec4 U = solution->conserved(x);
        return DynVec{U[0], U[1], U[2], U[3]};
    };
    if (opts.pseudo_transient) {
        PseudoTransientConfig config;
        config.criterion.relative_tol = opts.residual_tol_rel;
        config.max_steps = opts.ptc_max_steps;
        config.jacobian_max_age = opts.ptc_jacobian_max_age;
        // The start is the projected exact solution (close to the discrete steady state).
        config.cfl_initial = 100.0;
        auto ic = [solution](const Vec2& x) -> DynVec {
            const Vec4 U = solution->conserved(x);
            return DynVec{U[0], U[1], U[2], U[3]};
        };
        // Invalid configuration (std::invalid_argument) is a caller error and propagates; any
        // failure of the solve itself (runtime_error, a non-admissible state reported as
        // invalid_argument, Trilinos/Amesos2 std::exception) is recorded as a failed run.
        (void)PseudoTransientNewtonSolver(config);
        try {
            const PseudoTransientResult r = solver.solve_to_steady_state_ptc(ic, config);
            result.pseudo_steps = r.steps;
            result.jacobian_refreshes = r.jacobian_refreshes;
            result.residual_evaluations = r.residual_evaluations;
            result.initial_residual = r.history.front().residual.scaled_l2;
            result.final_residual = r.history.back().residual.scaled_l2;
            result.final_max_relative = r.history.back().residual.max_relative;
            result.converged = r.converged;
            result.floor_reached = r.floor_reached;
            result.stop_reason = r.stop_reason;
            if (!r.converged) {
                result.failure = "PTC stopped: " + r.stop_reason;
            }
            result.state = solver.flatten_state(r.state);
        } catch (const std::exception& error) {
            result.converged = false;
            result.stop_reason = "exception";
            result.failure = error.what();
            const double nan = std::numeric_limits<double>::quiet_NaN();
            result.l2_error = Vec4{nan, nan, nan, nan};
            result.l2_error_total = nan;
            result.l2_error_velocity = nan;
            result.l2_error_temperature = nan;
            return result;
        }
        return measure_errors(opts, *solution, mesh, space, std::move(result));
    }
    std::vector<DView2> frames;
    double accept_tol = 0.0;
    auto fresh_integrator = [&solver, &newton]() {
        solver.set_time_integrator(std::make_shared<ImplicitEulerNewtonTimeIntegrator>(newton));
    };
    try {
        // First call: max_steps = 1 with an infinite tolerance only evaluates the residual of the
        // projected exact solution (the callback fires, then the loop exits before stepping).
        (void)solver.solve_to_steady_state(ic, 1, std::numeric_limits<double>::infinity(),
                                           /*save_every=*/1000000, opts.target_cfl);
        const double tol =
            std::max(opts.residual_tol_abs, opts.residual_tol_rel * result.initial_residual);
        accept_tol =
            std::max(opts.residual_tol_abs, opts.residual_accept_rel * result.initial_residual);
        try {
            fresh_integrator();
            frames = solver.solve_to_steady_state(ic, opts.max_pseudo_steps, tol,
                                                  /*save_every=*/1000000, opts.target_cfl);
        } catch (const std::runtime_error& error) {
            // A pseudo-step after the last accepted one was rejected (Newton stalled). If the
            // accepted steps already reached the accept tolerance, replay exactly those steps
            // with a fresh integrator (bit-identical to the failed run up to that point). The
            // callback fired once per evaluated residual: step 0 (projected exact solution) and
            // after each accepted pseudo-step, so pseudo_steps - 1 steps were accepted, and
            // max_steps = k takes exactly k steps (the residual after the last one is not
            // re-evaluated, so the failed run's final residual is kept).
            if (!(result.pseudo_steps > 1 && result.final_residual <= accept_tol)) {
                throw;
            }
            result.recovered_newton_failure = error.what();
            const int accepted_steps = result.pseudo_steps - 1;
            const int pseudo_steps = result.pseudo_steps;
            const double final_residual = result.final_residual;
            fresh_integrator();
            frames = solver.solve_to_steady_state(ic, accepted_steps, tol,
                                                  /*save_every=*/1000000, opts.target_cfl);
            result.pseudo_steps = pseudo_steps;
            result.final_residual = final_residual;
        }
    } catch (const std::runtime_error& error) {
        // Newton failure: report it instead of aborting a convergence sweep.
        result.converged = false;
        result.failure = error.what();
        const double nan = std::numeric_limits<double>::quiet_NaN();
        result.l2_error = Vec4{nan, nan, nan, nan};
        result.l2_error_total = nan;
        result.l2_error_velocity = nan;
        result.l2_error_temperature = nan;
        return result;
    }
    result.converged =
        solver.step_control_stats().steady_converged || result.final_residual <= accept_tol;
    result.state = frames.back();
    return measure_errors(opts, *solution, mesh, space, std::move(result));
}

namespace {

NSManufacturedResult measure_errors(const NSManufacturedOptions& opts,
                                    const NSManufacturedSolution& exact,
                                    const std::shared_ptr<DGMesh>& mesh,
                                    const std::shared_ptr<DGSpace>& space,
                                    NSManufacturedResult result) {
    const NSManufacturedSolution* solution = &exact;

    // Error norms on an over-integrated rule ((p+3)^2 Gauss points), independent of the
    // solver's (p+1)^2 rule: the leading L2-projection error ~ P_{p+1}(xi) vanishes at the
    // (p+1) Gauss points, so measuring with the solver's own rule under-reports it.
    const int n_basis = space->get_basis()->get_n_basis();
    const auto error_quad = QuadratureFactory::gauss_legendre_quad(opts.order + 3);
    const auto basis = space->get_basis();
    const auto mapping = space->get_mapping();
    const int n_error_quad = static_cast<int>(error_quad->weights.extent(0));
    std::vector<DView1> phi_error(n_error_quad);
    for (int q = 0; q < n_error_quad; ++q) {
        phi_error[q] = basis->evaluate(row2(error_quad->points, q));
    }
    Vec4 err_sq{};
    double err_vel_sq = 0.0;
    double err_T_sq = 0.0;
    for (int e = 0; e < mesh->get_n_elements(); ++e) {
        const DView2 vertices = mesh->get_element_vertices(e);
        for (int q = 0; q < n_error_quad; ++q) {
            const MappingData map = mapping->compute_mapping(vertices, row2(error_quad->points, q));
            const Vec4 exact = solution->conserved(map.x_phys);
            const double w = error_quad->weights[q] * std::abs(map.J_T_det);
            Vec4 U_h{};
            for (int v = 0; v < 4; ++v) {
                for (int i = 0; i < n_basis; ++i) {
                    U_h[v] += phi_error[q][i] * result.state(e, i * 4 + v);
                }
                err_sq[v] += w * (U_h[v] - exact[v]) * (U_h[v] - exact[v]);
            }
            const Vec4 W_h = conserved_to_primitive(U_h, opts.gamma);
            const Vec4 W = solution->primitive(map.x_phys);
            const double du = W_h[1] - W[1];
            const double dv = W_h[2] - W[2];
            const double dT = W_h[3] / W_h[0] - W[3] / W[0];
            err_vel_sq += w * (du * du + dv * dv);
            err_T_sq += w * dT * dT;
        }
    }
    result.l2_error_velocity = std::sqrt(err_vel_sq);
    result.l2_error_temperature = std::sqrt(err_T_sq);
    double total = 0.0;
    for (int v = 0; v < 4; ++v) {
        result.l2_error[v] = std::sqrt(err_sq[v]);
        total += err_sq[v];
    }
    result.l2_error_total = std::sqrt(total);
    result.n_dofs = mesh->get_n_elements() * n_basis * 4;
    return result;
}

}  // namespace

}  // namespace dgfem
