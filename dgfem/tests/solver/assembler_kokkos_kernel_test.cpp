// Regression test for B2: a Kokkos::View allocation/deallocation inside a Kokkos::OpenMP kernel
// deadlocks (the kernel holds OpenMPInternal::m_instance_mutex, the View's Kokkos::fence takes
// it), even with one thread. DGAssembler::assemble_euler_residual runs its volume/face loops as
// Kokkos kernels, so it must not allocate inside them. A watchdog turns a hang into a fast
// failure instead of a ctest timeout.
#include <dgfem/boundary/conditions.hpp>
#include <dgfem/core/mesh.hpp>
#include <dgfem/core/space.hpp>
#include <dgfem/kokkos_math.hpp>
#include <dgfem/solver/assembler.hpp>
#include <dgfem/solver/dg_residual_operator.hpp>
#include <dgfem/weak_forms/navier_stokes_weak_formulation.hpp>

#include <gtest/gtest.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <future>
#include <thread>
#include <vector>

#include "test_helpers.h"

using namespace dgfem;

namespace {

template <class F>
void run_with_watchdog(F&& f, int seconds) {
    std::promise<void> done;
    auto fut = done.get_future();
    std::thread watchdog([&] {
        if (fut.wait_for(std::chrono::seconds(seconds)) != std::future_status::ready) {
            std::fprintf(stderr, "assembler_kokkos_kernel_test: DEADLOCK (no progress in %d s)\n",
                         seconds);
            std::_Exit(124);
        }
    });
    try {
        f();
    } catch (...) {
        done.set_value();
        watchdog.join();
        throw;
    }
    done.set_value();
    watchdog.join();
}

struct AssemblerCase {
    std::shared_ptr<DGMesh> mesh;
    std::shared_ptr<DGAssembler> assembler;
    std::vector<DView2> u_coeffs;
};

AssemblerCase make_setup(double rho) {
    const double gamma = 1.4;
    AssemblerCase s;
    s.mesh = create_test_mesh();
    auto space = std::make_shared<DGSpace>(s.mesh->get_element_type(), 1);
    s.mesh->initialize_dg_space(space, 4);
    const Vec4 uniform = primitive_to_conserved(Vec4{rho, 0.5, 0.0, 1.0}, gamma);
    auto bc = std::make_shared<BoundaryConditionEuler>(BCTypeEuler::NO_SLIP_WALL,
                                                       Vec4{1.0, 0.0, 0.0, 1.0});
    for (const auto& [name, _] : s.mesh->get_boundary_tags()) {
        s.mesh->set_boundary_condition_euler(name, bc);
    }
    auto weak_form = std::make_shared<NavierStokesWeakFormulation>(gamma, 1.0e-3, 0.72, 5.0);
    s.assembler = std::make_shared<DGAssembler>(s.mesh, weak_form);
    const int n_basis = space->get_basis()->get_n_basis();
    s.u_coeffs.resize(s.mesh->get_n_elements());
    for (auto& u : s.u_coeffs) {
        u = DView2("u", n_basis, 4);
        for (int v = 0; v < 4; ++v) {
            u(0, v) = uniform[v];
        }
    }
    return s;
}

}  // namespace

TEST(AssemblerKokkosKernelTest, NavierStokesResidualCompletesInsideKokkosKernels) {
    AssemblerCase s = make_setup(1.0);
    std::vector<DView2> residuals;
    run_with_watchdog([&] { s.assembler->assemble_euler_residual(s.u_coeffs, residuals); }, 60);
    ASSERT_EQ(residuals.size(), s.u_coeffs.size());
    double total = 0.0;
    for (const auto& R : residuals) {
        total += frobenius_norm(R);
    }
    EXPECT_GT(total, 1e-6);
    // A second call reuses every buffer (and must give the same answer).
    std::vector<DView2> again;
    run_with_watchdog([&] { s.assembler->assemble_euler_residual(s.u_coeffs, again); }, 60);
    for (size_t e = 0; e < residuals.size(); ++e) {
        for (int i = 0; i < static_cast<int>(residuals[e].extent(0)); ++i) {
            for (int v = 0; v < 4; ++v) {
                EXPECT_EQ(residuals[e](i, v), again[e](i, v));
            }
        }
    }
}

TEST(AssemblerKokkosKernelTest, KernelBodyExceptionPropagatesToCaller) {
    // Negative density -> NonPhysicalStateError inside a face kernel; it must be rethrown on the
    // calling thread (an exception escaping an OpenMP region would std::terminate).
    AssemblerCase s = make_setup(-1.0);
    std::vector<DView2> residuals;
    run_with_watchdog(
        [&] {
            EXPECT_THROW(s.assembler->assemble_euler_residual(s.u_coeffs, residuals),
                         std::runtime_error);
        },
        60);
}

namespace {
// Operator that does NOT override the *_into variants (the allocating defaults).
class AllocatingOperator : public DGResidualOperator {
public:
    [[nodiscard]] int get_n_vars() const noexcept override { return 1; }
    [[nodiscard]] DView2 volume_residual(int, const DView2& state, const ElementData&,
                                         std::shared_ptr<DGSpace>) const override {
        return DView2("vol", state.extent(0), 1);
    }
    [[nodiscard]] std::tuple<DView2, DView2>
    interior_face_residual(int, int, const DView2& a, const DView2& b, const FaceData&,
                           const FaceData&, std::shared_ptr<DGSpace>,
                           const IView1&) const override {
        return {DView2("L", a.extent(0), 1), DView2("R", b.extent(0), 1)};
    }
    [[nodiscard]] DView2 boundary_face_residual(int, int, const DView2& state, const FaceData&,
                                                std::shared_ptr<BoundaryConditionEuler>,
                                                std::shared_ptr<DGSpace>) const override {
        return DView2("bnd", state.extent(0), 1);
    }
};
}  // namespace

// The allocating default *_into fallback must fail loudly inside a Kokkos parallel region
// (it would otherwise deadlock under Kokkos::OpenMP). Under Serial it stays usable.
TEST(AssemblerKokkosKernelTest, DefaultIntoFallbackThrowsInsideParallelRegionInsteadOfHanging) {
    AllocatingOperator op;
    DView2 state("state", 3, 1);
    DView2 out("out", 3, 1);
    ElementData elem_data;
    int threw = 0;
    run_with_watchdog(
        [&] {
            Kokkos::parallel_reduce(
                "fallback_in_kernel", 1,
                [&](const int, int& n) {
                    try {
                        op.volume_residual_into(0, state, elem_data, nullptr, out);
                    } catch (const std::logic_error&) {
                        n += 1;
                    }
                },
                threw);
        },
        60);
#if defined(KOKKOS_ENABLE_OPENMP)
    EXPECT_EQ(threw, 1);
#else
    EXPECT_EQ(threw, 0);
#endif
}
