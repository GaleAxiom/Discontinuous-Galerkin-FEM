# Examples CMakeLists.txt
#
# Layout: dgfem/examples/{steady,unsteady}/<model>/ and dgfem/examples/utility/ for non-physics-
# case sanity checks (mesh, basis, elliptic). Target names are unchanged by this layout (still
# flat, e.g. `simple_mesh_test`), only the source path each add_executable() points at moved.
# Archived examples live under examples/archive/ (mirroring the same steady/unsteady/model split)
# and are intentionally not built.

# --- utility/ (mesh, basis, elliptic sanity checks -- not a steady/unsteady physics case) ---

add_executable(simple_mesh_test utility/simple_mesh_test.cpp)
target_link_libraries(simple_mesh_test dgfem)

add_executable(laplace_solver_test utility/laplace_solver_test.cpp)
target_link_libraries(laplace_solver_test dgfem)

add_executable(convergence_test utility/convergence_test.cpp)
target_link_libraries(convergence_test dgfem)

add_executable(high_order_test utility/high_order_test.cpp)
target_link_libraries(high_order_test dgfem)

# --- unsteady/euler ---

# Acoustic wave propagation test (dispersion/dissipation analysis for the Euler solver)
add_executable(acoustic_wave_test unsteady/euler/acoustic_wave_test.cpp)
target_link_libraries(acoustic_wave_test dgfem)

# Isentropic vortex test (smooth exact Euler solution, stationary vortex on periodic domain)
add_executable(euler_vortex_test unsteady/euler/euler_vortex_test.cpp)
target_link_libraries(euler_vortex_test dgfem)

# --- unsteady/advection ---

add_executable(advection_solver_test unsteady/advection/advection_solver_test.cpp)
target_link_libraries(advection_solver_test dgfem)

# --- steady/laminar_ns ---

# Viscous shear flow example (Navier-Stokes solver against an analytic steady profile)
add_executable(shear_flow_example steady/laminar_ns/shear_flow_example.cpp)
target_link_libraries(shear_flow_example dgfem)

# Viscous Couette flow example (no-slip wall BCs instead of far-field ghost states)
add_executable(couette_flow_example steady/laminar_ns/couette_flow_example.cpp)
target_link_libraries(couette_flow_example dgfem)

# Wolf Dynamics "Guided Tutorial 1: Laminar-Turbulent Pipe" reproduced as a 2D planar periodic
# channel (this codebase has no axisymmetric equation set) at the same Re=100 (laminar) and
# Re=10000 (turbulent) targets.
add_executable(pipe_gt1_laminar_example steady/laminar_ns/pipe_gt1_laminar_example.cpp)
target_link_libraries(pipe_gt1_laminar_example dgfem)

# --- steady/turbulent_sa ---

# Spalart-Allmaras (SA-noft2) counterpart of the (archived) turbulent_channel_flow_example -- same
# Re_tau=180 target, same mesh/BCs, for a direct comparison against the k-omega SST (raw and
# log-omega) results already on record for that exact case.
add_executable(pipe_gt1_sa_turbulent_example steady/turbulent_sa/pipe_gt1_sa_turbulent_example.cpp)
target_link_libraries(pipe_gt1_sa_turbulent_example dgfem)

# Archived examples (examples/archive/unsteady/euler: taylor_green_test,
# von_karman_vortices_example, sod_shock_tube_example; examples/archive/steady/turbulent_komega:
# turbulent_flat_plate_example, EXPERIMENTAL_nasa_flatplate_validation_example,
# turbulent_channel_flow_example, pipe_gt1_turbulent_example; examples/archive/scratch:
# scratch_flat_plate_graded_probe) are intentionally not built.
