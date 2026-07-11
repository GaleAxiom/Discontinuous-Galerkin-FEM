# Examples CMakeLists.txt

# Simple mesh test example
add_executable(simple_mesh_test simple_mesh_test.cpp)
target_link_libraries(simple_mesh_test dgfem)

# Laplace solver test example
add_executable(laplace_solver_test laplace_solver_test.cpp)
target_link_libraries(laplace_solver_test dgfem)

# Convergence test example
add_executable(convergence_test convergence_test.cpp)
target_link_libraries(convergence_test dgfem)

# Advection solver test example
add_executable(advection_solver_test advection_solver_test.cpp)
target_link_libraries(advection_solver_test dgfem)

# High-order elements test example
add_executable(high_order_test high_order_test.cpp)
target_link_libraries(high_order_test dgfem)

# Acoustic wave propagation test (dispersion/dissipation analysis for the Euler solver)
add_executable(acoustic_wave_test acoustic_wave_test.cpp)
target_link_libraries(acoustic_wave_test dgfem)

# Viscous shear flow example (Navier-Stokes solver against an analytic steady profile)
add_executable(shear_flow_example shear_flow_example.cpp)
target_link_libraries(shear_flow_example dgfem)

# Viscous Couette flow example (no-slip wall BCs instead of far-field ghost states)
add_executable(couette_flow_example couette_flow_example.cpp)
target_link_libraries(couette_flow_example dgfem)

add_executable(turbulent_channel_flow_example turbulent_channel_flow_example.cpp)
target_link_libraries(turbulent_channel_flow_example dgfem)

# Wolf Dynamics "Guided Tutorial 1: Laminar-Turbulent Pipe" reproduced as a 2D planar periodic
# channel (this codebase has no axisymmetric equation set) at the same Re=100 (laminar) and
# Re=10000 (turbulent) targets.
add_executable(pipe_gt1_laminar_example pipe_gt1_laminar_example.cpp)
target_link_libraries(pipe_gt1_laminar_example dgfem)

# Turbulent counterpart, at Re_tau=300 (derived from Re_bulk=10000 via Dean's correlation) using
# the default (2003-revision, matching GT1's own printed OpenFOAM constants) KOmegaSSTWeakFormulation.
# Confirmed converged: residual to ~5e-6, u+/y+ profile tracks the log-law closely in the log
# layer (e.g. u+=15.12 vs log-law 15.17 at y+~60).
add_executable(pipe_gt1_turbulent_example pipe_gt1_turbulent_example.cpp)
target_link_libraries(pipe_gt1_turbulent_example dgfem)

# Spalart-Allmaras (SA-noft2) counterpart of turbulent_channel_flow_example.cpp -- same Re_tau=180
# target, same mesh/BCs, for a direct comparison against the k-omega SST (raw and log-omega)
# results already on record for that exact case.
add_executable(pipe_gt1_sa_turbulent_example pipe_gt1_sa_turbulent_example.cpp)
target_link_libraries(pipe_gt1_sa_turbulent_example dgfem)

# Isentropic vortex test (smooth exact Euler solution, stationary vortex on periodic domain)
add_executable(euler_vortex_test euler_vortex_test.cpp)
target_link_libraries(euler_vortex_test dgfem)

# Archived examples (taylor_green_test, von_karman_vortices_example, sod_shock_tube_example,
# turbulent_flat_plate_example, scratch_flat_plate_graded_probe,
# EXPERIMENTAL_nasa_flatplate_validation_example) live under examples/archive/ and are
# intentionally not built.
