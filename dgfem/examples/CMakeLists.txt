# Examples CMakeLists.txt
#
# Layout: dgfem/examples/{steady,unsteady}/<model>/ and dgfem/examples/utility/ for non-physics-
# case sanity checks (mesh, basis, elliptic). Target names are unchanged by this layout (still
# flat, e.g. `simple_mesh_test`), only the source path each add_executable() points at moved.
# Archived examples live under examples/archive/ (mirroring the same steady/unsteady/model split)
# and are intentionally not built.
#
# dgfem_add_example(name source) -- defined in dgfem/cmake/DgfemExample.cmake -- adds the
# executable, links dgfem, and (if <name>_config.yaml exists next to this file) copies it next to
# the built executable so the example finds its own default config at runtime via
# dgfem::config::resolve_config_path.

# --- utility/ (mesh, basis, elliptic sanity checks -- not a steady/unsteady physics case) ---

dgfem_add_example(simple_mesh_test utility/simple_mesh_test.cpp)
dgfem_add_example(laplace_solver_test utility/laplace_solver_test.cpp)
dgfem_add_example(convergence_test utility/convergence_test.cpp)
dgfem_add_example(high_order_test utility/high_order_test.cpp)

# --- unsteady/euler ---

# Acoustic wave propagation test (dispersion/dissipation analysis for the Euler solver)
dgfem_add_example(acoustic_wave_test unsteady/euler/acoustic_wave_test.cpp)

# Isentropic vortex test (smooth exact Euler solution, stationary vortex on periodic domain)
dgfem_add_example(euler_vortex_test unsteady/euler/euler_vortex_test.cpp)

# --- unsteady/advection ---

dgfem_add_example(advection_solver_test unsteady/advection/advection_solver_test.cpp)

# --- steady/laminar_ns ---

# Viscous shear flow example (Navier-Stokes solver against an analytic steady profile)
dgfem_add_example(shear_flow_example steady/laminar_ns/shear_flow_example.cpp)

# Viscous Couette flow example (no-slip wall BCs instead of far-field ghost states)
dgfem_add_example(couette_flow_example steady/laminar_ns/couette_flow_example.cpp)

# Wolf Dynamics "Guided Tutorial 1: Laminar Pipe" reproduced as a 2D planar periodic
# channel (this codebase has no axisymmetric equation set) at the laminar Re=100 target.
dgfem_add_example(pipe_gt1_laminar_example steady/laminar_ns/pipe_gt1_laminar_example.cpp)

# Archived examples (examples/archive/unsteady/euler: taylor_green_test,
# von_karman_vortices_example, sod_shock_tube_example) are intentionally not built.

# --- verification/ (short before/after VTK drivers for solver-correctness fixes; write VTK to argv[1]) ---

dgfem_add_example(s1_advection_inflow verification/s1_advection_inflow.cpp)
dgfem_add_example(s2_periodic_advection verification/s2_periodic_advection.cpp)
dgfem_add_example(s4_laplace_clockwise verification/s4_laplace_clockwise.cpp)
dgfem_add_example(sst_verification verification/sst_verification.cpp)
# SSPRK3 dt_crit bisection for the coupled SST operator (uniform periodic state + 1e-10 seed):
#   sst_stability_study out.csv [k0=.. dx=.. order=.. steps=.. flux_scale=..]
dgfem_add_example(sst_stability_study verification/sst_stability_study.cpp)
dgfem_add_example(transient_verification verification/transient_verification.cpp)
# Pointwise frozen-mean SST closure on a prescribed shear field (TMR alignment before/after):
#   sst_tmr_alignment <out_dir> [SST|SST-Vm]
dgfem_add_example(sst_tmr_alignment verification/sst_tmr_alignment.cpp)
# Pointwise C++ SST closure on 1D shear states (snapshot for the Python 1D channel reference):
#   sst_closure_dump tools/tests/data/sst_closure_1d_cpp.csv
dgfem_add_example(sst_closure_dump verification/sst_closure_dump.cpp)
dgfem_add_example(ns_sipg_mms verification/ns_sipg_mms.cpp)
# W4/R1: specific-scalar rates with a varying density (free-stream preservation of k, omega).
dgfem_add_example(sst_freestream_r1 verification/sst_freestream_r1.cpp)
# W4: log-omega near-wall exact solution (T4) and log-omega vs rho*omega equivalence (T3).
dgfem_add_example(sst_logomega_verification verification/sst_logomega_verification.cpp)
# W5b: pseudo-transient Newton steady acceptance (SST channel strip from the 1D reference; SST
# MMS implicit vs explicit):  sst_implicit_steady <out_dir> channel|mms [key=value ...]
dgfem_add_example(sst_implicit_steady verification/sst_implicit_steady.cpp)

# W7b: steady SST manufactured-solution sweeps (Gate 3 k/omega alone, Gate 5 all six):
#   sst_mms_study <out_dir> case=.. variable=log|rho order=P cells=4,8,16 [key=value ...]
dgfem_add_example(sst_mms_study verification/sst_mms_study.cpp)
# Steady SA-neg manufactured-solution sweeps (positive nu_tilde / zero-crossing nu_tilde):
#   sa_neg_mms_study <out_dir> family=positive|crossing order=P cells=4,8,16 [key=value ...]
dgfem_add_example(sa_neg_mms_study verification/sa_neg_mms_study.cpp)

# --- turbulence/ (SST verification examples; small, seconds-long runs) ---

# Decaying homogeneous turbulence: uniform periodic state, analytic k(t)/omega(t) decay for
# F1 -> 1 and F1 -> 0, SSPRK3 and point-implicit SSPRK3, temporal convergence. Usage:
#   sst_decaying_turbulence [config.yaml] [out_dir]; plot with turbulence/plot_sst_decay.py.
dgfem_add_example(sst_decaying_turbulence turbulence/sst_decaying_turbulence.cpp)
# W6: body-forced periodic compressible SST channel, initialized from the 1D reference.
dgfem_add_example(sst_channel turbulence/sst_channel.cpp)
# W8: TMR zero-pressure-gradient turbulent flat plate (M=0.2, Re=5e6), SST-Vm, steady PTC.
dgfem_add_example(sst_flat_plate turbulence/sst_flat_plate.cpp)
# W32: TMR flat plate with SA-neg (5-state coupled), constrained PTC; same outputs as sst_flat_plate.
dgfem_add_example(sa_flat_plate turbulence/sa_flat_plate.cpp)
dgfem_add_example(sa_wall_flow turbulence/sa_wall_flow.cpp)
# W37: TMR 2D bump-in-channel (M=0.2, Re=3e6) with SA-neg; sa_flat_plate driver + bump mesh.
dgfem_add_example(sa_bump turbulence/sa_bump.cpp)
# TMR 2D bump-in-channel (M=0.2, Re=3e6) with k-omega SST-Vm.
dgfem_add_example(sst_bump turbulence/sst_bump.cpp)
# W15: plane Couette (moving top wall, no forcing), same driver (sst_wall_flow_common.hpp).
dgfem_add_example(sst_couette turbulence/sst_couette.cpp)
