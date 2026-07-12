# Split up `dgfem/*/solver/` into topic directories

## Context

`dgfem/src/solver/` (and its header counterpart `dgfem/include/dgfem/solver/`) has grown into
a 24-header / 25-source-file catch-all covering unrelated concerns: the core DG solver engine,
time integration, slope limiting/troubled-cell detection, turbulence/flow diagnostics, flux
eigensystems, and mesh connectivity utilities. This mirrors what already happened once before —
weak formulations were pulled out into their own top-level `dgfem/weak_forms/` directory. This
plan continues that pattern: split `solver/` into focused top-level directories under `dgfem/`,
matching the existing flat, one-level convention (`basis/`, `boundary/`, `core/`, `weak_forms/`,
`utils/`), and mirror the split in `tests/`.

The reorg is purely mechanical (move + fix include paths + fix CMake lists) — no code logic
changes. Because `dgfem/CMakeLists.txt` builds the library via `file(GLOB_RECURSE src/*.cpp)`,
the main library target needs zero CMake changes; only `tests/CMakeLists.txt` (which lists test
files explicitly) needs updating.

## New directory layout

| New dir (include + src) | Files moving in |
|---|---|
| `solver/` (unchanged location, pruned) | `dg_solver.hpp`, `assembler.hpp/.cpp`, `solver_base.cpp`, `compressible_solver_base.cpp`, `euler_solver.cpp`, `navier_stokes_solver.cpp`, `laplace_solver.cpp`, `advection_solver.cpp` |
| `time_integration/` | `time_integrator_base.hpp/.cpp`, `time_stepping.hpp/.cpp`, `newton_time_integrator.hpp/.cpp`, `point_implicit_time_integrator.hpp/.cpp`, `timestep_controller_base.hpp/.cpp`, `cfl_ramping_policy.hpp/.cpp` |
| `reconstruction/` | `reconstruction_technique_base.hpp`, `minmod_reconstruction.hpp/.cpp`, `weno_reconstruction.hpp/.cpp`, `troubled_cell_indicator_base.hpp/.cpp`, `persson_peraire_indicator.hpp/.cpp`, `basis_mode_map.hpp` |
| `diagnostics/` | `channel_flow_diagnostics.hpp/.cpp`, `dns_reference_data.hpp/.cpp`, `wall_distance.hpp/.cpp`, `convergence_analysis.hpp/.cpp` |
| `eigensystems/` | `flux_eigensystem_base.hpp`, `euler_eigensystem.hpp/.cpp` |
| `connectivity/` | `neighbor_connectivity.hpp/.cpp`, `dof_coloring.hpp/.cpp` |
| `dgfem/` top level (alongside `kokkos_math.hpp`) | `trilinos_types.hpp/.cpp` — foundational Tpetra type aliases, not solver-specific |
| `weak_forms/` | `weak_form.hpp` — this file is already just a backward-compat shim re-including headers from `weak_forms/`; it belongs there, not in `solver/` |

Each new directory gets created under both `dgfem/include/dgfem/<dir>/` and `dgfem/src/<dir>/`.

## Test directory mirror (`dgfem/tests/`)

Move only the unit tests whose primary subject is one of the moved files. Leave in
`tests/solver/` everything that's a physics/weak-formulation test or a full-pipeline integration
test (these were already living alongside solver/ tests before this change and aren't part of
what's being split):

| New test dir | Files moving in |
|---|---|
| `tests/time_integration/` | `newton_time_integrator_test.cpp`, `point_implicit_time_integrator_test.cpp`, `cfl_ramping_policy_test.cpp`, `local_stability_rate_test.cpp` |
| `tests/reconstruction/` | `basis_mode_map_test.cpp`, `reconstruction_technique_test.cpp`, `troubled_cell_indicator_test.cpp`, `compressible_dg_solver_limiter_test.cpp` |
| `tests/diagnostics/` | `channel_flow_diagnostics_test.cpp`, `dns_reference_data_test.cpp`, `wall_distance_test.cpp`, `convergence_analysis_test.cpp` |
| `tests/eigensystems/` | `euler_eigensystem_test.cpp` |
| `tests/connectivity/` | `neighbor_connectivity_test.cpp`, `dof_coloring_test.cpp` |
| `tests/solver/` (stays) | `assembler_test.cpp`, `weak_form_test.cpp`, `dg_solver_test.cpp`, `convergence_test.cpp`, `p_convergence_test.cpp`, `time_dependent_test.cpp`, `n_vars_generalization_test.cpp`, `compressible_blasius_accuracy_test.cpp`, `navier_stokes_weak_formulation_test.cpp`, `shear_flow_accuracy_test.cpp`, `sod_shock_tube_test.cpp`, `smooth_advection_limiter_test.cpp`, all `k_omega_sst_*_test.cpp`, all `spalart_allmaras_*_test.cpp`, `body_forced_*_test.cpp` |

## Execution steps

1. **Create new directories**: `mkdir -p` under both `include/dgfem/` and `src/` for
   `time_integration`, `reconstruction`, `diagnostics`, `eigensystems`, `connectivity`; and
   under `tests/` for the same four (time_integration, reconstruction, diagnostics,
   eigensystems, connectivity).

2. **Move files with `git mv`** (preserves history) according to the tables above — headers,
   sources, and the selected test files. `trilinos_types.hpp/.cpp` moves to `include/dgfem/` and
   `src/` top level; `weak_form.hpp` moves to `include/dgfem/weak_forms/`.

3. **Repo-wide include path rewrite.** Every consumer includes these headers as
   `dgfem/solver/<name>.hpp` in both quoted (`"..."`, used in `src/`) and angle-bracket
   (`<...>`, used in `tests/`) forms — confirmed via repo-wide grep, touching ~25 example files,
   ~35 test files, and all `src/` files. For each moved header, run a repo-wide
   search/replace of `dgfem/solver/<name>.hpp` → `dgfem/<new_dir>/<name>.hpp` (or
   `dgfem/<name>.hpp` for `trilinos_types.hpp`, `dgfem/weak_forms/weak_form.hpp` for the shim),
   across `dgfem/src/`, `dgfem/include/`, `dgfem/tests/`, `dgfem/examples/` (including
   `examples/archive/`). Do this per-file (not a blanket `solver/` → `x/` rename) since
   different files move to different destinations.

4. **Update `dgfem/tests/CMakeLists.txt`**: rewrite the explicit file list so each moved test
   file's path reflects its new directory (e.g. `solver/newton_time_integrator_test.cpp` →
   `time_integration/newton_time_integrator_test.cpp`).

5. **Check `dgfem/examples/CMakeLists.txt`** for any explicit path references that need
   updating (currently it only references example `.cpp` files by their own names, not solver/
   headers directly, so likely no change needed — verify during execution).

6. **Verify the build end-to-end**: configure + build the `dgfem` library and `dgfem_tests`
   target, then run `ctest` (or the `dgfem_tests` binary) to confirm every moved test still
   compiles, links, and passes. Grep for any leftover `dgfem/solver/` includes referencing
   files that no longer live there, to catch anything the rewrite missed.
