# Investigation: isothermal wall BC + total-stress-linearity diagnostic fix — RESOLVED

## Status

All three changes landed and are verified. The original ~9% total-stress-linearity deviation
(present across k-omega SST raw-omega, log-omega, AND Spalart-Allmaras -- i.e. shared
infrastructure, not a per-model bug) is now understood in full:

1. **Isothermal wall boundary condition** — DONE, verified.
2. **`compute_total_stress_linearity`'s finite-difference gradient replaced with a DG-native
   gradient reconstruction** — DONE, verified. Took the converged deviation from 8.71% to 1.74%.
3. **h-refinement check on the remaining ~1.7% deviation** — DONE, verified. At half the mesh
   spacing (dx 0.0125 -> 0.00625) the deviation dropped to 0.554% and now PASSES the diagnostic's
   own 1% threshold outright. Confirms the residual 1.7% was genuine discretization error from
   the coarse order-1 mesh, not a persistent conservation defect.

## Context

The turbulence-validation methodology (Opus consultation, earlier this session) flagged
`compute_total_stress_linearity`'s persistent ~6-12% deviation as the highest-priority open lead:
for fully-developed, homogeneous-in-x channel flow, `(mu+mu_t)*du/dy` must be *exactly* linear
from wall to centerline — `tau_wall*(1 - y/delta)` — independent of turbulence closure. This
check failed at roughly the same magnitude across both k-omega SST variants (raw-omega and
log-omega) and, after implementing Spalart-Allmaras as a completely independent turbulence model
this session, SA too (~9%) — strong evidence the defect was shared infrastructure, not a
per-model bug.

## Change 1: isothermal wall BC

**Problem**: `NO_SLIP_WALL` was implicitly adiabatic — velocity enforced, but the energy
equation's wall penalty was hardcoded to zero (`penalty[3] = 0.0` in
`NavierStokesWeakFormulation::viscous_boundary_face_residual`, `dgfem/src/weak_forms/
navier_stokes_weak_formulation.cpp`). Under the constant volumetric body force used to drive the
periodic channel-flow validation cases, this has no heat sink to balance the `force_x*u`
mechanical-work source, so mean energy drifts secularly and the residual never truly settles.

**Fix**: `BoundaryConditionEuler` (`dgfem/include/dgfem/boundary/conditions.hpp`) gained an
opt-in `set_isothermal_wall_temperature(double T)` / `get_isothermal_wall_temperature() ->
std::optional<double>`, unset by default (zero behavior change for every existing caller). When
set, the energy row's SIPG penalty targets `rho_bc*R*T_wall + wall_kinetic_energy` instead of
being zeroed. `NavierStokesWeakFormulation` gained a `get_gas_constant()` accessor to compute the
target. Wired into `pipe_gt1_sa_turbulent_example.cpp`, `turbulent_channel_flow_example.cpp`, and
`pipe_gt1_turbulent_example.cpp`, targeting the same reference temperature already implied by
each file's wall/IC state (`T = p/(rho*R) = 1.0`).

**Verified** (SA case, Re_tau=180, converged 600k-step run):

| metric | adiabatic (old default) | isothermal |
| --- | --- | --- |
| Residual decay | Stalled | **Exponential** (r2=0.935) |
| Wall shear rel. error | 0.41% (loose PASS) | **0.11%** (PASS) |
| DNS sublayer error | 1.54% | 0.21% |
| DNS log/outer error | 2.92% | 4.61% (still PASS, <5%) |

Tests: `NoSlipWallDefaultAdiabaticGivesZeroEnergyPenalty`,
`NoSlipWallIsothermalTemperatureDrivesEnergyPenaltyToHandDerivedTarget`
(`dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp`).

## Change 2: DG-native gradient replaces finite-difference in the stress-linearity diagnostic

**Root cause of the ~9% deviation**: `compute_total_stress_linearity` (and two sibling
diagnostics, `compute_turbulence_structure_diagnostics`'s Bradshaw ratio and
`compute_sa_turbulence_diagnostics`'s mu_t sanity check) estimated `du/dy` via a **centered
finite difference across neighboring cells' averaged u values** —
`(profile[i+1].u - profile[i-1].u) / (y[i+1]-y[i-1])`. Two compounding, curvature-proportional
`O(h^2)` error sources stack there, both worst in the near-wall sublayer (highest curvature):
the cell-average-vs-pointwise bias (same mechanism as the earlier laminar h-refinement fix, see
`compare_profile_to_analytic_laminar`'s `cell_height` correction) and the FD stencil's own
truncation error.

**Confirmed via instrumented per-point debug output** before implementing the fix: deviation
ran ~7-8% at the first few near-wall points, decaying smoothly to <0.1% by mid-channel — the
signature of truncation error concentrated where curvature is largest, not a uniform
conservation defect.

**Fix**: added `ChannelProfilePoint::dudy`, computed in `extract_channel_profile`
(`dgfem/src/solver/channel_flow_diagnostics.cpp`) directly from the DG solution's own polynomial
coefficients — ALL basis modes, not just mode 0 — via the quotient rule
`d(u)/dy = (d(rho*u)/dy - u*d(rho)/dy) / rho`, evaluated at each volume quadrature point using
the same `dphi_dx_vol`/Jacobian machinery `NavierStokesWeakFormulation::
compute_primitive_gradients` already uses internally for the real viscous flux, and averaged
over the cell with the true physical quadrature weight
(`quad->weights(q) * std::abs(J_det(q,0))` — matches `accumulate_volume_residual`'s own
convention exactly, `dgfem/include/dgfem/weak_forms/quadrature_loop.hpp`). No cross-cell
dependency at all, so every profile point is now checkable (the old FD had to skip the first/
last point; the loop bounds in all three consuming functions were widened accordingly).

**Verified — converged (600k-step) SA case, apples-to-apples comparison**:

| metric | old FD-based diagnostic | new DG-gradient diagnostic |
| --- | --- | --- |
| Total-stress linearity max_rel_deviation | **8.71%** (FAIL) | **1.74%** (FAIL, but ~5x closer to the 1% pass threshold) |
| n_points_checked | 39 | 40 (endpoints now included) |

Per-point breakdown (150k-step run, matching data) confirms the max (1.83% at that step count)
sits at a point that was *already* inside the old FD's checked range, not one of the two newly
included endpoints — the two new points (wall cell, centerline cell) show some of the *smallest*
deviations (1.29% and 0.014%). So the improvement is a real reduction at an already-measured
point, not a range-widening artifact.

Tests: `ExtractChannelProfileRecoversExactDGGradientForLinearField` (new — projects an exactly
linear conserved field via `project_initial_condition`, confirms `dudy` recovers the known slope
to `1e-9`), plus every existing synthetic-profile test in `channel_flow_diagnostics_test.cpp`
updated to set `dudy` explicitly (analytically, not via FD) since it's no longer computed
internally from neighboring `u` values.

## Change 3: h-refinement check — resolved, genuine discretization error

The converged 1.74% (dx=0.0125) was still above the diagnostic's own 1% pass threshold. Two
explanations were on the table: genuine discretization error from the coarse order-1 mesh
(y1+~2.25), which should shrink with refinement; or a smaller real defect previously masked by
the much larger FD artifact, which would not.

Added a `--dx` CLI override to `pipe_gt1_sa_turbulent_example.cpp` (previously hardcoded
`constexpr double dx = 0.0125`) and re-ran at `--dx 0.00625` (half spacing, ~2x the elements in
y), 600k steps:

| dx | total-stress linearity max_rel_deviation | verdict |
| --- | --- | --- |
| 0.0125 | 1.74% | FAIL |
| 0.00625 | **0.554%** | **PASS (<1%)** |

A ~3.1x drop for a 2x mesh refinement (this run also hadn't fully converged in 600k steps at the
finer resolution -- residual decay PowerLaw not Exponential, wall shear rel_error 0.82% -- so the
true asymptotic rate is likely even better than this). Confirms the residual 1.74% at dx=0.0125
is genuine discretization error, not a persistent conservation defect. **Investigation closed.**

## Files changed

- `dgfem/include/dgfem/boundary/conditions.hpp`, `dgfem/include/dgfem/weak_forms/
  navier_stokes_weak_formulation.hpp`, `dgfem/src/weak_forms/navier_stokes_weak_formulation.cpp`
  — isothermal wall BC.
- `dgfem/examples/pipe_gt1_sa_turbulent_example.cpp`,
  `dgfem/examples/turbulent_channel_flow_example.cpp`,
  `dgfem/examples/pipe_gt1_turbulent_example.cpp` — wired isothermal wall in by default; SA
  example also gained the `--dx` override for the refinement check.
- `dgfem/include/dgfem/solver/channel_flow_diagnostics.hpp`,
  `dgfem/src/solver/channel_flow_diagnostics.cpp` — `ChannelProfilePoint::dudy`,
  DG-gradient reconstruction, all three FD call sites switched over.
- `dgfem/tests/solver/navier_stokes_weak_formulation_test.cpp`,
  `dgfem/tests/solver/channel_flow_diagnostics_test.cpp` — new/updated tests per above.

Full `ctest` regression gate: 386/387 passing throughout (the one pre-existing, unrelated
failure — `NavierStokesWeakFormulationTest.DetectsDivergenceFromNonFiniteState` — is untouched
by any of this).

The temporary `DGFEM_STRESS_DEBUG`-gated per-point debug print used during this investigation
(added twice: once for the FD version, once for the DG-gradient version) has been removed from
`compute_total_stress_linearity` now that the investigation is closed.
