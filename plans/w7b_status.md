# W7b status: steady SST MMS rates (handover)

Worktree `/Users/florentdistree/Documents/Uni/dgfem-wt-B-steady`, branch `w7b/mms-rates`
(branched from `aeabfb2`, not pushed, not merged). CMake root `dgfem/`, Ninja+ccache build in
`build/`. Outputs (gitignored) under
`/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/output/verification/sst_mms/`
(written `$O` below).

**Bottom line:** the steady MMS harness, sweeps, plots and fast gtests are done. Verification
did **not** pass at p = 2: at even p the k/omega rates are ~p instead of p+1, and in the coupled
Gate 5 the p = 2 rates are ~2.2 and the p = 1 rho / rho E rates fall with h. Production code was
not changed (W7b rule). The cause is not established.

## Where W7b stopped

- Last code commit before this document: `cb34456` (item 8). This document is committed alone
  on top of it.
- The tree was clean at that point (`git status --short` empty). No runs are in progress.
- Full ctest at `cb34456`: 581/581 passed, 3 disabled (not run), 72.7 s total.

## Items 1-8

| Item | Status | Commits | Evidence |
|---|---|---|---|
| 1 MMS strong form vs finite differences | done | 7a0da78 | `tests/turbulence/sst_manufactured_solution_test.cpp` / source-check test |
| 2 Steady MMS, explicit SSPRK3 local pseudo-time march | done | 6b9f9a1 | `SteadyMarchConvergesAndItsErrorIsIndependentOfPseudoTimeStep` |
| 3 Gate 3 rates, k-only / omega-only, p=1-3, >=4 meshes, log-omega and rho-omega | done; p = 2 below target | 60b5cd8, d386bda, 4ceadb0 | `$O/gate3/`, `$O/gate3_convergence.png`, `$O/rates.csv` |
| 4 Gate 5 rates, six variables, p=1-3, both formulations | done; target rates not met | 4ceadb0 | `$O/gate5/`, `$O/gate5_convergence_{log,rho}.png`, `$O/rates.csv` |
| 5 Periodic conservation with a non-constant state | done | f108be2 | `Gate5Periodic*` tests |
| 6 Full-residual mu_t -> 0 with walls and far fields | done | 9a41c90 | `Gate5MuTZeroFullResidualEqualsLaminarWithWallsAndFarFields` |
| 7 Fast rate gtests | done: 8 enabled, 3 disabled known failures | 4ceadb0 | `tests/turbulence/sst_manufactured_solution_test.cpp` |
| 8 Outputs + Gate 3/5 rows in `plans/komega_sst_dgfem_research.md` | done | cb34456 | `$O/rates.csv`, PNGs, VTK, plan rows 3 and 5 |

Harness changes (diagnostics/driver only, commit 60b5cd8 and d386bda):
- `l2_errors` integrates on a (p+3)^2 Gauss rule mapped per element. On the solver's (p+1)^2
  rule the L2 projection interpolates the exact solution for tensor Q_p, hiding its error.
- Iteration-error estimate `iteration_error_ratio` = max over evolved columns of
  `d rho/(1-rho) / ||U_h - U||` (d = change of U per check, rho = worst ratio of successive
  changes over 3 intervals). On a 1e-10-converged run it was 1-4x above the true remaining
  change at every check (conservative).
- Stop: residual r <= 1e-10, or iteration error <= `iteration_error_fraction` (sweeps: 1e-5) of
  the discretisation error for 3 consecutive checks; plateau stop only once r <= 1e-6.
- Error VTK also carries `k_h` and `log_omega_h` / `omega_h`.
- Test/diagnostic switches (defaults = original case): `test_omit_gradient_term`,
  `rho_amplitude`, `velocity_amplitude`, `linear_velocity`; driver keys `omit_grad`, `rho_amp`,
  `vel_amp`, `linear_velocity`, `penalty`, `iter_frac`.

Case (driver defaults): unit square, distortion 0.08, notional wall at y = -0.3 (F1 spans
~0.01..1), mu = 1e-3, k0 = 0.04, omega0 = 5 (mu_t/mu ~ 7-9), SIPG prefactor 5, cfl 0.8.

## Rate tables (rates between consecutive meshes; last value = final pair)

Gate 3 (log-omega and rho-omega identical to 2 decimals unless shown):

| Case | p=1, n=4,8,12,16 | p=2, n=4,8,12,16 | p=3, n=3,4,6,8 |
|---|---|---|---|
| k alone (err k) | 2.18 2.08 2.04 | 1.89 1.98 2.00 | 3.91 4.14 4.14 (log n=12: 4.15) |
| omega alone, log (err ln omega) | 2.24 2.14 2.08 | 1.92 1.97 2.00 | 3.88 3.68 4.03 |
| omega alone, rho (err omega) | 2.17 2.09 2.04 | 1.92 1.97 2.00 | 3.95 3.81 4.09 |

Gate 5, all six variables (log path; rho path identical except rho phi5 in brackets):

| Column | p=1, n=4,8,12,16 | p=2, n=4,6,8,12 | p=3, n=3,4,6,8 |
|---|---|---|---|
| rho | 1.98 1.75 1.58 | 2.03 2.17 2.30 | 3.27 3.48 3.43 |
| rho u | 2.06 2.01 1.95 | 2.36 2.33 2.32 | 3.50 3.94 3.98 |
| rho v | 2.09 2.06 2.04 | 2.73 2.78 2.79 | 3.69 4.10 4.14 |
| rho E | 1.89 1.73 1.64 | 2.29 2.33 2.37 | 3.22 3.74 3.78 |
| rho k | 1.79 1.83 1.86 | 2.15 2.18 2.20 | 3.64 4.10 3.79 |
| rho phi5 | 1.92 1.82 1.74 (1.99 1.89 1.82) | 2.28 2.29 2.29 | 3.45 3.37 3.51 (3.70 3.51 3.65) |

Iteration vs discretisation error (estimated ratio, worst per group):
- Gate 3: all runs converged; <= 9.3e-6.
- Gate 5: several fine meshes stopped on the plateau at r ~ 1e-6 (`plateau` = 1 in
  `rates.csv`): p = 1 <= 7.6e-5, p = 2 <= 1.9e-5, p = 3 <= 1.1e-4.
- No sweep point was dropped. Longest runs: Gate 3 k log p=3 n=12 444 s; Gate 5 p=2 n=12
  460 s (log) / 396 s (rho); Gate 5 p=3 n=8 354 s / 341 s. n > 16 (p=1), n > 12-16 (p=2), and
  Gate 5 p=3 n > 8 do not fit the 10-minute cap with the explicit march.

## Even-p rate loss

Symptoms:
- Gate 3 p = 2: k and omega errors converge at ~2 (both formulations, identical numbers), while
  the frozen mean columns (projection) converge at 3 and p = 1, 3 are optimal.
- Diagnostic p = 4 (k alone): 3.30, 3.73 (n = 2,3,4); with uniform density 3.42, 3.93.
  Coarse meshes only, so p = 4 is weak evidence either way.
- Gate 5 p = 2: 2.15-2.37 for all columns but rho v (2.79). Gate 5 p = 1 rho / rho E rates
  fall with h (1.58 / 1.64 on 12->16). Gate 5 p = 3 rho stays ~3.4.

Experiments (k alone, log path, p = 2 unless noted; all in `$O/diag/`):

| File | Change | err_k | Rates |
|---|---|---|---|
| `d0_k_log_p2.csv` | distortion 0 | 1.07e-4, 2.87e-5 | 1.90 |
| `mu1e-2_k_log_p2.csv` | mu = 1e-2 | 9.60e-5, 2.55e-5 | 1.91 |
| `mu1e-4_k_log_p2.csv` | mu = 1e-4 | 1.06e-4, 2.85e-5 | 1.89 |
| `pen20_k_log_p2.csv` | SIPG prefactor 20 | 1.01e-4, 2.84e-5 | 1.83 |
| `wall3_k_log_p2.csv` | wall offset 3 (F1 ~ 0 everywhere) | 1.04e-4, 2.81e-5 | 1.89 |
| `rho0_k_log_p2.csv` | uniform density | n=4,8,12 | 1.90 1.98 |
| `vel0_k_log_p2.csv` | uniform velocity | 1.43e-5, 1.85e-6, 5.00e-7 | 2.95 3.22 |
| `linvel_k_log_p2.csv` | linear velocity (constant strain, exact projection) | n=2..12 | 2.95 2.79 2.89 3.11 3.21 |
| `vel0_all_log_p2.csv` | Gate 5, uniform mean velocity | n=4,8 | rho 3.32, rho u 2.82, rho v 3.16, rho E 2.69, rho k 3.03, rho phi5 2.94 |
| `k_log_p4.csv`, `rho0_k_log_p4.csv` | p = 4 | n=2,3,4 | 3.30 3.73 / 3.42 3.93 |
| `omit_w_log_p1.csv`, `omit_w_log_p3.csv` | negative control (no Gamma_w |grad lw|^2) | see below | |

The p = 2 error is ~7x larger with the sinusoidal velocity than with a linear one at n = 4.
In the p = 2 error VTK (`$O/gate3/err_k_only_log_p2_n*.vtk`, field `err_k`) the error is
largest in the interior/right half, with the nodal maximum on element-edge lines (e.g. (0.81,
0.5) at n = 16). That is a nodal-value observation only; it is not a proof that the error is an
interface effect.

Hypotheses (not confirmed; confidence low-moderate):
1. **Velocity-gradient consistency.** Closure/source terms (P_k strain, SST limiter
   a1 k / max(a1 omega, S F2), production limiter) use the element-wise (broken) gradient of the
   projected velocity. Its error is O(h^p). At odd p it may cancel between neighbours, at even p
   not. A uniform or linear velocity removes both the strain error and the problem, which is
   consistent with this. A lifted (BR2) gradient of velocity would be the fix to try.
2. **Discrete mass flux of the frozen mean.** The rho k / rho phi5 advective flux is the
   continuity Rusanov mass flux times the upwinded specific scalar (R1). For a frozen projected
   mean that flux is not discretely divergence-consistent with the exact rho u used by the
   forcing; the mismatch vanishes when the velocity is exactly representable. The linear/uniform
   velocity experiments do NOT distinguish 1 from 2 (both vanish). The uniform-density run does
   not remove it, so it is not purely a density effect.
Neither explains alone why Gate 5 p = 1 rho / rho E degrade; that may be a third issue.

Disabled tests (fail when run with `--gtest_also_run_disabled_tests`):
- `SSTManufacturedSolutionTest.DISABLED_Gate3KAloneLogOmegaP2RateIsOptimal` (rate 1.89)
- `SSTManufacturedSolutionTest.DISABLED_Gate3LogOmegaAloneP2RateIsOptimal` (rate 1.92)
- `SSTManufacturedSolutionTest.DISABLED_Gate5AllSixVariablesLogOmegaP2RateIsOptimal`
  (rates 2.09-2.75)

## Weaknesses of the fast tests

- `Gate5AllSixVariables{Log,Rho}OmegaP1` check only n = 4 -> 8 (rates 1.79-2.09 pass the 1.7
  threshold). The decline of rho / rho E on finer meshes (1.58 / 1.64 on 12 -> 16) is only
  visible in the sweep; no fast test catches it.
- Missing-term detection: the Gamma_w |grad lw|^2 term is ~0.5% of the omega source for this
  solution. At p = 1 it is NOT detected on n <= 8 (errors 8.8e-3, 1.6e-3 vs 9.2e-3, 1.9e-3
  correct; rate 2.44); it shows only at n = 16 (8.1e-4 vs 4.5e-4). The test therefore uses p = 3
  on n = 3 -> 4 (floor 1.06e-3, 1.02e-3, rate 0.13, vs 3.39e-5 correct). Smaller wrong terms
  would still pass; a solution with stronger |grad ln omega| would make it sharper.
- The p = 3 fast tests use n = 3 -> 4 (rates 3.91 / 3.95); the sweep shows 4.1 later, so they
  sit at the edge of the asymptotic range.
- `Gate3KAloneP2IsOptimalWithAnExactlyProjectedVelocity` (n = 3 -> 6, rate 2.85) is a control
  that shows the harness can see p+1 at p = 2; it does not test the default case.
- The references in the tests are 2% bands on this machine's sweep values; a legitimate change
  of the discretisation will need them regenerated.

## Next steps (priority order)

1. **Separate hypotheses 1 and 2 without a long run.** Add a test-only switch in the
   diagnostics wrapper (not production) that evaluates the Gate 3 truncation residual of the
   projected exact solution, `||M^-1 R_h(Pi U)||`, split into volume source, volume flux and face
   terms, for n = 4, 8, 16 at p = 2 and p = 3. The term whose rate drops to p at even p is the
   culprit. Alternative quick check: a linear velocity plus a sinusoidal density
   (`linear_velocity=1`, default `rho_amp`) keeps the strain exact but not the mass flux.
   Command pattern (run from a directory two levels deep, capped):
   `perl ~/Documents/Uni/dgfem-orchestrator-files/timeout 600 build/examples/sst_mms_study $O/diag case=k_only variable=log order=2 cells=4,8,12 linear_velocity=1 tag=<tag> tol=1e-10 iter_frac=1e-5 check=25 vtk=0`
   (the scratch wrapper used for the sweeps did exactly this plus `vtk=1 max_seconds=560`).
2. **If hypothesis 1:** a production change (lifted velocity gradient in the SST closure) is a
   new wave with its own review; then enable the three disabled tests.
3. **Gate 5 p = 1 rho / rho E decline:** look at `$O/gate5/err_all_log_p1_n16.vtk`, fields
   `err_rho`, `err_rho_E`: check whether the error concentrates at the far-field boundaries
   (boundary treatment of the coupled state) or the interior.
4. Faster steady solver (validated W5b implicit) to extend meshes (p = 1 n = 32, p = 2 n = 16
   for Gate 5, p = 3 n = 12) once it is validated; do not rely on it before.
5. Regenerate `rates.csv` / PNGs after any change:
   `/opt/homebrew/bin/python3.13 dgfem/examples/verification/plot_sst_mms.py $O`.

## What the user should look at by eye

- `$O/gate3_convergence.png`: p = 2 (red) curves parallel to slope 2, not the dotted p+1 line;
  p = 1 and 3 on their lines.
- `$O/gate5_convergence_log.png` and `_rho.png`: rho and rho E at p = 1 bending away from slope
  2; p = 2 all columns ~2.2-2.4.
- `$O/gate3/err_k_only_log_p2_n16.vtk`, field `err_k` (and `k_h` for the solution): where the
  p = 2 error sits. Compare with `err_k_only_log_p3_n8.vtk` (optimal case).
- `$O/gate3/err_omega_only_log_p2_n16.vtk`, field `err_log_omega`.
- `$O/gate5/err_all_log_p1_n16.vtk`, fields `err_rho`, `err_rho_E`, and `F1`, `mu_t_over_mu`
  for the closure ranges.
- `$O/rates.csv`: every point (converged/plateau flags, final residual, iteration ratio, time).
