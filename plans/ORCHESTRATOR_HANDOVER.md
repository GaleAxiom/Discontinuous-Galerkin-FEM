# Orchestrator handover: DG-FEM solver-correctness and SST completion

Written 2026-09-26 by the previous orchestrator session, for the next one. You play the same
role: you coordinate subagents, review their results, merge, and report to the user. The user
checks physics visually in ParaView or by looking at plots. Read this whole file first, then
`plans/sst_completion_plan.md`. **Its "Progress tracker" table is the single source of truth** for status, branches, commits, evidence and blockers. Sections 4–5 below are history; update the tracker, not this file, on every merge, agent result or user decision.

**Never run two orchestrator sessions at once.** On 2026-09-26 a paused session resumed and re-launched agents on top of a peer session's work. Before acting, check `git log`, the reflogs and the tracker for work done elsewhere.

## 1. Goal
Make every solver in this C++20/Trilinos high-order DG code **demonstrably correct**, with a test
that fails before each fix and passes after it, plus convergence-rate evidence. Then bring the
k-ω SST RANS model to a validated state:
- channel flow against an exact 1D reference and DNS data
- then the NASA TMR flat plate

## 2. Repo, branches and worktrees
- Repo: `~/Documents/Uni/Discontinuous-Galerkin-FEM`. The CMake root is `dgfem/`.
- Build: `build/` (Release, Makefiles, with Trilinos from `~/trilinos-install`). `ctest --test-dir build -j6`.
- **Active branch `SA`** @ `96bd41c` or later. It is about 30 commits ahead of `origin/SA` and **not pushed**. Pushing needs the user's explicit OK every time; they approved it once, earlier.
  - The branch name is historical: Spalart-Allmaras was deleted in `952da26`, and `SA` now carries the SST work.
  - `main` has not moved since 2025-10. CI only triggers on `main`, and the CI Docker image lacks Trilinos, so CI is effectively dead.
- Worktrees, each with its own `build/` (Ninja + ccache):

  | Path | Branch | State |
  |---|---|---|
  | `../dgfem-wt-A-transient` | `fix/A-transient` | merged, idle |
  | `../dgfem-wt-B-steady` | `fix/B-steady` | merged, idle |
  | `../dgfem-wt-C-sst` | `fix/sst-penalty-stability` | **in progress** (see §5) |
- Configure a new worktree build with:
  `cmake -S dgfem -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=/Users/florentdistree/trilinos-install -DCMAKE_CXX_COMPILER_LAUNCHER=ccache`
- Untracked on `SA`: `plans/sst_completion_plan.md` and this file. Commit both when convenient.

## 3. User's working rules (must follow and pass on to every subagent)
1. **Delegate work to subagents**, running several in parallel only when they don't edit the same files. Each agent gets its own worktree and branch. You review the result and merge it.
2. **Some runs are very long.** Every build, test or example run goes in the background with a **hard 10-minute cap**. If a run hits the cap, shrink it or report it; never wait longer.
3. **Never run the existing long examples** (couette, pipe, euler_vortex, acoustic, advection, …) unless the user asks for it. The user asked once, and they were all run; see §4.
4. **The user judges physics visually.** Agents write before/after VTK or PNG output to `output/verification/<case>/{before,after}/` (gitignored), report the numbers, and **never declare a physics fix correct themselves**. Merge only after the user says the results look good.
5. Each fix gets its own commit, with the test written first, ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
6. `git commit --no-verify` **is approved.** The pre-commit clang-tidy hook breaks on Kokkos headers. Run `/Library/Developer/CommandLineTools/usr/bin/clang-format -i` by hand first. Fixing the hook is on the cleanup list.

## 4. What has been done
**Audits** of the steady, transient and SST solvers found about 15 confirmed bugs, all now fixed and merged into `SA`. Every one has a test that fails before its fix and passes after:
- **B (steady):**
  - S1: the advection-diffusion inflow sign.
  - S2: the periodic-face bookkeeping, plus dropped seam faces on 2-cell-wide meshes.
  - S4: the Laplace source used a signed J_det.
  - S5: Gauss–Legendre nodes by Newton iteration, and a Duffy triangle rule, giving exact quadrature for p = 1–10.
  - The YamlConfig temp-file collision.
- **A (transient):**
  - T1: `compute_max_physical_step` counted ρ twice, which froze SSPRK3.
  - T2: the last step is clipped so runs end exactly at T_final.
  - T3: time-accurate runs reject and halve dt instead of silently shrinking the stage.
  - T4: unconverged Newton steps are rejected, and `solve_to_steady_state` flags `reached_max_steps`.
  - T5: all `BoundaryConditionEuler` values are **primitive (ρ,u,v,p)**.
  - T6: the Rusanov flux throws `NonPhysicalStateError` on a negative pressure.
- **C (SST):**
  - K1: β\* in the k Jacobian.
  - K2: inflow callbacks used on inflow faces, interior trace otherwise, zero Neumann data allowed, and a new `sst_boundary_test`.
  - K3: the wall-distance field is required, with a floor of 1e-8, and `diagnostics/wall_distance.hpp` was restored.
  - K4: admissibility also checks face traces.

**SST decaying homogeneous turbulence**: example `examples/turbulence/sst_decaying_turbulence.*`, a gtest, and the plot `output/verification/sst_decaying_turbulence/sst_decay.png`.
- SSPRK3 matches the analytic k(t) and ω(t) to about 1e-6 at order 3.0.
- The point-implicit path is first order, by design.
- F1=1 (β₁) and F1=0 (β₂) are both verified. This closes the Gate-3 "analytic source decay" item.

**Examples run on the merged `SA`** (outputs in `output/examples_run/<name>/`; `euler_vortex` is in `output/verification/euler_vortex_example/`):
- All exited with code 0, except `acoustic_wave_test`, which hit the 10-minute cap during its 3rd (coarse) test.
- Couette and shear flow: errors of 1e-8 or less.
- Laplace `convergence_test`: optimal h-rates, L2 ≈ p+1 (1.90, 3.10, 4.06, 5.25, 5.79) and H1 ≈ p.
- The vortex core is advected exactly.
- **The pipe example now reports "NOT converged"**: its absolute tolerance of 1e-12 is unreachable, and the residual plateaus around 2e-7. That was always true; T4 now makes it visible.
- **Gotcha:** several examples hard-code `../../output/`, so run them from a directory two levels down.

The full suite passed 491/491 on `SA` @ `7281199`.

## 5. In flight when this was written
0. **UPDATE:** the penalty/stability work is **merged** (`96bd41c`; 493/493 tests).
   - dt_crit improved up to 2.54× at high μt.
   - `max_stable_dt` is within 10% of the measured limit; use cfl ≤ 0.8.
   - Next up: Wave 2 (worktree `dgfem-wt-A-transient`, branch `wave2/sipg`) and W3a (worktree `dgfem-wt-B-steady`, branch `w3a/tmr-alignment`), in parallel.
1. **Penalty and stability agent (historical)** (worktree `dgfem-wt-C-sst`, branch `fix/sst-penalty-stability`). It had committed `f21e057`, a dt_crit bisection harness, and `bd5c441`, per-equation turbulent penalty scales.
   - **The finding it addresses:** in the decaying-turbulence case with k0=1 (μt=10μ), SSPRK3 goes unstable at dt=0.0025, about 10× below the laminar viscous-rate estimate.
   - **Suspected cause:** `sst_coupled_residual.cpp:214`, `penalty_scale = max(mu_t, kappa_t)`. κt ≈ 3.9 μt is applied to *every* equation, including momentum, and to ρE jumps rather than T.
   - **Also:** `SSTCoupledSolver` has no stable-dt estimate at all.
   - **Tasks:** measure, fix the penalty, add `max_stable_dt`, re-measure.
   - **Expected output:** `output/verification/sst_stability/{before,after}/*.csv`, `dt_crit.png`, and a regenerated `sst_decay.png`.
   - If its report never reached you, inspect that branch and output directly. Then **show the user both PNGs before merging**.
2. **Plan review: DONE.** Its findings are already folded into `plans/sst_completion_plan.md` rev. 2:
   - The TMR flat-plate data is SST-Vm, not SST, so a production-form switch is needed.
   - **The code's production limiter is the SST-2003 form.** It uses 10β\* and feeds the limited P into ω (`sst_frozen_mean_model.cpp:91-98`), whereas TMR SST uses 20β\* in the k equation only. Verified in code. γ is also rounded (`.hpp:80-81`).
   - A body-forced channel with adiabatic walls has no steady state, so it needs isothermal walls and the f·u work term.
   - Wall ω depends on the mesh, so Δd₁ must be defined once (D6).
   - Bassi's realizability and k̄ pieces were added to W4.
   - W5 was rescoped. The integrators are already generic in n_vars; the real costs are extracting the adjacency/retry logic and a coloured finite-difference Jacobian of about 1350 residual evaluations per Jacobian.
   - The kd-tree was cut, and the realistic flat-plate levels are 35×25 and 69×49.
   - **Open decision D7 (negative-k policy) still needs the user's answer.** The recommendation is Bassi's: clip k̄ = max(k,0) inside the closure only, never reject, count activations.

## 6. What comes next
See `plans/sst_completion_plan.md` for details.
- **Decisions D1–D5, user-approved:**
  - Model: exactly TMR "SST" (Menter 1994).
  - Log-ω (ρω̃, ω̃ = ln ω).
  - ρE excludes ρk, and −⅔ρk is dropped.
  - TMR free-stream values.
  - **No DNS runs** (the machine can't): channel validation is against an exact 1D reference plus published Lee & Moser data.
- **Order (rev. 2):**
  1. Merge the penalty fix, after the user's visual OK.
  2. Run **Wave 2** (SIPG, S3, and an isothermal wall) **in parallel with W3a** (TMR constants and limiter, the SST/SST-Vm switch, free-stream helper, frozen-mean fixes, reporting of limiter activations). They touch different files.
  3. W3b: boundary penalties and the h⊥ check.
  4. W4: log-ω, including the wall BC, realizability and the D7 policy.
  5. W5: the rescoped implicit solver.
  6. W6: the channel. The 1D Python reference (agent B) may start right after W3a.
  7. W7: the trimmed MMS gates.
  8. W8: the flat plate, using SST-Vm.
  - Waves that edit `sst_coupled_residual.cpp` (the penalty fix, W2, W3b, W4, W5) must run **strictly in sequence**.
- **Older plan still valid for the non-SST parts:** `~/.claude/plans/and-make-a-plan-modular-squirrel.md`.
  - Phase 2: convergence-rate tests for the Euler vortex, Sod, advection, graded Laplace and Poiseuille-from-rest cases; delete the tautological tests.
  - Phase 3: the suspected issues, e.g. the Laplace penalty using face length instead of h⊥.
- **Cleanup list:**
  - the broken clang-tidy hook
  - the Dockerfile lacks Trilinos and uses a missing `external/` directory
  - CI only runs on `main`
  - stale top-level `examples/`, `tests/` and `trilinos_smoke_test/` build leftovers
  - `inlet_outlet_bc`'s `aa0de37` is obsolete (the code it patched no longer exists)
  - delete the merged, stale branches (ask the user first)
  - normalise the pipe example's tolerance
  - the acoustic example's 3 sequential tests exceed 10 minutes

## 7. Environment gotchas
- **macOS has no `timeout`.** Use this perl shim, saved to your scratchpad as `timeout` and called as `perl timeout 600 <cmd>`:
  ```perl
  #!/usr/bin/perl
  my $t = shift; my $pid = fork();
  if ($pid == 0) { setpgrp(0,0); exec @ARGV or exit 127; }
  local $SIG{ALRM} = sub { kill 'TERM', -$pid; sleep 2; kill 'KILL', -$pid; print STDERR "TIMEOUT after ${t}s\n"; exit 124; };
  alarm $t; waitpid($pid,0); exit($? >> 8);
  ```
- **Python with numpy and matplotlib is only `/opt/homebrew/bin/python3.13`.** The repo `.venv` has no numpy.
- **Give each parallel agent its own scratchpad subdirectory** (A/, B/, …); a shared scratchpad caused log collisions earlier.
- **8 cores.** With 3 parallel agents, use `-j3` each.
- **The user's saved memory already records the workflow rules** (dgfem-verification-workflow) and the SST decisions (dgfem-sst-model-decisions).
