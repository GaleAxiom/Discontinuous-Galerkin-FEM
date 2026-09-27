# Orchestrator handover: DG-FEM solver correctness and k-ω SST completion

Written 2026-09-27 09:00 by orchestrator session `208529bb` for the next orchestrator. You
coordinate subagents, verify their results yourself, get an independent review, report to the
user, and merge only with the user's OK. Read this whole file, then the **Progress tracker** at the
top of `plans/sst_completion_plan.md`, which is the single source of truth.

## 0. First five minutes (do this before anything else)
1. **Check that nobody else is working.** Only one orchestrator may run at a time. Overnight on
   2026-09-26 a second tool (Codex, in the ChatGPT app, worktree `~/.codex/worktrees/w6-channel`)
   worked in parallel and merged partial work as ✅. Check `git log --format='%h %an %ad %s' SA`,
   `git worktree list`, the reflogs of the worktree branches, and
   `ps aux | grep -E "build/examples|dgfem_tests|ninja|ctest"`.
2. **Check whether the W5b and W7b agents (§4) are still alive.** They belonged to session
   `208529bb`. If that session ended, they are dead. Signs of life are new commits, changing files
   in their worktrees, and running `build/examples/...` processes under their worktree paths. If
   they are dead, **don't throw away their work**: it is committed on their branches plus
   uncommitted edits in their worktrees. Relaunch an agent on the same branch with the brief in §4,
   telling it to first inspect `git log aeabfb2..HEAD` and `git status` and continue from there.
3. Read `plans/sst_completion_plan.md` (tracker, decisions log, wave sections).

## 1. Goal
Make every solver in this C++20/Trilinos high-order DG code demonstrably correct, with a test
that fails before each fix and passes after it, plus convergence-rate evidence. Then bring the
k-ω SST RANS model to a validated state:
1. DG channel (W6-A) against the exact 1D reference (`tools/sst_channel_1d.py`) and DNS data
   (data only; the machine cannot run DNS);
2. the NASA TMR flat plate in SST-Vm (W8).

## 2. The user's rules (binding; pass the relevant ones to every subagent)
1. **Nothing goes into `SA` until it works.** "Works" means the wave's acceptance checks from the
   plan pass, not just "builds and tests are green".
2. **Every wave gets an independent read-only reviewer subagent** that audits the result against the
   wave brief item by item before you ask the user to merge. Mark partial work as 🟡 PARTIAL,
   never ✅.
3. **Write everything down** in the tracker, and commit the tracker (plans/ only) after every
   event: launch, report, review, decision, merge.
4. **Delegate to subagents.** Each gets its own worktree and branch. Run agents in parallel only
   when they edit different files.
5. **Some runs are very long.** Every build, test or run goes in the background with a **hard
   10-minute cap** (shim in §6). Never wait longer: shrink the run, split it, or report.
6. **Never run the long existing examples** (couette, pipe, euler_vortex, acoustic, advection,
   shear) unless the user asks.
7. **The user judges physics by eye.** Output goes to `output/verification/<case>/...` (gitignored)
   as PNG and VTK. Agents never call physics correct themselves. The user also asked the
   orchestrator to help judge: recompute key numbers independently (for example the independent
   TMR closure check and the independent 1D channel solver used on 2026-09-26) and explain the
   plots in plain words.
8. **Commits:** one per fix, test first. Run
   `/Library/Developer/CommandLineTools/usr/bin/clang-format -i` first, then
   `git commit --no-verify` (approved; the clang-tidy hook is broken). End every message with
   `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. **Never push without the user's
   explicit OK.**
9. The user's saved memories hold these rules as well: dgfem-verification-workflow,
   dgfem-sst-model-decisions, dgfem-plan-tracking, dgfem-commit-and-review-rules.

## 3. Repo state (2026-09-27 09:00)
- Repo: `~/Documents/Uni/Discontinuous-Galerkin-FEM`. The CMake root is `dgfem/`. The main
  checkout's `build/` uses Makefiles; the worktrees use Ninja with ccache.
- **`SA` @ `8041d12`**, about 110 commits ahead of `origin/SA`, **not pushed**. `main` is stale,
  and CI is effectively dead because the Docker image has no Trilinos.
- **The main checkout holds UNCOMMITTED W6-A validation work.** Don't commit it until W6-A is
  accepted:
  - `examples/turbulence/sst_channel.cpp` and `sst_channel_config.yaml` (modified), plus the new
    `sst_channel_re550_config.yaml`;
  - `sst_coupled_residual.{hpp,cpp}`, which gains the `channel_point_data` and
    `compute_wall_momentum_flux_diagnostic` diagnostics;
  - the new `tools/plot_sst_channel_profiles.py`.

  A backup (`w6a_uncommitted.patch` + `w6a_untracked.tgz`) is in
  `~/Documents/Uni/dgfem-orchestrator-files/`. With it, `SA` builds and passes
  569/569 tests.
- **Worktrees:**

  | Path | Branch | State |
  |---|---|---|
  | `../dgfem-wt-A-transient` | `w5b/ptc-steady` | W5b agent, in progress (§4) |
  | `../dgfem-wt-B-steady` | `w7b/mms-rates` | W7b agent, in progress (§4) |
  | `../dgfem-wt-C-sst` | `w4/logomega-spec` | merged, idle, and free for the next wave |
  | `~/.codex/worktrees/w6-channel/...` | `w6/channel` | Codex; merged as 78c1931, idle |

- A new worktree build is configured with `cmake -S dgfem -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
  -DCMAKE_PREFIX_PATH=/Users/florentdistree/trilinos-install -DCMAKE_CXX_COMPILER_LAUNCHER=ccache`.

## 4. Waves in flight
Both waves branch from `aeabfb2`. Neither is merged, and neither has had its final report or
independent review yet.

### W5b: complete the W5 implicit steady solver (`dgfem-wt-A-transient`, `w5b/ptc-steady`)
**Why it exists:** W5, merged by Codex as 9f337ae, was only partial. The audit, done 2026-09-27
by an independent reviewer, found:
- there is **no pseudo-transient continuation**: dt is fixed and only halved on failure;
- the Jacobian, the CRS pattern and the KLU symbolic factorisation are rebuilt on **every** Newton
  iteration;
- there are no normalised residuals and no steady-state stopping rule;
- the pipe example's tolerance was not fixed;
- the stall on aspect-ratio ≥ 100 meshes was not fixed;
- there is no convergence evidence.

This is why the W6 channel never converged: fixed-dt backward Euler with dt far below δ²/ν_t.

**Brief items:**
1. `pseudo_transient_newton.{hpp,cpp}`, generic in n_vars:
   - local dt from the local max stable dt × CFL0;
   - SER ramp up to about 1e8, with rejection cutting the CFL;
   - a Jacobian refresh policy;
   - reuse of the CRS pattern (`make_crs_pattern`/`fill_shifted_negative`) and of the KLU2
     symbolic factorisation;
   - optionally Ifpack2 ILU + GMRES.
2. Normalised per-equation residuals, a steady-state stopping rule, and the pipe example's
   tolerance (don't run pipe).
3. The graded-mesh stall: NS MMS at aspect ratio 118, p=2, n=8, must converge; report the rates.
4. The SST acceptance case must converge ≥ 8 orders, with residual history in
   `output/verification/sst_implicit/`, and the implicit and explicit steady states must agree.
5. Re-run `sst_stability_study` into `after_w5b/` and `dt_crit_w5b.png`, and add a test that
   measured/estimate ≥ 1.

Another risk: the |Δω̃| ≤ ln 10 trust region scales the whole update by the worst point.

**Status at 09:00:**
- Committed: `247cdb0` (item 2) and `8e31e4b` (item 1, PTC).
- Uncommitted: the NS MMS graded-mesh work, the new driver `examples/verification/sst_implicit_steady.cpp`,
  and `plot_sst_implicit.py`.
- **First result**, `output/verification/sst_implicit/channel_re100/`: a Re_τ = 100 channel with
  24 elements at p=2 (1296 DOFs).
  - PTC converged **10.2 orders in 30 steps, in 8.2 s**, with 30 Jacobian refreshes, 4891
    residual evaluations and 1 symbolic factorisation.
  - The old fixed-dt path managed 0.99 orders in 9 steps (67 s), and then failed.
  - **Look into this:** `k_clipped` = 43,844 closure evaluations clipped k<0 (D7). That is a
    large count. Is k undershooting near the wall, is this a projection artefact of the 1D
    initialisation, or is it physical? The reviewer should check.

### W7b: real MMS gates (`dgfem-wt-B-steady`, `w7b/mms-rates`)
**Why it exists:** W7, merged by Codex as 7f9d3c4, cannot detect a wrong forcing:
- Gate 3 only asserts rate > 1.2 at p=2 on 2×2 → 4×4 (expected 3);
- Gate 5 uses one mesh with no rate, and passes even with the forcing deleted;
- `terms()` is never checked against FD;
- conservation is tested on a constant state;
- μt→0 is checked on volume terms only.

The earlier p=1 rates of 0.90 and 0.77 were probably caused by t_final = 0.02 being far below the
flow time scales.

**Brief items:**
1. The source against FD, including the heat-flux temperature convention.
2. A steady MMS (preferred) or a long-time MMS.
3. Gate 3 rates for k-only and ω̃-only, p=1–3, ≥4 meshes, log-ω and ρω.
4. Gate 5 rates for all six variables at p=1, 2(, 3).
5. Conservation with a non-constant state.
6. The full μt→0 residual with walls and far fields.
7. Fast gtests asserting rate ≥ p+1−0.3, with the full sweeps in a driver.
8. `output/verification/sst_mms/` plots/CSV/VTK, and the Gate 3/5 rows in
   `plans/komega_sst_dgfem_research.md`.

W7b must not touch solver/residual production code. If it finds a production bug, it writes a
failing test and reports it.

**Status at 09:00:**
- Committed: `7a0da78` (item 1), `6b9f9a1` (item 2, steady MMS marched with explicit SSPRK3),
  `f108be2` (item 5) and `9a41c90` (item 6).
- Uncommitted: the sweep driver `sst_mms_study.cpp`, the MMS module, the test file and
  `plot_sst_mms.py`.
- **Problem:** the explicit march to steady state is slow on fine meshes. `k_only_log p1 n=32`
  had not converged after 571 s, and some ρω runs were killed at the cap (rc=143). `k_only_log p2
  n=16` did converge: residual 1.6e-10, err_k 7.1e-6.
- **Recommended fallback:** run the fine-mesh sweep points with W5b's PTC solver once W5b is
  validated. Alternatively keep n ≤ 16 and use p=1–3 with 4 meshes (for example n=4, 6, 8, 12).

### After both finish (for each wave)
1. Verify yourself: re-run its ctest in its worktree and recompute rates from the raw CSVs.
2. Launch an **independent read-only reviewer** with the brief, the audit points and the agent's
   report.
3. Update the tracker, then report to the user with plots (use SendUserFile) and a plain-language
   explanation.
4. Merge into `SA` only with the user's OK. Then rebuild and re-run the full suite on `SA`.

## 5. What comes next (plan order)
1. **W6-A, the DG channel**, needs a validated W5b. Rebase or re-apply the uncommitted W6-A work
   onto `SA` after the W5b merge, switch the channel driver to the PTC solver, and fix the
   audit's W6 points:
   - cf must use ρ_b, as the reference does (it currently uses ρ_wall: a 0.16% bias);
   - `sst_wall_omega` must get ν, not μ;
   - **assert** the total-shear identity τ(y) = τ_w(1 − y/δ);
   - report the realizability and clipping counts (O4) and the SST variant (D1) in the outputs;
   - add a unit test for the wall diagnostic (exact laminar Poiseuille τ_w).

   Then run the production cases:
   - Re_τ 180 and 550, p=2, one streamwise element, first element at y⁺ ≈ 2–4;
   - bulk Mach 0.1–0.2 with isothermal walls, the f·u work term and D6 Δd₁⁺ = 0.1;
   - initialised from the 1D reference.

   Acceptance: converged residuals, global conservation, the total-shear identity, cf/τ_w/U_b
   against the 1D reference (compressible variant at the same Mach), **h/p convergence of cf and
   τ_w**, a log-law report, and `output/verification/sst_channel/profiles.png`. Report the
   comparison with DNS; don't assert it.
2. After the W6-A merge, delete the ρω path in its own commit (the user's decision).
3. **W8, the TMR flat plate in SST-Vm:**
   - analytic wall distance;
   - TMR grids 35×25 and 69×49 at p=1–2;
   - restart files so each run is ≤ 10 min;
   - compare cf(x) and u⁺ at x=0.97 against the TMR CFL3D/FUN3D SST-Vm results.
4. Deprioritised by the user: the Phase 2 non-SST convergence tests and the cleanup list
   (clang-tidy hook, Dockerfile, CI, stale branches, the acoustic example exceeding 10 min).

## 6. Environment
- **The 10-minute shim.** macOS has no `timeout`. Save this as `timeout` in your scratchpad and
  call it as `perl <scratchpad>/timeout 600 <cmd words>`. Pass the command words directly; zsh
  won't split a variable. It exits 0 when the child is killed by a signal, so check the output,
  not the exit code.
  ```perl
  #!/usr/bin/perl
  my $t = shift; my $pid = fork();
  if ($pid == 0) { setpgrp(0,0); exec @ARGV or exit 127; }
  local $SIG{ALRM} = sub { kill 'TERM', -$pid; sleep 2; kill 'KILL', -$pid; print STDERR "TIMEOUT after ${t}s\n"; exit 124; };
  alarm $t; waitpid($pid,0); exit($? >> 8);
  ```
  A durable copy is `~/Documents/Uni/dgfem-orchestrator-files/timeout`. The W5b/W7b agents use the
  copy in session `208529bb`'s scratchpad; if you relaunch them, point them at the durable copy.
- **Python with numpy and matplotlib is only `/opt/homebrew/bin/python3.13`.** scipy and pytest
  are not installed, and sympy is unverified.
- **8 cores.** With 2 agents building, use -j4 and -j3.
- **Session limits:** agents have died mid-work twice (API "session limit"). When that happens,
  resume them from their branch plus uncommitted state; don't restart from scratch.
- **Examples:** several hard-code `../../output/`, so run them from a directory two levels deep.
- **Durable copies** of the timeout shim and of the independent check scripts from 2026-09-26
  (`check_w3a.py`, `indep_channel.py`) are in `~/Documents/Uni/dgfem-orchestrator-files/`. The
  approach: re-derive the TMR formulas in
  numpy and compare field by field; for the channel, use a separate finite-difference solver in
  (u, k, ln ω) with coloured-FD Newton.
