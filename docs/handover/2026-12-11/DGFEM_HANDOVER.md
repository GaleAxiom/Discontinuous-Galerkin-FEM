# DG-FEM RANS solver — handover document

- **Written:** 2026-12-11, 19:50–20:10 CET.
- **Author:** Claude (Anthropic AI assistant, model Opus 5.5), working in Claude Code for the project owner.
- **Purpose:** let another engineer or AI agent continue the work without this conversation.

**How to read this document**
- Every factual claim names the file, log or git object it comes from, so it can be checked.
- Claims that come from another agent's report and that I did not re-check myself are marked **[reported, not re-verified]**.
- Section 11 lists mistakes and misstatements I made during the work, so that nothing here depends on trusting earlier messages.

---

## 1. Goal and current priority

**Overall goal:** a correct, verified, high-order discontinuous Galerkin (DG) compressible RANS solver.
- **SA-neg** (Spalart–Allmaras, negative variant) is done and verified. That was earlier work, recorded in `DGFEM_STATUS.md` and the memory files.
- **k-ω SST (SST-Vm)** must converge to a relative residual of 1e-10 from a free-stream start, with results accurate against NASA TMR (Turbulence Modeling Resource) SST-Vm reference data.
- Order of priorities: robustness first, then speed. High order (p ≥ 2) is the end goal.

**Decision taken with the owner on 2026-12-11:**
- The SST robustness path is **`sst.negative_k: sa_neg_style`**: SA-neg-style treatment of negative k.
- Alternatives are parked. The gentle artificial viscosity on k (branch `w56/k-av`) is kept only as a documented fallback.
- Source: owner message in the conversation; `DGFEM_TRACKS.md`, section "2026-12-11 — DECISION".

**Acceptance matrix.** Everything runs from free stream to 1e-10, with `sa_neg_style` and `cross_diffusion_gradient: lifted_consistent`:

| id | case | status |
|---|---|---|
| FSN0 | L0, 3040 elements, p=1 | **FAILS: stalls at 1.3e-7** (section 7) |
| R1b | L1, 6840 elements, p=1 | converged: 98 steps, 6.07e-11, independently verified |
| FSN2 | L2, 15390 elements, p=1 | not started |
| FSNp2 | one mesh at p=2 | not started |
| FSNgc | cf / C_D grid-convergence plot against TMR | not started |

---

## 2. Working rules agreed with the owner

These rules apply to whoever continues. They are stored as memory files in `~/.claude/projects/-Users-florentdistree-Documents-Uni-AI/memory/`.

**Fixing and judging problems**
1. **Fix root causes, not patches.** No tuning knobs added just to make a run converge. Reduce a problem to a reproducer and use theory, papers and open-source codes. Small principled tricks are acceptable.
2. **Judge fixes from free stream only.** Restarting from a stalled ("plateau") state is misleading: even a configuration known to converge stalls when restarted from the plateau (run w57/C1). All plateau-restart verdicts are void. Restarts are allowed only for diagnostics, and for plain continuations of the same configuration.
3. **Judge by the whole trend, not the last number.** Read the full residual history, the CFL history, the wall cf over the whole plate and a leading-edge zoom, and the error against TMR.
4. **Notice anything weird and say so**, even when it may not be harmful. Stop runs that are clearly bad instead of waiting for them.
5. **Never claim to have checked something you didn't see.** State exactly what was checked.
6. **Independent verification before reporting a result:** a separate reviewer agent re-derives the numbers from the files.

**Process**
7. **Status file:** `DGFEM_STATUS.md` is append-only, with timestamps in `YYYY-MM-DD HH:MM`. Big wins go in **BOLD CAPS**. Update it often.
8. **Track registry:** `DGFEM_TRACKS.md` maps every experiment id to a plain-English name. Always write the id together with its plain name.
9. **Commits:** run clang-format, then `git commit --no-verify`. The message ends with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` (adapt the attribution if another agent commits).
10. **Merging and pushing:** merge only validated work, with an independent review per change. After a validated merge, push branch `SA` without asking. Never push experimental side branches unless asked.

**Machine**
11. Cap every command with `perl /Users/florentdistree/Documents/Uni/dgfem-orchestrator-files/timeout N <cmd>`.
12. Run every build through `dgfem-orchestrator-files/buildlock.sh`, at `-j4` or lower. The lock is the directory `/private/tmp/dgfem_build.lock`; if a build is killed, the lock may need to be removed by hand.
13. The machine has 8 cores. Don't oversubscribe it: the sum of OpenMP threads across runs should be 8 or less, and test suites run single-threaded (section 9.5).
14. **Kokkos portability is required.** Do not replace `Kokkos::parallel_for` with native OpenMP.
15. **Linux box** (`tailscale ssh florent@florent-ms-7d98`, data on `/mnt/seagate/dgfem`): the owner prefers not to use it. Never delete or reformat the SEAGATE disk.
16. Never touch `~/llm`.
17. **Dashboard:** every run must be visible in the dashboard. This is now automatic (section 4.2).

**Working mode**
18. Prefer background subagents over separate sessions. New subagents use the Sonnet model.
19. Consolidated mode: the lead runs the experiments. At most one code-writing agent at a time, plus short read-only reviewers.
20. The owner dictates by voice, so expect transcription errors and read for intent.

---

## 3. Environment

### 3.1 Machine
- MacBook (Apple Silicon), macOS 14 (Darwin 23.5.0), 8 cores.
- **The disk is about 98% full: 12 GiB free of 460 GiB** (`df -h`, 19:49).
- **Idle sleep has killed runs overnight before.** Enable "Keep computer awake" before long runs; my programmatic keep-awake request was refused by the permission system.
- **At handover a Homebrew upgrade/install is running.** It is building z3 from source and pushed the load to about 35. Homebrew has upgraded `fmt` to 12.2.1, which breaks `ccache` (section 3.4).

### 3.2 Repository
- Main checkout: `/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM`.
- Remote: `origin = https://github.com/GaleAxiom/Discontinuous-Galerkin-FEM.git`.
- **Integration branch: `SA`**, at **`8c04368`**, pushed.
- C++ sources are under `dgfem/`. Relevant code:
  - **Turbulence models:** `dgfem/include/dgfem/turbulence/`, `dgfem/src/turbulence/`. Main SST files:
    - `sst_frozen_mean_model.{hpp,cpp}`: point closure, F1, cross-diffusion, `SSTNegativeK`, `smooth_k_cd`;
    - `sst_coupled_residual.cpp`: DG residual, source Jacobian diagonal, `clip_consistent_cd_gradients`;
    - `sst_boundary.cpp`, `sst_admissibility.cpp`.
  - **Solver:** `dgfem/src/solver/pseudo_transient_newton.cpp`. This holds the PTC Newton loop, the coloured FD Jacobian, GMRES with MDF block-ILU, and the `jacobian_consistency` diagnostic near line 2256. That diagnostic is wired into `sa_flat_plate`, not into `sst_flat_plate`.
  - **Flat-plate driver:** `dgfem/examples/turbulence/sst_flat_plate.cpp`. It reads the YAML config; section 6.3 lists the keys.
  - **Tests:** `dgfem/tests/`, a GoogleTest binary `dgfem_tests`.

### 3.3 Git worktrees and branches
`git worktree list` shows 22 worktrees. The ones relevant now:

| worktree | branch / HEAD | content | state |
|---|---|---|---|
| `Discontinuous-Galerkin-FEM` | `SA` 8c04368 | integration branch | pushed |
| `dgfem-wt-N-kneg` | `diag/probe-on-SA` d7858a5 | SA + cherry-pick of dc6d8e8 (FD probe floor), for the diagnostic in section 7.4 | local only, has a built `build-omp/` |
| `dgfem-wt-T-b2` | `b2/kokkos-fence-deadlock` da7d491 | built reference binary of the previous SA (`dgfem/build-omp`) | merged |
| `dgfem-wt-R-kav` | `w56/k-av` 35b9f9e | artificial viscosity on ρk (fallback) | local, unmerged |
| `dgfem-wt-S-cdk` | `w57/cd-kfactor` dc6d8e8 | `sst.cd_k_factor_width` (9b53feb) and `ptc_fd_floor_rho_k` (dc6d8e8) | local, unmerged |
| `dgfem-wt-Q-bench` | `w55b/gmres-block-op` 0de6f07 | GMRES on block operator, 2.69× end-to-end **[reported, not re-verified]**, off by default | local, unmerged |
| `dgfem-wt-O-ctrl` | `w53b/ctrl+kneg` b4dab77 | step controller "expur" + k-neg | parked |
| `dgfem-wt-P-prec` | `w54/turb-prec` 3431946 | turbulence CFL ratio, sink-only preconditioner | parked (no effect) |
| `dgfem-wt-D-channel` | `w28/fast-steady-solver` | **hosts the dashboard data directory** (section 4.2) | — |

The other worktrees (A–M, Q-base, the codex w6-channel) belong to older waves, already merged or abandoned. Check `git log SA..<branch>` before deleting any of them.

**Recent history of SA** (newest first, `git log --oneline SA`):
- `8c04368`: review fixes for sa_neg_style. Three tests added, F1 doc corrected, `k_clip_smoothing` warning added.
- `a4e6a3a`: **`sst.negative_k: sa_neg_style`**.
- `da7d491`: OpenMP deadlock fix (B2). The Euler/NS assembler kernels no longer allocate memory.
- `8ee0224` … `562f169` (track w55): speed-ups.
  - DSATUR distance-2 colouring.
  - Localized FD re-evaluation.
  - Generation-keyed caches.
  - Parallel lift RHS.
  - Direct CRS fill.
  - Block SpMV.
  - Reported as 1.79× end-to-end and bitwise identical **[reported, not re-verified]**.
- `c72e89e`: `YamlConfig::get` returns the fallback when a whole section is missing. This fixes "B1"; `DGFEM_TRACKS.md` still says B1 is PENDING, which is stale.

### 3.4 Building
- Build directory used: `<worktree>/build-omp` (Release, Kokkos OpenMP+Serial, Trilinos 17.1.1 at `/Users/florentdistree/trilinos-install-threads`, `DGFEM_NATIVE_ARCH=ON`; source in `CMakeCache.txt`).
- **ccache is currently broken**: `/opt/homebrew/bin/ccache` 4.11.3_1 is linked against `libfmt.11.dylib`, and Homebrew moved fmt to 12.2.1. `brew reinstall ccache` did not fix it while the other Homebrew job was running.
- **Workaround** (no system change): the CMake launcher is the bare name `ccache`, so put a pass-through shim first in `PATH`:
  ```bash
  PATH=/Users/florentdistree/Documents/Uni/dgfem-orchestrator-files/noccache:$PATH \
    perl /Users/florentdistree/Documents/Uni/dgfem-orchestrator-files/timeout 3000 \
    /Users/florentdistree/Documents/Uni/dgfem-orchestrator-files/buildlock.sh \
    cmake --build build-omp --target sst_flat_plate -j3
  ```
  The `noccache/ccache` shim only runs `exec "$@"`.
- Once Homebrew settles, `brew reinstall ccache` (or `brew upgrade ccache`) should relink it to fmt 12. Then the shim is no longer needed.

### 3.5 Scratch data
- The working scratchpad `/private/tmp/claude-501/s/046420275926/scratchpad` **is temporary**: a reboot or cleanup can wipe it.
- At 19:50 I copied the important run data (logs, configs, outputs, CSVs; not the large checkpoints, except two) to **`/Users/florentdistree/Documents/Uni/AI/dgfem_handover_data/`** (72 MB). The directory names match the scratchpad (`fs/`, `w52/`, `w52m/`, `w56/`, `w57/`, `t5/`).
- The A/B runs of section 7 were still running then and are **not** yet copied (`scratchpad/ab/`).

---

## 4. Tools built for monitoring

### 4.1 Status image per run: `dgfem-orchestrator-files/live_png.py`
- Runs as a background daemon (`live_png.py`, no arguments). Every 20 s it finds running solvers (`sst_flat_plate*`, `sa_flat_plate*`, `*_wall_flow*` with a `.yaml` argument) and reads `output: dir:` from each YAML.
- Every 10 steps (or every 120 s) it writes **`<run dir>/live/status.png`**: a 3×3 panel figure.
- **Panels:**
  - residual per equation plus max relative;
  - CFL, with red lines at rejected steps;
  - cf(0.97) and C_D against TMR;
  - wall cf over all points, autoscaled;
  - |cf| on log-log, with negative points marked;
  - an automatic zoom on the first cf anomaly;
  - (DG − TMR)/TMR cf in %;
  - first-cell y+;
  - negative-k count and min k.
- **Automatic red flags in the title:**
  - cf ≤ 0;
  - cf zig-zag (local extrema);
  - frozen residual (less than 20% change over 20 steps while above 1e-9);
  - CFL collapse (below 1e-3 of the peak);
  - divergence (above 1e3 times the best residual).
- One-off use: `live_png.py [--zoom X0 X1] <run_dir>` writes `status.png`, or `zoom_X0_X1.png` when zooming.
- Interpreter: `/opt/homebrew/opt/python@3.13/bin/python3.13`, which has matplotlib 3.10.3. The default `python3` does not have matplotlib.
- Restart command:
  ```bash
  cd /Users/florentdistree/Documents/Uni/dgfem-orchestrator-files && nohup /opt/homebrew/opt/python@3.13/bin/python3.13 live_png.py > /tmp/live_png.log 2>&1 &
  ```

### 4.2 Dashboard with automatic run discovery: `dgfem-orchestrator-files/dash_server.py`
- An HTTP server on `127.0.0.1:8765` that serves `/Users/florentdistree/Documents/Uni/dgfem-wt-D-channel/output/verification/sst_channel`. It replaces the earlier plain `python -m http.server`.
- **Page:** `http://localhost:8765/flat_plate/index.html`.
- **Endpoint `/flat_plate/running.json`:**
  - scans running solvers;
  - symlinks each one's output directory into `flat_plate/auto/<parent>_<name>`;
  - records it in `flat_plate/auto/registry.json`;
  - returns the running and recent runs.
- The page adds a "🟢 RUNNING NOW (auto)" group and a "🕘 Recently run" group at the top of the dropdown, and selects the first running run when no `?run=` is given.
- **Optional label:** a first line `# dashboard: <plain-English label>` in the run YAML.
- Backup of the page before this change: `flat_plate/index.html.bak_auto`.
- Restart command:
  ```bash
  nohup /opt/homebrew/bin/python3 /Users/florentdistree/Documents/Uni/dgfem-orchestrator-files/dash_server.py 8765 --bind 127.0.0.1 --directory /Users/florentdistree/Documents/Uni/dgfem-wt-D-channel/output/verification/sst_channel &
  ```
- Note: browser screenshots of the dashboard taken by an agent can render the plots blank. Use `status.png` instead.

---

## 5. The test case: NASA TMR 2D zero-pressure-gradient flat plate, SST-Vm

**Configuration** (from the YAML comments in `sst_diag/G1b.yaml`):
- **Flow:** M = 0.2, Re = 5e6 per unit length, Pr = 0.72, Pr_t = 0.9, γ = 1.4.
- **Non-dimensionalisation:** ρ∞ = 1, a∞ = 1, so U∞ = 0.2; μ∞ = 4e-8 (constant).
- **Free-stream turbulence:** k∞ = 9e-9, ω∞ = 25 (μ_t/μ = 0.009).
- **Boundary conditions:** total-pressure inflow (`bc.inflow: total`), Riemann far field on top.
- **Wall ω:** "D6" condition, Δd1+ = 0.1, applied from x ≥ `wall_omega_x_min` = 0.01.
- **Discretisation:** modal DG on quadrilaterals, SIPG viscous terms, p=1 unless stated. Variables: ρ, ρu, ρv, ρE, ρk, ρ ln ω. Model: SST-Vm.
- **Solver:**
  - pseudo-transient continuation (PTC) Newton, starting at CFL 1;
  - coloured finite-difference Jacobian;
  - GMRES (tol 1e-6, 400 iterations, restart 200) with MDF-ordered block-ILU;
  - convergence when the max relative residual (`ptc_rel_tol`) reaches 1e-10.
- **Reference** (`flat_plate/reference.json`, `tmr_sst`): CFL3D 545×385 finest grid. cf(x=0.97) = 2.6909e-3, C_D = 2.8533e-3, plus the cf(x) curve (448 points; the x=0 point is singular). A Schlatter & Örlü 2010 DNS profile is included for u+.

**Mesh family** (refinement factor 1.5, corner-resolved, values from the YAMLs):

| level | file | nx_upstream + nx_plate | ny | x_growth_plate | target y+1 | elements |
|---|---|---|---|---|---|---|
| L0 | `sst_diag/G60f.yaml` | 16 + 60 | 40 | 1.2 | 1.0 | 3040 |
| L1 | `sst_diag/G1b.yaml`, `G1c.yaml` | 24 + 90 | 60 | 1.1292 | 0.667 | 6840 |
| L2 | `sst_diag/G2b.yaml` | 36 + 135 | 90 | 1.0844 | 0.444 | 15390 |
| L3 (strict) | `sst_diag/Y135L3s.yaml` | 48 + 149 | 135 | — | 0.296 | 26595 |

Path prefix for `sst_diag/`: `/Users/florentdistree/Documents/Uni/dgfem-wt-D-channel/output/verification/sst_channel/flat_plate/sst_diag/`.

---

## 6. Results so far (SST, p=1)

### 6.1 Converged or verified runs
All values are taken from the last `SST flat plate …` and `PTC status=…` lines of each log.

| run | what | steps / final residual | cf(0.97) | C_D | source |
|---|---|---|---|---|---|
| G60f | L0, lifted_consistent CD, clip (old default), free stream | 93 / 9.6e-12 | 2.577e-3 (−4.2%) | 2.740e-3 (−4.0%) | `sst_diag/G60f.log` |
| G1b | L1, **broken** CD, clip, free stream | 122 / 3.5e-11 | 2.625e-3 (−2.4%) | 2.784e-3 (−2.4%) | `sst_diag/G1b.log` |
| G1c | L1, lifted_consistent CD, clip | **stalls at ~7e-8** (the original problem) | — | — | `sst_diag/G1c.log` |
| **R1b** | G1c + `negative_k: sa_neg_style`, free stream | **98 / 6.07e-11**, independently verified | 2.623e-3 | 2.782e-3 | `handover_data/fs/R1b.log` |
| FSA2 | G1c + gentle AV on ρk (κ0 = −0.204), free stream | 104 / 6.46e-11, partially verified (section 11) | 2.625e-3 | 2.785e-3 | `handover_data/w56/FSA2.log` |
| Y60L1x | L1 variant, wall-ω from x = 1e-4 (cf-dip test) | 122 / 1.4e-11 | 2.642e-3 | 2.801e-3 | `sst_diag/Y60L1x.log` |
| Y135L3s | L3 strict family, **two segments**: 118 steps to 1.45e-5 (time limit), then a plain continuation of the same config, 34 steps to 3.9e-11 | 152 total / 3.9e-11 | 2.695e-3 (+0.15%) | 2.852e-3 (−0.05%) | `sst_diag/Y135L3s.log`, `Y135L3s_s2.log` |

Percentages are against TMR (2.6909e-3, 2.8533e-3). The trend from L0 → L1 → L3 is consistent with discretisation error decreasing toward TMR. The L2 member was never completed: `G2b.log` ends at a step-120 checkpoint.

### 6.2 Root cause of the L1 stall (G1c), established 2026-12-08
Details are in `DGFEM_TRACKS.md` (rows D1, V1, J1, J1a) and `DGFEM_STATUS.md`.
- **Where:** at boundary-layer-edge cells near the leading edge, k is about 1e-11 to 1e-9.
- **Why F1 matters there:** SST's blending function F1 contains the cross-diffusion branch arg1 = 4ρσk/(CD·d²), with CD ∝ ∇k·∇ω. That branch is degree-0 homogeneous in k, so F1 depends only on the *shape* of k and is extremely sensitive to it near k = 0.
- **Probe too large:**
  - The FD Jacobian probe for ρk was 1e-12: eps_rel 1e-8 times the floor max(rms(ρk), 1e-4).
  - The Jacobian columns are only correct for probes ≤ 1e-13, so the Newton direction was wrong (Jacobian/residual mismatch of 1.8).
  - An absolute floor `ptc_fd_floor_rho_k: 9e-9` (probe ≈ 9e-17) reduced the ω-row mismatch to 2e-4 (J1a).
- **A step at k = 0:** in the `lifted_consistent` CD mode, the k-factor 0.5(1+k/√(k²+ε²)) with ε = 1e-10 is effectively a step at k = 0 (D1).
- **Fixes that broke the stall from free stream:** `sa_neg_style` (R1b) and the gentle k-AV (FSA2). FSJ1a (probe fix alone) reached 6e-6 at step 92 when its time limit hit; the Mac had slept.
- **Open-source practice** (track L2): SU2, OpenFOAM and CFL3D segregate the turbulence equations, use approximate source Jacobians (destruction only), floor CD, and clip k after the update. CFL3D needs about 7500 iterations to reach 1.3e-10 on this case **[reported by a research subagent, not re-verified]**.

### 6.3 `sst.negative_k: sa_neg_style`: what it does (in SA since a4e6a3a / 8c04368)
Source: `sst_frozen_mean_model.hpp` doc comments and the reviewer's report.
- **Config:** `sst.negative_k: clip | sa_neg_style`. The default is `clip`, which is unchanged and bit-identical.
- **Blend width:** `sst.k_delta` is an *absolute* width in k units.
  - The flat-plate driver defaults it to 1e-3·k∞ = 9e-12.
  - The wall-flow driver requires it explicitly; its NaN default throws an error.
- **Destruction:** uses raw k, β*ρkω with k possibly negative, so it pushes negative k back toward zero.
- **Closure:** eddy viscosity and production use **k_plus**, a C¹ blend: k_plus = 0 for k ≤ 0, k_plus = k for k ≥ δ, and 0 ≤ k_plus ≤ k. The factor dk_plus/dk reaches about 1.9 inside the blend; it is not bounded by 1.
- **Cross-diffusion branch:** F1's arg1 uses a floored smooth `k_cd` ≥ δ/2. With CD_kw at its 1e-20 floor, F1 → 1 at the wall. With an ordinary positive CD_kw, F1 is a constant (not necessarily 1) for k ≤ 0.
- **Ignored setting:** `sst.k_clip_smoothing` has no effect in this mode, and a one-time warning is printed.

**Verification of the change:**
- **Default path bit-identical:** PTC lines of a short default run are identical between the old SA binary and the new one, except evals and time. Files: `handover_data/w52m/bit_old.ptc`, `bit_new.ptc`.
- **Unit tests:** 46/46 tests matching `SSTFrozenMeanModelTest.*:SSTLogOmegaTest.*:SSTCrossDiffusionGradientTest.*:*SaNeg*:*NegativeK*` pass, run single-threaded on 8c04368 (I ran this myself at about 19:18).
- **Full ctest:** earlier "failures" were OpenMP oversubscription (section 9.5).
- **Independent review:** verdict "MERGE WITH FIXES"; all fixes applied in 8c04368.
- **Not yet done:** a k_delta sensitivity run.

---

## 7. CURRENT OPEN PROBLEM: L0 + sa_neg_style stalls at 1.3e-7

### 7.1 Observation
Run FSN0: G60f config + `negative_k: sa_neg_style`, free stream, binary at SA 8c04368, 4 OpenMP threads. Log: `handover_data/fs/FSN0.log`. Status image: `handover_data/fs/FSN0/live/status.png`.
- **Steps 0–100:** normal PTC transient. Residual about 1e-2 to 1e-3 with oscillations; the CFL reaches about 1.5e5 by step 99.
- **Around step 101:** the max relative residual reaches **3.0e-8**.
- **Steps 102 to 236 (killed):** every equation's residual is **frozen**:
  - max_rel about 1.3e-7;
  - ρu absolute residual 1.26e-6;
  - ρE about 2.4e-7;
  - ρk about 2.8e-9.
- **CFL:** rejected steps cluster around steps 100–120, 155–165 and 230; the CFL collapses to 1e-3 and partly recovers. No PTC step reduces the residual.
- **Switch activity** (`FSN0/live/switches.csv`): at step 110 a few switches still flip (μt-limiter 2, arg1-CD 12, CD-floor 1). At the sampled steps 150, 200 and 233 no switch flips at all, so the late stall is **not** a switch chattering between branches. I sampled only those steps, not every step.
- **Negative k:** about 866 points have k < 0, with **min k = −1.33e-5**. That is a large undershoot: peak k in the boundary layer is of order 1e-4.
- **Comparison:** the same mesh without the fix (G60f) converges to 9.6e-12 in 93 steps.
- **Same signature elsewhere:** FSJ1b, the continuation of FSJ1a on L1 with the clip mode and the probe fix, binary `w57/sst_flat_plate_j1a`. It froze at about 9.6e-8 with the CFL collapsing to about 0.3 (`handover_data/w57/FSJ1b.log`).

### 7.2 A/B diagnosis (started 19:30; running at handover in `scratchpad/ab/`)
Both runs use binary `scratchpad/ab/sst_flat_plate_8c04368`, which is byte-identical to SA 8c04368's `sst_flat_plate` (checked with `cmp`), at 4 threads each.
- **A, `A_clip_newbin`** (G60f config on the new binary, with checkpoints):
  - Identical PTC lines to the original G60f through step 22.
  - From step 23 on there are 4th-digit differences (step 23: rel 6.459e-5 vs 6.460e-5).
  - Probable cause: a different OpenMP thread count changes the reduction order (the thread count of the original G60f run is not recorded). Unproven.
  - **What to check:** whether A still converges in about 93 steps. If it does, the newly merged code is not the cause and the stall is specific to `sa_neg_style`.
- **B, `B_saneg_ckpt`** (FSN0 config + `restart_every: 10`):
  - Identical PTC lines to FSN0 through at least step 13, so the stall is deterministic and reproducible.
  - `sa_neg_style` and `clip` give identical PTC lines at steps 5 and 10 (the ones I compared). At step 13 rel is still equal but rms differs (2.84e1 vs 7.50); the split is around when k first becomes negative. The exact first differing step was not determined.
- **Progress at 19:49:** A at step 64, B at step 41. Both are slowed about 3× by the Homebrew compile.

### 7.3 Hypothesis (UNCONFIRMED)
- The `sa_neg_style` blend width k_delta = 9e-12 is the same order as the FD probe for ρk (about 1e-12, as in 6.2).
- For points with 0 < k < δ, or where k_cd is near its floor, the FD Jacobian columns then carry large truncation error. That gives a wrong Newton direction near convergence.
- That fits large-CFL steps being rejected, the CFL collapsing, and the residual freezing.
- This is the same mechanism as the L1 probe problem (6.2), now exposed by the new C¹ blend.

**Alternatives not yet excluded:**
1. A non-smooth or inconsistent term in the sa_neg_style residual vs its Jacobian (reviewer finding 4: k_cd floor).
2. The negative-k undershoot (−8% of peak) itself: a DG resolution problem at the boundary-layer edge.
3. Interaction with the leading-edge singularity cells (7.5).

### 7.4 Planned next test (ready to run)
1. Wait until B passes its stall (step ~110; checkpoints `scratchpad/ab/B_saneg_ckpt.out` every 10 steps).
2. **Localise the frozen residual:**
   - restart from the step-110 checkpoint with `solver.ptc_max_steps: 1` and `restart_in: …/B_saneg_ckpt.out`;
   - the run then writes `element_residual.csv` at the end, giving the cells and equation that hold the residual;
   - this is a diagnostic restart, which the protocol allows.
3. **Probe test:**
   - restart the same checkpoint with binary `scratchpad/ab/sst_flat_plate_probe` (SA + dc6d8e8, built 19:43 on branch `diag/probe-on-SA`) and `solver.ptc_fd_floor_rho_k: 9.0e-9`;
   - **if it converges, the hypothesis is confirmed.** The principled fix is then to make the ρk probe scale with `k_delta` (or k_delta ≫ probe) automatically, followed by a free-stream rerun of FSN0;
   - **if it doesn't,** go to alternatives 1–3, using the `jacobian_consistency` diagnostic (`pseudo_transient_newton.cpp` ~L2256), which needs wiring into `sst_flat_plate`.
4. Then continue the acceptance matrix (section 1).

### 7.5 Other problems visible in the L0 output
All of these are also present in the converged G60f, so they predate sa_neg_style. They are still real.
- **Leading-edge cf:** cf = 0.40 at x = 3.5e-6, **−0.014 at x = 1.1e-5**, then 0.062 at x = 2.1e-5: a zig-zag over the first 3 wall points. First-cell y+ there is 12.2 / 2.3 / 4.8. The leading-edge singularity is under-resolved. The first 7 wall points of G60f and FSN0 agree to 3 digits.
- **Transition too late:** cf follows the laminar branch to x ≈ 0.01, undershoots TMR around 3e-3 to 1e-2, then overshoots TMR by **+5% at x ≈ 0.02**.
- **Downstream drift:** the cf error vs TMR goes from about −1% at x = 0.1 to **−4.5% at x = 2**, increasing along the plate. On L3 it is +0.15% at x = 0.97, so it is plausibly discretisation error, but the trend with x should be explained.
- **Negative-k undershoot:** min k is −1.3e-5.
- Earlier test Y60L1x showed the leading-edge "cf dip" is not caused by `wall_omega_x_min`.

---

## 8. Unmerged work and its state

| branch | what | state / what's needed |
|---|---|---|
| `w56/k-av` (30bd55e, 35b9f9e) | Persson–Peraire sensor artificial viscosity on ρk. Keys `sst.k_av`, `k_av_eps0` (0.1), `k_av_kappa0` (default −4·log10(p+1); −0.204 recommended at p=1), `k_av_dkappa` (0.5), `k_av_on_log_omega`, `k_av_k_ref` | Fallback only. With the default κ0, cf moved by −2.3% (too invasive). |
| `w57/cd-kfactor` (9b53feb, dc6d8e8) | `sst.cd_k_factor_width`; `solver.ptc_fd_floor_rho_k` (absolute FD probe floor, default off) | dc6d8e8 is likely needed (section 7.4). Review before merging. |
| `w55b/gmres-block-op` (0de6f07) | `solver.ptc_gmres_block_operator` | Reported 2.69× end-to-end, history within 1e-5. **Not bitwise when off** (7e-9): -ffast-math codegen in the edited `pseudo_transient_newton.cpp`. Suggested fix: move the operator choice into an out-of-line helper. Then review and a free-stream check. **[reported, not re-verified]** |
| `w53/ptc-ctrl`, `w53b` | "expur" PTC controller | Parked; it had no effect on the stall. |
| `w54/turb-prec` | Turbulence CFL ratio, sink-only preconditioner | Parked (no effect). |
| `diag/probe-on-SA` | Diagnostic build branch | Local; delete after use. |

---

## 9. Other open issues and facts

1. **SST at p ≥ 2 fails** (2026-12-06; memory file `dgfem-sa-neg-switch.md`). This is the main blocker for "high order".
2. **MMS:** test `SSTManufacturedSolutionTest.Gate5AllSixVariablesLogOmegaP2RateIsOptimal` is DISABLED in the test suite.
3. **Leading-edge cf / transition / downstream drift:** section 7.5.
4. **k_delta sensitivity run:** not done.
5. **Test-suite timeouts are oversubscription, not bugs.**
   - Under full `ctest`, 14 tests timed out at about 1000 s each.
   - Run alone with `OMP_NUM_THREADS=1`, the 6 that remained all **pass in 0–14 s** on both the previous SA (da7d491) and the new code (a4e6a3a), with identical numbers:
     - `SodShockTubeTest.IndicatorWenoSuppressesDensityOvershootThatUnlimitedProduces`
     - `SANegManufacturedSolution.CrossingFamilyMatchesProductionClosure`
     - `SSTManufacturedSolutionTest.Gate3KAloneRhoOmegaP3`
     - `SSTManufacturedSolutionTest.Gate3LogOmegaAloneP2RateIsOptimal`
     - `SSTManufacturedSolutionTest.Gate3DetectsAManufacturedSourceWithAMissingTerm`
     - `SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP2RateIsOptimal`: rate 2.896 on both builds.
   - Logs: `handover_data/t5/`.
   - **Run test suites with `OMP_NUM_THREADS=1`** (or a low thread count with ctest `-j`).
   - The B2 session reported ctest 709/709 at OMP=2 **[reported, not re-verified]**.
6. **Kokkos OpenMP deadlock (B2), fixed in da7d491:**
   - Cause: ParallelFor holds the instance mutex, and View allocation, deallocation or deep_copy inside a kernel fence on the same mutex.
   - Rule: **no allocations inside Kokkos kernels.** The default `*_into` fallbacks throw inside parallel regions.

---

## 10. Recommended next steps, in order
1. Finish 7.4: localisation plus the probe test on B's checkpoint. Read A's whole trend.
2. Fix the root cause found. Re-run FSN0 **from free stream** and verify it with an independent reviewer.
3. **Confirm the L1 result still holds:** rerun R1b from free stream on the final binary, because R1b ran on a pre-rebase binary.
4. Run L2 (FSN2), then build the cf/C_D grid-convergence plot against TMR, adding L3.
5. Do the k_delta sensitivity check, for example 9e-12 vs 9e-11 on L0.
6. Investigate the leading-edge resolution, the transition location and the downstream cf drift.
7. Tackle p=2 robustness.
8. Speed: w55b with the bitwise-off fix, and Jacobian reuse.

---

## 11. Corrections to my own earlier statements (for the record)
- **Wall cf:** on 2026-12-11 I described the L0 run as "still in the transient" and later implied I had looked at the wall cf. I had not seen a cf plot: my dashboard screenshot rendered blank. I had only read the first 40 wall points from `wall.csv`. The owner noticed the cf ≤ 0 and zig-zag first. The PNG tool (4.1) was built as a result.
- **FSA2 baseline:**
  - I first stated that FSA2 matched "G1b + k-AV keys".
  - The independent check found that FSA2 differs from G1b also in `cross_diffusion_gradient` (lifted_consistent vs broken).
  - The correct baseline is **G1c**, which stalls, and FSA2's accuracy is compared against G1b.
  - The AV was not isolated by an AV-off run with identical settings, because that run is G1c, which stalls.
  - The AV footprint location (x, y) was not determined.
- **Test failure:** I first reported `Gate3KAloneLogOmegaP2RateIsOptimal` as "failing identically on SA". Run single-threaded, it passes on both builds; the failure was a timeout under oversubscription.
- **Build estimate:** I said the A/B runs would take about 10 minutes. With the concurrent Homebrew compile they run about 3× slower.
- **Probe binary:** the first attempt failed because ccache was broken. My script then copied an *old* binary under the name `sst_flat_plate_probe`. I noticed and deleted it before any run used it; the correct binary was built at 19:43.

---

## 12. Processes running at handover (19:50)
List them with `ps -axo pid,command | grep -E "sst_flat_plate|live_png|dash_server"`.
- `sst_flat_plate_8c04368 A_clip_newbin.yaml` and `… B_saneg_ckpt.yaml` in `scratchpad/ab/`, 4 threads each, 3600 s cap.
- `live_png.py` (status images) and `dash_server.py` (dashboard, port 8765).
- The Homebrew build (not started by me).

**To stop the runs:**
```bash
pkill -f A_clip_newbin.yaml; pkill -f B_saneg_ckpt.yaml
```

---

## 13. File index
- `/Users/florentdistree/Documents/Uni/AI/DGFEM_STATUS.md`: chronological log, append-only.
- `/Users/florentdistree/Documents/Uni/AI/DGFEM_TRACKS.md`: experiment id → plain name and status. **Stale rows:** B1 is done (c72e89e in SA); the FSJ1b row should say "stalled at 9.6e-8, killed".
- `/Users/florentdistree/Documents/Uni/AI/DGFEM_HANDOVER.md`: this document.
- `/Users/florentdistree/Documents/Uni/AI/dgfem_handover_data/`: durable copies of run data.
- `/Users/florentdistree/Documents/Uni/dgfem-orchestrator-files/`: `timeout`, `buildlock.sh`, `live_png.py`, `dash_server.py`, `noccache/`.
- Dashboard data: `/Users/florentdistree/Documents/Uni/dgfem-wt-D-channel/output/verification/sst_channel/flat_plate/`, with reference data in `reference.json`.
- Memory files: `~/.claude/projects/-Users-florentdistree-Documents-Uni-AI/memory/*.md`.

---

## 14. UPDATE 20:05 — supersedes parts of sections 7.2–7.3
- **Run A also stalls.** A is the *old* config: clip mode, no negative-k fix, the G60f config on the new binary.
  - It matches G60f exactly to step 22, then differs at round-off level from step 23 (4th digit).
  - The two paths diverge during the transient. G60f converged at step 93; A reached 1.4e-7 at step ~98 and froze there, with rejections and the CFL falling from 9e4 to about 1e3.
- **Consequence:** the ~1e-7 stall is **not specific to `sa_neg_style`**. The same plateau level appears in:
  - G1c (7e-8);
  - FSJ1b (9.6e-8);
  - FSN0 (1.3e-7);
  - A (1.45e-7).

  The convergence of G60f was path-dependent ("lucky"). The statement in 7.2 that the new binary "is clean so far" no longer holds as a conclusion. The binary may still be fine; the old run may simply have taken a different path.
- **Test started 20:02.** Both are restarts from A's step-100 checkpoint (`scratchpad/ab/A_ck.out`), binary `sst_flat_plate_probe`, 60-step cap, 3 threads each:
  - `A_ctrl`: no change, the control;
  - `A_probe`: `ptc_fd_floor_rho_k: 9.0e-9`.
- **Reading the result:**
  - If A_probe converges and A_ctrl stays frozen, the FD-probe hypothesis is confirmed as a general root cause, not one specific to sa_neg.
  - **Caveat:** restarts from a plateau were shown to trap even a converging config (C1). So a non-converging A_probe would not refute the hypothesis; only a converging one is informative.
- **The label bug:** the solver's YAML parser rejects non-ASCII characters such as "—" even in comments. Keep `# dashboard:` labels ASCII.

---

## 15. FINAL STATE — development stopped by the owner, 2026-12-11 ~20:15
- **All solver runs are stopped.** The `live_png.py` daemon is stopped. The dashboard server `dash_server.py` (port 8765) is left running; it is harmless and can be killed with `pkill -f dash_server.py`.
- **Last result (A_ctrl vs A_probe):** both are restarts from A's stalled step-100 checkpoint.
  - After 9 steps they are **identical**: rel 1.453e-7 → 1.464e-7, both frozen.
  - So the small ρk FD probe (`ptc_fd_floor_rho_k: 9e-9`) did **not** unfreeze the stall in this test.
  - It's inconclusive, because restarts from a plateau can trap even converging configurations (C1). Still, it **weakens the FD-probe hypothesis** of 7.3 as the general cause of the ~1e-7 freeze.
- **Where B stopped:** run B (L0 + sa_neg_style) reached 9.8e-8 at step 99, when it was stopped. That is just before the point where FSN0 froze.
- **Recommended first actions for the successor:**
  1. Localise the frozen residual. Restart from `dgfem_handover_data/ab/A_ck.out` with `solver.ptc_max_steps: 1` and inspect `element_residual.csv`: which elements and which equation.
  2. Wire the existing `jacobian_consistency` diagnostic (`pseudo_transient_newton.cpp` ~L2256) into `sst_flat_plate` and run it at that checkpoint. It compares the FD Jacobian with directional derivatives of the residual and tells whether the Newton direction is wrong, and in which rows.
  3. Check whether the linear solve is the limit at the stall. Log the GMRES relative residual reached per step, and try an exact solve (KLU exists for SA-neg) at the checkpoint.
  4. Only after a root cause is found, rerun the acceptance matrix (section 1) from free stream.
- **Data archive:** `/Users/florentdistree/Documents/Uni/AI/dgfem_handover_data/` holds `ab/` (A/B, A_ctrl, A_probe logs, configs and live CSVs, plus checkpoints `A_ck.out` step 100 and `B_ck_step90.out`), `fs/`, `w52/`, `w52m/`, `w56/`, `w57/` and `t5/`.
- **Git:** this document, `DGFEM_STATUS.md`, `DGFEM_TRACKS.md` and the monitoring tools are committed into the repository on branch `SA` under `docs/handover/2026-12-11/` and `tools/monitoring/`. The unmerged branches in section 8 stay **local and unpushed**, as agreed (no experimental branches pushed).
