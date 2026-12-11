# DG-FEM RANS solver: live status

*One file. Updates are only ever **appended at the end**, newest last, with a timestamp. Big wins are in **BOLD CAPS**.*

---

## Where we stand

| Area | Status |
|---|---|
| **SA-neg model (flat plate)** | ✅ works and is verified on the flat plate. p=1 converges to 1e-11. Mesh refinement gives cf −2.7 → −1.5 → −0.6% vs TMR SA |
| **Accurate run (y⁺=1, 4500 el, p=1)** | ✅ **converged to 2.0e-11**. cf −0.54%, C_D −0.84% vs TMR SA |
| **p=2** | ✅ stable on corner-graded meshes (cf +0.45%). The full mesh-refinement study at p=2 is still to do |
| **Linear solver** | ✅ assembled GMRES + MDF block-ILU is the SA default. It fixed the stalls on stretched meshes |
| **Multithreading (OpenMP)** | ✅ for the SA path. Identical results, 1e-10 reference in 32.5 s (88 s before). Scaling stops at ~8 threads |
| **SST** | ⏸ paused. Works at p=1, fails at p≥2 |
| **`SA` branch** | ✅ **tagged `v0.4-sa-neg-verified`** (`f2645aa`), **pushed to GitHub** together with the tag |
| **SA-neg MMS (order of accuracy)** | ✅ **rates ≈ p+1 at p=1,2,3** (ν̃ 2.0 / 3.2 / 4.1; 14/14 tests). Caveats: the p=1 ν̃>0 finest step gives 1.29; ft2 isn't exercised by this solution; p=3 on 16 cells isn't converged (the Newton/PTC driver fixes that) |
| **SA channel/Couette** | ✅ **matches the 1D SA reference: p=1 within 0.6 %, p=2 within 0.02 %** (τ_w, U_b⁺, u⁺, ν_t). Residual floor ~1e-8 (energy round-off at M=0.1). Couette p=2 stalls at 7.7e-3 (open) |
| **GPU / remote machine** | ✖ dropped. Mac only |

## Plan (approved 2026-12-07)

1. **Consolidate:** review, test and merge `w33` (which contains `w32`) into `SA` ✅
2. **Robust convergence to 1e-10 on accurate meshes** ✅ (root cause: linear solve)
3. **Verify SA-neg:**
   - MMS ✅ (rates ≈ p+1)
   - flat-plate h/p graph
   - channel/Couette vs 1D reference (1D ✅, 2D queued)
4. **Model variants:** SA-comp, QCR2000, SA-RC
5. **TMR bump with SA**

## What is left (analysis, 2026-12-07)

| # | Item | State | Next action |
|---|---|---|---|
| 1 | SA channel and Couette vs 1D reference | ✅ p=1 0.6 %, p=2 0.02 % | Couette p=2 stall (7.7e-3); merge `w35` after the full test suite |
| 1b | **Wall-shear diagnostic omits the Rusanov wall dissipation** λρ(u−u_wall) | found | include the full applied wall flux (adjoint-consistent); then channel τ_w = 1.00000 exactly. Also affects the flat-plate cf |
| 2 | Newton/PTC MMS driver | written (`w38`) | build; rerun p=2 and p=3 on 16 cells to 1e-10 → clean rates |
| 3 | MMS anomaly: ν̃ rate 1.29 (p=1, ν̃>0, finest mesh) | open | investigate once item 2 gives converged fine meshes |
| 4 | ft2 smoothness (SA-neg is C0 at ν̃=0 when ft2 is off) | open | MMS with small ν̃/ν so ft2 matters; accurate flat plate with ft2 on |
| 5 | SA-comp + QCR2000 | written (`w36`), formulas checked against TMR | build, unit tests, flat plate unchanged |
| 6 | TMR bump with SA | written (`w37`) | add the total-pressure/total-temperature inflow BC (TMR's condition), then run vs TMR cf/cp |
| 7 | Flat-plate h/p convergence graph | p=1 done, p=2 paused | finish with the GMRES+MDF default to 1e-10, plot vs slopes 2 and 3 |
| 8 | **k-ω SST at p≥2** | retest: **p=1 converged to 9.6e-11** (1900 el, cf −10 %, mesh-limited); p=2 running, residual falling steadily (1e-3 at step 33) | (a) retest with all fixes, no tricks ⏳; (b) if it fails: Bassi limited-state closure + projected wall ω (being written); (c) longer term: the k-g form (g=1/√ω, linear at the wall like SA) |
| 9 | SA-RC (rotation/curvature) | not started | needs second velocity derivatives; design spike |
| 10 | OpenMP for the Euler and SST paths | not done | later (performance phase) |

## Running now
- **CPU: SST retest, all fixes, no tricks.** p=1 ✅ converged to 9.6e-11 (126 steps). p=2 running: residual 4.7e-2 → 1e-3, CFL rising, no bursts so far.
- **Written, queued for one batch build and test:** w35 (channel/Couette), w36 (SA-comp, QCR), w37 (bump + TMR inflow BC), w38 (Newton MMS), w39 (full wall-flux diagnostic), w40 (SST limited-state option).
- *Rule:* code-writing agents run in parallel; builds and runs go one at a time.

## Open questions
- SA-neg with `ft2` off (our default) is only C0 at ν̃=0: the production slope jumps. Allmaras et al. make it C1 with `ft2` on (TMR's definition). Test: rerun the accurate case with `ft2` on.
- The MMS driver uses slow explicit-style pseudo-time: p=3 on the finest mesh doesn't reach 1e-10 within the time cap. It should be switched to the Newton/PTC solver.

---

## Log (oldest → newest)

### 2026-12-06
- SST paused; switched to SA-neg.
- **FD JACOBIAN PROBE BUG FOUND AND FIXED:** the perturbation was ~10% of ν̃ (~100% of k for SST).
- **p=2 NO LONGER DIVERGES:** the root cause was the leading-edge singularity polluting the solution. Corner-graded meshes fix it.
- **SA-NEG p=1 CONVERGES TO 1e-11 FROM FREE STREAM (93 STEPS).**
- **UNDEFINED-BEHAVIOUR BUG IN MESH CONNECTIVITY (std::minmax) FOUND VIA THE LINUX BUILD AND FIXED.**
- **O(N²) BUG IN THE JACOBIAN CONSTRUCTION FOUND AND FIXED: 2.5–3.6× FASTER.**
- **MULTITHREADING WORKS: SAME CONVERGED ANSWER, 1e-10 REFERENCE IN 32.5 s INSTEAD OF 88 s.**

### 2026-12-07
- New plan approved. No GPU, no remote machine. Models first, performance later.
- The pre-merge review found a blocker: the O(N) feasibility probe would break SST's checks. Fixed (opt-in per-element check) and tests added.
- **ROOT CAUSE OF THE STRETCHED-MESH STALL FOUND AND FIXED: THE LINEAR SOLVE. THE ACCURATE y⁺=1 RUN NOW CONVERGES TO 2.0e-11 (10 STEPS FROM THE STALLED STATE, CFL DOUBLING EVERY STEP).**
- **MERGED INTO `SA`: SA-NEG, THE SOLVER FIXES AND THE MULTITHREADED SA PATH (`204adae`). ALL 663 TESTS PASS; THE 1e-10 REFERENCE IS BIT-IDENTICAL.**
- **1D SA CHANNEL REFERENCE WORKS:** Re_τ 180 centreline u⁺ = 18.47; log fit κ = 0.404, B = 4.97 (SA theory: κ = 0.41, B ≈ 5). 8 tests pass.
- SA-neg MMS: interim observed rates (refinement 4 → 8 → 16 cells):

| Case | p | ρu rates | ν̃ rates | Expected | Notes |
|---|---|---|---|---|---|
| ν̃ > 0 | 1 | 2.11, 2.03 | 2.04, **1.29** | 2 | ν̃ drops on the finest step: to investigate |
| ν̃ > 0 | 2 | 2.68, 2.69 | 3.28, 3.18 | 3 | ν̃ optimal; ρu ≈ p+½ (as seen before for the mean flow) |
| ν̃ > 0 | 3 | 3.90, 3.92 | 4.10, 4.15 | 4 | finest mesh not fully converged (residual 2e-3) |
| ν̃ crossing 0, ft2 off | 1 | 2.12, 2.08 | 2.13, 2.04 | 2 | |
| ν̃ crossing 0, ft2 off | 2 | 2.78, 2.85 | 2.54, 3.02 | 3 | |
| ν̃ crossing 0, ft2 off | 3 | 4.03, 3.89 | 3.60, 4.66* | 4 | *16-cell solve not converged |
| ν̃ crossing 0, ft2 on | 1–3 | same as ft2 off to 3 digits | | | ft2 not exercised (χ ~ 5 ⇒ ft2 ~ 4e-6) |
- **SA-NEG MMS ORDER-OF-ACCURACY VERIFIED: RATES ≈ p+1 AT p=1, 2, 3 (ν̃: 2.0 / 3.2 / 4.1), INCLUDING THE CASE WHERE ν̃ CROSSES ZERO. 14/14 TESTS.** Plot: `dgfem-wt-D-channel/output/verification/sa_mms/sa_neg_mms_rates.png`.

---

- **TAGGED THE VERIFIED BASELINE: `v0.4-sa-neg-verified` (`f2645aa`), ALL 667 TESTS PASS.**
- Written, waiting to build: the SA-comp + QCR2000 variants (`w36`; formulas checked against TMR), the TMR bump with SA (`w37`; the inflow differs from TMR's total-pressure condition, to fix), and the MMS driver on Newton/PTC (`w38`).

- **SA-NEG CHANNEL AND COUETTE MATCH THE 1D SA REFERENCE: p=1 WITHIN 0.6 %, p=2 WITHIN 0.02 % (A 30× REDUCTION FROM p=1 TO p=2).** New body-force test passes. Found: the wall-shear diagnostic omits the Rusanov wall term (adding it gives τ_w = 1.00000, the exact momentum balance).

## Updates (appended, newest at the bottom)

**2026-12-07 (earlier) — VERIFIED VERSION TAGGED `v0.4-sa-neg-verified` AND PUSHED. SA-NEG CHANNEL/COUETTE MATCH THE 1D REFERENCE (p=1 0.6 %, p=2 0.02 %).**

2026-12-07 19:43 — SST retest (all fixes, no tricks): p=1 converged to 9.6e-11 in 126 steps (corner-graded 1900 el; cf −10 %, mesh-limited). p=2 running: residual 4.7e-2 → 1e-3 by step 33, CFL rising, no bursts so far. Six branches are written and queued for one batch build and test (channel/Couette, SA-comp/QCR, bump + TMR inflow, Newton MMS, full wall-flux diagnostic, SST limited-state).

**2026-12-07 19:57 — K-ω SST NOW CONVERGES AT p=2: RESIDUAL 5.5e-11 IN 70 STEPS, ZERO REJECTIONS, NO TRICKS (UNCHANGED TMR SST-Vm MODEL). ON THE SAME 1900-EL MESH, p=1 → p=2 CUTS THE cf ERROR FROM −10 % TO −1.3 % (C_D −9.6 % → −1.5 %).** It works because of today's solver fixes: the Jacobian probe size, assembled GMRES + MDF, and the corner-graded mesh. The Bassi limited-state option isn't needed; it stays off and available.

**2026-12-07 20:13 — BATCH 1 MERGED INTO `SA` AND PUSHED (`5907c8c`): SA CHANNEL/COUETTE, SA-COMP + QCR2000, TMR BUMP + TOTAL-PRESSURE INFLOW, NEWTON-BASED MMS, FULL WALL-FLUX cf DIAGNOSTIC, SST LIMITED-STATE OPTION. 687/687 TESTS.** The new cf matches the old to 0.001 % (C_D +0.044 %, now with the Rusanov wall term). Newton MMS: p=2 converges in 7–9 steps, rates 3.2–3.3; p=3 rates 4.1.


2026-12-07 21:45 — SST family, level L0 at p=1 (1392 el): the outputs converged (cf 2.408e-3, C_D 2.563e-3), but the residual stalled at about 3e-8, so I stopped the family and diagnosed it. Every test restarted from the same state:
- a linear solve tightened to 1e-11 gives the same residual sequence;
- matrix-free JFNK (an exact directional derivative) gives the same sequence;
- smoothed model switches give pure Newton (CFL 1e8) but an exact 4-step cycle at about 4e-9.

So the solver is not the cause. The leftover residual sits in the log-ω equation at the boundary-layer edge, where k undershoots below zero (−2.6e-8, about 3× the freestream k). The likely root cause is the mesh: with ny=24 the wall-normal growth is 1.62, so the BL edge falls inside one cell and p=1 cannot represent the k-ω edge front. Running now: the same x-mesh with ny=40 from free stream, to test this.
The dashboard now compares SST runs against the TMR SST-Vm data (CFL3D finest grid profiles, ν_t, cf(x)).

2026-12-07 22:25 — The root cause of the SST stall is confirmed: the boundary-layer edge was not resolved.
- **Test:** same x-mesh, ny 24 → 40 (2320 el, p=1), from free stream.
- **Convergence:** 1.26e-11 in 98 steps, with a clean, accelerating final drop and no cycling (ny 24 stalled at 3e-8).
- **Accuracy:** cf(0.97) −3.4 % and C_D −3.2 % vs TMR SST-Vm (ny 24: −10.5 %).
- **Independent verifier:** satisfied on both. It recomputed cf and C_D from wall.csv and they match exactly.
- **Caveats the verifier flagged:**
  - k still undershoots below zero at the BL edge (clipped, as Bassi does).
  - Transition near x≈0.01 happens late.
  - μ_t is about 4.5 % low in the log layer.
  - At equal degrees of freedom, p=1 is less accurate than CFL3D. p=2 is the fix.
- **Running now:** p=2 on the same mesh, started from the p=1 solution.

2026-12-07 23:05 — The SST channel (Re_τ 180) is now compared against the 1D SST reference, with PTC to a 1e-10 target. First attempt at p=2: an exact 3-cycle at residual 0.1, because the channel driver always ran the hard realizability limiter. I added the `sst.realizability` key to the channel driver (`9e523ea`) so it uses the same settings as the flat plate (limiter off, smooth k clip). With that, both orders converge:

| Order | Residual floor | Steps | τ_w | u⁺ centre | U_b⁺ | k⁺ | ν_t |
|---|---|---|---|---|---|---|---|
| p=1 | 2.9e-10 | 65 | 1.0000 | −2.8 % | −2.9 % | 5.7 % | 0.8 % |
| p=2 | 5.8e-10 | 76 | 1.0000 | +0.7 % | +0.7 % | 1.4 % | 0.2 % |

The floors at 3–6e-10 are energy round-off at M=0.1. These results are not yet independently verified.

Running in parallel now, since the solver is serial and the Mac has 4 performance cores:
- SST flat plate p=2 on ny 40, segment 2;
- SST flat plate L1 at p=1 (ny 60);
- SA on the TMR bump at p=1;
- SST channel at p=3 and a finer p=2;
- an agent multithreading the SST path.

2026-12-07 23:55 — Several results since the last update.
- **SA bump, first run (default mesh, 5184 el, p=1): wrong answer.** cf is 1.8–2× TMR upstream of the bump (cp is roughly right), and the residual stagnates at 4e-4.
  - Ruled out: the cf definition (identical to the flat plate's) and GMRES accuracy (it now converges and the result does not change).
  - Root cause is the mesh again. ny 36 stretched to y=5 gives a growth of 1.43, so only about 2 cells cross the boundary layer, and ν̃ goes negative inside the BL.
  - Now running: the bump on a refined mesh (15840 el, ny 72 growth 1.18, 28 cells on the bump, cell sizes matched at the bump junctions), multithreaded.
- **SST channel p=3:** it cycles at 7e-4 because the SST eddy-viscosity limiter max(a1 ω, Ω F2) flips at 4–16 quadrature points per step. p=1 and p=2 converge. Logged and parked.
- **SST multithreading (w41):**
  - Every residual evaluation is allocation-free and parallel.
  - The Jacobian's feasibility check is now element-local, which removes an O(N²) cost.
  - The parallel residual matches the serial one bit for bit.
  - An independent reviewer approved it, with minor comments only.
  - The full test suite is running on the merged code; it merges into `SA` if everything passes.
- **SST flat plate p=2 (ny 40):** still in the physical transient. cf(0.97) is falling 3.9e-3 → 2.9e-3 and continuing.

2026-12-08 00:40 — SST p=2 on the L0 x-mesh with ny 40 failed.
- **Symptom:** after the transient, the residual grew steadily (6e-4 → 4.6e-2) while the CFL fell. The per-element residual map puts the growing mode in the cells just upstream of the leading edge (x ≈ −1e-5 to −1e-4, first cell row): the singular corner.
- **Cause:** the same leading-edge corner effect we found for SA at p=2. This mesh's first streamwise cell (2.7e-5) is 4× coarser than on the g60 mesh (7.1e-6), where SST p=2 converged.
- **Rerun:** g60 x-distribution (16+60 cells, growth 1.2, which resolves the corner) with ny 40 (which resolves the BL edge). That is 3040 el at p=2, multithreaded.
- **Channel:** the finer p=2 channel (y+ 0.5) shows the same limiter 2-cycle as p=3 (12 points flipping the a1 limiter). Recorded as an open item. The y+ 1 p=2 result stands.
- **Merge testing:** the OpenMP full test suite hit 2 timeouts. Both tests run the Euler/laminar assembly path, which is documented as not OpenMP-safe and is not touched by this change. Now running the full suite on a serial build of the merged code.

2026-12-08 01:20 — SST L1 at p=1 (5220 el, ny 60) converged to 1.7e-11.
- **Result:** cf(0.97) −0.33 % and C_D −0.19 % vs TMR SST-Vm.
- **Independent verifier, convergence and numbers:** satisfied. It recomputed cf and C_D exactly, and the restart between segments was seamless.
- **Independent verifier, mesh convergence:** not satisfied, and I agree.
  - From L0 to L1 the cf error shifts by about +3 % almost uniformly along the plate (x=0.1: −0.6 → +2.2 %; x=0.97: −3.4 → −0.3 %), so x=0.97 sits close to where the error crosses zero.
  - The profiles are not converged either: there is still a 2–3 % buffer-layer velocity deficit, and the k undershoot just outside the boundary layer has not shrunk.
  - L2 (11790 el, ny 90, multithreaded) is running to settle it.
- **Also running:** SST p=2 on the corrected mesh (g60 x + ny 40), now at step 25 (4e-5), and the refined SA bump.
- **Merged into `SA` and pushed:** SST multithreading (`2806cf5`; serial suite 688/688) and the tracker (`901f2d0`).

2026-12-08 01:55 — The SA bump error is NOT mesh resolution.
- **Finding:** the refined mesh (15840 el) gives the same cf, about 1.9× TMR. Earlier I blamed the mesh; that was wrong.
- **Ruled out:** a new split of the wall shear (commit `fc5b73c`) shows the Rusanov ghost part is negligible. The viscous shear itself is about 2× TMR, even on the flat section upstream of the bump.
- **Contradiction:** the same SA operator matches TMR on the flat plate. A quick estimate from the bump's own near-wall velocity profile gives roughly the TMR value.
- **Next:** an agent is comparing the bump driver's setup line by line with the flat-plate driver (μ/Re, inflow BC, wall tagging, normals and penalty length on the spline mesh, cf post-processing).
- **Bump runs:** stopped until the cause is found.

2026-12-08 00:24 — Correction: my last three entries carry wrong times. "00:40", "01:20" and "01:55" actually happened between about 23:40 and 00:20.

**2026-12-08 00:24 — FOUND AND FIXED THE SA BUMP BUG: THE WALL-SHEAR POST-PROCESSING READ PAST THE END OF THE FACE-NORMAL ARRAY, SO EVERY BUMP cf, y+ AND C_D WAS EXACTLY 2× (AND y+ √2×). THE FLOW SOLUTION ITSELF WAS RIGHT.**
- **Effect of the fix:** on the flat section upstream of the bump, cf is now within 1–2 % of TMR (x=0.066: 0.982 of TMR; x=0.18: 0.976; x=0.33: 0.988).
- **Evidence:** an agent evaluated μ du/dy directly at the wall, and it matched the operator's consistency term.
- **Merged into `SA` and pushed:** `f3b8db0`, together with the new cf_viscous / cf_convective diagnostic columns (`fc5b73c`).
- **Still to resolve:** that check was on the old, unconverged coarse run, which still reads 10–50 % low on the crest and aft part of the bump. The refined-mesh bump has restarted with the fixed binary; that run will show whether the gap is resolution or something else.

2026-12-08 01:47 — SST L2 at p=1 (11790 el) reached 9.8e-11, but the finish is not clean: a plateau at about 5e-10 and 4 rejections before the last drop. A short continuation is checking it. Its outputs are cf(0.97) +1.45 % and C_D +1.6 % vs TMR SST.
- **p=1 family so far:** L0 −3.4 %, L1 −0.33 %, L2 +1.45 %. Not monotone.
- **My mistake:** I kept the first wall cell at y+ 1 on every level, so the near-wall region was never refined and this is not a true refinement family.
- **Rerunning:** L1 at y+ 0.667 and L2 at y+ 0.444, with ny and nx scaled as before.
- **SST p=2 on the corrected mesh (3040 el):** step 225, residual 5e-5. Its cf(0.97) is about −0.7 % and still settling.

2026-12-08 02:03 — Confirmed that SST L2 (y+ 1) is truly converged: 8 more steps took the residual from 8.8e-11 down to 9.4e-15 with no rejections, and the outputs did not change. Refined SA bump (fixed cf, still unconverged at residual 2.7e-3): cf is within 0.3–0.7 % of TMR for x < 0.35 and cp matches; it is 3–6 % low on the crest and 14–25 % low on the aft bump (x 0.86–1.0). It continues automatically. The strictly refined L1 (y+ 0.667) is running.

2026-12-08 02:17 — SA bump, refined mesh (15840 el, p=1) with the fixed cf. It stagnates at residual 5e-4. The leftover residual sits in the near-wake cells just behind the trailing edge (x 1.56–1.64, first row on the symmetry line), where the constrained Newton step is cut to 0.3–0.8 every step. The cf stations are frozen to 1e-4, so these values are what this mesh gives:

| x | cf vs TMR SA |
|---|---|
| 0.07–0.33 (upstream) | −0.3 to −0.7 % |
| 0.63 | −3.1 % |
| 0.75 | −7.4 % |
| 0.87 | −13.8 % |

cp matches TMR within about 0.02. The deficit on the aft bump is most likely p=1 resolution (28 cells over the bump). Open: the trailing-edge near-wake stagnation, and a p=2 or finer bump run. Bump runs are paused to give the SST work the cores.

2026-12-08 02:19 — SST p=2 on the corrected mesh (g60 x + ny 40, 3040 el): the outputs have converged but the residual has not.
- **Outputs:** cf(0.97) 2.6757e-3 (−0.56 % vs TMR SST-Vm) and C_D 2.8329e-3 (−0.71 %), jittering by ±0.05 % from step to step. Not yet independently verified.
- **Residual:** stuck around 1e-6. The switch log shows dozens of quadrature points flipping between branches of the SST model's min/max functions every step (CDkω floor 17–44, arg1 11–29, a1 eddy-viscosity limiter 1–12, k clip 2–12), with about 1080 more points within 1 % of the a1 limiter. That non-differentiability is what stops Newton.
- **Test, not yet adopted:** a restart with C1-smoothed switches (relative width 1e-3, already an option in the code). If it reaches 1e-10 with cf and C_D unchanged within the ±0.05 % jitter, the floor is only a kink effect. Whether to adopt smoothing is a decision for you.

2026-12-08 02:37 — Strictly refined SST family at p=1, with the first wall cell now refined too:

| Level | Elements | First-cell y+ | Residual | cf(0.97) vs TMR | C_D vs TMR |
|---|---|---|---|---|---|
| L0 | 2320 | 1 | 1.3e-11 | −3.42 % | −3.24 % |
| L1 | 5220 | 0.667 | 7.8e-12 (clean final drop) | −1.82 % | −1.83 % |

From L0 to L1 the error drops by a factor of 1.88 (2.25 is the ideal second-order value for this refinement ratio). The earlier +1.45 % at L2 came from a mesh that kept y+ 1. The first-cell height alone moves cf by about 1.5 % at p=1.
Now running: strict L2 (y+ 0.444) and strict L3 (26.5k el, y+ 0.30).
The C1-smoothing test was invalid. A bug in that option (off in every production run) made the smooth minimum go hugely negative when one branch is around 1e20 (arg1's CD branch at the CDkω floor), so F1 jumped. Fixed on branch w43 (not merged); the test is rerunning with the fix.

2026-12-08 03:16 — SST p=2 residual floor (about 1e-6 on g60 x + ny 40): root cause narrowed down.
- **Smoothing test, rerun:** a second bug in the optional smoothing turned up (floating-point cancellation: smin(1, 1e20) returned 0). Fixed with the cancellation-free form on branch w43 (not merged).
- **Result with correct smoothing:** cf(0.97) is 2.6754e-3, against 2.6757e-3 without smoothing (0.01 %), so the p=2 answer is robust. The residual still stays near 1e-6.
- **What remains:** the k clip max(k, 0) at about 1900 quadrature points where k undershoots below zero (down to −6.9e-6, about 4 % of peak k) at the boundary-layer edge. That is the edge front under-resolved at p=2, the same root cause as at p=1, just finer.
- **Now running:** p=2 on g60 x + ny 60 (4560 el, multithreaded), keeping the corner resolution (first-cell dx/dy 1.3) and adding resolution at the edge.
- **Mesh rule learned:** p=2 needs leading-edge corner cells with dx/dy around 1–2. The L0/L1 family meshes (dx/dy about 5) went unstable at p=2.
- **Also running:** strict L2 and L3 at p=1.

2026-12-08 04:15 — Strict SST p=1 family, independently verified.

| Level | Elements | First-cell y+ | Final residual | cf(0.97) vs TMR | C_D vs TMR |
|---|---|---|---|---|---|
| L0 | 2320 | 1 | 1.3e-11 | −3.43 % | −3.24 % |
| L1 | 5220 | 0.667 | 7.8e-12 | −1.83 % | −1.85 % |
| L2 | 11790 | 0.444 | 6.4e-15 (confirmed by a continuation run) | −0.69 % | −0.80 % |

The verifier confirmed:
- every level converged below 1e-10;
- the outputs approach TMR from below, about uniformly for x ≥ 0.3;
- the profiles converge: μ_t peak 220.9 vs TMR 221.4, the negative-k undershoot shrinks about 2× per level.

The verifier was not satisfied with "second order":
- the order observed from these 3 levels is only 0.7–0.8, so L0 is probably pre-asymptotic;
- cf at L2 shifts by 2 % between first-cell y+ 1 and 0.44;
- near the leading edge (x=0.03) cf converges to about +3 % above TMR;
- the edge velocity sits 0.3 % above TMR's.

At equal unknowns, DG p=1 is still 2–5× less accurate than CFL3D. Strict L3 (26.6k el) is running to settle the order.

**2026-12-08 07:17 — K-ω SST (TMR SST-Vm, UNCHANGED MODEL) NOW CONVERGES TO 1e-10 AND BELOW ON A STRICTLY REFINED MESH FAMILY, AND ITS ERRORS SHRINK STEADILY TOWARD TMR: L2 (11790 el, p=1) CONVERGES TO 6.4e-15 WITH cf(0.97) −0.69 % AND C_D −0.80 % VS TMR SST-Vm. THE CONVERGENCE AND THESE NUMBERS ARE INDEPENDENTLY VERIFIED.**

Morning summary of the night:
- **Root causes found and fixed. No model changes, no tuning.**
  1. The SST stall came from the mesh: the boundary-layer edge was under-resolved, so k undershot and the model's switches cycled. A mesh that resolves the edge fixes it.
  2. p=2 needs leading-edge corner cells with dx/dy ≈ 1–2. A coarser corner (dx/dy ≈ 5) produces a growing mode at the leading edge.
  3. My first "family" kept y+ 1 on every level, which is why it looked non-monotone. The strict family scales the first cell too.
  4. **The SA bump cf was exactly 2× because of an out-of-bounds read in the post-processing.** Fixed and merged (`f3b8db0`). Upstream of the bump it now agrees with TMR within 0.3–0.7 %.
  5. The optional switch smoothing (off by default) had two numerical bugs. Fixed and merged with tests (`651be02`).
- **Merged into `SA` and pushed:**
  - SST multithreading, with the threaded residual bit-identical to serial;
  - the bump cf fix;
  - the smoothing fix;
  - the `sst.realizability` switch for the channel driver.
  - Full test suite: 690/690.
- **SST channel vs the 1D reference:** p=1 u+ −2.8 %; p=2 +0.7 %, k+ 1.4 %, ν_t 0.2 %. The residual floor of 3–6e-10 is energy round-off at M=0.1.
- **Still open:**
  - **SST p=2:** on g60 x + ny 60 (4560 el, still running), cf(0.97) is +0.06 to +0.15 % and C_D −0.65 % vs TMR. The residual is around 1e-4 and still falling. The earlier p=2 mesh (ny 40) stalled near 1e-6 because of k-clip kinks at the k undershoot at the BL edge.
  - **Strict L3:** running, to settle the order of accuracy. The verifier measured 0.7–0.8 from 3 levels, not yet 2.
  - **SA bump:** about 7 % low on the crest and 14 % low aft of it at p=1. A run with 44 cells over the bump is going to test whether that is resolution. The near-wake residual stagnation is also open.
  - SST channel at p=3 and at y+ 0.5: a 2-cycle from the a1 limiter.

2026-12-08 08:24 — SA bump: the cf deficit aft of the crest is discretization error.
- **Evidence:** going from 28 to 44 cells over the bump (21600 el, p=1) roughly halves the cf error everywhere on and behind the bump, an observed order of about 1.5–2:

| x | 28 cells | 44 cells |
|---|---|---|
| 0.63 | −3.2 % | −1.5 % |
| 0.75 | −7.4 % | −4.2 % |
| 0.87 | −13.9 % | −7.3 % |
| 1.00 | −23.7 % | −10.9 % |
| 1.20 | −12.1 % | −5.3 % |
| 1.40 | −7.5 % | −3.6 % |

- **Upstream:** unchanged at −0.7 to −0.9 %.
- **Residual:** both runs stagnate at about 5e-4 in the near wake behind the trailing edge (still open). The cf stations are frozen there.
- **Next for the bump:** p=2, or a finer bump.
- **SST p=2, g60 x + ny 60:** cf(0.97) 2.6906e-3 (−0.01 % vs TMR), C_D 2.835e-3 (−0.65 %). The residual is down to 2.6e-5, but the CFL has fallen to about 80: 2–15 elements are locally step-limited on almost every step, which blocks the CFL growth rule. Identifying those elements when the segment ends.

2026-12-08 08:52 — SST p=2 on g60 x + ny 60, segment 1 (375 steps): residual 2.9e-6, cf(0.97) about −0.2 %, C_D −0.63 %. The leftover residual and the locally limited elements sit at the boundary-layer edge near the end of the plate (x 1.53 and 1.83, y 0.014–0.028). There the plate cells are about 0.25 long (growth 1.2), so the k-ω edge front is under-resolved streamwise — the same root cause again. Started p=2 on 16+90 cells (growth 1.12, first cell 8.9e-6, corner still resolved) × ny 60, 6360 el, projected from the p=2 solution. Segment 2 of the current mesh also continues.

2026-12-08 09:28 — Four-level strict SST p=1 family, independently verified.

| Level | Elements | Final residual | cf(0.97) vs TMR | C_D vs TMR |
|---|---|---|---|---|
| L0 | 2320 | 1.3e-11 | −3.43 % | −3.24 % |
| L1 | 5220 | 7.8e-12 | −1.83 % | −1.85 % |
| L2 | 11790 | 6.4e-15 | −0.69 % | −0.80 % |
| L3 | 26595 | 3.9e-11 (2.2e-12 on the check run) | +0.14 % | −0.04 % |

- **Convergence:** verified, all four levels ≤ 1e-10.
- **Accuracy: verifier NOT satisfied with "converges to TMR".**
  - The successive differences shrink only by a factor of about 1.39 per level, an observed order of 0.8 that is stable between the two triples. The sequence is passing through TMR, not settling on it.
  - Extrapolated, the DG continuum value is 1.7–2.1 % above TMR's own extrapolated value, against TMR's uncertainty of 0.2–0.3 %.
  - Near the leading edge (x=0.03) cf is stuck at +3.3 %.
- **Leads (not discretisation):**
  1. The DG edge velocity is 1.0017 U∞ on every level, against TMR's 0.9985, with a 0.4 % velocity overshoot at the BL edge that does not shrink. That suggests a boundary-condition difference (TMR uses total-pressure inflow, pressure outflow and a far-field top).
  2. Our wall ω condition (correlation-based friction velocity, fixed Δd1+) differs from TMR's grid-based formula.
- **Next:** check the flat-plate boundary conditions against TMR's.

2026-12-08 09:45 — Merged into `SA` and pushed (`774b03b`): the flat-plate drivers (SST and SA) now accept `bc.inflow: total`, TMR's subsonic total-pressure/total-temperature inflow (p0/p∞ 1.02828, T0/T∞ 1.008, confirmed from TMR's BC figure). The default (`farfield`) is bit-identical. Independent reviewer approved; full suite 692/692. Running now: strict L0 and L1 with the TMR inflow, to measure its effect on the edge velocity and cf. TMR's top boundary is a Riemann far-field condition; ours imposes the free stream through the Rusanov flux. That is the next difference to look at. SST p=2 on g60 x + ny 60: stopped at a residual floor of about 1e-6 (k-clip kinks at the BL edge front); cf(0.97) −0.24 %, C_D −0.64 %.

2026-12-08 10:01 — Merged into `SA` and pushed (`1f18d0f`): the characteristic Riemann far-field condition (FAR_FIELD_RIEMANN, Blazek / Carlson) and `bc.top: riemann` for the flat-plate drivers. Together with `bc.inflow: total` this reproduces TMR's flat-plate boundary conditions. The default is bit-identical; independent reviewer approved; full suite 696/696. One reviewer caveat: where the normal velocity at the top boundary is close to 0, the upwind switch is non-smooth. Running now: L0 with inflow total only, L0 with total + Riemann, and L1 with inflow total, to compare against the far-field baseline.

2026-12-08 10:04 — First result with TMR's total-pressure inflow (L0, p=1): cf(0.97) 2.5831e-3, 0.6 % lower than with the free-stream inflow (2.5987e-3), the direction and size expected from the edge-velocity effect. A cf shift of −0.6 % per level would close about a third of the 1.7–2.1 % gap to TMR's extrapolated value. New problem: with this inflow condition Newton stalls at about 8e-7 (steps rejected even at CFL 10–100), where the free-stream inflow converged to 1e-11. That points to a weakly damped global mode in the mass flow or pressure (a total-pressure inflow with a pressure outflow does not pin the mass flow). The SA bump uses the same inflow and also stagnates; that stagnation may share this cause and is worth re-checking. Under investigation.

2026-12-08 10:10 — **CONFIRMED: THE BL-EDGE VELOCITY OFFSET WAS OUR INFLOW BOUNDARY CONDITION.** With TMR's total-pressure inflow the L0 edge velocity is 0.99841 U∞ (TMR 0.9985); with our old free-stream inflow it was 1.00162. cf(0.97) drops 0.6 %. Still open: with this inflow, Newton develops a slowly growing mode after about 1e-7 (the residual grows even at CFL ~2). An agent is diagnosing it from the saved state.

2026-12-08 10:25 — L0 with both TMR boundary conditions (total-pressure inflow + Riemann top): edge velocity 0.99852 U∞, matching TMR's 0.9985 to 4 digits. cf(0.97) 2.584e-3 (−0.57 % vs our old far-field setup), C_D 2.745e-3. Same convergence problem as the inflow-only run: the residual floors at about 2–5e-7 with an oscillating growing mode. So the instability comes from the total-pressure inflow, not the top boundary. Diagnosis in progress.

2026-12-08 10:33 — L1 with TMR's total-pressure inflow converged cleanly to 8.3e-11, so this BC can converge; the L0 stall is something specific and is being diagnosed. Edge velocity 0.99848 U∞ (TMR 0.9985). cf(0.97) 2.626e-3 and C_D 2.784e-3, both 0.59 % below the run with our old far-field inflow, the same shift as at L0.
Second modelling offset: our wall ω uses Δd1+=0.1. In the 1D channel study that gives cf +0.36 % above the smooth-wall limit (0.04 % at Δd1+=0.01). TMR's wall formula tends to the smooth-wall limit as their grid is refined.
Running now: L1 with all three TMR-consistent settings (total inflow, Riemann top, Δd1+=0.01). If that holds, I will rerun the strict family with these BCs.

2026-12-08 10:40 — Diagnosis of the L0 stall with the TMR inflow (agent, with eigenvalues and Jacobian checks): the inflow condition is NOT the cause.
- Its face Jacobian is consistent and smooth (FD error ~1e-8), and with turbulence frozen the mean flow converges quadratically (1e-6 → 1e-12).
- **The real cause:** an unstable, non-smooth log-ω mode (Jacobian eigenvalue +6700, pure log ω) in the first cell row above the symmetry plane just upstream of the leading edge (x −1e-3 to −1e-4, y 2.7e-6). A weaker one sits at the leading edge in the boundary layer (x≈0.01).
- **The same mode is present in the converged far-field solution.** That run converged only because its path happened to reach Newton's basin of convergence. Whether a run converges is therefore path-dependent, and this also explains the earlier p=2 leading-edge problems.
- **Ruled out:** switch smoothing (no effect) and the SST min/max switches.
- **Candidates, from theory:**
  - the log-ω gradient source Γ|∇ln ω|², which is anti-dissipative and becomes enormous where ω drops from about 1e7 at the wall to freestream across one cell at the corner;
  - the upwinding by the sign of the mass flux on faces where ρv≈0;
  - the max() in the interior penalty.
- **Next:** decompose that equation term by term in those cells, then fix the discretisation at the corner with a theory-based approach. TMR's inflow stays.

2026-12-08 10:41 — L1 with total inflow + Riemann top + Δd1+=0.01 collapsed early: steps rejected down to CFL 0.006 from step 53. A 100× larger wall ω makes the leading-edge log-ω mode much worse, consistent with the diagnosis. Δd1+ stays at 0.1 until that mode is fixed at its root. Term-by-term diagnosis in progress.

2026-12-08 10:53 — **ROOT CAUSE OF THE LEADING-EDGE log-ω INSTABILITY FOUND: THE CROSS-DIFFUSION BRANCH OF MENTER'S F1, 4ρσ_ω2 k/(CD_kω d²), EVALUATED WITH ELEMENT-WISE GRADIENTS.** Next to the symmetry plane just upstream of the leading edge, the wall-normal slopes of k and ln ω are discretisation noise (they should be about 0 by symmetry). The 1/d² factor (d ≈ 3e-4) turns that noise into an F1 flip from 1 to 0.02: an order-one kink and positive feedback (Jacobian eigenvalue +6700). Removing only that branch removes both the kink and the mode; every other candidate term leaves it. So this is our discretisation, not the SST model. It also explains why convergence depended on the solver's path, and the p=2 and Δd1+ sensitivity.
- **Fix being implemented:** an option to evaluate CD_kω from the BR2-lifted gradients of k and ln ω, consistent with how the Γ|∇ln ω|² source is already treated (Bassi et al. 2005). The default stays bit-identical. Test: restart the stalled L0 TMR-inflow case and see whether it reaches 1e-10.

2026-12-08 11:27 — **THE LEADING-EDGE log-ω FIX WORKS: THE STALLED CASE (L0, TMR INFLOW) CONVERGES TO 6.8e-11 WITH THE CROSS-DIFFUSION TERM COMPUTED FROM LIFTED GRADIENTS. THE OLD VERSION STALLED AT 8e-7. INDEPENDENTLY VERIFIED: GENUINE CONVERGENCE, OUTPUTS FROZEN.**
- **Merged into `SA` and pushed:** `5b4271d`, option `sst.cross_diffusion_gradient: lifted` (default unchanged and bit-identical).
  - Reviewer approved.
  - Full suite 701/701.
  - The lifted-minus-element-wise difference shrinks at O(h) to O(h²) on smooth data.
- **Verifier caveats:**
  - log ω alone sets the criterion and passes with only a 1.46× margin.
  - On this coarse mesh the option changes μ_t at the BL edge substantially (−12 to −45 %), and cf(0.97) by −0.35 %.
  - That must shrink with refinement before cf is quoted.
- **Edge velocity:** 0.99845 U∞, matching TMR.
- **Running now:** strict L0 and L1 with the full TMR-consistent setup (total inflow, Riemann top, lifted CD) to rebuild the family. L2 with the TMR inflow only is also running.

2026-12-08 11:49 — L0 from free stream with the full TMR-consistent setup (total inflow, Riemann top, lifted CD): it reached 1.3e-6, then a rejection at CFL 5.9e4 collapsed the CFL to about 0.3, and the residual grows at low CFL. The lifted CD removed the symmetry-row mode, but a second unstable mode remains in the first plate cells after the leading edge (x 1e-4 to 1e-3; eigenvalues about 7.7e3 ± 7.7e3i, found in the earlier diagnosis). Restarting from a nearly converged state does converge, so the outcome still depends on the solver's path. The diagnosis agent is isolating that mode term by term. Candidates: F1 on faces still from element-wise gradients, the wall ω boundary condition near the leading edge, the k clip, and genuine leading-edge transition dynamics of SST. The y+-1 family from earlier (free-stream inflow, element-wise CD) converged by its path and stays valid as a result.

2026-12-08 12:10 — L0 with the full TMR-consistent setup (total inflow, Riemann top, lifted CD) converged from free stream to 7.3e-11 in 336 steps, after two setbacks at low CFL. The last steps decay linearly (CFL toggling 7e4/1.5e5), and the margin is thin.
- Results: cf(0.97) 2.575e-3 (−4.3 % vs TMR), C_D 2.733e-3 (−4.2 %), edge velocity 0.99857 U∞ (TMR 0.9985).
- Running: L1 with the same setup, and L2 with the TMR inflow only.
- Diagnosis of the remaining leading-edge mode is in progress.

2026-12-08 12:24 — **SECOND LEADING-EDGE MODE ALSO FOUND: AGAIN THE CROSS-DIFFUSION BRANCH OF F1. THIS TIME IT IS THE NEGATIVE-k UNDERSHOOT AT THE WALL JUST PAST THE LEADING EDGE GIVING CD_kω THE WRONG SIGN (d ≈ 1e-6), PLUS THE SYMMETRY ROW, WHERE THE LIFTING DOES NOT YET ENFORCE THE ZERO NORMAL GRADIENT.** In the continuous solution F1 = 1 at both places, so this is our discretisation, not RANS dynamics. Ruled out: face-point lifted CD, the production limiter, Γ|∇ln ω|², the upwinding, the penalty, the wall ω boundary condition near the leading edge. Evidence: with that branch disabled (diagnostic only), the reproduced state converges to 5e-13 in 13 steps, and cf and C_D change by < 0.04 %. Being implemented: (1) CD_kω from the clipped-k gradient, consistent with the k clip used everywhere else in the closure; (2) the symmetry-plane zero normal gradient imposed in the corrected gradient. Neither changes the model.

2026-12-08 12:28 — Strict L2 (11790 el) with the TMR total-pressure inflow (CD from element-wise gradients) converged to 4.1e-11: cf(0.97) 2.656e-3 (−1.30 %), C_D 2.814e-3 (−1.38 %), edge velocity 0.99852 U∞. With this inflow, L1 → L2 moves cf by the same step as the far-field family, about 0.6 % lower throughout. An extrapolated gap of about 1–2 % to TMR remains open (low observed order; the wall ω Δd1+ effect of about 0.36 %). Next: the robust CD fix (w48) for the leading edge, possibly also for the p=2 residual floor at the BL edge (the same k-undershoot mechanism).

2026-12-08 12:51 — L1 with the full TMR-consistent setup (total inflow, Riemann top, lifted CD) converged to 5.0e-11 (250 steps, slightly bumpy finish): cf(0.97) 2.619e-3 (−2.67 %), C_D 2.778e-3 (−2.64 %). Full-setup family so far: L0 −4.3/−4.2 %, L1 −2.67/−2.64 %. The step between levels is the same as in the free-stream-inflow family; the whole family is about 0.85 % lower, so its extrapolated value moves closer to TMR. L2 is running (11790 el, 4 threads).

2026-12-08 13:15 — Robust CD fix, new option `lifted_consistent` (branch w48, under review): (i) CD_kω from the gradient of the clipped k, consistent with the k clip; (ii) zero normal gradient imposed weakly on symmetry and outflow faces in the corrected gradient. Full suite 703/703; default bit-identical.
- **Results:** the stalled restart converges to 1e-11 in 16 steps with no rejections, and the wall-row F1 is now 1 at every point. But L0 from free stream still stalls at about 2e-7.
- **What remains:** a mode with eigenvalue about 1.5e5 in the interior cells at the leading-edge corner. There, the discrete ln ω and k gradients are 10–100× larger than the continuous corner solution: the leading-edge singularity is under-resolved, and F1's 1/d² amplifies it.
- **Effect on the answer:** small (cf +0.16 %, C_D +0.3 % vs `lifted`). It decides robustness, not accuracy.
- **Options:** leading-edge corner resolution; F1's CD input evaluated at the element level; or a change to the CFL controller so that rejections do not drop it into the CFL range that amplifies these modes.

2026-12-08 13:17 — Merged into `SA` and pushed (`fbcae75`): `sst.cross_diffusion_gradient: lifted_consistent`. Reviewer approved (minor notes: sequential correction at multi-Neumann corners, a cacheable allocation, a missing fence; none affect the flat plate). Full suite 703/703.

2026-12-08 13:32 — **ROBUST RECIPE FOUND: TMR BOUNDARY CONDITIONS + `lifted_consistent` CROSS-DIFFUSION + A RESOLVED LEADING-EDGE CORNER (FIRST CELL 7.1e-6, dx/dy ≈ 1.3). p=1 (3040 el) CONVERGES FROM FREE STREAM TO 9.6e-12 IN 93 STEPS, WITH ONLY 3 REJECTIONS AND A CLEAN NEWTON FINISH (4.5e-7 → 9e-9 → 6e-10 → 9.6e-12).** The absolute residual peak is 1.2e-2, about 30× lower than before. cf(0.97) 2.577e-3, C_D 2.740e-3, edge velocity 0.99859 U∞. Not yet independently verified.
- **Now running:** the corner-resolved strict family on that basis, with the corner, the first wall cell and every dimension refined by 1.5 per level:
  - L1: 6840 el, first dx 4.6e-6, y+ 0.667;
  - L2: 15390 el, first dx 3.0e-6, y+ 0.444.
- The old-corner L2 run is superseded and was stopped.

2026-12-08 13:35 — Corner-resolved L0 (3040 el, TMR BCs, lifted_consistent) independently verified: SATISFIED. The verifier confirmed:
- convergence to 9.6e-12 from free stream in 93 steps with 3 rejections, the switches stable at the end, and cf and C_D frozen to 6 digits;
- cf(0.97) 2.577e-3 and C_D 2.740e-3 (exact recomputation);
- edge velocity 0.99859 U∞ (TMR 0.99853).

Caveats:
- one 1.6× uptick at step 91 (switch flips that stop by step 93);
- max_relative is limited by rho_k against its floored reference (margin 4.9×);
- rhs_inf is the log-ω residual in the leading-edge corner cell;
- the robustness gain over the old run cannot yet be credited to lifted_consistent alone, because the mesh changed too.

Running the same corner-resolved mesh with the old CD (broken) to separate the two effects.

2026-12-08 14:25 — Separating the mesh effect from the CD option, on the same corner-resolved mesh with TMR BCs:

| CD gradient | Steps to converge | Rejections | Notes |
|---|---|---|---|
| lifted_consistent | 93 | 3 | clean finish, 9.6e-12 |
| broken (old) | 208 | 6 | plateau at about 1.5e-7 from step 100 to 160, then 4.8e-11 |

So both matter. The resolved corner lets the old scheme converge at all; lifted_consistent halves the step count and removes the plateau. cf is essentially the same (see summary line).

2026-12-08 14:37 — Corner-resolved L1 (6840 el, lifted_consistent): plateau at about 8e-8 from step 155 on, with rejections at CFL 4e3–5e4. This time the stuck residual is x-momentum (about 9.7e-7 raw), not turbulence, and very few switches flip. Hypothesis: the weakly damped global mass-flow mode of the total-pressure inflow + pressure outflow pair (eigenvalue about −0.09 in the diagnosis; Newton with an exact solve converged it quadratically). GMRES + block-ILU at 1e-6 relative tolerance may not resolve that global mode. Letting the run continue: the same-mesh broken-CD run at L0 broke out of a similar plateau on its own. Corner-resolved L2 is still in its transient.

2026-12-08 16:32 — Corner-resolved L1 with GMRES tightened to 1e-10 / 1500 iterations is back on the same plateau (8.6e-8, x-momentum dominated). So linear-solve accuracy is NOT the cause; hypothesis rejected. The same-mesh L0 comparison broke out of a similar plateau on its own, so L1 keeps running. Corner-resolved L2 (15390 el) has gone past that level without stalling: 3.7e-9 at step 215 with no rejections. An agent is adding `solver.restart_every` (periodic restart files) so a stalled run can be diagnosed from its current state without being killed.

2026-12-08 16:51 — Merged into `SA` and pushed (`0969780`): `solver.restart_every: N` periodic atomic restart checkpoints (SST/SA flat plate, bump). Reviewer approved, minor notes: an unchecked flush, the rename window, no fsync. Suite 703/703. Corner-resolved L2 (15390 el) also plateaus at about 3e-8 with the CFL cut to about 5e3. Testing L1 without the Riemann top: the suspect is its upwind switch in tangential velocity where v changes sign at y=1, which would be a non-smooth x-momentum term.

2026-12-08 17:40 — L1 without the Riemann top is on the same plateau (7.3e-8), so the Riemann top is NOT the cause; hypothesis rejected. Remaining difference: L1 with TMR inflow, coarse corner and broken CD converged to 8.3e-11, while the corner-resolved mesh with lifted_consistent plateaus. Controlled pair now running on the corner-resolved L1 mesh (TMR inflow, far-field top, checkpoint every 10 steps): `lifted_consistent` vs `broken`. The checkpoints let the plateau state be diagnosed in place.

2026-12-08 18:19 — Controlled pair on the corner-resolved L1 mesh (6840 el, TMR inflow, far-field top):
- **broken CD:** converged to 3.5e-11 in 122 steps with a clean Newton finish; cf(0.97) 2.625e-3, C_D 2.784e-3.
- **lifted_consistent:** plateau near 6e-7 at step 120.

**Honest overall picture:** neither CD variant is robust on every mesh.

| Mesh | lifted_consistent | broken |
|---|---|---|
| Corner-resolved L0 | 93 steps | 208 steps (plateau) |
| Corner-resolved L1 | plateau | 122 steps |

The converged answers agree to about 0.3 %. Convergence is path-dependent, driven by a few non-smooth or weakly damped modes near the leading edge (k clip, CD floor and branch switches, under-resolved corner). This is a robustness problem, not an accuracy problem. The plateaued lifted_consistent L1 run is still going, with checkpoints every 10 steps, so its plateau state can be diagnosed.

2026-12-08 19:08 — Plateau with lifted_consistent at corner-resolved L1 (x-momentum about 1e-6, in the thin upstream symmetry cells):
- **Diagnosis:**
  - A CFL limit cycle: leading-edge log-ω modes present with both CD variants kick the ω residual up above CFL ~5e4, while the upstream cells only relax above that CFL.
  - In addition, lifted_consistent's Newton direction is poor at that state: with an exact solve the step is rejected at CFL 1e5–1e6, while broken is accepted and converges linearly.
- **Ruled out:**
  - the outflow Neumann correction;
  - the global mass-flow mode;
  - the linear solve (GMRES 1e-10 and KLU);
  - the Riemann top boundary.
- **Constrained PTC from the plateau:** no help. Even restricted to ρ and ρE, the step fraction is 0.14, because the Newton direction asks for more than 100 % change there.
- **Likeliest culprit:** the near-on/off k̄ factor (eps 1e-10) at the leading-edge wall rows, but this is not isolated yet.
- **Practical status:** broken CD + corner-resolved mesh + TMR inflow converges at L1 (3.5e-11, 122 steps); lifted_consistent converges at L0 (93 steps). No single configuration has yet converged cleanly at every level.
- **Stopped:** G1c and the constrained tests.

2026-12-08 19:59 — Leading-edge cf (user question about the dip near x≈0.001–0.01):
- **Our cf is mesh-converged there:** it is identical to 3 digits across L0–L3, e.g. 3.13–3.18e-3 at x=0.01; L3 has 69 wall faces below x=0.01.
- **TMR is not converged below x≈0.005:** CFL3D vs FUN3D give 15.1 vs 8.25 (×1e-3) at x=0.001 and 4.51 vs 5.60 at x=0.005, with only 9 grid points below x=0.01.
- **The real discrepancy is x≈0.007–0.015:** both TMR codes give 5.35e-3 at x=0.01, ours 3.2e-3. Our transition to turbulence comes later. That is a problem-definition difference, not resolution.
- **Prime suspect:** our D6 wall-ω condition takes u_τ at max(x, 0.01), so ω_wall is frozen for x<0.01, exactly that region; TMR uses the first-cell distance.
- **Test running:** L1 with wall_omega_x_min = 1e-4.
- **Also running:** two literature agents (DG-RANS papers; books and production-code practice) for robustness fixes.

2026-12-08 20:05 — Literature agent (papers) reported. Ranked fixes:
1. **Globalization (path only):** Ceze & Fidkowski 2013 / Mavriplis 2018. Armijo line search on the UNSTEADY residual, a per-point update limiter (k allowed to cross 0), CFL ×1.5–2 if α>0.75 and cut only if α<0.1, and a CFL floor out of the window where the leading-edge modes are amplified (0 < λΔt < 2).
2. **Persson–Peraire sensor artificial viscosity on k** (Schoenawa & Hartmann 2014, DLR SST-DG; Nguyen–Persson–Peraire 2007). Vanishes with refinement and targets the BL-edge undershoot.
3. **SA-neg-style k branch:** raw k in destruction and in the flux, k̄ only in μ_t and P_k; the clip smoothed over about 0.05 k∞ instead of 1e-10 (Moro et al.).
4. **Leading edge:** log-form CD with lifted gradients; smooth eikonal wall distance; F1 inputs from element means if needed.
5. **Endgame:** freeze the active switch branches below 1e-6, then verify.
Also running: books / production-code agent; performance finder and implementer agents (Jacobian reuse, mesh/order sequencing). Plan: implement 1 and 3 first, then 2.

2026-12-08 20:07 — Books / production-code agent reported:
- **Key fact:** DLR's DG k-ln ω papers stop at a 1e-6 residual reduction; no source shows DG p≥2 SST at machine zero with clipped closures.
- **What the FV codes that do converge (USM3D, Langer–Swanson NASA TM) have in common:**
  1. a smooth residual: SA-neg-style, the turbulence variable allowed below 0, C1 closure;
  2. only the stabilising (negative) source parts in the PRECONDITIONER (Newton operator exact);
  3. accept/reject CFL control: ×2 on success, rollback and ÷10 on failure, with a floor;
  4. a separate, lower turbulence CFL (FUN3D 50 vs 200; CFL3D cflturb).
- **Started (parallel, separate files, all options with default unchanged):**
  - w52: C1 negative-k continuation, SA-neg style (raw k in destruction; μ_t and P_k C1 at k=0 over k_δ ≈ 1e-3 k∞);
  - w53: EXPur/HANIM controller with safe-state rollback, line search on the unsteady residual, CFL floor.
  - Both are tested on the corner-resolved L1 lifted_consistent plateau case.
- **Also running:** performance finder; implementer (Jacobian reuse + sequencing); corner-resolved L2; the wall-ω x_min test.

2026-12-08 20:31 — Robustness tests (plateau restarts from L1 lifted_consistent step 150, 7e-8):
- **w52 k-neg (SA-neg-style C1 closure):**
  - First try was worse (4.8e-6 → 2.5e-5). The exact k_plus=0 in k<0 pockets drove F1's CD branch to 0 at the wall (F1=0, an artefact).
  - With the k_cd floor fix (F1=1 where k≤0, passive for k≥k_δ): first step 3.8e-7 vs 4.8e-6, rms 0.023 vs 3, and the CFL held. Still running.
- **w53 expur controller (cfl_min 200 from the measured LE rates):** no progress on its own. Even α=0.125 fails the per-equation unsteady-residual test, so the Newton direction is not a descent direction. The FD Jacobian is inconsistent with the non-smooth closure; a controller alone cannot fix that. Next: the controller combined with the k-neg closure (E3).
- **Speed (w55):** localized FD Jacobian probes are bit-identical (0 of 8.6M entries differ); wall distance cached; M⁻¹ applied in place; no per-point heap allocations. About 1.8× on the Jacobian (rough, under heavy load).
- **Infrastructure:** ccache made path-independent across worktrees (10 GB); global build lock (buildlock.sh). Robustness runs are visible in the dashboard under '🛠 Robustness tests'.

2026-12-08 20:35 — Profiling (finder) report:
- **Where the time goes:** at p=1, a step is about 49 % FD Jacobian and 52 % GMRES; about 80 % of wall time is the mid-run plateau phase; steps with local limiting take 69 % of wall time (each retry redoes the full GMRES solve).
- **Levers:**
  - Eisenstat–Walker tolerance (−25–35 %);
  - cheaper local-trust retries;
  - colouring 7→5 (−13–18 %);
  - precomputed wall distance;
  - block SpMV (p=2: 55 % of the linear solve);
  - DGKS orthogonalisation;
  - concurrent FD evaluations;
  - OPENBLAS_NUM_THREADS was unset, which oversubscribes the machine.
- **Threading:** 3 threads give only 1.25× (serial colour loop, ILU, scatter).
- **Hand-off:** forwarded to the speed agent (non-conflicting items). The controller and tolerance items wait for the robustness controller work.

2026-12-08 20:41 — **KEY FINDING (controller agent, per-equation line-search diagnostics at the plateau state): THE ρ ln ω RESIDUAL BEHAVES DISCONTINUOUSLY. For tiny steps (α=1/64) equations 0–4 give exactly the smooth ratio 1−α, but ρ ln ω gives 1.5–6.7: its residual does not tend to the base value as α→0.**
- So the plateau is not only a non-smooth Jacobian: some switch in the ω equation jumps under tiny state changes, and no controller can fix that.
- sa_neg_style makes the jump larger (ratio 5–7 vs 1.0–1.2 with the clip).
- **Controller verdicts:** E1/E2 (expur alone) DROP, flat at 7.3–7.6e-8. E3 (expur + k-neg) BORDERLINE→DROP: about −30 % in 12 steps but 6× above the plateau, with 6 of 12 steps forced at the CFL floor.
- **Other verdicts:** R1b (k-neg + F1 fix, default controller) slow decrease 3.8e-7 → 6.6e-8, BORDERLINE. w54(a), turbulence CFL ×0.25: about −1 %/step, BORDERLINE.
- **Now:** D1, a per-element localisation of the jump (switch states before/after a tiny step).

2026-12-08 20:45 — New track started (user OK): w56, sensor-based artificial viscosity on k (Schoenawa & Hartmann 2014; Persson–Peraire sensor). Off by default, ε continuous across elements, same SIPG/BR2 discretisation as the physical diffusion. It will be tested on the plateau checkpoint (dashboard: robust/w56/A1). Other tracks stay open: D1 ω-jump localisation, R2b wider-blend k-neg, w54(b) sink-only preconditioner, and the speed work.

2026-12-08 20:46 — w54 verdicts (plateau restarts from G1c150), both DROP:
- (a) turbulence CFL ×0.25: dipped to 6.05e-8 by step 9, then rose to 8.3e-8 by step 22, with 2 rejections. Same pattern as G1c.
- (b) sink-only preconditioner: the trajectory and GMRES counts match G1c exactly. Production derivatives are ≤0.3% of the transport diagonal, so the preconditioner is NOT the cause of the plateau.
Side finding: the SSTCoupled* tests deadlock with OMP_NUM_THREADS=2. A Kokkos View is allocated inside an OpenMP parallel_for in FrozenEddyViscositySSTForm. This is a pre-existing bug, to be fixed separately. Lead remains D1 (jump in the ln ω residual).

2026-12-08 20:49 — Added DGFEM_TRACKS.md, a registry of every experiment id with a plain-English name, its status, and the parked ideas. R2b (wider-blend negative-k) at step 10: 7.14e-8, CFL rising to 4e4. Still settling, verdict at steps 15–20.

2026-12-08 20:50 — D1 ROOT CAUSE CANDIDATE (pending independent check V1): the plateau comes from the k-factor in the consistent cross-diffusion gradient. It is a smoothed step with width 1e-10, about 100× smaller than freestream k (9e-9). Near the leading edge at the BL edge, Newton moves k across 0, CD_kw jumps ~500× in 1–2 elements, and ~100% of the ω-equation excess comes from there. No CFL controller can fix this; E2/E3 final verdicts are DROP. Started w57: tests that widen the step (F1 1e-9, F2 9e-9) or drop the k-factor (F3) from the plateau, then a proper code fix (F4) and free-stream confirmation (FS1). All are in the dashboard under robust/w57.

2026-12-08 20:52 — R2b (wider-blend negative-k), step 15: 6.76e-8, one rejection, CFL back down to 3e3. Same picture as R1b: hovering just under 7e-8, BORDERLINE. This fits D1: k still crosses 0 through a narrow switch (k_δ 4.5e-10 ≪ k_inf 9e-9).

2026-12-08 20:54 — V1 independent check of D1: PARTLY CONFIRMED.
- CONFIRMED: the k-factor step (sst_coupled_residual.cpp:1051) and the numbers. Element 4577 carries 99.4% of the ω-excess, and CD 3788→7.5 matches the factor ratio. The default 'broken' mode has no factor, which explains why G1b converges.
- NEW: excluding the switch elements, the ω residual still barely drops (0.95). This is linear behaviour concentrated in leading-edge wall elements 1502/1623/1320, so either the Jacobian does not match the residual or the linear solve is inexact there. The FD probe may be larger than eps. So fixing the switch alone may not clear the plateau.
- Width scaling changes the model: eps = k_inf gives k̄ = 1.21·k_inf in the freestream. Preferred fix: drop the factor (Menter's form; F3).
- Forwarded to w57: run F3 first, treat F2 as a screen only, and add a check of the Jacobian against the residual on those 3 elements.

2026-12-08 20:56 — R2b at step 20: 6.69e-8 with the CFL falling to 950. Flat just under the plateau, so the verdict is BORDERLINE→DROP. The negative-k blends (R1b, R2b) are parked; the k-factor fix (w57) supersedes them.

2026-12-08 20:56 — w55 speed (faster Jacobian), p=2 numbers: FD Jacobian 1.94× faster at 1 thread and 2.5× at 2 threads (48→19 s), evaluations 378→270, bit-identical. New hotspots found: fill_shifted_negative 1–1.4 s per refresh and choose_feasible_eps ~2 s per Jacobian. Batch 2 (cached CRS fill, parallel probes/lifts, block SpMV proposal, GMRES orthogonalisation comparison) is being verified bitwise. The deadlock it hit was a Kokkos deep_copy (fence) inside a parallel_for, the same class of bug as B2.

2026-12-08 20:57 — R2b final: 22 steps, residual 6.67e-8, 5 rejections, CFL down to 760. DROP confirmed.

2026-12-08 20:58 — Robustness gets one more 20-minute batch (user agreed), then we pivot to speed.
- w57 screens: F1 (width 1e-9) jumped after the restart and is still rising (3e-6→6e-6 at step 11); verdict at step 15.
- F2 (width = k_inf, a model change) is rising at 3–4e-5, so it is stopped.
- F3 (drop the k-factor, Menter's form) starts now in its slot; this is the decisive test.

2026-12-08 20:59 — Restart-validity question (from the user). Two kinds of restart:
(1) Solver-only changes (CFL, controller, preconditioner) keep the same discrete equations. The plateau state stays meaningful and a restart is a fair test: w54b reproduced G1c step for step.
(2) Model or discretisation changes (F1, F2, F3) change the equations. The plateau state is no longer near the new solution, so the residual JUMPS (F3 step 1: 9.4e-6), and Newton has to travel to a new solution. A rise there is not automatically a failure.
Calibration run C1 started: the same restart, but switched to the ORIGINAL cross-diffusion, which is known to converge from free stream (G1b, 122 steps). If C1 converges cleanly, a restart is a fair test for model changes too. If C1 jumps and wanders like F1, restart verdicts on model changes are not trustworthy, and those must be judged from free stream only. Dashboard: robust/w57/C1.

2026-12-08 21:00 — w56 k artificial viscosity, batch 1: implemented and committed (30bd55e). Off = bit-identical; 5 new tests pass. Plateau restart A1: the sensor marks ~850/6840 elements (BL edge, leading edge, wall rows), max ε 3.7e-4.
- Steps 151–154: 3e-3 → 1.4e-4, the transient towards the AV-modified solution.
- Negative-k points: 1863 → 1046.
- cf(0.97): −0.15%. C_D: −0.2%.
The AV is a model change, so A1 is judged against calibration C1. Asked the agent to make the sensor less broad (A2) if the wall rows dominate.

2026-12-08 21:02 — Y60L1x (leading-edge dip test, wall-ω from x=1e-4), step 100: residual 6.2e-7, CFL 7e4, still converging.

2026-12-08 21:04 — w57 batch 1:
- F1 (width 1e-9): DROP, rising monotonically to 1.1e-5.
- F2 (width = k_inf): DROP.
- F3 (drop the k-factor): oscillating at 3e-6–1e-5 after 7 steps, with trust-region cuts, so leaning DROP.
- JACOBIAN CHECK, KEY FINDING (pending independent check): on the 3 leading-edge wall cells the GMRES solve is exact, but the ASSEMBLED FD JACOBIAN IS WRONG in the ρk columns. |J·du| = 1.5 vs a true directional derivative of 0.3, pointing nearly opposite. Every other variable matches to 1e-6. The ρk DOFs there are 1e-11 to 2e-9 and the FD probe is 1e-12. Some k-nonlinearity at that tiny scale corrupts single-DOF FD columns, while R is linear along the actual Newton direction. The effect is independent of the cross-diffusion mode (F3 shows it too). Next: per-DOF probe scan to locate the term and scale.
- Calibration C1 (restart with the original cross-diffusion): 2.0e-5 → 7.5e-8 by step 8, a clean decrease. Watching whether it also stalls near 7e-8. If it does, the plateau is the FD-Jacobian issue, not the cross-diffusion.

2026-12-08 21:05 — w55 SPEED: 10-STEP END-TO-END 1.79× FASTER (161 s → 90 s), BITWISE IDENTICAL residual history and outputs. Batch 2 is also bitwise at p=2.
- Block SpMV straight from the element blocks is 5× faster than Tpetra (p=2).
- GMRES overhead: Belos/Arnoldi costs 4–8× the SpMV per iteration, so it is now the main GMRES cost. DGKS is the slowest orthogonalisation.
- w54 committed (3431946, defaults off).
- B2 (Kokkos deadlock) turned out broader than thought: every assembler-based test hangs in OpenMP builds, even at OMP=1, from View allocations inside parallel_for (ns_manufactured_solution.cpp:268/279, ensure_zeroed_scratch). A fix agent (Sonnet) started on branch b2/kokkos-fence-deadlock.

2026-12-08 21:06 — Started L2 (Sonnet): read the SST source of SU2, CFL3D, OpenFOAM and any open high-order DG RANS codes. Questions: k positivity, CD/F1 floors, Jacobian treatment, coupling, converged level. Goal: align with mainstream practice instead of inventing fixes.

2026-12-08 21:08 — L2 open-source survey (SU2, OpenFOAM, CFL3D source; DG codes not available, so unverified):
- All three SEGREGATE the turbulence equations from the mean flow.
- None uses an exact FD source Jacobian. SU2 keeps destruction terms only; OpenFOAM uses Sp/SuSp, which keeps the matrix diagonally dominant.
- All three floor CD with max(CD, 1e-10 or 1e-20) and clip k after the update.
- SU2 also limits the per-cell update fraction and lowers the turbulence CFL.
- CFL3D's flat-plate SST reaches 1.3e-10, but only after 7500 iterations.
This supports the J1 finding (wrong FD ρk columns). Next fix candidates, sent to w57:
- J1a: a sane FD probe floor for ρk. Solver-only change, so a valid restart test.
- J1b: an SU2-style destruction-only source Jacobian (fallback).

2026-12-08 21:08 — IMPORTANT, CALIBRATION RESULT C1: a restart from the G1c plateau with the ORIGINAL cross-diffusion, which converges from free stream (G1b, 3.5e-11), ALSO STALLS: 2e-5 → 7.1e-8 by step 9, then 6.5–8e-8 through step 13.
- So the plateau STATE itself is a trap. Restart tests of model changes from it are biased towards failure.
- F1, F2, F3 and A1 cannot be rejected on restart evidence alone.
- Solver-only changes are still fair to test by restart (w54b reproduced G1c exactly), but even those are now judged from free stream as well.
NEW PROTOCOL: candidate fixes are judged FROM FREE STREAM, at about 45 min each at 2 threads (G1c: 150 steps ≈ 2665 s), up to 2–3 in parallel. Started FS-F3 (drop the CD k-factor, from free stream); dashboard: robust/w57/FSF3.

2026-12-08 21:11 — ALL PLATEAU-RESTART VERDICTS ARE VOID (user decision, following C1). Every earlier restart experiment is being redone FROM FREE STREAM. Queue (2 at a time, ≤95 min each; dashboard: robust/fs/*), in this order: R1b, E1, w54a, F1, E3, R2b, E2, R1, w54b. Also from free stream: FSF3 (running), FSA1 (AV agent), FSJ1a (FD-probe fix, agent). Estimated total ~5–6 h.
B2 (test deadlock): root cause confirmed in the Kokkos source. The proper fix is a 1–2 day refactor (allocation-free *_into weak-form variants, 3 waves). PARKED; the uncommitted fallback stays in worktree dgfem-wt-T-b2. Production runs are unaffected.

2026-12-08 21:12 — FIRST CONVERGENCE PAST THE PLATEAU (indicative only, it is a restart): w56 A1, artificial viscosity on k, default sensor. From the G1c plateau to 1.2e-10 by step 167, clean Newton, CFL doubling to 3.4e6, no rejections.
- BUT the answer moves: cf(0.97) −2.3%, C_D −2.4% vs G1b. That is too much and further from TMR.
- The sensor fires in 477 elements, 201 of them in wall rows. With the threshold raised (kappa0 −0.204) only 88 fire, all at the BL edge with negative k, none at the wall.
- Running now from free stream: FSA2 (gentler sensor); dashboard robust/w56/FSA2.
- Bit-identity with AV off confirmed end to end; SST ctest 159/160 (the 1 is the known B2 hang).

2026-12-08 21:13 — Speeding up the redo (user request):
- The machine has 8 cores (4 performance) and the load was 65, so every run got about 40% of its CPU, roughly 2.5× slower than nominal. OpenMP barriers also degrade badly when the machine is oversubscribed.
- Actions:
  (1) The redo queue is trimmed from 9 to 5 high-value runs: R1b, E1, w54a, F1, E3. Parked: R2b, E2, R1, w54b; they will be rerun only if a sibling works.
  (2) Calibration C1 stopped. Final: a slow drift 7.1e-8 → 5.3e-8 over 19 steps, versus G1b converging from free stream.
  (3) SPEED IS NOW TOP PRIORITY: w55 (1.79×, bitwise) to be landed in SA today after an independent review; next item is block SpMV + cheaper GMRES orthogonalisation.

2026-12-08 21:15 — Redo trimmed to the THEORETICALLY most promising runs (user). We won't use the Linux box (different hardware and OS would make comparisons messy). Kept, all from free stream:
- FS-J1a: fix the FD probe for k. Targets the verified wrong-Jacobian root cause.
- FS-A2: gentle k artificial viscosity at the BL edge, which keeps k from crossing 0.
- FS-F3: drop the CD k-factor (Menter's form).
- fs/R1b: SA-neg-style negative-k handling (mainstream for SA).
Stopped and parked: E1, E2, E3 (controllers cannot fix a wrong Jacobian), w54a and w54b (CFL and preconditioner), F1 and R2b (width variants), R1.

2026-12-08 21:16 — w55 speed: 6 commits on top of SA c72e89e (fast-forward). Bitwise evidence: F0/J dumps at p=1/p=2 and the 10-step e2e. Independent reviewer (Sonnet) started before the merge. Next speed item: w55b, the block-SpMV GMRES operator. Orthogonalisation stays as is: Belos default ≈ ICGS, and DGKS is slower.

2026-12-08 21:17 — J1 Jacobian scan, KEY RESULT (independent check pending; it will be confirmed by the FSJ1a outcome plus a reviewer):
- The FD probe for ρk is TOO LARGE, not too small. The ρk→ω Jacobian columns are huge (2e13–6e13) and correct only for probes ≤1e-13. Our probe is 1e-12 (floor = rms(ρk) 3e-5 → 1e-4 floor), which gives 1–5% column error. After cancellation in J·du that becomes an O(1) error, the mismatch we found.
- Cause: F1's cross-diffusion branch, arg1 = 4ρσk/(CD d²) with CD ∝ ∇k. It is homogeneous of degree 0 in k, so F1 depends on the SHAPE of k. With k modes of 1e-11 it is extremely sensitive.
- Not the cause: the k-factor, the hard switches, the cross-diffusion mode. Broken CD has the same error, which explains why C1 stalled too.
- Next: J1a, an absolute ρk probe floor ≈ ρ·k_inf (probe ~1e-16), then FSJ1a from free stream.
- F3 restart final: never below 7e-8. C1 final: slow creep 7.5e-8 → 5.3e-8.
- Cleanup: the old B2 subagent kept building in the B2 session's worktree; it is stopped and its build killed.

2026-12-08 21:19 — w55 independent review: MERGE WITH FIXES. No correctness bug found. The colouring is a valid distance-2 colouring (BR2 lifts are volume-only), the localized re-evaluation is correct under its preconditions, and there are no Kokkos allocations in the new parallel regions. The bitwise outputs are confirmed byte for byte.
To fix before merging:
- stale-base hazard when SST setters change mid-solve;
- cache keys based on the pointer or element count;
- a DSATUR validity assertion;
- tests (localized vs full, SA-neg bitwise e2e);
- confirm the admissibility path does not allocate.
Sent to the speed agent; then a focused re-review and the merge.

2026-12-08 21:23 — J1a CHECK PASSED on the plateau state: with the k probe at ~1e-16, the Jacobian's ω-row prediction matches the true residual change to ~1e-4 relative. The mismatch went from 1.8/1.65/0.89 to 2e-4/1e-4/9e-5 on the 3 cells, and globally from 2.69 to 3e-3. The mean-flow rows get slightly noisier from round-off (0.2–1% of their own small residual), which is acceptable. Committed dc6d8e8 (ptc_fd_floor_rho_k, default off, bit-identical). FSJ1a from free stream started 21:19, step 6 identical to G1c/G1b. The verdict comes around steps 100–125, where G1c stalls at 7e-8 and G1b converges.

2026-12-08 21:30 — Y60L1x (wall-ω condition from x=1e-4 instead of 0.01) CONVERGED in 122 steps (1.4e-11), but the leading-edge cf is UNCHANGED (x=0.01: +0.4%, elsewhere 0.0%). Hypothesis REJECTED: the wall-ω x_min does not cause the leading-edge dip. Dashboard cleaned up: removed the parked redo entries that never ran.

2026-12-08 21:33 — w53 (controller) final hand-back. The expur controller is committed on w53/ptc-ctrl (2cb28f2) and w53b (b4dab77); 37/37 PTC tests pass, nothing merged. Restart verdicts E1–E3 are void per the new protocol, and the track is parked. Its D1 'k=0 switch' finding and w57's 'FD ρk probe too large' finding are two parts of the same F1-near-k=0 problem; w57's per-DOF scan ruled the switch out as the cause of the Jacobian error.

2026-12-08 21:33 — w54 (turbulence CFL ratio + sink-only preconditioner) final. Committed 3431946 on w54/turb-prec, defaults off, not merged. ctest: 674/708 pass, 0 assertion failures, 34 timeouts = the B2 deadlock. Its restart verdicts are void under the new protocol; the track is parked.

2026-12-08 21:35 — WORKING MODE CHANGE (user): consolidate. I run all experiments myself. At most ONE code agent at a time (now: w55 speed fixes), plus short read-only reviewers for verification. w56 and w57 are frozen: they only finish FSA2 and FSJ1a and report once. No new tracks until the 4 free-stream runs (FSJ1a, FSF3, FSA2, R1b) have answered.

2026-12-08 21:37 — w55 review fixes done: stale-base generation counter, mesh-generation cache keys, CRS hash key, always-on DSATUR check, 3 new tests, and an SA-neg bitwise e2e (13.0 → 8.4 s). The filtered ctest passes 222/222; the excluded tests are the known B2 hang and a slow test. A focused re-review is running, then the fast-forward merge into SA.
w55b (GMRES with the block matrix-vector product): 10-STEP E2E 2.69× FASTER (183 → 68 s). Not bitwise but within GMRES tolerance (1e-5 relative), with identical linear iteration counts. It stays OFF by default until its own review and a free-stream check.

2026-12-08 21:38 — **SPEEDUP MERGED AND PUSHED: SA = 8ee0224 (w55, ~1.8× END-TO-END, BITWISE IDENTICAL).** The focused re-review said MERGE: all 5 fixes verified. Only non-blocking comment nits remain.
B2 deadlock fix (dd8e68c, Kokkos kept, ctest 706/706 at OMP=2, bitwise) conflicts in one file with the new SA. The B2 session is rebasing and retesting it, then I merge.
w55b (GMRES block operator, 2.69× e2e, not bitwise) is still on its own branch, off by default, pending its review.

2026-12-08 21:51 — **B2 DEADLOCK FIX MERGED AND PUSHED: SA = da7d491. FULL CTEST 709/709 ON THE OPENMP BUILD (2 threads), Kokkos kept, numerics bitwise.** The evals drop 170→122 matches w55's colouring (7→5). The only disabled test is the known SST p=2 MMS rate test (DISABLED_Gate5…, pre-existing, cause unknown; noted for later). The B2 session's work is complete.

2026-12-08 21:53 — w55 speed agent final hand-back; agent stopped.
- w55b (GMRES block operator, 2.69× e2e) is on w55b/gmres-block-op 0de6f07, off by default.
- Caveat: with the option OFF it is still not bitwise (7e-9 relative). That comes from -ffast-math codegen of the edited pseudo_transient_newton.cpp; moving the operator choice into a separate helper should restore bitwise.
Next speed items (parked until the robustness answers are in):
  1. w55b: bitwise fix, review, free-stream check, then make it the default.
  2. Jacobian reuse (FD Jacobian ~50–70% of a step).
  3. Face closures compute coefficients only.
  4. Skip the redundant feasibility check.
  5. Smaller GMRES restart.

2026-12-08 22:20 — R1b (SA-neg-style negative-k handling + F1 k_cd fix) FROM FREE STREAM: CONVERGED in 98 steps to 6.07e-11 (2 rejections). cf(0.97) 2.623e-3, C_D 2.782e-3 vs G1b 2.625e-3/2.784e-3. G1c with the same mesh and settings stalls at 7e-8. PENDING INDEPENDENT VERIFICATION. Other free-stream runs:
- FSA2 (gentle AV): step 96, 9.3e-7, CFL 7e5, looks healthy.
- FSJ1a (Jacobian probe fix): step 83, 6.1e-4, slower.
- FSF3 (drop k-factor): step 122, 2.1e-4, CFL 620 with trust-region cuts, looks bad.

2026-12-08 22:21 — **VERIFIED: SA-NEG-STYLE NEGATIVE-k HANDLING (sst.negative_k: sa_neg_style, w52 d2899f0) MAKES THE STUCK L1 CASE CONVERGE FROM FREE STREAM: 98 STEPS, 6.07e-11.** Independent reviewer: CONFIRMED.
- The only physics difference vs G1c is negative_k: sa_neg_style; it was a true free-stream start.
- Clean Newton tail from step ~84, 2 rejections total, none at the end.
- Same answer as G1b: cf(0.97) −0.09%, C_D −0.09%, wall cf max diff 0.40% (x=0.013), u profile 0.34%.
- Caveats: one mesh at p=1. ~70 plateau-like steps before the tail drop. Negative k is not eliminated (1255 points, min −8e-6, as in G1b). Wall time is not comparable (machine overloaded).
NEXT:
(1) rebase w52 onto the new SA, full ctest, default bit-identity, review, merge;
(2) confirm on the family (L0, L2) and at p=2 with sa_neg_style, from free stream.

2026-12-08 22:25 — FSA2 (gentle k artificial viscosity, kappa0 −0.204) FROM FREE STREAM: CONVERGED in 104 steps to 6.46e-11 (2 rejections). cf(0.97) 2.6252e-3, C_D 2.7848e-3, within ≤0.03% of G1b. AV active in 308/6840 elements with a weak ramp (max ε 5e-5). Negative k: 1318 points. Pending independent verification. The default kappa0 (−1.204) is too aggressive at p=1 (A1 moved cf by −2.3%).

2026-12-08 23:34 — FSF3 (drop the CD k-factor) from free stream: DROP. Time limit after 135 steps at 2.2e-4, CFL stuck at 400–1500, cf still transitional (3.3e-3). FSJ1a (Jacobian probe fix): step 91, 1.7e-5, CFL 2.5e4, still running.

2026-12-09 05:32 — Overnight: the Mac went to sleep several times (01:02 → 02:29 → 04:05). Consequences:
- FSJ1a hit its wall-clock limit at step 92, at 6.0e-6 with the CFL rising to 1e5. Unfinished, not a failure. Checkpoint: w57/FSJ1a.out (step 90).
- The FSA2 verifier died from the API timeout and must be rerun.
- w52 (sa_neg_style) rebased onto SA da7d491. Builds; default bitwise identical to the old SA (PTC lines). ctest: 701/715 then 8 of the 14 timeouts passed on rerun. The remaining 6 heavy MMS/Sod tests time out or fail. SSTManufacturedSolutionTest.Gate3KAloneLogOmegaP2RateIsOptimal FAILS IDENTICALLY on SA da7d491 (994 s each), so it is pre-existing, not from w52; to investigate.
- Keep-awake request failed (classifier gave no verdict; network unstable).

2026-12-09 18:18 — PAUSED at the user's request. No runs, builds or agents active; a hung 21-h leftover test process from w55 was killed.
Resume list:
(1) check the other 5 failing tests against SA;
(2) redo the FSA2 verification;
(3) continue FSJ1a from w57/FSJ1a.out (step 90);
(4) review and merge w52 sa_neg_style (rebased a4e6a3a);
(5) family L0/L2 and p=2 with sa_neg_style.

2026-12-11 19:14 — RESUMED.
- (1) DONE: the 6 "failing" tests on w52 (incl. Gate3KAloneLogOmegaP2) all PASS on both SA da7d491 and w52 a4e6a3a when run single-threaded (0–14 s each, identical numbers). The ~1000 s timeouts were OpenMP oversubscription under parallel ctest, not regressions.
- (2) FSA2 re-verified: PARTIALLY CONFIRMED. Free-stream start, 104 steps, 6.46e-11, cf(0.97) within 1e-5 of G1b, C_D 0.03%. Correction: the baseline is G1c (lifted_consistent, stalls at 7e-8), not G1b. AV alone (without sa_neg_style) also breaks the stall. Not isolated with AV off on identical settings (that is G1c, which stalls).
- (4) w52 code review: MERGE WITH FIXES (tests for source_jacobian_diag / CD-gradient clip in SA mode, F1 doc wording, stale comment, k_clip_smoothing warning). One Sonnet code agent is applying them.
- Running: FSJ1b (FSJ1a continued from step 92, same config), FSN0 (L0 3040 el + sa_neg_style, from free stream).

2026-12-11 19:20 — **SA-NEG-STYLE NEGATIVE k (sst.negative_k: sa_neg_style) MERGED INTO SA AND PUSHED (8c04368).** The review fixes are applied (3 new tests: point-implicit diagonal vs FD for all k regimes, CD gradient of k_plus, F1 near k=0 with ordinary CD), plus the F1 doc correction and the k_clip_smoothing warning. 46/46 SST model tests pass. The default path is unchanged (bitwise PTC check done on a4e6a3a; 8c04368 only adds a config-time warning).
- Dashboard: auto-discovery. The new server (dgfem-orchestrator-files/dash_server.py, port 8765) scans running solvers and adds a "RUNNING NOW" + "Recently run" group automatically. Optional `# dashboard: <label>` line in the YAML.

2026-12-11 19:45 — HANDOVER STATE (for whoever continues)
- SA = 8c04368 (pushed): includes sst.negative_k: sa_neg_style (+review fixes). Default path unchanged.
- PROBLEM FOUND: L0 (3040 el, G60f config + sa_neg_style) from free stream converges to 3e-8 at step ~101, then FREEZES at 1.3e-7 in all equations; CFL collapses (rejections at high CFL). FS-J1b (old L1 Jacobian-probe branch) shows the same signature. Both runs killed.
- A/B (scratchpad/ab, running): A = G60f config on the new binary reproduces the old converged G60f step for step (new code is not the cause, so far). B = FSN0 + checkpoints every 10 steps, reproduces FSN0 exactly (deterministic). sa_neg and clip split at step ~13 (first negative k).
- Hypothesis (unconfirmed): the sa_neg_style k_plus blend width k_delta = 9e-12 is comparable to the FD probe for rho*k (~1e-12), giving a wrong Newton direction near convergence. Test: restart B from its step-~110 checkpoint with ptc_fd_floor_rho_k 9e-9 (binary scratchpad/ab/sst_flat_plate_probe = SA + cherry-picked dc6d8e8, branch diag/probe-on-SA in dgfem-wt-N-kneg; building).
- Other issues seen on L0 (also in the old converged G60f): cf <= 0 at x=1.1e-5 and zig-zag over the first 3 wall cells (first-cell y+ 12 / 2.3 / 4.8, LE singularity under-resolved); transition too late vs TMR (+5% overshoot at x≈0.02); cf error drifts from −1% (x=0.1) to −4.5% (x=2); min k −1.3e-5 (≈8% of peak k) undershoot.
- Tools: dgfem-orchestrator-files/live_png.py (auto status.png every 10 steps per running run, with automatic red flags; --zoom X0 X1); dash_server.py (port 8765, auto-discovers running runs). Builds: ccache currently broken by the fmt 12 upgrade; use PATH=dgfem-orchestrator-files/noccache:$PATH.

2026-12-11 20:00 — Full handover written: DGFEM_HANDOVER.md (goal, rules, environment, case, verified results, open L0 stall + A/B plan, unmerged branches, corrections to my earlier statements, running processes, file index). Key run data copied from the temporary scratchpad to dgfem_handover_data/ (72 MB). Disk analysis (read-only, nothing deleted): DISK_CLEANUP_REPORT.md — disk 98% full (12 GiB free).
