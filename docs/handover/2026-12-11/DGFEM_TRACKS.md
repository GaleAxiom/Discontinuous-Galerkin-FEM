# DG-FEM — track registry (single source of truth for names)

Every experiment has ONE id and ONE plain-English name. Status: RUNNING / KEEP / BORDERLINE / DROP / PARKED / DONE.
Dashboard path = `robust/<id>` unless noted. PROTOCOL CHANGE 2026-12-08: candidate fixes are now judged FROM FREE STREAM (C1 showed the plateau state traps even the converging configuration). Old verdict rule for plateau restarts (from G1c step 150, stuck at 7e-8):
keep = steadily decreasing below 7e-8 over 10–15 steps; borderline = oscillating but trending down; drop = flat/rising.
Anything KEEP must be re-confirmed from free stream (restarts can mislead; a restart reproduces G1c bit-for-bit, checked via w54b).

## Baseline
| id | plain name | status |
|---|---|---|
| G1c | Stuck reference run: corner-resolved L1 mesh, TMR boundary conditions, consistent lifted cross-diffusion — plateaus at 7e-8 | the problem |
| G1b | Same mesh, original cross-diffusion — converges 3.5e-11 (cf 2.625e-3, C_D 2.784e-3) | reference answer |

## Convergence (robustness) tracks
**ALL restart-based verdicts below are VOID; every test is being redone from free stream (queue in robust/fs/).**
| id | plain name | status |
|---|---|---|
| D1 | Find which term makes the ω equation residual jump (non-smooth) | DONE: k-factor in the cross-diffusion gradient is a step at k=0 (width 1e-10 ≪ k_inf 9e-9); being verified |
| V1 | Independent check of the D1 finding | PARTLY CONFIRMED: switch is real (99% of excess in 1 element); but a 2nd, linear issue at 3 leading-edge wall elements (Jacobian/linear-solve mismatch?) also holds the residual up |
| w57/F1, F2 | Widen the switch to 1e-9 / 9e-9 | DROP (both rise steadily) |
| w57/F3 | Drop the k-factor (Menter's form) | leaning DROP (3e-6–1e-5, oscillating, step 7) |
| w57/J1 | Jacobian check on 3 leading-edge wall cells | DONE: FD truncation error in ρk columns from F1's cross-diffusion branch (degree-0 in k); same in every CD mode |
| w57/C1 | CALIBRATION: restart from plateau with the original cross-diffusion (known to converge) | DONE: ALSO STALLS at 6.5–8e-8 → plateau state is a trap; restart tests of model changes are not trustworthy |
| w57/FSF3 | Drop the CD k-factor, run FROM FREE STREAM | DROP (2.2e-4 after 135 steps, CFL stuck) |
| w57/F4, FS1 | Proper code fix (separate width for the cross-diffusion k-factor), then free-stream confirmation | PARKED (2026-12-11: path = sa_neg_style) |
| E1, E2 | Smarter CFL/step controller alone (Ceze–Fidkowski style) | DROP (flat) |
| E3 | Smarter controller + negative-k handling | DROP (2.4e-7 after 28 steps) |
| R1 | Negative-k handling alone (SA-neg style for k) | DROP (worse) |
| R1b (fs/R1b) | Negative-k handling + fix of k in the blending-function cross-diffusion term — FREE STREAM: CONVERGED 98 steps 6.1e-11, cf 2.623e-3 — VERIFIED | old restart verdict: BORDERLINE (6.5e-8 at step 20) |
| R2b | Same as R1b, wider smoothing blend | DROP (final 6.67e-8 after 22 steps, 5 rejections) |
| w54a | Smaller CFL for turbulence equations (×0.25) | DROP (dips then rises) |
| w54b/b2 | Preconditioner built from sink terms only | DROP (identical to baseline); code committed 3431946, off |
| w56/A1 | Artificial viscosity on k, default sensor (restart) | CONVERGED 1.2e-10 from plateau (indicative) BUT cf −2.3%, C_D −2.4% — too invasive |
| w56/FSA2 | Artificial viscosity on k, gentler sensor (BL edge only), FROM FREE STREAM | CONVERGED 104 steps 6.5e-11, cf within 0.03% of G1b — VERIFIED (partially: baseline is G1c). FALLBACK only |

| L2 | Read how open-source solvers implement SST | DONE: all segregate, none uses exact FD source Jacobians (destruction-only / Sp-SuSp), CD floored, k clipped after update; CFL3D reaches 1.3e-10 in 7500 its |
| J1a | Fix FD probe size for ρk: probe was TOO LARGE (1e-12; columns correct only ≤1e-13 because F1 ∝ shape of k); new absolute floor ≈ρ·k_inf → probe ~1e-16 | FSJ1a hit time limit at 6e-6 (sleep); FSJ1b continuation running to close out; then PARKED |
| J1b | SU2-style Jacobian: turbulence sources = destruction terms only | QUEUED (fallback) |

## Accuracy tracks
| id | plain name | status |
|---|---|---|
| Y60L1x | Leading-edge cf dip: wall-ω condition applied from x=1e-4 instead of 0.01 | DONE: converged 122 steps, cf unchanged → not the cause of the dip |

## Speed tracks
| id | plain name | status |
|---|---|---|
| w55 | Faster Jacobian (better colouring, localized probes) — Jacobian p=2 2.5×; END-TO-END 1.79× faster, bitwise identical | MERGED into SA 8ee0224 + pushed |
| w55b | Speed: GMRES uses the 5× faster block matrix-vector product — 2.69× e2e, off by default (branch 0de6f07) | PARKED: needs bitwise-when-off fix, review, free-stream check |

## Bugs / housekeeping
| id | plain name | status |
|---|---|---|
| B1 | Config: missing `bc:` section crashes older configs — fix committed locally, needs build+ctest+push | PENDING (machine load) |
| B2 | Tests deadlock in OpenMP builds | MERGED SA da7d491 + pushed; ctest 709/709 |

## Parked ideas (later batch)
- Speed next: Jacobian reuse (FD Jacobian 50–70% of a step); face closures coefficients-only; skip redundant feasibility check; smaller GMRES restart
- Eisenstat–Walker adaptive linear tolerance (speed; after robustness)
- BSR block SpMV, concurrent FD evaluations (speed)
- REDO queue items parked (rerun only if a sibling works): R2b, E2, R1, w54b
- Controller-settings sweep (after a fix breaks the plateau)
- Turbulence CFL ratio 0.1, or ratio + controller (low priority after w54a drop)
- SST p=2 MMS rate test disabled (rates ~2 instead of optimal, cause unknown) — investigate after robustness
- p=2 family rerun, bump at p=2 (after robustness)

## 2026-12-11 — DECISION (user-confirmed)
SST robustness path = **w52 `sst.negative_k: sa_neg_style`** (SA-neg-style negative k). Everything else parked; k-AV (w56) is the documented fallback.
Acceptance matrix (all FROM FREE STREAM to 1e-10, sa_neg_style, lifted_consistent CD):
| id | plain name | status |
|---|---|---|
| FSN0 | L0 (3040 el) p=1 | RUNNING |
| R1b | L1 (6840 el) p=1 | DONE ✅ verified (98 steps, 6.1e-11) |
| FSN2 | L2 (15390 el) p=1 | QUEUED |
| FSNp2 | one mesh at p=2 | QUEUED |
| FSNgc | cf / C_D grid convergence vs TMR plot | QUEUED |
