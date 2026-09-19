# Matrix-free Newton–Krylov (JFNK) implicit integrator

## Context

`ImplicitEulerNewtonTimeIntegrator` currently forms the Newton Jacobian of
`G(u) = (u − u_n)/dt − L(u)` by brute-force finite differences: one full residual assembly
per column, uncolored, ~`n_dofs` residual evaluations per Newton iteration
(implicit_euler_newton_time_integrator.cpp:168-207). It then assembles a Tpetra CRS matrix and
solves with a direct factorization (Amesos2 `klu2`). This was a deliberate robustness-first choice
for small meshes — measured at ~500ms FD assembly vs ~2.2ms factor+solve on a 1600-DOF
compressible case —
with graph-coloring, Krylov, and JFNK all explicitly deferred until a larger mesh's measured cost
warranted them (see that file's header doc comment).

This plan adds the deferred **Jacobian-free Newton–Krylov (JFNK)** path: never form the Jacobian;
solve `J δ = −G` with GMRES, which needs only the Jacobian-vector product
`J·v ≈ (G(u + εv) − G(u))/ε` — one residual evaluation per Krylov iteration instead of `n_dofs`
per Newton iteration. With an effective preconditioner keeping GMRES to ~20-50 iterations, this is
a 30-80× reduction in residual-eval count per Newton step even at the current mesh, widening as
`n_dofs` grows (assembly is O(N); preconditioned Krylov iteration counts grow far slower). This is
the approach production DG-CFD codes (e.g. SU2) actually use.

**Scope boundary.** This changes *only how the Newton direction δ is computed*. The nonlinear
layer — backward-Euler PTC, per-element local dt, the Armijo + `max_physical_step` backtracking
line search, the realizability guarantees, `ResidualContext`, `StepDiagnostics` — is unchanged.
The weak formulations are untouched. The existing direct-solve integrator stays as-is: it becomes
the small-mesh default and, critically, the **correctness oracle** for the matrix-free operator
(its explicit FD Jacobian is exactly the matrix whose action JFNK approximates). p-multigrid /
MueLu preconditioning is out of scope (a future follow-on).

**Dependencies are already satisfied.** Belos (Krylov) and Ifpack2 (preconditioners) ship in the
existing Trilinos install (`~/trilinos-install/include/BelosSolverFactory.hpp`,
`Ifpack2_Factory.hpp`), same package set as the Amesos2 already in use. No new external dependency;
only a `find_package(Trilinos)` component/link addition.

## Design decisions

### 1. Sibling class, shared helpers

Add `ImplicitEulerJFNKTimeIntegrator` alongside the existing integrator rather than adding a mode
flag to it — the two share a nonlinear driver but differ entirely in the linear-solve block, and a
sibling keeps each class readable. Factor the currently-anonymous-namespace helpers used by both —
`flatten`, `unflatten`, `compute_G`, `l2_norm`, `make_unit_delta`, `choose_feasible_eps`, and the
Armijo line-search loop — into a shared internal header (e.g.
`include/dgfem/solver/newton_integrator_detail.hpp`) so there is one implementation of each, not
two that can drift.

### 2. The matrix-free operator

A `Tpetra::Operator<TpetraScalar, TpetraLocalOrdinal, TpetraGlobalOrdinal>` subclass whose
`apply(V, Y)` computes, for each column `v` of `V`:

```
J·v ≈ (G(u + εv) − G(u)) / ε        // G(u) cached from the current Newton iterate
```

- The operator captures the current iterate `u_flat`, `u_n_flat`, `dt`, `ctx.rhs_func`, and the
  cached `G` at `u` — so each `apply` costs ~one `compute_G` (one residual assembly + mass solve),
  matching the current per-column cost but incurred per *Krylov* iteration, not per *column*.
- **Perturbation scaling (Walker–Pernice):** `ε = sqrt(mach_eps) · (1 + ‖u‖₂) / ‖v‖₂`, computed
  per `apply`. Because the state mixes magnitudes (ρ~1 vs ρ·ω~10-100 for k-ω), use a per-variable
  or L2-scaled norm rather than a raw global one so no variable's contribution is lost to
  cancellation.

### 3. GMRES via Belos

`Belos::LinearProblem` built from the operator (not a matrix), RHS `−G`, initial guess 0, solved
by `Belos::BlockGmresSolMgr`. Reuses the existing `TpetraMultiVector` / `make_serial_map`
machinery. Extract δ from the solution multivector exactly as the current code extracts it from the
Amesos2 solve.

### 4. Preconditioner (the load-bearing piece)

Unpreconditioned GMRES on a stiff compressible system needs hundreds of iterations and loses to the direct
solver. The preconditioner is what makes JFNK pay off. Introduce it in phases, cheapest-useful
first:

- **Phase 2a — block-Jacobi (per-element):** assemble only the element-local diagonal Jacobian
  blocks (DG is element-compact, so these dominate) and invert them. Reuses machinery close to the
  existing point-implicit / `source_jacobian_diag_func` path. Strong, cheap starting preconditioner
  for DG.
- **Phase 2b (optional) — element-block ILU** via Ifpack2 `RILUK`/`RBILUK` on a cheaply- or
  frozen-assembled approximate Jacobian, if block-Jacobi leaves iteration counts too high.
- **Frozen-Jacobian bridge:** assemble the *existing* explicit FD Jacobian once every K Newton
  steps, factor it, and reuse as a right-preconditioner. Pragmatic, reuses current assembly code,
  and a useful fallback/benchmark.

### 5. The arbitrary-direction feasibility problem (central risk)

The existing feasibility framework (`choose_feasible_eps`, `max_physical_step`) protects
*per-column unit probes* — a single DOF perturbed in a known direction, so the +ε/−ε/shrink logic
in choose_feasible_eps applies. In JFNK the probe direction `v` is an arbitrary dense Arnoldi basis
vector mixing all variables and both signs; a per-variable feasible sign no longer exists. For a
state near a positivity boundary, one sign of ε can push some quadrature point unphysical, and the
residual's internal realizability clamp then returns a *wrong* directional derivative — the exact
silent-corruption failure mode the current header warns about.

There is no free fix; the realistic strategy, in escalation order:

1. **Global ε-bound + loose Krylov tolerance (baseline):** bound `|ε|` so `u ± εv` stays feasible
   (a `max_physical_step`-style query along `v`), and rely on **inexact Newton** — the outer line
   search + `max_physical_step` still guarantee the *accepted* step is physical regardless of
   matvec noise, and a loose early Krylov tolerance tolerates an imperfect `J·v`. Closest to what
   production codes lean on.
2. **Escalate only if GMRES iteration counts blow up** on the validation case (the signal that ε-noise is
   biting): tighten the ε strategy or the preconditioner.
3. **Complex-step matvec** (`J·v = Im[G(u+iεv)]/ε`) eliminates subtractive cancellation and the
   feasibility sign issue entirely, but requires complexifying the residual/weak forms — large and
   invasive. Noted as the "correct" long-term answer; **out of scope** here.

### 6. Inexact Newton (Eisenstat–Walker)

Do not solve the Krylov system tightly, especially early. Tie the GMRES relative tolerance to the
current nonlinear residual via an Eisenstat–Walker forcing term (loose when far from the solution,
tightening as `‖G‖` drops). This is where JFNK gets most of its speed and it interacts directly
with the ε-noise tolerance in decision 5. A few lines, but introduce it in phase 3 so phases 0-1
isolate correctness from adaptivity.

## Config and diagnostics

`ImplicitEulerJFNKConfig` (namespace-scope struct, mirroring `ImplicitEulerNewtonConfig`):
Newton tolerances and line-search params carried over unchanged, plus: `gmres_max_iters`,
`gmres_restart`, `linear_tol` (base/fixed Krylov tolerance for phases before Eisenstat–Walker),
`ew_gamma`/`ew_alpha` (forcing-term params), `precond_kind`, `precond_refresh_every`.

Extend `StepDiagnostics` (time_integrator_base.hpp:90) with `int krylov_iters = 0` (total across
the step's Newton iterations) and populate the already-present `final_linear_residual` field
(currently hardcoded to 0 for the direct solve at implicit_euler_newton_time_integrator.cpp:228).
The solver's diagnostic log block (compressible_solver_base.cpp:308-316) already prints whatever
the active integrator reports, so surfacing Krylov counts there is free.

## Execution steps

1. **Wire up Belos/Ifpack2 in CMake.** Add them to the `find_package(Trilinos)` usage / target link
   in `dgfem/CMakeLists.txt` (Amesos2 is already linked; confirm the `Trilinos_LIBRARIES` set picks
   them up, or add explicit `Belos`/`Ifpack2` components). Build a throwaway smoke `.cpp` that
   constructs a `Belos::BlockGmresSolMgr` to confirm headers + link before touching solver code.

2. **Extract shared helpers.** Move `flatten`/`unflatten`/`compute_G`/`l2_norm`/`make_unit_delta`/
   `choose_feasible_eps` and the Armijo line-search loop out of the anonymous namespace in
   implicit_euler_newton_time_integrator.cpp into a shared internal header; have the existing
   integrator include it and confirm its tests still pass unchanged (pure refactor, no behavior
   change).

3. **Phase 0 — matrix-free operator + spike.** Implement the `Tpetra::Operator` subclass (decision
   2) and an *unpreconditioned* `Belos` GMRES solve. Unit-test `J·v` against the existing explicit
   FD Jacobian's `J·v` on a 1-2 element synthetic case (the direct integrator is the exact oracle):
   assemble the current CRS `J`, apply it to random `v`, compare to the matrix-free result within FD
   tolerance. Tight, fast test.

4. **Phase 1 — correctness gate.** Assemble `ImplicitEulerJFNKTimeIntegrator` using the shared
   nonlinear driver + the matrix-free GMRES solve, with the global ε-bound baseline (decision 5.1)
   and a fixed loose `linear_tol`. Gate: it must converge the Stage-2 laminar Poiseuille case and a
   second compressible case to the **same fixed point / same validated profiles** as the direct integrator
   (reuse the existing gate examples / analytic comparisons). Expected slow here — correctness only.

5. **Phase 2 — preconditioner.** Add the per-element block-Jacobi preconditioner (decision 4,
   phase 2a) as an Ifpack2 or hand-rolled block-diagonal apply. Measure GMRES iterations/step on
   the validation case; if still too high, try element-block ILU (2b). This is where the payoff is
   demonstrated or the ε-noise problem surfaces.

6. **Phase 3 — inexact Newton + adaptivity.** Add the Eisenstat–Walker forcing term (decision 6)
   and, if phase 2 showed ε-noise sensitivity, the feasibility-aware ε refinement (decision 5.2).

7. **Diagnostics + config.** Add `ImplicitEulerJFNKConfig`, extend `StepDiagnostics` with
   `krylov_iters`, populate `final_linear_residual`, and confirm the solver's existing diagnostic
   log surfaces them.

8. **Performance crossover study.** Compare JFNK vs the direct integrator across mesh sizes:
   residual-evals/step, GMRES iters/step, wall-clock/step, and confirm identical converged
   solutions. Record where JFNK overtakes the direct solver. Add a unit test asserting JFNK and the
   direct integrator produce matching steady states on a small shared case, so the two paths can't
   silently diverge.

## Testing summary

- **Matvec oracle test** (phase 0): matrix-free `J·v` vs explicit-Jacobian `J·v`, tight tolerance,
  tiny mesh.
- **Fixed-point equivalence** (phases 1, 8): JFNK converges to the same profile as the direct
  integrator on the representative validation cases, within the same analytic-comparison tolerances already in
  use.
- **Robustness regression** (phase 1+): the near-boundary positivity case must stay physical
  throughout (the accepted-step guarantee is unchanged, so this must hold regardless of matvec
  noise) — mirror the existing `FdProbeNeverEvaluatesResidualAtInfeasibleState` intent for the
  JFNK path.
- **Diagnostics populated**: `krylov_iters` and `final_linear_residual` non-trivially set after a
  step.
