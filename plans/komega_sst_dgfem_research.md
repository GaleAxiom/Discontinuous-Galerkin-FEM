# Research plan: Menter \(k\)-\(\omega\) SST with DG/SIPG

## Purpose and conclusion of the literature review

This document defines a source-backed research and implementation plan for assessing
standard Menter \(k\)-\(\omega\) SST in this repository's discontinuous Galerkin (DG)
solver, with particular attention to symmetric interior penalty Galerkin (SIPG) treatment
of the variable-coefficient diffusion terms.

The literature supports **feasibility**, not a drop-in implementation:

- A fully coupled DG discretization of compressible RANS and a \(k\)-\(\omega\)
  turbulence model was published by Bassi, Crivellini, Rebay, and Savini, including
  viscous DG details and implicit time integration.
- A later IPDG study explicitly combined an improved IPDG method with SST and reported
  subsonic, transonic, and supersonic cases. Its abstract also states that SST was
  handled with a finite-volume hybrid because turbulence-model instability remained a
  practical issue. This is evidence of compatibility, but also a warning against
  assuming that the mean-flow IPDG discretization automatically makes the SST transport
  robust.
- The SST equations contain positive turbulence variables, nonlinear production and
  destruction, wall-distance-dependent blending, and a cross-diffusion term. These are
  the dominant research risks for this codebase, not the existence of a DG weak form by
  itself.

The recommended first target is therefore a **wall-resolved, original Menter SST model
with conservative ρk and ρω transport**, preceded by a generic variable-coefficient
scalar SIPG prototype and frozen-mean turbulence-equation tests. No production
implementation should begin until the model equations, wall data, positivity policy,
and source treatment are fixed in writing.

## Current repository alignment

The current active path is a four-variable compressible solver:

- `WeakFormulation` exposes `get_n_vars()` and volume/interior-face/boundary assembly
  hooks. `EulerWeakFormulation` returns four variables and supplies Rusanov inviscid
  fluxes.
- `NavierStokesWeakFormulation` adds laminar viscous terms with SIPG-style consistency
  and penalty residuals. Its stress/heat-flux physics uses fixed-size `Vec4` and
  `GradU4` types, while some outer assembly buffers are dynamic.
- `DGAssembler` allocates element degrees of freedom from `get_n_vars()`, but also
  retains formulation-specific pointers for backward compatibility. This is usable for
  a prototype but should not be treated as a complete arbitrary-state architecture.
- `BoundaryConditionEuler` accepts `DynVec` but currently documents and initializes a
  four-component Euler/Navier--Stokes convention. A six-variable SST state must not be
  silently passed through this API without an explicit state-layout contract.
- `ResidualContext` already provides hooks for a residual, post-stage limiter,
  diagonal source Jacobian, physical-step limiting, and element adjacency. These are
  relevant extension points for positivity and stiff-source integration.
- The existing Navier--Stokes SIPG implementation uses a face-normal element scale
  (`h_perp`) and a penalty proportional to the viscosity and approximately
  `(p+1)^2/h`. Any SST scalar penalty must account for its own effective diffusion
  coefficient and use the same geometric convention.

This research must preserve the existing four-variable Euler and laminar
Navier--Stokes paths. The current non-example CTest suite contains 441 tests and is
passing in the working tree; examples are not part of the SST research gate and must
not be used as a substitute for automated verification.

## Implementation status

The repository now contains the first four research layers as reviewable code, while
the coupled RANS/SST solver and physical validation cases remain deliberately gated.
The latest full non-example run is **441/441 tests passing**; no example executable was
run.

| Gate | Status | Implemented evidence | Remaining work |
|---|---|---|---|
| 0 — baseline preservation | complete | Four-variable assembler, Euler, and laminar Navier--Stokes paths remain covered by the regression suite | Keep this suite green for every coupled change |
| 1 — normative specification | complete | `plans/sst_model_specification.md`, explicit U6 energy convention, constants, blending, source, and boundary contracts | Any variant or compressibility correction must be a separate specification |
| 2 — scalar variable-coefficient SIPG | mostly complete | Generic scalar advection--diffusion weak form, variable positive diffusion, SIPG faces, mesh BC dispatch, source-hook assembly, direct mapped-source quadrature verification, local-RHS size validation, constant/variable manufactured h/p tests, boundary/conservation tests, and a graded anisotropic manufactured case | Add explicit coefficient-jump cases; the current pointwise coefficient API still needs one-sided element/face traces to represent an aligned discontinuity unambiguously |
| 3 — frozen-mean turbulence transport | mostly complete | SST evaluator, k/omega volume/interior/boundary residuals, cross diffusion, density-weighted mass, SSPRK3 and point-implicit drivers, quadrature admissibility checks, and source-only RHS agreement with the evaluator. **Analytic source decay (decaying homogeneous turbulence):** coupled U6 solver on a fully periodic 4x4 P2 quad mesh, uniform (rho,u,v,p) = (1, 0.3, 0.1, 1/1.4), k0 = 0.01, omega0 = 100, t_final = 1 (beta* omega0 t = 9), vs omega = omega0/(1+beta omega0 t), k = k0 (1+beta omega0 t)^(-beta*/beta). F1 stays saturated: d = 1e-3 gives F1 = 1 exactly (beta1), d = 1e3 gives F1 in [1.5e-20, 8.9e-19] (beta2). Final relative errors at dt = 0.005: SSPRK3 k -2.9e-6 / -2.2e-6, omega -1.1e-6 / -1.3e-6 (inner/outer); point-implicit SSPRK3 k -5.5e-3 / -9.3e-3, omega +1.2e-2 / +1.3e-2. Observed temporal order over dt/2..dt/8: SSPRK3 3.03, 3.02, 3.01; point-implicit 0.95-0.99 (k), 1.00 (omega) -- first order because the per-stage 1/(1 - dt_i J) rescaling is an O(dt) modification of every stage. Mean state uniform to round-off (spatial deviation of rho,u,v,p <= 1.5e-11, mean drift <= 1.2e-14, |P_k| <= 5e-24). The case is stable only below the explicit SIPG/viscous limit: dt = 0.02 amplifies round-off ~1e3x/step (k0 = 0.01); with k0 = 1 (mu_t = 10 mu) dt >= 0.0025 blows up and dt = 0.001 is stable. Evidence: `examples/turbulence/sst_decaying_turbulence.cpp` (+ `plot_sst_decay.py`), `tests/turbulence/sst_decaying_turbulence_test.cpp`. **W7b steady manufactured rates (k alone / omega alone, frozen projected mean, notional wall y = -0.3 so F1 spans 0.01..1, mu = 1e-3, mu_t/mu ~ 7-9, distortion 0.08; explicit SSPRK3 local pseudo-time march to r <= 1e-10 or estimated iteration error <= 1e-5 of the discretisation error; L2 errors on a (p+3)^2 rule). Observed rates between consecutive meshes, identical to 2 decimals for the log-omega and rho-omega formulations unless noted:** k alone p=1 n=4,8,12,16: 2.18 2.08 2.04; p=2 n=4,8,12,16: 1.89 1.98 2.00; p=3 n=3,4,6,8(,12 log): 3.91 4.14 4.14 (4.15). omega alone (ln omega / omega) p=1: 2.24 2.14 2.08 (log), 2.17 2.09 2.04 (rho); p=2: 1.92 1.97 2.00; p=3: 3.88 3.68 4.03 (log), 3.95 3.81 4.09 (rho). Max iteration/discretisation error 9.3e-6. **p = 2 is suboptimal (rate ~p, not p+1; p = 4 diagnostic 3.3, 3.7 on n = 2,3,4)**: insensitive to mu, SIPG penalty, distortion, wall offset and a uniform density; optimal (2.95-3.2) when the frozen velocity is uniform or linear, and peaked on element interfaces -- suspected broken velocity gradient in the closure/source (O(h^p) consistency error at even p). Negative control: a forcing without Gamma_w |grad lw|^2 is detected at p=3 (floor 1.0e-3 vs 3.4e-5) but NOT at p=1 on n<=8 (the term is ~0.5% of the omega source). Evidence: `examples/verification/sst_mms_study.cpp`, `plot_sst_mms.py`, `tests/turbulence/sst_manufactured_solution_test.cpp` (DISABLED_Gate3*P2RateIsOptimal), output/verification/sst_mms/{rates.csv,gate3_convergence.png,gate3/,diag/} | Resolve the even-p rate deficit (production code; W7b did not change it) | **W9 (lifted model velocity gradient, default `sst.model_velocity_gradient: lifted`), Gate 3 log path, n=4,8,12,16 / p=3 n=3,4,6,8, before (broken) -> after:** k p=1 2.18 2.08 2.04 -> 2.41 2.26 2.17, p=2 1.89 1.98 2.00 -> 2.90 3.29 3.34, p=3 3.91 4.14 4.14 -> 4.21 4.50 4.30; ln omega p=1 2.24 2.14 2.08 -> 2.35 2.25 2.17, p=2 1.92 1.97 2.00 -> 3.14 3.12 3.13, p=3 3.88 3.68 4.03 -> 3.81 3.83 3.89. Even-p loss resolved; `output/verification/sst_mms/w9/{before,after}` |
| 4 — extended-state architecture | complete for the first coupled gate | Explicit `SSTStateLayout`, U6 conversion/admissibility API, standalone state-width-independent residual assembler, dedicated turbulence boundary provider, coupled U6 residual, and a separate six-state solver; the existing four-state solver is unchanged | Extend the API only if later limiter/reconstruction work requires it |
| 5 — coupled RANS/SST | mostly complete | Coupled conservative rho-k/rho-omega advection, variable-coefficient SIPG diffusion, production/destruction/cross-diffusion, turbulent momentum stress and heat flux, U6 face/boundary terms, ordinary six-state mass, constant-state/face-conservation tests, and a zero-turbulent-flux laminar regression. **W7b steady all-six-variable manufactured rates** (same case, both formulations identical to 2 decimals except rho phi5): p=1 n=4,8,12,16: rho 1.98 1.75 1.58, rho u 2.06 2.01 1.95, rho v 2.09 2.06 2.04, rho E 1.89 1.73 1.64, rho k 1.79 1.83 1.86, rho phi5 1.92 1.82 1.74 (log) / 1.99 1.89 1.82 (rho); p=2 n=4,6,8,12: rho 2.03 2.17 2.30, rho u 2.36 2.33 2.32, rho v 2.73 2.78 2.79, rho E 2.29 2.33 2.37, rho k 2.15 2.18 2.20, rho phi5 2.28 2.29 2.29; p=3 n=3,4,6,8: rho 3.27 3.48 3.43, rho u 3.50 3.94 3.98, rho v 3.69 4.10 4.14, rho E 3.22 3.74 3.78, rho k 3.64 4.10 3.79, rho phi5 3.45 3.37 3.51 (log) / 3.70 3.51 3.65 (rho). Several fine meshes stop on the slow-convergence plateau at r ~ 1e-6 with estimated iteration error <= 1.1e-4 of the discretisation error. p=2 with a uniform mean velocity: 2.68-3.32 (n=4,8). Non-constant periodic conservation and full-residual mu_t -> 0 checks: `sst_manufactured_solution_test.cpp` (W7b items 5, 6) | p=1 rho/rho E rates fall with h and p=2 rates are ~2: not optimal; see Gate 3 even-p finding (DISABLED_Gate5AllSixVariablesLogOmegaP2RateIsOptimal) | **W9 lifted model gradient:** Gate 5 log p=1 n=4..16 rho 1.98 1.75 1.58, rho E 1.89 1.73 1.64 UNCHANGED (decline persists), rho k 2.03 1.95 1.86, rho phi5 1.90 1.77 1.66; p=2 n=4,6,8: rho 2.03 2.17, rho u 2.36 2.33, rho v 2.73 2.78, rho E 2.29 2.32, rho k 2.39 2.38, rho phi5 2.20 2.31 (mean columns unchanged to 0.1%). Coupled p=2 / p=1 rho, rho E loss has another cause; `DISABLED_Gate5AllSixVariablesLogOmegaP2RateIsOptimal` stays disabled |
| 6 — stiff integration and robustness | mostly complete | SSPRK fraction-to-boundary hooks, quadrature-level admissibility, standalone coupled SSPRK3 and point-implicit SSPRK3 drivers, and conservative k/omega destruction Jacobian estimates | Add explicit limiter/rejection/clipping diagnostics and a documented coupled implicit/IMEX policy before physical validation |
| 7 — physical validation | not started | — | Channel, flat-plate, separation, and later compressible validation with h/p and wall-resolution studies |

The current code now demonstrates a reviewable coupled DG/SIPG residual and stepping path,
but it is not yet a production validated SST implementation. Gates 5–7 must not be claimed
complete until their manufactured, robustness, and physical-validation criteria are met.

## Selected baseline model proposal

### Model variant

Use the original Menter SST two-equation model as the first research target:

- no transition model;
- no buoyancy, curvature, or compressibility correction in the first phase;
- wall-resolved integration to the wall;
- standard SST blending functions \(F_1\) and \(F_2\);
- SST eddy-viscosity limiter;
- production limiter only when required by the selected reference formulation;
- dimensional equations internally, or one explicitly documented nondimensional system
  applied consistently at input, restart, output, and diagnostics.

The model must be selected from one exact reference formulation. “SST” is not a
sufficient specification because the 1994 formulation, 2003 update, compressibility
corrections, wall functions, and production-limit variants differ in constants and
source terms. The baseline should use the original formulation first; an updated SST
variant is a separate comparison, not an accidental mixture of constants.

### Strong-form ingredients to specify

For mean velocity \(\boldsymbol{u}\), density \(\rho\), molecular viscosity \(\mu\),
wall distance \(d\), and eddy viscosity \(\mu_t\), the selected reference must define
equations of the form

\[
\partial_t(\rho k)+\nabla\cdot(\rho k\boldsymbol{u})
 = \nabla\cdot[(\mu+\sigma_k\mu_t)\nabla k]+\rho Q_k,
\]

\[
\partial_t(\rho\omega)+\nabla\cdot(\rho\omega\boldsymbol{u})
 = \nabla\cdot[(\mu+\sigma_\omega\mu_t)\nabla\omega]+\rho Q_\omega.
\]

The source specification must include, without hidden “standard” defaults:

- \(F_1\), \(F_2\), and every blended coefficient;
- production and destruction terms for \(k\) and \(\omega\);
- the ω cross-diffusion term;
- the eddy-viscosity limiter;
- any production limiter and its constant;
- the exact stress-production convention and sign;
- the regularization used in denominators and cross-diffusion.

The published SST description gives the representative structure: SST changes the
eddy viscosity, diffusion coefficients, and source terms relative to Wilcox
\(k\)-\(\omega\);
ω contains a cross-diffusion contribution proportional to

\[
2(1-F_1)\sigma_{\omega2}\omega^{-1}
\nabla k\cdot\nabla\omega,
\]

and the eddy viscosity uses a minimum involving \(1/\omega\), \(F_2\), and the local
strain/rotation scale. These terms must be transcribed and tested from the chosen
reference, not reconstructed from memory.

## State and energy convention alternatives

### Alternative A: conservative six-variable state

\[
U_6=(\rho,\rho u,\rho v,\rho E,\rho k,\rho\omega).
\]

Advantages:

- conservative transport form for the turbulence equations;
- directly compatible with the existing `get_n_vars()` and dynamic coefficient
  allocation concepts;
- makes face conservation and restart/output semantics explicit.

Risks:

- positivity is not equivalent to a simple component bound on ρk or ρω;
- primitive conversion must divide by ρ and distinguish ω from ρω;
- all flux, boundary, limiter, and diagnostic code must become state-layout aware.

### Alternative B: conservative mean flow plus primitive \(k,\omega\)

Store \((\rho,\rho u,\rho v,\rho E,k,\omega)\), or evolve \(k,\omega\) in a separate
block.

Advantages:

- direct positivity checks on \(k\) and \(\omega\);
- simpler model code and diagnostics;
- easier first frozen-mean prototype.

Risks:

- the turbulence equations are no longer represented as a single conservative state;
- interface coupling and conservation accounting become less uniform;
- the transport form must carefully retain the ρ-weighted time and advection terms.

### Alternative C: logarithmic turbulence variables

Use Ω = log ω, optionally with K = log k, and reconstruct positive physical
variables through exponentiation.

Advantages:

- strict positivity is built into pointwise reconstruction;
- logarithmic ω can be numerically easier near the wall than a quadratic ω
  singularity.

Risks:

- transforming the diffusion produces an additional
  \(\Gamma_\omega|\nabla\Omega|^2\) term;
- transformed source and boundary equations are not algebraically free;
- \(\log k\) cannot represent the exact wall value \(k=0\) without a wall-function or
  limiting interpretation;
- nondimensionalization becomes part of the variable definition and restart contract.

### Recommendation

Use Alternative A for the coupled design, but do not commit to its production
implementation until the scalar and frozen-mean stages are complete. For the first
prototype, permit an internal model-state adapter so that direct \(k,\omega\) and
\(\log\omega\) can be compared without changing the four-variable public solver path.
Recommend direct \(k,\omega\) for the reference equations and a positivity-preserving limiter/source
strategy first; evaluate log-ω as a controlled numerical variant, not as a silent
equation change.

The total-energy convention must be decided before coupling:

1. **Mean-flow total energy only**: ρE excludes turbulent kinetic energy and turbulence
   transport modifies the modeled stresses/heat flux but does not add ρk to the stored
   energy. This is the recommended baseline because it preserves the usual RANS
   conservative variables and makes the first coupling comparable with published
   compressible RANS implementations.
2. **Total energy includes turbulent kinetic energy**: ρE contains ρk, requiring
   explicit production/destruction exchange and a carefully audited energy source.
   This is a later alternative only if the chosen reference formulation requires it.

The selected convention must be stated in the model metadata, primitive conversion,
boundary-state builder, diagnostics, and restart format.

## Complete research questions

### Model definition and dimensions

- Which exact Menter variant and publication is the normative source?
- Are all variables dimensional or nondimensional? What are the reference scales?
- What are the units of \(k\), \(\omega\), \(\mu_t\), production, destruction, and
  cross diffusion?
- Which density factors belong in conservative transport and source terms?
- Does ρE exclude or include ρk?
- Which stress tensor enters \(P_k\) and \(P_\omega\)?
- Are compressibility corrections explicitly excluded in the baseline?
- What regularization is used for \(k\to0\), \(\omega\to0\), \(F_1\), \(F_2\), and
  \(C_D\)?
- Which production limiter is selected and how is it differentiated for implicit solves?

### DG advective discretization

- Should \(k\) and \(\omega\) use the existing Rusanov flux or a scalar upwind flux?
- Is the turbulence advective flux conservative in the selected state variables?
- Which left/right primitive conversion is used at an interface with discontinuous ρ,
  k, and ω?
- Are turbulence variables included in one coupled wave-speed estimate or given scalar
  transport speeds \(\boldsymbol{u}\cdot\boldsymbol{n}\)?
- How are positivity and admissibility enforced at interface quadrature points?
- Does the flux preserve a uniform six-variable state exactly?

### SIPG diffusion and cross diffusion

- What is the exact scalar SIPG bilinear form for
  \(\nabla\cdot(\Gamma_k\nabla k)\) and
  \(\nabla\cdot(\Gamma_\omega\nabla\omega)\)?
- Are Γ values evaluated from the interior state, a common trace, or a face average?
- Should arithmetic, harmonic, or maximum diffusion be used at a face?
- How does the penalty scale with Γ, `h_perp`, polynomial degree, and anisotropy?
- How is the penalty bounded when μ_t changes by orders of magnitude or approaches zero?
- Are the consistency terms symmetric, and do boundary terms use the same convention?
- Is the ω cross-diffusion term treated as a volume source, a coupled diffusive flux,
  or a split form?
- If treated as a source, how are ∇k and ∇ω obtained consistently with the SIPG
  traces?
- Can the discrete diffusion operator be shown coercive for frozen positive Γ?
- What quadrature order is needed for the products of gradients, blending functions,
  and rational regularizations?

### Boundary-value problem

- What exact \(k\) value is imposed at a no-slip wall: zero, limiting value, or wall
  function?
- What ω wall behavior is used, including its distance and viscosity dependence?
- Is the wall condition imposed strongly through a ghost state or weakly through SIPG?
- What is the consistent boundary flux for ω's singular/near-singular wall behavior?
- Which turbulence values are specified at inflow and far field from turbulence intensity
  and length scale?
- Is outflow zero-gradient, characteristic, or model-specific?
- Are periodic interfaces required to preserve both mean-flow and turbulence conservation?
- How is signed/unsigned wall distance obtained on general meshes?
- What happens for a mesh that does not resolve the wall layer sufficiently for the chosen
  wall-resolved treatment?

### Positivity and robustness

- Must positivity hold at coefficients, quadrature points, face states, every explicit
  stage, and every nonlinear iteration?
- Is a Zhang--Shu-style scaling limiter applicable to the coupled state and selected
  quadrature rule?
- Is clipping allowed, and if so, what bound and diagnostic make it measurable rather
  than hidden?
- Does a log-ω representation improve robustness enough to justify its transformed
  diffusion/source terms?
- How are ρk and ρω limited when ρ is positive but the turbulence component is not?
- Can the limiter preserve the cell average and boundary values?

### Stiff sources and time integration

- What explicit timestep restriction is caused by wall ω destruction and cross diffusion?
- Is source treatment fully coupled inside the residual, point-implicit, IMEX, or fully
  implicit?
- Can the existing `source_jacobian_diag_func` represent the selected source Jacobian,
  or are coupled/off-diagonal derivatives required?
- How do Newton/JFNK finite-difference perturbations preserve positivity?
- Does a non-smooth limiter invalidate Newton convergence, and how is that detected?
- What source balance and steady-state tolerances are required before validation?
- Are local timesteps compatible with the stiff turbulence equations?

### Coupling to mean flow

- How does μ_t modify momentum and energy fluxes?
- Is the turbulent heat flux included, and which turbulent Prandtl number is used?
- Are the mean-flow and turbulence residuals assembled at identical quadrature points?
- Does the zero-μ_t limit reproduce the current laminar Navier--Stokes residual?
- Are turbulence production and mean-flow energy exchange conservative under the chosen
  energy convention?

## DG/SIPG compatibility assessment

The answer to “is SST compatible with DG?” is **yes at the formulation level, with a
substantial robustness qualification**.

Evidence:

- Bassi et al. explicitly solved compressible RANS coupled to high- or low-Reynolds
  number \(k\)-\(\omega\) with DG and implicit time integration.
- The 2023 IPDG/SST paper reports an improved IPDG method and SST validations, but its
  abstract describes a hybrid approach in which finite volume was used for the SST
  model to overcome instability. That result directly motivates a staged scalar and
  frozen-mean research path for this repository.
- The 2020 boundary-value analysis writes SST as conservative ρk/ρω transport with
  state-dependent diffusion, an eddy-viscosity limiter, blending functions, and
  cross-diffusion. These terms are all expressible in DG residual form, but they do not
  share the simplicity of the current four-variable laminar SIPG flux.

The main compatibility risks are:

1. **Variable diffusion**: Γ depends on μ_t, which depends on k, ω, strain/rotation,
   blending, and wall distance. The SIPG penalty must be local, positive, and robust to
   high coefficient contrast.
2. **Nonlinear face states**: a valid mean state can produce invalid k/ω traces. Flux
   evaluation must validate or limit states before division and square roots.
3. **Cross diffusion**: the term couples gradients of two discontinuous variables and
   may be better treated as a carefully linearized source during the first prototype.
4. **Stiff reaction**: wall destruction and production can impose a time scale much
   smaller than the advective CFL scale.
5. **Wall distance and boundary data**: SST behavior is strongly controlled by ω wall
   and far-field values; a generic four-state ghost-state API is insufficient.
6. **Energy coupling**: turbulent stress and heat flux must be consistent with the
   selected ρE convention.

## Proposed implementation gates

### Gate 0 — Baseline preservation

Deliverables:

- architecture map of all fixed-four-variable assumptions;
- model-independent state-layout and admissibility requirements;
- unchanged current four-variable regression suite.

Pass condition: baseline tests remain green and no SST behavior is added to the current
Euler/laminar production path.

### Gate 1 — Normative SST specification

Deliverables:

- one selected SST reference and variant;
- full strong form and constants table;
- dimensional/nondimensional convention;
- total-energy convention;
- boundary-condition table;
- regularization and production-limiter policy.

Pass condition: no term, sign, unit, boundary value, or denominator rule is left to an
implementer's discretion.

### Gate 2 — Generic scalar variable-coefficient SIPG

Deliverables:

- scalar advection--diffusion weak form;
- positive variable diffusion;
- interior and boundary SIPG terms;
- face coefficient and penalty policy;
- conservation and manufactured-solution tests.

Pass condition: correct h- and p-rates, face conservation, boundary consistency, and
stable penalty behavior on coefficient jumps and anisotropic elements.

### Gate 3 — Frozen-mean turbulence transport

Deliverables:

- k-only and ω-only transport tests;
- complete frozen-mean production/destruction/cross-diffusion residual;
- positivity and source diagnostics;
- explicit timestep and point-implicit comparisons.

Pass condition: source-only equilibria, diffusion decay, manufactured solutions, and
positive states at all tested quadrature points and stages.

### Gate 4 — Extended-state architecture

Deliverables:

- explicit six-state layout/conversion API;
- turbulence-specific boundary interface;
- admissibility and limiter contract;
- assembly path independent of four-variable downcasts;
- preserved Euler and laminar APIs.

Pass condition: the existing four-variable path is behaviorally unchanged and the SST
path does not depend on undocumented vector indices.

### Gate 5 — Coupled RANS/SST

Deliverables:

- μ_t closure;
- turbulent momentum and heat flux;
- coupled source and residual assembly;
- zero-μ_t laminar regression;
- constant-state and periodic conservation checks.

Pass condition: coupled residuals remain admissible, conservative where required, and
stable under mesh and polynomial refinement.

### Gate 6 — Stiff integration and robustness

Deliverables:

- selected explicit, point-implicit, IMEX, or fully implicit strategy;
- positivity-preserving nonlinear globalization;
- source Jacobian policy;
- diagnostics for clipping, limiter activation, rejected states, and nonlinear failure.

Pass condition: a steady frozen-mean and coupled case converges without uncontrolled
resolution-dependent clipping.

### Gate 7 — Physical validation

Deliverables:

- channel-flow validation;
- zero-pressure-gradient flat plate;
- separated/adverse-pressure-gradient case;
- compressible case only after the preceding cases.

Pass condition: results are consistent under h/p refinement, wall resolution, timestep
changes, and documented turbulence boundary data.

## Verification and validation matrix

| Stage | Case | Primary checks | Required evidence |
|---|---|---|---|
| Scalar SIPG | Constant q, periodic | exact preservation, face cancellation | residual and conservation norms |
| Scalar SIPG | Manufactured q with constant Γ | consistency and h/p order | L2/H1 rates |
| Scalar SIPG | Manufactured q with variable Γ | variable-coefficient volume/face terms | rates versus quadrature and penalty |
| Scalar SIPG | Jump in Γ | coefficient averaging and coercivity | stability under arithmetic/harmonic candidates |
| Scalar SIPG | Wall-graded anisotropic mesh | `h_perp` penalty scaling | no aspect-ratio instability |
| Frozen mean | k advection/diffusion | conservative scalar transport | face balance and rates |
| Frozen mean | ω advection/diffusion | positive transport variable | no invalid quadrature states |
| Frozen mean | source-only ODE | production/destruction equilibria | analytic/reference equilibrium |
| Frozen mean | cross diffusion | gradient coupling and regularization | manufactured/source-balance check |
| Frozen mean | RK stages | positivity and timestep restriction | minimum k/ω history and limiter counts |
| Frozen mean | point-implicit/implicit | stiff source robustness | nonlinear convergence and cost |
| Coupled | uniform free stream | constant-state preservation | machine-level residual where applicable |
| Coupled | periodic box | conservation of mean and turbulence quantities | global integral history |
| Coupled | μ_t→0 | laminar compatibility | comparison with current Navier--Stokes |
| Coupled | manufactured RANS/SST | full residual correctness | h/p rates for all state components |
| Coupled | face orientation/order permutations | assembly invariance | identical residuals within tolerance |
| Validation | turbulent channel | velocity, k, ω, wall shear, y+ | mesh/p/timestep study |
| Validation | zero-pressure-gradient flat plate | Cf and boundary-layer thickness | reference-data comparison |
| Validation | adverse pressure gradient/separation | separation and reattachment | refinement and wall-data sensitivity |
| Validation | compressible boundary layer/shock interaction | compressibility and energy coupling | only after low-speed gates pass |

Every validation run must record mesh, polynomial degree, wall resolution, boundary
values, nondimensionalization, timestep strategy, limiter/clipping counts, residual
history, and reference data source.

## Go/no-go criteria

Proceed to a production-quality SST implementation only if:

- the normative model and energy convention are fixed;
- scalar SIPG diffusion passes manufactured, conservation, coefficient-jump, and
  anisotropic-penalty tests;
- k/ω remain positive through quadrature evaluation and time-integration stages;
- wall and far-field conditions are reproducible and documented;
- source stiffness is handled by a documented integration strategy;
- coupled residuals preserve the required conservation properties;
- the existing four-variable regression suite remains unchanged and passing;
- channel and flat-plate cases show consistent h/p and wall-resolution behavior.

Stop or redesign if stability requires arbitrary clipping, if ω or k repeatedly becomes
negative at valid input states, if SIPG penalties have no defensible coefficient/mesh
bound, if wall states depend on undocumented ghost conventions, or if energy coupling
cannot be made dimensionally consistent.

## References

1. F. R. Menter, “Two-Equation Eddy-Viscosity Turbulence Models for Engineering
   Applications,” *AIAA Journal* 32 (1994), 1598–1605. NASA-hosted copy:
   [https://ntrs.nasa.gov/api/citations/20200002666/downloads/20200002666.pdf](https://ntrs.nasa.gov/api/citations/20200002666/downloads/20200002666.pdf)
   DOI: [10.2514/3.12149](https://doi.org/10.2514/3.12149).

2. NASA, “SST Two-Equation Model,” *Turbulence Modeling Resource*, describing the
   Menter SST model classification, blending, and eddy-viscosity limiter:
   [https://ntrs.nasa.gov/api/citations/19970017828/downloads/19970017828.pdf](https://ntrs.nasa.gov/api/citations/19970017828/downloads/19970017828.pdf).

3. F. Bassi, A. Crivellini, S. Rebay, and M. Savini, “Discontinuous Galerkin solution
   of the Reynolds-averaged Navier–Stokes and k–ω turbulence model equations,”
   *Computers & Fluids* 34 (2005), 507–540. DOI:
   [10.1016/j.compfluid.2003.08.004](https://doi.org/10.1016/j.compfluid.2003.08.004).
   The abstract explicitly describes DG space discretization and implicit integration
   for compressible RANS coupled with k–ω equations.

4. Y. Xie, X. Deng, and H. Zhang, “Turbulence simulations with an improved interior
   penalty discontinuous Galerkin method and SST k-ω model,” *Computers & Fluids* 263
   (2023), 105967. DOI:
   [10.1016/j.compfluid.2023.105967](https://doi.org/10.1016/j.compfluid.2023.105967).
   Its abstract is particularly relevant to this plan because it reports IPDG/SST
   simulations while describing a hybrid finite-volume treatment for the SST model to
   address instability.

5. M. A. H. Darwish and A. Abdel-Wahab, “On Boundary-Value Problems for RANS Equations
   and Two-Equation Turbulence Models,” *Journal of Scientific Computing* 86 (2021).
   [https://link.springer.com/article/10.1007/s10915-020-01323-9](https://link.springer.com/article/10.1007/s10915-020-01323-9).
   The paper gives explicit SST transport/source structures, discusses wall and far-field
   boundary behavior, and analyzes logarithmic variable substitutions and positivity.

6. F. Bassi, A. Crivellini, S. Rebay, and M. Savini, “A parallel, high-order
   discontinuous Galerkin code for laminar and turbulent flows,” *Computers & Fluids*
   36 (2007), 1013–1032. DOI:
   [10.1016/j.compfluid.2007.01.005](https://doi.org/10.1016/j.compfluid.2007.01.005).
   This is supporting evidence that high-order DG RANS implementations have been used
   with two-equation turbulence closures, while not being the normative SST equation
   source.

7. E. Burman and P. Hansbo, “Interior-penalty-stabilized linear finite element methods
   for the incompressible Navier–Stokes equations,” and related SIPG penalty analyses
   should be supplemented by a project-specific variable-coefficient coercivity review.
   For a directly relevant penalty-parameter reference, see “Estimation of penalty
   parameters for symmetric interior penalty Galerkin methods,” *Journal of
   Computational and Applied Mathematics* (2007), DOI:
   [10.1016/j.cam.2006.08.029](https://doi.org/10.1016/j.cam.2006.08.029).

## Scope and change-control rules

- The document records both the research plan and the staged implementation status; it
  does not imply that the coupled production solver is complete.
- The current SST code includes the normative evaluator, explicit U6 state contract,
  generic scalar SIPG transport, frozen-mean and coupled k/omega transport, turbulent mean
  fluxes, standalone six-state stepping, and robustness tests; physical validation is still open.
- The existing four-variable solver remains the production path until the coupled U6
  residual passes its remaining manufactured and physical verification gates.
- No examples are required for the research gates; dedicated verification tests must
  precede any future example.
- Each implementation gate should remain a separately reviewable commit and must
  preserve the current four-variable regression baseline.
