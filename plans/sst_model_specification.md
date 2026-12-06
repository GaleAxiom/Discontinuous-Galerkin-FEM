# Baseline SST model specification

**Model variant: TMR "SST" (Menter 1994), exact.** Production form: `SST` (default,
\(P=\tau_{ij}\partial u_i/\partial x_j\)) or `SST-Vm` (\(P=\mu_t\Omega^2\)), selected by
`SSTProductionForm` (decision D1); the variant name is `SSTFrozenMeanModel::variant_name()` and
every SST output file reports it. Reference: NASA TMR, https://tmbwg.github.io/turbmodels/sst.html.

This document closes the model-definition gate for the first frozen-mean SST
prototype. It deliberately fixes one model variant before any `k`/`omega` source
implementation is added. The existing four-variable Euler/Navier--Stokes path is
unchanged.

## Selected scope

The prototype uses the standard Menter SST (k)--\(\omega\) closure in its
conservative transport form, with these exclusions:

- no transition, curvature, buoyancy, or compressibility correction;
- no freestream sustaining terms;
- wall-resolved variables, not wall functions;
- dimensional variables inside the model evaluator;
- the 2D mean-flow strain/vorticity supplied by the caller;
- source terms evaluated explicitly at first, with point-implicit treatment deferred
  to the robustness gate.

The selected baseline is the NASA Turbulence Modeling Resource "SST" model, i.e. the
original Menter (1994) formulation: computed \(\gamma_{1,2}\), vorticity \(\Omega\) in the
eddy-viscosity limiter, and the \(20\beta^*\) production limiter in the k equation only. The
SST-2003 coefficient set (rounded \(\gamma\), \(10\beta^*\) limiter also applied to
\(\omega\), strain in \(\mu_t\)) and later corrections are comparison models, not defaults.
The `SST-Vm` production form (below) is the variant used by the TMR flat-plate reference data.

## State and energy convention

The future coupled state is

\[
U_6=(\rho,\rho u,\rho v,\rho E,\rho k,\rho\omega).
\]

W4 replaces \(\rho\omega\) by \(\rho\tilde\omega\), \(\tilde\omega=\ln(\omega/\omega_{ref})\) (decision D4); see
"Log-omega formulation (W4)". Until that lands, the current \(\rho\omega\) path described here applies.

**Decision D2 (user-approved).** The stored \(\rho E\) is mean-flow total energy and
excludes \(\rho k\), so the pressure and temperature are

\[
p=(\gamma-1)\Big(\rho E-\frac{|\rho\boldsymbol u|^2}{2\rho}\Big),\qquad T=\frac{p}{\rho R},\quad R=1,
\]

independent of \(\rho k\). The isotropic part \(-\tfrac23\rho k\delta_{ij}\) of the Reynolds
stress is dropped **from the mean momentum and energy equations only** (TMR explicitly allows
this); the turbulent stress there is \(\tau^t_{ij}=\mu_t(2S_{ij}-\tfrac23\nabla\cdot\boldsymbol u\,
\delta_{ij})\). The k-production \(P\) keeps both \(\tfrac23\) terms in SST mode (see
"Strong form"), so the model remains "SST", not "SSTm". No energy exchange term between
\(\rho E\) and \(\rho k\) is added.

`tests/turbulence/sst_energy_convention_test.cpp` pins that \(p\) and \(T\) are computed
identically, and independently of \(\rho k\), by `SSTStateLayout::pressure` (the coupled
residual's turbulent heat flux, \(T=p/\rho\)), the inviscid flux helpers, the laminar
Navier--Stokes viscous flux (\(R=1\)), the boundary ghost-state conversions, and
`VTKWriter::write_euler_solution` applied to the mean part of \(U_6\).

The closure requires

\[
\rho>0,\qquad \omega>0,\qquad d>0,\qquad \mu>0,
\]

and rejects (throws on) any state that violates them or is not finite.

**Negative-k policy (decision D7, user-approved 2026-09-26; Bassi et al.).** A negative
\(k\) is *not* rejected. The closure uses \(\bar k=\max(k,0)\) everywhere it needs \(k\):
in \(\mu_t\), in every source (destruction \(\beta^*\rho\omega\bar k\), the
\(-\tfrac23\rho\bar k\nabla\cdot\boldsymbol u\) production term, the limiter
\(20\beta^*\rho\omega\bar k\)) and in \(F_1,F_2\). The conserved \(\rho k\) is never modified,
so conservation holds. At \(\bar k=0\): \(\mu_t=0\), \(P=P_k=0\), \(\Gamma_{k,\omega}=\mu\),
\(F_1=0\), and the \(\omega\) production takes its finite \(k\to0^+\) limit because it is
evaluated with \(k\) cancelled,
\(P_\omega=\gamma\rho\big(2S_{ij}S_{ij}-\tfrac23(\nabla\cdot\boldsymbol u)^2\big)
-\tfrac23\gamma\rho\,\nabla\cdot\boldsymbol u\,\max(a_1\omega,\Omega F_2)/a_1\) (SST) or
\(\gamma\rho\Omega^2\) (SST-Vm). Every clip and every limiter activation is counted
(`SSTFrozenMeanModel::activation_counts()`, reported in the solver step-control stats).

Implementation status: the frozen-mean evaluator, transport and solver follow D7. Since W4 the
six-state coupled path does too: `SSTStateLayout::is_admissible`/`validate` and `SSTAdmissibility`
require only a finite \(\rho k\) (no floor, no fraction-to-boundary on \(k\)); \(\rho\) and \(p\) keep
theirs (spec L7).

## Strong form

For frozen mean density \(\rho\), velocity \(\boldsymbol u\), molecular viscosity
\(\mu\), and wall distance \(d\), define

\[
\partial_t(\rho k)+\nabla\cdot(\rho\boldsymbol u k)
 = \nabla\cdot(\Gamma_k\nabla k)+P_k-\beta^*\rho k\omega,
\]

\[
\partial_t(\rho\omega)+\nabla\cdot(\rho\boldsymbol u\omega)
 = \nabla\cdot(\Gamma_\omega\nabla\omega)
   +P_\omega-\beta\rho\omega^2+D_{\omega k},
\]

with

\[
\Gamma_k=\mu+\sigma_k\mu_t,\qquad
\Gamma_\omega=\mu+\sigma_\omega\mu_t,
\]

\[
P_\omega=\gamma\frac{\rho}{\mu_t}P,
\qquad
D_{\omega k}=2(1-F_1)\rho\sigma_{\omega2}
\frac{\nabla k\cdot\nabla\omega}{\omega}.
\]

The k equation uses the TMR SST (Menter 1994) bounded production

\[
P_k=\min\left(P,\ 20\beta^*\rho\omega k\right),
\]

applied **in the k equation only**. The \(\omega\) production \(P_\omega=\gamma\rho P/\mu_t\)
uses the **unlimited** \(P\). (The SST-2003 form, \(10\beta^*\) with the limited \(P\) also
fed into \(\omega\), is a different variant and is not used.)

The raw production \(P\) depends on the production form (decision D1):

| form | name | \(P\) |
|---|---|---|
| `SSTProductionForm::STRESS` (default) | SST | \(\tau_{ij}\partial u_i/\partial x_j = 2\mu_t S_{ij}S_{ij}-\tfrac23\mu_t(\nabla\cdot\boldsymbol u)^2-\tfrac23\rho k\,\nabla\cdot\boldsymbol u\) |
| `SSTProductionForm::VORTICITY` | SST-Vm | \(\mu_t\Omega^2\) |

with \(\tau_{ij}=\mu_t(2S_{ij}-\tfrac23\nabla\cdot\boldsymbol u\,\delta_{ij})-\tfrac23\rho k\delta_{ij}\).
The SST form keeps both \(\tfrac23\) terms (so the model is "SST", not "SSTm"); decision D2
drops \(-\tfrac23\rho k\delta_{ij}\) only from the mean momentum and energy equations. In pure
2D shear (\(S_{ij}S_{ij}=\Omega^2/2\), \(\nabla\cdot\boldsymbol u=0\)) the two forms coincide.

Evaluator inputs: `strain_rate` is \(\sqrt{S_{ij}S_{ij}}\) (TMR's \(S=\sqrt{2S_{ij}S_{ij}}\) is
\(\sqrt2\) times it), `vorticity` is \(\Omega=\sqrt{2W_{ij}W_{ij}}=|\partial_x v-\partial_y u|\), and
`velocity_divergence` is \(\nabla\cdot\boldsymbol u\). The coupled residual builds all three
from the broken (element-local) primitive velocity gradient.

## Blending and eddy viscosity

For any coefficient \(\varphi\) in the coefficient table,

\[
\varphi=F_1\varphi_1+(1-F_1)\varphi_2.
\]

Use

\[
F_1=\tanh(\operatorname{arg}_1^4),\qquad
F_2=\tanh(\operatorname{arg}_2^2),
\]

\[
\operatorname{arg}_1=\min\left[
\max\left(\frac{\sqrt{k}}{\beta^*\omega d},
           \frac{500\nu}{d^2\omega}\right),
\frac{4\rho\sigma_{\omega2}k}{C_{D,k\omega}d^2}
\right],
\]

\[
\operatorname{arg}_2=\max\left[
\frac{2\sqrt{k}}{\beta^*\omega d},
\frac{500\nu}{d^2\omega}
\right],
\qquad \nu=\frac{\mu}{\rho},
\]

\[
C_{D,k\omega}=\max\left(
2\rho\sigma_{\omega2}\frac{\nabla k\cdot\nabla\omega}{\omega},
10^{-20}\right).
\]

The eddy viscosity is

\[
\mu_t=\frac{\rho a_1 k}
{\max(a_1\omega,\Omega F_2)},
\]

where \(\Omega\) is the supplied vorticity magnitude. The denominator floor and
the wall-distance floor are implementation parameters, not model constants; their
values must be recorded in diagnostics and tests.

## Coefficients

| coefficient | inner set (1) | outer set (2) |
|---|---:|---:|
| \(\sigma_k\) | 0.85 | 1.00 |
| \(\sigma_\omega\) | 0.50 | 0.856 |
| \(\beta\) | 0.075 | 0.0828 |
| \(\gamma\) | 0.5531667 (computed) | 0.4403547 (computed) |

The shared constants are

\[
\beta^*=0.09,\qquad a_1=0.31,\qquad \kappa=0.41,
\]

and, as on the TMR SST page (Menter 1994), \(\gamma\) is computed, not rounded:

\[
\gamma_{1,2}=\frac{\beta_{1,2}}{\beta^*}-\frac{\sigma_{\omega1,2}\kappa^2}{\sqrt{\beta^*}},
\qquad \gamma_1=0.553166\ldots,\quad \gamma_2=0.440354\ldots
\]

The rounded values 5/9 and 0.44 belong to the SST-2003 set and are not used.

## Boundary data contract

The frozen-mean boundary API must distinguish transport data from diffusive data:

| boundary | \(k\) | \(\omega\) | first prototype |
|---|---|---|---|
| no-slip wall | limiting wall value, \(k=0\) in the resolved idealization | wall-distance/viscous-limit value from the selected reference | weak scalar SIPG data, with positive regularized evaluator input |
| inflow/far field | prescribed from turbulence intensity and length scale | prescribed from turbulence intensity and length scale | scalar upwind inflow plus SIPG trace |
| outflow | extrapolated | extrapolated | scalar upwind outflow plus natural diffusion |
| periodic | periodic trace | periodic trace | paired conservative face assembly |

**Free-stream values (decision D3).** `dgfem/turbulence/sst_freestream.hpp`:
`sst_freestream_from_tmr_guidance(ref, omega_factor=5, k_factor=5e-3)` sets
\(\omega_\infty=c_\omega U_\infty/L\), \(k_\infty=c_k U_\infty^2/Re_L\) inside the TMR SST page's
ranges (\(1\le c_\omega\le10\), \(10^{-5}\le c_k\le0.1\); then
\(\mu_{t\infty}/\mu=c_k/c_\omega\), default \(10^{-3}\)); `sst_freestream_from_values` accepts
per-case values; `sst_tmr_flat_plate_freestream` gives the flat-plate
\(k_\infty=9\times10^{-9}a_\infty^2\), \(\omega_\infty=10^{-6}\rho_\infty a_\infty^2/\mu_\infty\)
(\(\mu_t/\mu=0.009\)). Every result carries flags saying whether \(\omega_\infty\), \(k_\infty\) and
\(\mu_{t\infty}/\mu\) lie inside the page's guidance (the flat-plate \(\omega_\infty\) and
\(k_\infty\) do not, at M = 0.2, Re = 5e6).

The exact finite wall value used for \(\omega\), and the treatment of the singular
limit at \(k=0\), remain explicit inputs to the wall-boundary implementation. They
must not be inferred from a generic scalar Dirichlet callback.

## Interior penalty scaling

The coupled residual adds the turbulent mean-flow fluxes (stress \(\tau_t\) and heat
flux \(q_t=-\kappa_t\nabla T\), \(\kappa_t=\mu_t c_p/Pr_t=\gamma\mu_t/((\gamma-1)Pr_t)\),
\(T=p/\rho\) with \(R=1\)) with the same symmetric interior penalty (SIPG) discretisation as the
laminar viscous flux, after Hartmann & Houston (J. Comput. Phys. 227, 2008). Write the
turbulent flux as \(F_t(U,\nabla U)=G_t(U)\nabla U\) with \(\mu_t\) frozen at the trace. On an
interior face, with \([U]=(U_L-U_R)\otimes n_L\) on the mean-flow variables:

- consistency: \(\{F_t(U,\nabla U)\}\cdot n\);
- adjoint term: \(-\theta\langle\{G_t^T(U)\nabla v\}:[U]\rangle\), \(G_t\) at each side's own trace;
- penalty: \(\sigma_0(p+1)^2/h_\perp\;\tfrac12\big(G_t(U_L)+G_t(U_R)\big)[U]\cdot n\),
  with \(h_\perp=\min(h_{\perp,L},h_{\perp,R})\) (the laminar form's length).

The penalty is weighted by the flux Jacobian itself, so each equation is penalised with its own
turbulent diffusivity (at rest: \(\mu_t/\rho\) tangential and \(\tfrac43\mu_t/\rho\) normal momentum,
\(\kappa_t(\gamma-1)/\rho=\gamma\mu_t/(Pr_t\rho)\) energy), the continuity equation is not penalised,
and a jump along the entropy/density direction \(U\to(1+\epsilon)U\) (same velocity and
temperature on both sides), which lies in the null space of \(G_t\), is not penalised either
(HH08 §5.1 / Remark 4.2: a scalar penalty on all conserved jumps loses an order at even p).
Because every ingredient is linear in \((\mu_t,\kappa_t)\), with a frozen uniform \(\mu_t\) the SST
mean-flow residual equals the laminar residual with \(\mu_{eff}=\mu+\mu_t\) and
\(Pr_{eff}=\mu_{eff}/(\mu/Pr+\mu_t/Pr_t)\) term by term
(`SSTCoupledResidualTest.FrozenUniformEddyViscosityMatchesLaminarWithEffectiveViscosity`).

On a boundary face with the laminar boundary state \(U_b\) (`viscous_boundary_state`: wall
velocity and interior density at a no-slip wall, \(T_w\) at an isothermal one, the prescribed
state at a far field, the interior trace at slip walls and outflows) the terms are
\(F_t(U_b,\nabla U_h)\cdot n\), \(-\theta\,G_t^T(U_b)\nabla v:(U_h-U_b)\otimes n\) and
\(\sigma_0(p+1)^2/h_\perp\,G_t(U_b)(U_h-U_b)\otimes n\cdot n\); at an adiabatic wall \(G_t\) and
\(F_t\) exclude the turbulent heat flux.

Anisotropy (W3b h\(_\perp\) check): on a wall-graded mesh with bottom-row aspect ratio 100-112
(\(n\times4n\) cells, \(y\mapsto(e^{5y}-1)/(e^5-1)\)) the box MMS (\(\mu_{eff}=0.21\)) keeps the
velocity rates of the aspect-ratio-1 mesh (p = 1: 1.83-1.89 vs 1.91-1.95; p = 2: 2.88 vs 2.74 on
n = 4 to 6), laminar and frozen-\(\mu_t\) SST giving the same errors
(`ns_manufactured_solution.hpp` options `y_stretch`, `y_cells_factor`,
`frozen_turbulent_viscosity`). The FD-Jacobian steady Newton stalls near a relative residual of
1e-7 on these meshes and fails at p = 2, n = 8 (an implicit-solver issue for W5, not a
coercivity one: raising \(\sigma_0\) to 20 did not help).

The \(k,\omega\) equations keep a scalar SIPG penalty
\(\sigma_0(p+1)^2\max(\Gamma_{k,\omega}/h_{\perp,L},\Gamma_{k,\omega}/h_{\perp,R})\) on the jumps of
\(k,\omega\).

History: the first implementation used the single scale \(\max(\mu_t,\kappa_t)=\kappa_t\) on the
momentum and energy jumps (\(1/(\gamma-1)=2.5\times\) the energy diffusivity,
\(\approx2.9\times\) the momentum one); measured with `examples/verification/sst_stability_study`
(decaying-turbulence state, SSPRK3) that over-penalisation alone set the explicit limit
(\(dt_{crit}\approx0.2\) of the viscous estimate). It was replaced by a per-equation diagonal
scalar (\(\tfrac43\mu_t/\rho\) on \([\rho\boldsymbol u]\), \(\kappa_t(\gamma-1)/\rho\) on \([\rho E]\), max
over the two sides), which still acted on the density/entropy direction whenever
\(\boldsymbol u\neq0\) and was not the transpose partner of the \(G_t\)-weighted adjoint term; W3b
replaced it by the \(G_t\)-weighted form above. The laminar four-state penalty is unchanged.

`SSTCoupledSolver::max_stable_dt(state, cfl)` returns \(\mathrm{cfl}/\max_e r_e\) with
\(r_e=(2p+1)(|\boldsymbol u|+c)/h+2\max(\sigma_0,1)(p+1)^4\nu_{max}/h^2
+\max(\beta^*\omega,2\beta\omega)\),
\(\nu_{max}=\max\big(\tfrac43(\mu+\mu_t)/\rho,\ \gamma(\mu/Pr+\mu_t/Pr_t)/\rho,\
\Gamma_k/\rho,\ \Gamma_\omega/\rho\big)\), maximised over the element's volume
quadrature points; the factor 2 is the spatial dimension (the laminar 1D-form estimate
under-predicted the measured 2D viscous limit by about 2).

## Step-control statistics

`SSTFrozenMeanSolver::step_control_stats()` (and `SSTCoupledSolver::step_control_stats()`)
return an `SSTStepControlStats` accumulated since the last `reset_step_control_stats()`:
steps taken; step-fraction callback calls, how many returned \(\alpha<1\), and the smallest
\(\alpha\); closure evaluations, D7 clips (\(k<0\)) and k-production limiter activations.
The frozen-mean step fraction keeps \(\omega>10^{-12}\) with a 0.5 fraction-to-boundary margin
at every volume quadrature point **and every face-quadrature trace**; \(k\) only has to be
finite (D7).

## Verification gates

Before coupling to the mean flow, the model evaluator must pass:

1. coefficient-table and blending-function value tests;
2. positivity/admissibility rejection tests for \(\rho,k,\omega,d,\mu\);
3. source-only production/destruction equilibrium tests;
4. zero-gradient cross-diffusion reduction;
5. manufactured frozen-mean transport tests using the scalar SIPG layer;
6. h/p refinement and face-orientation invariance tests;
7. minimum-value and regularization-activation diagnostics for every time stage.

No coupled SST implementation should be merged until these tests pass and the existing
four-variable regression suite remains green.

## Log-omega formulation (W4)

**Status: implemented in W4 steps 2–5** (branch `w4/logomega-code`): `SSTOmegaVariable`, the
log path of `SSTCoupledResidualOperator`, `SSTFrozenMeanModel::evaluate_log_omega`, tests T1–T8
(`sst_log_omega_test.cpp`, `sst_log_omega_verification_test.cpp`, `sst_scalar_flux_consistency_test.cpp`,
`sst_decaying_turbulence_test.cpp`). Implementation notes are marked **[W4]**; deviations forced by the
implementation are marked **[W4 deviation]**. The chapter below is the approved specification. It
replaces the \(\rho\omega\) unknown of the six-state coupled path by \(\rho\tilde\omega\) (decision
D4). The frozen-mean path (`SSTFrozenMeanTransport`, `SSTFrozenMeanSolver`) and the 1D reference
(`tools/sst_channel_1d.py`, which already iterates on \(\ln\omega\)) are not affected. Items the
user must decide are marked **[OPEN]**.

### L1. Conservative variable and reference scale

The coupled state becomes
\[
U_6=(\rho,\rho u,\rho v,\rho E,\rho k,\rho\tilde\omega),\qquad
\tilde\omega=\ln(\omega/\omega_{ref}),\qquad \omega=\omega_{ref}\,e^{\tilde\omega}.
\]
This is the choice of Bassi, Crivellini, Rebay and Savini (2005), who solve the Wilcox
\(k\)–\(\omega\) model with \(\tilde\omega=\ln\omega\) as the unknown and report that it removes the
positivity problem of \(\omega\) and eases the steep near-wall \(\omega\) profile.

Why \(\rho\tilde\omega\) rather than \(\tilde\omega\) alone:
- \(\partial_t(\rho\tilde\omega)+\nabla\cdot(\rho\boldsymbol u\tilde\omega)\) is a conservation
  law, so the equation keeps the same advective flux, Lax–Friedrichs form and mass-matrix
  structure as \(\rho k\) and the mean flow.
- A non-conservative \(\tilde\omega\) equation would need \(\boldsymbol u\cdot\nabla\tilde\omega\),
  which has no natural DG upwind flux.
- \(\omega\) itself is not a conserved quantity either, so nothing physical is lost.

Other options considered:
- \(\rho\omega\), the current path: \(\omega\) spans about 10 decades between the wall and the far
  field, it must stay positive, and it has an \(O(y^{-2})\) singular profile.
- \(\rho/\omega\) or \(\tau=1/\omega\): these are regular at the wall, but the model becomes a
  different discrete system, and neither is D4.

**Reference scale (decided here).** The logarithm needs a dimensionless argument, so every use of
\(\omega\) goes through \(\omega=\omega_{ref}e^{\tilde\omega}\).
- \(\omega_{ref}\) is a constructor parameter of the residual operator. Its default is
  \(\omega_{ref}=1\) *in the solver's unit system*, i.e. \(U_{ref}/L_{ref}\) for the
  nondimensional examples (channel: \(u_\tau/\delta\); flat plate: \(a_\infty/L\)).
- It is recorded in every output header, next to the variant name.
- It drops out of all gradients and ratios: \(\nabla\tilde\omega=\nabla\omega/\omega\).
- It does **not** drop out of the stored \(\rho\tilde\omega\). A shift \(\tilde\omega\to\tilde\omega+c\)
  adds \(c\rho\) to the conserved variable, and the discrete equations are shift-invariant only
  if the \(\rho\tilde\omega\) advective flux equals \(c\times\) the discrete continuity flux (see
  risk R1). Choosing \(\omega_{ref}\) at the flow's own scale keeps
  \(|\tilde\omega|=O(1\text{–}20)\).

### L2. Derivation of the \(\tilde\omega\) equation

Start from the TMR SST \(\omega\) equation of "Strong form", in which \(\Gamma_\omega=\mu+\sigma_\omega\mu_t\):
\[
\partial_t(\rho\omega)+\nabla\cdot(\rho\boldsymbol u\omega)=\nabla\cdot(\Gamma_\omega\nabla\omega)
+\gamma\frac{\rho}{\mu_t}P-\beta\rho\omega^2+2(1-F_1)\rho\sigma_{\omega2}\frac{\nabla k\cdot\nabla\omega}{\omega}.
\]
Continuity makes the left side equal to \(\rho\,D\omega/Dt\). With \(\omega=\omega_{ref}e^{\tilde\omega}\):
- \(D\omega/Dt=\omega\,D\tilde\omega/Dt\);
- \(\nabla\omega=\omega\nabla\tilde\omega\);
- \(\nabla\cdot(\Gamma_\omega\omega\nabla\tilde\omega)=\omega\nabla\cdot(\Gamma_\omega\nabla\tilde\omega)+\Gamma_\omega\nabla\omega\cdot\nabla\tilde\omega
  =\omega\big[\nabla\cdot(\Gamma_\omega\nabla\tilde\omega)+\Gamma_\omega|\nabla\tilde\omega|^2\big]\).

Divide by \(\omega>0\), then use continuity again to return to conservative form:
\[
\boxed{\partial_t(\rho\tilde\omega)+\nabla\cdot(\rho\boldsymbol u\tilde\omega)
=\nabla\cdot(\Gamma_\omega\nabla\tilde\omega)+\Gamma_\omega|\nabla\tilde\omega|^2
+\frac{\gamma\rho P}{\mu_t\,\omega}-\beta\rho\,\omega
+2(1-F_1)\rho\sigma_{\omega2}\frac{\nabla k\cdot\nabla\tilde\omega}{\omega}}
\]
For the last term, \(\frac1\omega\cdot\frac{\nabla k\cdot\nabla\omega}{\omega}=\frac{\nabla
k\cdot(\omega\nabla\tilde\omega)}{\omega^2}=e^{-\tilde\omega}\omega_{ref}^{-1}\nabla k\cdot\nabla\tilde\omega\).
So the \(\tilde\omega\) *equation* keeps one factor \(1/\omega\), which comes from dividing the
equation by \(\omega\). The *blending quantity* \(C_{D,k\omega}\) (L3) has none, because
\((1/\omega)\nabla k\cdot\nabla\omega=\nabla k\cdot\nabla\tilde\omega\) exactly. The W4 list in
`sst_completion_plan.md` is consistent with this: \(e^{-\tilde\omega}\) appears in the source and
not in \(C_{D,k\omega}\).

The \(k\) equation is unchanged apart from \(\omega\to\omega_r\) (L4) in its sources.

**The \(\Gamma_\omega|\nabla\tilde\omega|^2\) source term.**
- It is non-negative. It is not a model term: it is the exact image of the \(\omega\)-diffusion
  under the change of variable.
- **Gradient used: the broken (element-local) gradient** \(\nabla_h\tilde\omega\), evaluated at the
  volume quadrature points only, as \(\nabla\tilde\omega=(\nabla_h(\rho\tilde\omega)-\tilde\omega\nabla_h\rho)/\rho\).
  This is the same gradient the residual already uses for \(S\), \(\Omega\), \(\nabla\cdot\boldsymbol
  u\), \(C_{D,k\omega}\) and the diffusive fluxes.

Why the broken gradient:
1. The operator is SIPG and has no lifting operator. A BR2 lifting \(r_f([\tilde\omega])\) for this
   one term would need per-face local lifting solves, plus new data structures.
2. For a smooth exact solution the jumps vanish, so the lifted and broken gradients agree. The
   broken-gradient source is therefore **consistent**: the exact solution satisfies the discrete
   equations.
3. The broken gradient keeps the term pointwise \(\ge0\), exactly like the continuous one.

Consequences:
- The term is not adjoint-consistent in the SIPG sense, since it is a non-divergence
  quadratic-gradient term. The expected rate is \(p+1\) in \(L^2\) for smooth solutions, but
  losing one order is possible. The W4 MMS and near-wall tests (L9) must measure it.
- Under-resolution: where \(\tilde\omega\) jumps strongly across a face (first wall element), the
  broken gradient sees none of the jump, so the term is under-estimated there.
- **[W4] O1 resolved by measurement: BR2.** With the broken gradient the T4 near-wall test lost an
  order at p = 2 (L2(ω̃) rates 2.17, 2.15, 2.01 on N = 16, 32, 64; p = 1 and p = 3 were near p+1,
  the ρω path gave 2.84), as expected of an adjoint-inconsistent first-order term
  (the linearisation of \(\Gamma|\nabla\tilde\omega|^2\) is \(2\Gamma\nabla\tilde\omega\cdot\nabla\delta\)). With the globally lifted gradient
  \(\nabla_h\tilde\omega+\sum_f r_f\), \(\int_K r_f\cdot\tau=-\int_f(\tilde\omega_K-\hat{\tilde\omega})\tau\cdot n_K\),
  \(\hat{\tilde\omega}\) the trace average on interior faces and the Dirichlet datum on Dirichlet boundary
  faces (no lifting on flux faces), the rates are 2.35, 2.66, 2.83 (p = 1, 3 unchanged). BR2 is the
  default (`SSTLogOmegaGradientSource::BR2_LIFTED`); it is used **only** in
  \(G_{\tilde\omega}\), every other term keeps the broken gradient. Because a volume integral now needs
  neighbour traces, **[W4 deviation]** (a file outside the L10 list, forced by BR2)
  `DGResidualOperator` gained a `prepare_residual(state, mesh)` pre-pass (called by
  `DGResidualAssembler::assemble`; the operator throws if `volume_residual` is called for a state
  that was not prepared). Test `O1BrokenGradientLosesAnOrderAtP2AndBR2RecoversIt`.
- **[W9] Model velocity gradient lifted.** The velocity gradient of the model state (strain,
  vorticity, divergence, hence lambda_max(S*), the F2/mu_t limiter S and the production limiter)
  is \(\nabla u=(G(\rho u)-u\,G(\rho))/\rho\), \(G=\nabla_h+r\), r the global lifting of the
  trace jumps of \(\rho,\rho u,\rho v\) (trace average on interior/periodic faces, the viscous
  boundary state \(U_\Gamma\) on boundary faces), computed in `prepare_residual`. It is used at every
  element model evaluation (volume residual, `source_jacobian_diag`, stability rate,
  `channel_point_data`) on both omega paths; SIPG stress/heat flux and face-point closures keep
  the broken gradient (face-neighbour stencil). With the broken gradient (O(h^p) element-mean
  error, not cancelled at even p) Gate 3 p=2 converged at 2; lifted: 2.90-3.34. Switch
  `sst.model_velocity_gradient: lifted|broken` (default lifted; `SSTModelVelocityGradient`).
- (Original text) **[OPEN] O1:** if L9 shows sub-optimal rates, switch to the lifted gradient
  \(\nabla_h\tilde\omega+\sum_f r_f([\tilde\omega])\) (Bassi–Rebay BR2). I could not confirm from
  the abstract-level sources available here which gradient Bassi et al. (2005) use in the
  \(k\)–\(\omega\) sources. Check the paper before choosing.

**DG weak form of the diffusion.** The diffusion is the current SIPG form with \(\omega\) replaced by
\(\tilde\omega\):
- flux \(\Gamma_\omega\nabla\tilde\omega\);
- symmetric term and penalty \(\sigma_0(p+1)^2\Gamma_\omega/h_\perp\) on the jump of the *primitive*
  \(\tilde\omega\);
- penalty scale \(\Gamma_\omega\), unchanged (table in "Interior penalty scaling", with row
  \(\rho\omega\to\rho\tilde\omega\)).

### L3. Closure and sources in \(\tilde\omega\)

These use the conventions below: \(\bar k=\max(k,0)\) (D7, L5), \(\omega_r=\omega_{ref}e^{\tilde\omega_r}\)
(L4) and \(\nu=\mu/\rho\).

The eddy viscosity is
\[
\mu_t=\frac{\rho a_1\bar k}{\max(a_1\omega_r,\ \Omega F_2)},\qquad \Gamma_{k}=\mu+\sigma_k\mu_t,\quad\Gamma_\omega=\mu+\sigma_\omega\mu_t.
\]
The blending uses these arguments, with \(\omega\to\omega_r\) everywhere:
\[
C_{D,k\omega}=\max\big(2\rho\sigma_{\omega2}\,\nabla k\cdot\nabla\tilde\omega,\ 10^{-20}\big),
\]
\[
\arg_1=\min\Big[\max\Big(\frac{\sqrt{\bar k}}{\beta^*\omega_r d},\frac{500\nu}{d^2\omega_r}\Big),\frac{4\rho\sigma_{\omega2}\bar k}{C_{D,k\omega}d^2}\Big],\qquad
\arg_2=\max\Big(\frac{2\sqrt{\bar k}}{\beta^*\omega_r d},\frac{500\nu}{d^2\omega_r}\Big).
\]
Two points about \(C_{D,k\omega}\):
- The floor \(10^{-20}\) keeps its **original units and value**. \(C_{D,k\omega}\) is the same
  physical quantity in both formulations (same units, kg m⁻³ s⁻²), so nothing is rescaled by
  \(\omega_{ref}\).
- \(\nabla\tilde\omega\) is the gradient of the unclipped field. Where the realizability clip is
  active, \(\tilde\omega_r\) is locally constant in the clipped variable, but the transported
  field is \(\tilde\omega\). **[OPEN] O2** (minor): confirm that this unclipped gradient is what
  is wanted.

The raw production uses \(\Pi=2S_{ij}S_{ij}-\tfrac23(\nabla\cdot\boldsymbol u)^2\) (SST form) or
\(\Pi=\Omega^2\) (SST-Vm):
\[
P=\mu_t\Pi-\tfrac23\rho\bar k\,\nabla\cdot\boldsymbol u\quad(\text{SST}),\qquad P=\mu_t\Omega^2\quad(\text{SST-Vm}).
\]

Sources of the \(k\) equation (residual units of \(\rho k\)/time):
\[
P_k=\min(P,\ 20\beta^*\rho\,\omega_r\bar k),\qquad D_k=\beta^*\rho\,\bar k\,\omega_r .
\]

Sources of the \(\tilde\omega\) equation (residual units of \(\rho\tilde\omega\)/time). The \(P\) is
**unlimited**, and \(\rho\bar k/\mu_t=\max(a_1\omega_r,\Omega F_2)/a_1\) is cancelled as in the current
code, so the \(\bar k\to0^+\) limit stays finite:
\[
P_{\tilde\omega}=\frac{\gamma\rho P}{\mu_t\,\omega_r}=\frac{\gamma\rho}{\omega_r}\Big[\Pi-\tfrac23\nabla\cdot\boldsymbol u\,\frac{\max(a_1\omega_r,\Omega F_2)}{a_1}\Big]\ (\text{SST}),
\qquad P_{\tilde\omega}=\frac{\gamma\rho\,\Omega^2}{\omega_r}\ (\text{SST-Vm}),
\]
\[
D_{\tilde\omega}=\beta\rho\,\omega_r,\qquad
C_{\tilde\omega}=2(1-F_1)\rho\sigma_{\omega2}\,\frac{\nabla k\cdot\nabla\tilde\omega}{\omega_r},\qquad
G_{\tilde\omega}=\Gamma_\omega|\nabla\tilde\omega|^2 .
\]
Here \(1/\omega_r=e^{-\tilde\omega_r}/\omega_{ref}\). The total source is
\(S_{\tilde\omega}=P_{\tilde\omega}-D_{\tilde\omega}+C_{\tilde\omega}+G_{\tilde\omega}\). When
\(\tilde\omega_r=\tilde\omega\), the pointwise identity
\(\omega\,(P_{\tilde\omega}-D_{\tilde\omega}+C_{\tilde\omega})=P_\omega-D_\omega+D_{\omega k}\) (current
evaluator) holds exactly. That identity is test T2.

### L4. Realizability bound \(\tilde\omega_{r0}\)

Bassi et al. (2005) state that their realizability limiter makes the model's normal turbulent
stresses non-negative and the shear stresses satisfy the Schwarz inequality. They implement it as
a lower bound on \(\tilde\omega\) used inside the closure. **I could not retrieve their exact
formula**, so the bound below is derived here from that stated requirement and must be
cross-checked against the paper [OPEN O3].

**Which tensor.** The bound applies to the model's full Reynolds stress
\[
R_{ij}=\rho\overline{u_i'u_j'}=\tfrac23\rho\bar k\,\delta_{ij}-2\mu_t S^*_{ij},\qquad S^*_{ij}=S_{ij}-\tfrac13\nabla\cdot\boldsymbol u\,\delta_{ij},
\]
which *includes* \(\tfrac23\rho\bar k\). That is the tensor whose trace is \(2\rho\bar k\) and whose
contraction with \(\partial_ju_i\) gives the SST-mode \(P\), which keeps the \(\tfrac23\rho k\) term
(D2). D2 drops \(\tfrac23\rho k\delta_{ij}\) only from the mean momentum and energy fluxes. The
tensor used there, \(-\tau^t_{ij}=-2\mu_tS^*_{ij}\), is trace-free, so it cannot be realizable at
all. The bound is therefore a statement about the model, not about the flux that D2 retains.

**Derivation (2D mean flow, 3×3 tensor).** Take \(w=0\) and \(\partial_z=0\). Then \(S^*\) has:
- in-plane eigenvalues \(\lambda_\pm=\tfrac16\nabla\cdot\boldsymbol u\pm\sqrt{\tfrac14(S_{xx}-S_{yy})^2+S_{xy}^2}\);
- out-of-plane eigenvalue \(\lambda_z=-\tfrac13\nabla\cdot\boldsymbol u\).

Non-negative normal stresses (\(R_{xx},R_{yy},R_{zz}\ge0\)) together with the Schwarz inequality
\(R_{xy}^2\le R_{xx}R_{yy}\) are exactly the condition that \(R\succeq0\), i.e.
\(\tfrac23\rho\bar k-2\mu_t\lambda_{max}\ge0\) with \(\lambda_{max}=\max(\lambda_+,\lambda_z)\). The SST
limiter only lowers \(\mu_t\), since \(\mu_t=\rho a_1\bar k/\max(a_1\omega_r,\Omega F_2)\le\rho\bar
k/\omega_r\). A sufficient condition, independent of \(F_2\) and \(\bar k\), is therefore
\[
\omega_r\ge3\lambda_{max}\quad\Longrightarrow\quad
\boxed{\tilde\omega_{r0}=\ln\!\big(3\lambda_{max}/\omega_{ref}\big)\ \ (\lambda_{max}>0),\qquad \tilde\omega_{r0}=-\infty\ \ (\lambda_{max}\le0),}
\]
\[
\tilde\omega_r=\max(\tilde\omega,\tilde\omega_{r0}).
\]
This is sufficient because \(R\succeq0\) is convex in \(\mu_t\) about the isotropic state.
- Incompressible case: \(\lambda_{max}=\sqrt{S_{ij}S_{ij}/2}\), so
  \(\omega_{r0}=\tfrac{3}{\sqrt2}\sqrt{S_{ij}S_{ij}}=\tfrac32 S_{TMR}\).
- Log layer: \(\omega=u_\tau/(\sqrt{\beta^*}\kappa y)\) and \(\omega_{r0}=\tfrac32\,\partial_yu=\tfrac32u_\tau/(\kappa y)\), so
  \(\omega/\omega_{r0}=1/(1.5\sqrt{\beta^*})=2.22\) and the bound is inactive there. It is also inactive at the wall (\(\omega\) is large) and in decaying turbulence
  (\(S=0\)). It can act at boundary-layer edges and in wakes.

**Use.** \(\tilde\omega_r\) replaces \(\tilde\omega\) in \(\mu_t\), in every source (\(P_k\) limiter,
\(D_k\), \(P_{\tilde\omega}\), \(D_{\tilde\omega}\), \(C_{\tilde\omega}\)) and in \(F_1,F_2\) (L3).
- The conserved \(\rho\tilde\omega\), its advective flux, its diffusive flux and its SIPG jumps and
  penalties use the unclipped \(\tilde\omega\). This keeps conservation and consistency.
- Every activation is counted in a new `omega_realizability_clipped` counter, alongside
  `k_clipped`.
- Wherever the clip is active, the model deviates from exact TMR SST (D1). **[OPEN] O4:** add a
  switch `realizability_limiter {ON (default), OFF}`. It would stay OFF for the
  equivalence/TMR-comparison runs, and its activation count would be reported.
- The evaluator needs \(S_{xx},S_{yy},S_{xy}\) (or \(\lambda_{max}\)) and not only
  \(\sqrt{S_{ij}S_{ij}}\), so the interface changes (L10).

### L5. Negative \(k\) (D7)

This is unchanged from "Negative-k policy". \(\bar k=\max(k,0)\) is used in \(\mu_t\), all sources,
the limiter and \(F_1,F_2\).
- It is implemented in `SSTFrozenMeanModel::evaluate` (`sst_frozen_mean_model.cpp:64-65`) and
  counted in `SSTModelActivationCounters::k_clipped`.
- The coupled path adopts it in W4, so \(\rho k\le0\) is no longer rejected (L7).
- \(\nabla k\) in \(C_{D,k\omega}\) and in \(C_{\tilde\omega}\) is the gradient of the unclipped
  \(k\), as in the current code.
- With \(\bar k=0\) exactly, \(\arg_1=0\), so \(F_1=0\) (outer coefficients). See risk R3.

### L6. Wall boundary condition (with D6)

On a no-slip wall:
- \(k\): weak SIPG Dirichlet \(k_w=0\).
- \(\tilde\omega\): weak SIPG Dirichlet
  \[
  \tilde\omega_w=\ln\frac{\omega_w}{\omega_{ref}},\qquad \omega_w=10\cdot\frac{6\nu_w}{\beta_1\Delta d_1^2},\qquad \Delta d_1=0.1\,\nu_w/u_\tau\ (\Delta d_1^+=0.1,\ \text{fixed physical length, never }h\text{-dependent}).
  \]
  This gives \(\omega_w^+=8\times10^4\). The SIPG boundary terms of `boundary_face_residual` are
  used, with \(\omega\to\tilde\omega\): \(v\Gamma_\omega\partial_n\tilde\omega+\Gamma_\omega\partial_n v\,
  (\tilde\omega-\tilde\omega_w)-\sigma_0(p+1)^2\Gamma_\omega/h_\perp\,v(\tilde\omega-\tilde\omega_w)\),
  where \(\Gamma_\omega=\mu\) at the wall since \(\mu_t=0\).
- The data contract in `SSTTurbulenceBoundaryData` stays in **physical** \(\omega\) (callbacks
  return \(\omega>0\), validated as today). The residual converts with \(\ln(\omega/\omega_{ref})\).
- Neumann and Robin \(\omega\) data are reinterpreted as \(\tilde\omega\)-flux data,
  \(\Gamma_\omega\partial_n\tilde\omega=g\). The zero-gradient datum \(g=0\) is identical in both
  formulations. A non-zero \(\omega\)-flux datum \(g_\omega\) becomes \(g_\omega/\omega\).
- The advective ghost of the wall is irrelevant, since \(u_n=0\).

**Near-wall profile.**
- With \(k\to0\) and \(F_1=1\), the exact solution is \(\omega=6\nu/(\beta_1(y+y_0)^2)\). Its value
  at \(y=0\) fixes \(y_0=\sqrt{6\nu/(\beta_1\omega_w)}=\Delta d_1/\sqrt{10}\approx0.316\,\Delta d_1\)
  (\(y_0^+=0.0316\)).
- In log variables \(\tilde\omega=\ln\frac{6\nu}{\beta_1\omega_{ref}}-2\ln(y+y_0)\) and
  \(\partial_y\tilde\omega=-2/(y+y_0)\). So \(\tilde\omega\) is not singular, but it is steep.
- Across a first element of height \(h^+=3\), \(\tilde\omega\) drops by \(2\ln((h+y_0)/y_0)\approx9.1\).
  In \(\omega\) the drop is a factor of about \(9\times10^3\). A \(p=2\) polynomial still
  under-resolves this \(\log\) profile until \(h\lesssim y_0\).
- With weak imposition, the discrete wall trace of \(\tilde\omega\) is allowed to sit below
  \(\tilde\omega_w\). This is the intended behaviour: D6 makes the result insensitive to
  \(\omega_w\) (the channel reference shows a 0.24 % change in \(c_f\) per decade of \(\omega_w\)).
  The wall-trace deficit \(\tilde\omega_w-\tilde\omega_h(0)\) is reported as a diagnostic.
- Check: substituting the profile into the \(\tilde\omega\) equation with \(\mu_t=0\) and
  \(\boldsymbol u=0\) gives \(\mu(2+4)/(y+y_0)^2=\beta_1\rho\omega\). ✓

**Wall quadrature points.** The geometric \(d=0\) there is raised to
\(d_{min}=10^{-8}\) (`kDefaultWallDistanceFloor`, counted).
- \(500\nu/(d^2\omega_r)\) is huge but finite, so \(F_2=1\).
- If \(\bar k>0\) (and not below about \(C_{D,k\omega}d_{min}^2\)), then \(F_1=1\). If \(\bar k=0\), then \(\arg_1=0\) and \(F_1=0\).
- Face points need only \(\Gamma_{k,\omega}\). With \(\bar k\approx0\), \(\mu_t\approx0\) and
  \(\Gamma=\mu\), so the value of \(F_1\) there is immaterial. Sources are evaluated at volume
  points, where \(d>0\).

### L7. Admissibility after the switch

**`SSTStateLayout::is_admissible` / `validate`** must require only:
- a finite state;
- \(\rho>\) floor;
- \(p>\) floor (mean-flow \(p\), independent of \(\rho k\) by D2);
- \(\tilde\omega=\rho\tilde\omega/\rho\) finite, and \(\tilde\omega\le\tilde\omega_{max}=\ln(\text{DBL\_MAX}/\omega_{ref})-10\approx699\),
  so that \(e^{\tilde\omega}\) and \(\beta\rho\omega_r\) cannot overflow.

It must no longer require:
- \(\rho k>0\), since D7 handles the sign of \(k\), which only has to be finite;
- \(\rho\omega>0\), which is automatic.

**`SSTAdmissibility`** (volume points and face traces, unchanged coverage):
- drop the \(k\) and \(\omega\) floors and their fraction-to-boundary tests;
- keep the fraction-to-boundary on \(\rho\) and \(p\);
- replace `SPECIFIC_DISSIPATION_RATE` by `LOG_OMEGA` (non-finite or above \(\tilde\omega_{max}\));
- keep `TURBULENT_KINETIC_ENERGY` only for a non-finite \(k\);
- keep the report minima: \(\min k\) (now possibly negative, informational) and
  \(\min\tilde\omega\) / \(\min\omega\).

**[OPEN] O5:** add a trust region \(|\Delta\tilde\omega|\le\ln 10\) per step to
`max_admissible_step` for the W5 Newton path. Explicit SSPRK3 does not need it.

### L8. Point-implicit Jacobian (`source_jacobian_diag`)

These are the entries of the diagonal, conservative, frozen-coefficient estimate. The mean state,
\(F_1\), \(\nabla k\) and \(\nabla\tilde\omega\) are frozen, and \(\partial/\partial(\rho\phi)=\rho^{-1}\partial/\partial\phi\)
at frozen \(\rho\).

For the \(\rho\tilde\omega\) equation:
\[
\frac{\partial(-D_{\tilde\omega})}{\partial(\rho\tilde\omega)}=-\beta\,\omega_r\,\mathbb 1[\tilde\omega\ge\tilde\omega_{r0}],
\]
which is 0 where the clip is active. This is half the \(\rho\omega\) value \(-2\beta\omega\).

For the \(\rho k\) equation:
\[
\frac{\partial(-D_k)}{\partial(\rho k)}=-\beta^*\omega_r\,\mathbb 1[k>0].
\]
- The current code uses \(-\beta^*\omega\) unconditionally. Keeping \(-\beta^*\omega_r\) for
  \(k\le0\) as well is allowed, since it only damps the explicit update. **[OPEN] O6:** choose
  between the exact derivative and the unconditional damping. The recommendation is to keep the
  unconditional form, for robustness.

The other terms are left out:
- \(\partial P_{\tilde\omega}/\partial(\rho\tilde\omega)=-P_{\tilde\omega}/\rho\) (SST-Vm; the SST
  form is similar) is \(\le0\) where \(P_{\tilde\omega}>0\). It is a legitimate stabilising entry,
  but it is omitted to keep "destruction only" and first-order point-implicit behaviour.
  **[OPEN] O7:** include it.
- \(C_{\tilde\omega}\) is sign-indefinite, and \(G_{\tilde\omega}\) is gradient-dependent. Both are
  excluded.
- The \(\rho\omega\)-path `local_stability_rate` source term \(\max(\beta^*\omega,2\beta\omega)\)
  becomes \(\max(\beta^*\omega_r,\beta\omega_r)\).

**[W4]** Per O6/O7 the log path uses the exact derivatives, including \(\mathbb 1[k>0]\) in the
\(\rho k\) row (a zero entry for \(k\le0\)); the ρω path keeps its unconditional \(-\beta^*\omega\).

**Finite-difference test** (on the log path it is `PointImplicitDiagonalMatchesFiniteDifferenceOfTheLogOmegaSources`; the ρω test is kept):
1. Take a constant state with \(\rho=1\), \(k=0.04\), \(\omega=2\) and \(d=0.1\), so that \(F_1=1\) to
   \(10^{-14}\), as asserted today.
2. Perturb \(\rho\tilde\omega\) by \(\pm h\), \(h=10^{-6}\), in the closure, and take the central
   difference of \(-D_{\tilde\omega}\). The result must match `diag[5]`\(=-\beta_1\omega\) to
   \(10^{-8}\). Do the same for \(\rho k\) against \(-\beta^*\omega\).
3. Repeat with a shear state where \(\omega<3\lambda_{max}\) (clip active). There `diag[5]` must be
   0, and the FD derivative of the clipped \(D_{\tilde\omega}\) must also be 0.
4. Add a second FD test on the complete volume source \(S_{\tilde\omega}\) of a uniform state (so
   \(P=C=G=0\)). It must equal \(-\beta\omega\) including the \(F_1(\omega)\) dependence, choosing
   \(d\) so that \(F_1\) is saturated at 1 or 0.

### L9. Consistency checks the implementation must pass

| # | test | pass criterion |
|---|---|---|
| T1 | Decaying homogeneous turbulence, ω̃ path (`sst_decaying_turbulence` case, F1 = 1 and F1 = 0). Exact: \(\tilde\omega(t)=\ln(\omega_0/\omega_{ref})-\ln(1+\beta\omega_0t)\), \(k(t)=k_0(1+\beta\omega_0t)^{-\beta^*/\beta}\). The ODE is \(\rho\,d\tilde\omega/dt=-\beta\rho e^{\tilde\omega}\omega_{ref}\). | SSPRK3 error ≈1e-6 with observed order 3.0 (as for ρω); point-implicit order 1 |
| T2 | Evaluator identity at random admissible points (realizability OFF). | \(\omega(P_{\tilde\omega}-D_{\tilde\omega}+C_{\tilde\omega})=P_\omega-D_\omega+D_{\omega k}\), and \(\mu_t,F_1,F_2,C_{D,k\omega},P_k,D_k\) identical to the ρω evaluator, rel. 1e-13 |
| T3 | Equivalence with the ρω path (kept behind the flag). Smooth frozen or coupled case both can run (e.g. MMS mean flow with smooth positive k, ω; no wall), same mesh, p, dt, for a fixed number of steps. | \(\|\omega_{log}-\omega_{\rho\omega}\|\) decreases at \(\ge p+1\) under h-refinement (the continuous problems are identical), and each path converges to the MMS solution at its rate |
| T4 | Near-wall 1D exact solution. \(\boldsymbol u=0\), \(k\equiv0\) (so \(\mu_t=0\) and **\(F_1=0\), \(\beta=\beta_2\)**, see L5), Dirichlet \(\tilde\omega_w\) at \(y=0\), exact Dirichlet at \(y=Y\). Exact: \(\omega=6\nu/(\beta_2(y+y_0)^2)\) with \(y_0=\sqrt{6\nu/(\beta_2\omega_w)}\). The \(F_1=1\), \(\beta_1\) version (which is what D6's \(\Delta d_1/\sqrt{10}\) refers to) needs \(k=0^+\), or a test hook that forces \(F_1\). **[OPEN] O8.** | steady residual \(\to0\); \(L^2(\tilde\omega)\) rate on a coarse graded mesh, reported for \(h_1>y_0\) and \(h_1<y_0\); \(p+1\) expected only in the latter |
| T5 | SST blending on log-ω: a 1D profile through a boundary-layer edge / shear layer, with \(k\), \(\omega\), \(d\) given analytically. | \(F_1\) goes monotonically 1 → 0; values equal the ρω evaluator (T2) pointwise; \(C_{D,k\omega}\) floor activation matches. **[W4]** Implemented on a shear layer where \(k\) and \(\omega\) both fall (so the \(C_{D,k\omega}\) branch of arg₁ is active in the layer); there \(F_1\) is monotone to 1e-6: below \(F_1\approx10^{-5}\) the \(C_{D,k\omega}\) branch wiggles by 5e-7, which is model behaviour, identical in both evaluators. |
| T6 | Zero-μt limit: \(k\equiv0\). | \(\mu_t=0\) exactly; mean residual bit-identical to the laminar four-state residual; the ρω̃ equation reduces to the scalar \(\tilde\omega\) problem with \(\Gamma=\mu\) |
| T7 | Constant state conservation / free-stream preservation: uniform \(\rho,\boldsymbol u,k,\tilde\omega\) on a periodic and on a far-field mesh. | residual 0 to round-off (as `ConservesInteriorTurbulenceFluxForAConstantState`) |
| T8 | Realizability: a shear state with \(\omega<3\lambda_{max}\). | counter increments; \(R_{ij}\) eigenvalues \(\ge0\) with \(\omega_r\); conserved state unchanged |
| T9 | Existing suites: frozen-mean MMS, wall-distance floor, outflow, boundary contract, energy convention (with the index 5 semantics updated). | green |

### L10. Migration plan

**Flag:** `enum class SSTOmegaVariable { RHO_OMEGA, RHO_LOG_OMEGA }`.
- It is a constructor argument of `SSTCoupledResidualOperator`, stored with \(\omega_{ref}\), and it
  is reported in the outputs.
- The default stays `RHO_OMEGA` until T2 and T3 pass. After that the default switches, and the
  ρω path is deleted in a separate commit once the user approves.
- The index `SSTStateLayout::DENSITY_OMEGA = 5` is kept, with a new alias
  `DENSITY_LOG_OMEGA = 5`. The column's meaning is set by the flag.

Files and functions to change:
- `include/dgfem/turbulence/sst_state_layout.hpp`, `src/turbulence/sst_state_layout.cpp`:
  - add the `DENSITY_LOG_OMEGA` alias;
  - add `log_specific_dissipation_rate()`;
  - add `specific_dissipation_rate(state, variable, omega_ref)`;
  - make `is_admissible`/`validate` follow L7 for each variable choice;
  - make `from_mean_state` store \(\rho\ln(\omega/\omega_{ref})\) when requested.
- `include/dgfem/turbulence/sst_frozen_mean_model.hpp`, `src/turbulence/sst_frozen_mean_model.cpp`:
  - add `SSTLogOmegaState` (\(\tilde\omega\), \(\nabla\tilde\omega\), \(\omega_{ref}\), strain components
    \(S_{xx},S_{yy},S_{xy}\));
  - add `evaluate_log_omega()`, which returns L3's sources (including \(G_{\tilde\omega}\) and
    \(\tilde\omega_r\));
  - add the realizability counter and switch;
  - share `blend`/\(F_{1,2}\)/\(\mu_t\) code with `evaluate` so that T2 compares one implementation;
  - fix the header comment \(\gamma_2\approx0.440349\) (the computed value is 0.4403547).
- `src/turbulence/sst_coupled_residual.cpp` (+ `.hpp`):
  - `PointData` gets `log_omega`/`grad_log_omega`;
  - `evaluate_point`;
  - `volume_residual`, which adds \(G_{\tilde\omega}\), uses the flux \(\Gamma_\omega\nabla\tilde\omega\)
    and advects \(\rho\tilde\omega\);
  - `interior_face_residual` (LF flux on \(\rho\tilde\omega\), jumps and averages on \(\tilde\omega\));
  - `boundary_face_residual` (ghost \(\rho_R\ln(\omega_R/\omega_{ref})\), Dirichlet
    \(\tilde\omega_w\), Neumann reinterpretation);
  - `source_jacobian_diag` (L8);
  - `local_stability_rate` (source term);
  - a D6 helper `sst_wall_omega(nu, delta_d1)`, placed in `sst_boundary.hpp` or `sst_freestream.hpp`.
- `include/dgfem/turbulence/sst_boundary.hpp`: documentation of the \(\tilde\omega\) interpretation
  of flux data. The callbacks are unchanged.
- `include/dgfem/turbulence/sst_admissibility.hpp`, `src/turbulence/sst_admissibility.cpp`:
  options, the failure enum and `evaluate_point`/`trial_is_feasible` per L7.
- `include/dgfem/turbulence/sst_step_control_stats.hpp`, `src/turbulence/sst_coupled_solver.cpp`:
  report the realizability counts. The admissibility options pass the flag.
- `src/diagnostics/sst_decaying_turbulence.cpp` (+ `.hpp`): `initial_state` and `sample` (decode
  \(\omega=\omega_{ref}e^{\tilde\omega}\)).
- Examples: `examples/turbulence/sst_decaying_turbulence.cpp` (VTK writes \(\omega\) and \(\tilde\omega\)),
  `examples/verification/sst_stability_study.cpp` (the perturbation scale `density*omega0` at l.152),
  and `examples/verification/sst_verification.cpp`.
- Tests: `tests/turbulence/sst_state_layout_test.cpp`, `sst_admissibility_test.cpp`,
  `sst_boundary_test.cpp`, `sst_coupled_residual_test.cpp` (FD Jacobian, wall floor, source-units
  test), `sst_coupled_solver_test.cpp`, `sst_decaying_turbulence_test.cpp` and
  `sst_energy_convention_test.cpp`, plus new tests T2, T4, T5 and T8.
- Unchanged: `sst_frozen_mean_transport.*`, `sst_frozen_mean_solver.*`, `diagnostics/wall_distance.hpp`,
  `tools/sst_channel_1d.py`, and the time integrators (generic in `n_vars`).

### L11. Risks and open questions

- **R1 [OPEN] Free-stream preservation.** The \(\rho k\)/\(\rho\tilde\omega\) advective flux is a
  scalar Lax–Friedrichs flux with dissipation \(\max|u_n|\) (`sst_coupled_residual.cpp:400-407`).
  The continuity flux comes from the laminar form, with a different dissipation. So
  \(\tilde\omega=\)const with varying \(\rho\) is not preserved exactly, and the error scales with
  \(|\tilde\omega|\) (see L1). The fix is to build the scalar flux as
  \(\hat F_\rho\cdot\{\tilde\omega\}_{upwind}\) from the discrete mass flux. Decide whether to do
  this in W4, or accept it and keep \(\omega_{ref}\) at flow scale.
- **R2.** The broken-gradient \(G_{\tilde\omega}\) under-resolves the first wall element (O1).
- **R3 [OPEN].** With \(\bar k=0\) (D7 clip), \(F_1=0\), so outer coefficients (\(\beta_2\),
  \(\sigma_{\omega2}\), \(\gamma_2\)) are used at near-wall volume points where \(k\) undershoots,
  where TMR's near-wall limit is \(F_1=1\). The option is to define \(F_1=1\) when
  \(500\nu/(d^2\omega_r)\) dominates and \(\bar k=0\). That would be a model deviation, so the user
  decides. The recommendation is to leave it literal and count it.
- **R4.** The realizability bound is my derivation from Bassi's stated criterion (O3). The
  \(\tfrac23\rho k\) convention of D2 means it constrains the model tensor, not the momentum flux.
- O1–O8 are listed inline above.

### L12. Resolved decisions (user, 2026-09-26)
These answers to the L11 questions are binding for the W4 implementation.

- **O1 (gradient in Γ_ω|∇ω̃|²):** use the broken element gradient at volume points. If the
  log-ω manufactured-solution test loses an order, switch to the lifted BR2 gradient.
- **O3 (realizability bound):** use the bound derived in L4, ω̃_r0 = ln(3λ_max(S\*)/ω_ref),
  marked as *derived from Bassi's stated criterion, not checked against the paper's formula*.
  Count every activation.
- **O4 (realizability switch):** add a switch, **default ON**, with an activation counter. The
  verification cases (decaying turbulence, channel) must report zero activations, which keeps
  them equivalent to TMR SST. Report the count for the flat plate.
- **O5 (|Δω̃| trust region):** yes, implemented in W5 (the Newton path), not in W4.
- **O6/O7 (point-implicit Jacobian):** destruction terms only, as in the ρω path, but with exact
  derivatives with respect to the ω̃ variables. Verify them with the finite-difference Jacobian test.
- **O8 (near-wall exact test):** run both cases: the natural F1 = 0 (β₂) and a test hook that
  forces F1 = 1 (β₁).
- **R1 (scalar/continuity flux consistency): fix in W4.** The ρk and ρω̃ advective fluxes are
  built as the continuity mass flux times the upwinded specific scalar (k, ω̃), so a uniform
  ω̃ (or k) is preserved exactly when ρ varies. Add a regression test with varying ρ and constant ω̃.
- **R3 (F1 = 0 where k is clipped to 0):** accepted. TMR also gives F1 = tanh(0) = 0 wherever k = 0.

## Log-k formulation (W21)

**Status: implemented (time-boxed), branch `w21/log-k`.** `SSTKVariable {RHO_K (default), RHO_LOG_K}`
(`SSTCoupledResidualOperator::set_k_variable`, driver key `sst.k_variable: rho_k|rho_log_k`, `sst.k_ref`).
Column 4 becomes \(\rho\tilde k\), \(\tilde k=\ln(k/k_{ref})\), \(k=k_{ref}e^{\tilde k}>0\), so the D7 clip
never acts (`k_clipped` stays 0). Derivation as L2 with \(\omega\to k\):
\[
\partial_t(\rho\tilde k)+\nabla\cdot(\rho\boldsymbol u\tilde k)=\nabla\cdot(\Gamma_k\nabla\tilde k)+\Gamma_k|\nabla\tilde k|^2+\frac{P_k-D_k}{k},
\qquad \frac{D_k}{k}=\beta^*\rho\,\omega_r .
\]
- Advection: continuity mass flux times upwinded \(\tilde k\) (R1). SIPG diffusion on the primitive \(\tilde k\), penalty scale \(\Gamma_k\).
- \(\nabla k=k\nabla\tilde k\) in \(C_{D,k\omega}\), \(C_{\tilde\omega}\), \(F_1\). \(G_{\tilde k}=\Gamma_k|\nabla\tilde k|^2\) uses the
  **BR2-lifted** gradient (as \(G_{\tilde\omega}\); boundary datum = the weak Dirichlet \(\tilde k\) datum, no lifting on flux walls).
  Weak chain-rule mismatch vs the \(\rho k\) path converges at about 4th order (2nd with the broken gradient).
- Point-implicit diagonal of column 4: exactly 0 (\(D_k/k=\beta^*\rho\omega_r\) and \(P_k/k\) do not depend on \(\tilde k\) at frozen closure); no k term in the stability-rate source part.
- `solver.restart_in_k_variable: rho_k` converts a \(\rho k\) restart (L2 projection of \(\rho\ln(\max(k,k_w)/k_{ref})\)).
- Coarse channel p=1, \(y_1^+=3\): every wall option diverges from both the 1D reference and the converged \(\rho k\) state (W21 round 4); open.
- Boundary k data stay physical: Dirichlet \(\to\ln(k/k_{ref})\) (must be > 0), Neumann/Robin = \(\tilde k\)-flux data, inflow ghost \(\ln(k_{in}/k_{ref})\).

**Wall options** (`sst.log_k_wall`, NO_SLIP_WALL faces whose k data are Dirichlet), SIPG terms identical to the \(\tilde\omega\) wall (L6) with \(\omega\to k\):
\(v\Gamma_k\partial_n\tilde k+\Gamma_k\partial_nv(\tilde k-\tilde k_w)-\sigma_0(p+1)^2\Gamma_k/h_\perp\,v(\tilde k-\tilde k_w)\).
1. `small_value`: \(\tilde k_w=\ln(k_w/k_{ref})\), \(k_w=k_w^+u_\tau^2\), default \(k_w^+=0.083\,(y_0^+)^2=8.3\times10^{-5}\)
   (DNS near-wall asymptote \(k^+\approx0.083y^{+2}\) at the \(\omega\) offset \(y_0^+=\Delta d_1^+/\sqrt{10}\)); key `sst.log_k_wall_k_plus`.
2. `asymptotic`: same weak Dirichlet with a state-dependent datum \(\tilde k_w=\ln(A\,\Delta d_1^2/k_{ref})\), \(A=\bar k_K/(h_\perp/2)^2\)
   (\(\bar k_K\) element mean of \(k\); near-wall \(k\approx Ay^2\)), \(\Delta d_1\) the D6 offset.
3. `flux`: natural condition, no diffusive \(\tilde k\) wall term (zero flux); destruction alone drives \(k\) down.

Tests: `SSTLogKTest.*` in `sst_log_omega_test.cpp` (chain-rule image of the \(\rho k\) residual at uniform \(k\); finite wall residual per option).
Only `sst_channel` reads the keys (flat plate: TODO).

## References

- F. R. Menter, “Two-Equation Eddy-Viscosity Turbulence Models for Engineering
  Applications,” AIAA Journal 32 (1994), DOI
  [10.2514/3.12149](https://doi.org/10.2514/3.12149).
- NASA Turbulence Modeling Resource, “SST Two-Equation Model,”
  [NASA technical report](https://ntrs.nasa.gov/api/citations/19970017828/downloads/19970017828.pdf).
- NASA, *Solving Two-Equation Turbulence Models With a Perspective on Solving
  Transport Equations*, [NASA/TM-2021-0016636](https://ntrs.nasa.gov/api/citations/20210016636/downloads/NASA-TM-20210016636-final%20updated.pdf).
- F. Bassi, A. Crivellini, S. Rebay, M. Savini, “Discontinuous Galerkin solution of the
  Reynolds-averaged Navier–Stokes and k–ω turbulence model equations,” Computers & Fluids 34
  (2005) 507–540, [ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/S0045793004000374)
  (ln ω unknown, realizability constraints, k̄ = max(k,0); exact bound formula not verified here,
  see O3).
- F. Bassi et al., “A high-order Discontinuous Galerkin solver for the incompressible RANS and k–ω
  turbulence model equations,” Computers & Fluids (2014) (same ln ω approach, incompressible;
  bibliographic details not verified here).
