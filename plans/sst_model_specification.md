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

Implementation status: the frozen-mean evaluator, transport and solver follow D7. The
six-state coupled path (`SSTStateLayout::validate`, `SSTAdmissibility`) still rejects
\(\rho k\le0\); W4 extends D7 there.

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
\(T=p/\rho\) with \(R=1\)) with an interior penalty
\(\sigma_0(p+1)^2 s_v/h\,[U_v]\) on the conserved jump of each equation \(v\). The
scale \(s_v\) is the diffusivity of the equation's turbulent flux with respect to the
conserved variable it penalises, evaluated at frozen \(\rho\) (and \(\rho\boldsymbol u\)
for energy):

| variable | turbulent flux | \(s_v\) |
|---|---|---|
| \(\rho\) | none | 0 |
| \(\rho\boldsymbol u\) | \(\tau_t\cdot n\), \(\boldsymbol u=(\rho\boldsymbol u)/\rho\); normal eigenvalue \(\tfrac43\mu_t\) | \(\tfrac43\mu_t/\rho\) |
| \(\rho E\) | \(\kappa_t\nabla T\), \(\partial T/\partial(\rho E)=(\gamma-1)/\rho\) | \(\kappa_t(\gamma-1)/\rho=\gamma\mu_t/(Pr_t\rho)\) |
| \(\rho k,\ \rho\omega\) | \(\Gamma_{k,\omega}\nabla(k,\omega)\) | \(\Gamma_{k,\omega}\) on the jump of \(k,\omega\) (i.e. \(\Gamma/\rho\) on \([\rho k],[\rho\omega]\)) |

The first implementation used the single scale \(\max(\mu_t,\kappa_t)=\kappa_t\) on the
momentum and energy jumps, i.e. \(1/(\gamma-1)=2.5\times\) the energy scale and
\(\approx2.9\times\) the momentum scale. Measured with
`examples/verification/sst_stability_study` (decaying-turbulence state, SSPRK3), that
over-penalisation alone set the explicit limit in the eddy-viscosity-dominated regime:
\(dt_{crit}\approx0.2\) of the viscous estimate, and \(\approx1\) with the turbulent
penalty removed. The laminar four-state penalty is unchanged.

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

## References

- F. R. Menter, “Two-Equation Eddy-Viscosity Turbulence Models for Engineering
  Applications,” AIAA Journal 32 (1994), DOI
  [10.2514/3.12149](https://doi.org/10.2514/3.12149).
- NASA Turbulence Modeling Resource, “SST Two-Equation Model,”
  [NASA technical report](https://ntrs.nasa.gov/api/citations/19970017828/downloads/19970017828.pdf).
- NASA, *Solving Two-Equation Turbulence Models With a Perspective on Solving
  Transport Equations*, [NASA/TM-2021-0016636](https://ntrs.nasa.gov/api/citations/20210016636/downloads/NASA-TM-20210016636-final%20updated.pdf).

