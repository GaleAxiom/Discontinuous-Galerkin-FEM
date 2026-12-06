#!/usr/bin/env python3
"""Exact 1D reference solver: fully developed turbulent channel flow, TMR k-omega SST.

Model: TMR "SST" (Menter 1994), matching dgfem/src/turbulence/sst_frozen_mean_model.cpp
(checked pointwise against the C++ closure to rounding by test_closure_matches_cpp_pointwise,
see tools/README.md):
  * constants sigma_k1=0.85, sigma_w1=0.5, beta1=0.075, sigma_k2=1.0, sigma_w2=0.856,
    beta2=0.0828, beta*=0.09, kappa=0.41, a1=0.31; gamma_{1,2} COMPUTED as
    beta_i/beta* - sigma_wi kappa^2/sqrt(beta*);
  * mu_t = rho a1 k / max(a1 omega, Omega F2), Omega = |du/dy|;
  * P_k = min(P, 20 beta* rho omega k) in the k equation only; the omega production
    gamma rho P/mu_t uses the UNLIMITED P, written with k cancelled (= gamma rho Omega^2),
    exactly as the C++ closure does;
  * cross-diffusion 2 (1-F1) rho sigma_w2 (dk/dy)(dw/dy)/omega, CD_kw floor 1e-20;
  * D7 (Bassi): k_bar = max(k, 0) in mu_t, all sources, F1/F2 and the limiter.
In 1D fully developed flow div(u) = 0 and 2 S_ij S_ij = Omega^2 = (du/dy)^2, so the SST
production tau_ij du_i/dx_j and the SST-Vm production mu_t Omega^2 coincide:
P = mu_t (du/dy)^2. The results therefore hold for both variants.

Problem (half channel 0 <= y <= delta, symmetry at y = delta, wall distance d = y):
    0 = d/dy[(mu+mu_t) du/dy] + f
    0 = d/dy[(mu+sigma_k mu_t) dk/dy] + P_k - beta* rho omega k_bar
    0 = d/dy[(mu+sigma_w mu_t) dw/dy] + gamma rho Omega^2 - beta rho omega^2 + CD
with u = 0, k = 0, omega = omega_wall at y = 0. Nondimensionalisation: delta = 1, u_tau = 1,
rho_wall = 1, nu_wall = 1/Re_tau, and f = rho_w u_tau^2/delta = 1, so tau_w = f delta = 1.

Wall omega (decision D6, revised 2026-09-26): omega_wall = 10 * 6 nu_w/(beta1 Delta_d1^2) (the
TMR/Menter formula) with a FIXED, mesh-independent length Delta_d1. DEFAULT: Delta_d1+ = 0.1,
i.e. Delta_d1 = 0.1 nu_w/u_tau, so omega_wall = 60 nu_w/(beta1 Delta_d1^2)
= 6000 u_tau^2/(beta1 nu_w) = 8e4 u_tau^2/nu_w (omega_wall+ = 8e4). Delta_d1 is a physical
length, not a grid spacing: the DG code and this reference must use the same Delta_d1,
independent of h and p. At Delta_d1+ = 0.1 cf moves by
~0.24 % when omega_wall is multiplied by 10 and lies ~0.36 % above the omega_wall -> infinity
limit (Re_tau 180 and 550; Delta_d1+ = 1 gives ~2.4 % / ~3.7 %).
When u_tau is not known a priori (the DG channel prescribes the body force, a flat plate does
not know u_tau at all), give Delta_d1 directly as a length (--delta-d1, in units of delta), or
pick a y+ target with an ESTIMATED friction velocity, Delta_d1 = 0.1 nu_w/u_tau,est (e.g.
u_tau,est = sqrt(tau_w/rho_w) from the imposed force, or from a cf correlation). The target is
not critical: an error of a factor 2 in u_tau,est changes omega_wall by a factor 4, which
moves cf by less than ~0.15 % at Delta_d1+ ~ 0.1 (the sensitivity per decade of omega_wall is
~0.24 %). In this solver u_tau = 1 by construction, so Delta_d1 = Delta_d1+/Re_tau.
--omega-wall-menter instead uses the reference grid's own first spacing (Menter's rule), which
approximates the singular omega_wall -> infinity limit ("fine limit").

Compressible option (low Mach, as the DG channel will run): ideal gas, R = 1, gamma = 1.4,
constant mu (the C++ code has no Sutherland law), Pr = 0.72, Pr_t = 0.9 (C++ defaults),
isothermal walls, per-volume body force f with work f u in the energy equation (as in
dgfem/include/dgfem/weak_forms/body_force_source.hpp), uniform pressure, rho = p/T. With
rho E excluding rho k (D2) the energy equation reduces, using the momentum equation, to
    0 = d/dy[(kappa + kappa_t) dT/dy] + (mu + mu_t)(du/dy)^2,
kappa = gamma mu/((gamma-1) Pr), kappa_t = gamma mu_t/((gamma-1) Pr_t). T_w is iterated so
that the bulk Mach number U_b/sqrt(gamma T_w) equals --mach.

Discretisation: vertex-centred conservative finite volumes on a tanh-stretched grid
(second order), nodal closure with three-point gradients, face diffusivities by arithmetic
mean. Unknowns (u, k, ln omega[, T/T_w]); the discrete equations are those of the omega form,
so the solution does not depend on the choice of omega variable. Newton with an exact
complex-step Jacobian (coloured, block-tridiagonal) and pseudo-transient continuation.
The discrete face fluxes satisfy the total-shear identity (mu+mu_t) du/dy = tau_w (1 - y/delta)
exactly (to solver tolerance).

Couette mode (W15, entry point tools/sst_couette_1d.py; solve_channel(case="couette")): turbulent plane Couette flow, walls at y = 0 (at rest) and y = 2 delta
(moving at U_w), no body force, no pressure gradient. The solution is antisymmetric about the
centreline (u - U_w/2 odd; k, omega, rho, T even), so the same half domain 0 <= y <= delta is
solved with u(delta) = U_w/2 FREE and the prescribed centreline shear flux (mu+mu_t) du/dy = tau_w
(antisymmetric ghost for the nodal du/dy at the centre node, du/dy != 0 there); k, omega and T
keep their symmetry conditions. Units as for the channel (u_tau = 1, tau_w = 1, mu = 1/Re_tau):
U_w = 2 u(delta) is an OUTPUT, and --mach is the wall Mach number U_w/sqrt(gamma T_w). The
discrete face fluxes satisfy the Couette identity (mu+mu_t) du/dy = tau_w (constant) exactly.
The energy equation is unchanged (div q = -d/dy(u tau) = -(mu+mu_t)(du/dy)^2 since tau is
constant). The CSV keeps the channel columns (half domain); the full-gap fields follow from
u(2 delta - y) = U_w - u(y), k, omega, rho, T mirrored.
"""

from __future__ import annotations

import argparse
import dataclasses
import math
import sys
from typing import Optional

import numpy as np

# --------------------------------------------------------------------------------------
# TMR SST constants (identical to SSTFrozenMeanModel)
# --------------------------------------------------------------------------------------
BETA_STAR = 0.09
SQRT_BETA_STAR = 0.3
A1 = 0.31
KAPPA = 0.41
SIGMA_K1, SIGMA_K2 = 0.85, 1.0
SIGMA_W1, SIGMA_W2 = 0.5, 0.856
BETA1, BETA2 = 0.075, 0.0828
GAMMA1 = BETA1 / BETA_STAR - SIGMA_W1 * KAPPA**2 / SQRT_BETA_STAR
GAMMA2 = BETA2 / BETA_STAR - SIGMA_W2 * KAPPA**2 / SQRT_BETA_STAR
PRODUCTION_LIMITER = 20.0
CD_FLOOR = 1.0e-20

# decision D6 (revised): fixed, mesh-independent Delta_d1 = 0.1 nu_w/u_tau for omega_wall
DEFAULT_DELTA_D1_PLUS = 0.1

GAS_GAMMA = 1.4
PRANDTL = 0.72
PRANDTL_T = 0.9

VARIANT_NAME = "SST (TMR, Menter 1994); SST-Vm identical in 1D"

# complex-step size
_H = 1.0e-30
# tanh(x) == 1.0 in double precision for x > ~19.06; capping the argument keeps complex tanh
# finite without changing any real value.
_TANH_CAP = 50.0


# --------------------------------------------------------------------------------------
# complex-step-safe helpers (comparisons use the real part only)
# --------------------------------------------------------------------------------------
def cmax(a, b):
    return np.where(np.real(a) >= np.real(b), a, b)


def cmin(a, b):
    return np.where(np.real(a) <= np.real(b), a, b)


def cabs(a):
    return np.where(np.real(a) < 0.0, -a, a)


# --------------------------------------------------------------------------------------
# closure
# --------------------------------------------------------------------------------------
def sst_closure(rho, k, omega, mu, d, dudy, dkdy, dwdy):
    """Pointwise TMR SST closure (1D shear flow). Mirrors SSTFrozenMeanModel::evaluate.

    dwdy is d(omega)/dy (not of ln omega). Returns a dict of arrays.
    """
    kb = cmax(k, 0.0 * k)  # D7
    nu = mu / rho
    omega2_shear = dudy * dudy  # Omega^2 = 2 S_ij S_ij in 1D shear
    vort = cabs(dudy)
    grad_dot = dkdy * dwdy
    cd = cmax(2.0 * rho * SIGMA_W2 * grad_dot / omega, CD_FLOOR + 0.0 * grad_dot)
    sk = np.sqrt(kb)
    visc = 500.0 * nu / (d * d * omega)
    arg1 = cmin(cmax(sk / (BETA_STAR * omega * d), visc), 4.0 * rho * SIGMA_W2 * kb / (cd * d * d))
    arg2 = cmax(2.0 * sk / (BETA_STAR * omega * d), visc)
    a14 = arg1**4
    a22 = arg2**2
    F1 = np.tanh(cmin(a14, _TANH_CAP + 0.0 * a14))
    F2 = np.tanh(cmin(a22, _TANH_CAP + 0.0 * a22))
    sigma_k = F1 * SIGMA_K1 + (1.0 - F1) * SIGMA_K2
    sigma_w = F1 * SIGMA_W1 + (1.0 - F1) * SIGMA_W2
    beta = F1 * BETA1 + (1.0 - F1) * BETA2
    gamma = F1 * GAMMA1 + (1.0 - F1) * GAMMA2
    den = cmax(A1 * omega, vort * F2)
    mut = rho * A1 * kb / den
    p_raw = mut * omega2_shear
    p_cap = PRODUCTION_LIMITER * BETA_STAR * rho * omega * kb
    pk = cmin(p_raw, p_cap)
    return dict(
        k_bar=kb, F1=F1, F2=F2, sigma_k=sigma_k, sigma_w=sigma_w, beta=beta, gamma=gamma,
        mut=mut, P_raw=p_raw, P_k=pk, D_k=BETA_STAR * rho * omega * kb,
        P_w=gamma * rho * omega2_shear, D_w=beta * rho * omega * omega,
        CD_w=2.0 * (1.0 - F1) * rho * SIGMA_W2 * grad_dot / omega,
        CD_kw=cd, limiter_active=np.real(vort * F2) > np.real(A1 * omega),
        production_limited=np.real(p_raw) > np.real(p_cap),
        cd_floored=np.real(2.0 * rho * SIGMA_W2 * grad_dot / omega) < CD_FLOOR,
        k_clipped=np.real(k) < 0.0,
    )


# --------------------------------------------------------------------------------------
# grid and discrete operators
# --------------------------------------------------------------------------------------
def make_grid(n: int, stretch: float = 3.5) -> np.ndarray:
    """Nodes y_0 = 0 (wall) ... y_n = 1 (centreline), tanh clustering at the wall."""
    xi = np.linspace(0.0, 1.0, n + 1)
    if stretch <= 0.0:
        return xi
    y = 1.0 - np.tanh(stretch * (1.0 - xi)) / math.tanh(stretch)
    y[0], y[-1] = 0.0, 1.0
    return y


def nodal_gradient(y: np.ndarray, a: np.ndarray) -> np.ndarray:
    """Three-point second-order gradient at interior nodes; 0 at the symmetry node."""
    g = np.zeros(a.shape, dtype=a.dtype)
    hp = y[2:] - y[1:-1]
    hm = y[1:-1] - y[:-2]
    g[1:-1] = (hm * hm * a[2:] - hp * hp * a[:-2] + (hp * hp - hm * hm) * a[1:-1]) / (
        hp * hm * (hp + hm))
    g[-1] = 0.0
    return g


def cv_widths(y: np.ndarray) -> np.ndarray:
    """Control-volume widths of the unknown nodes 1..n (half cell at the symmetry node)."""
    return np.concatenate([(y[2:] - y[:-2]) / 2.0, [(y[-1] - y[-2]) / 2.0]])


def face_flux(y, gamma_nodal, a):
    """Gamma_{f} (a_{i+1}-a_i)/(y_{i+1}-y_i) at faces f = i+1/2, i = 0..n-1."""
    gf = 0.5 * (gamma_nodal[1:] + gamma_nodal[:-1])
    return gf * (a[1:] - a[:-1]) / (y[1:] - y[:-1])


def divergence(y, flux, vol, centre_flux=0.0):
    # zero flux at symmetry (centre_flux = tau_w for the antisymmetric Couette u)
    right = np.concatenate([flux[1:], centre_flux + np.zeros(1, dtype=flux.dtype)])
    return (right - flux) / vol


# --------------------------------------------------------------------------------------
# problem definition
# --------------------------------------------------------------------------------------
@dataclasses.dataclass
class Problem:
    y: np.ndarray
    mu: float  # molecular viscosity (constant); rho_w = 1 so nu_w = mu
    omega_wall: float
    force: float = 1.0
    compressible: bool = False
    t_wall: float = 1.0  # used only if compressible (T_w, with p = rho_w T_w, rho_w = 1)
    source: Optional[np.ndarray] = None  # (n, nv) manufactured sources, added to the RHS
    couette: bool = False  # W15: centreline shear flux tau_w instead of symmetry (force = 0)
    tau_w: float = 1.0  # Couette only: prescribed constant total shear

    @property
    def nv(self) -> int:
        return 4 if self.compressible else 3

    @property
    def n(self) -> int:
        return len(self.y) - 1


def expand(problem: Problem, x):
    """Full nodal arrays (including the wall node) from the unknown array x (n, nv)."""
    one = np.ones(1, dtype=x.dtype)
    u = np.concatenate([0.0 * one, x[:, 0]])
    k = np.concatenate([0.0 * one, x[:, 1]])
    w = np.concatenate([math.log(problem.omega_wall) * one, x[:, 2]])
    if problem.compressible:
        theta = np.concatenate([one, x[:, 3]])
    else:
        theta = np.ones(problem.n + 1, dtype=x.dtype)
    return u, k, w, theta


def evaluate(problem: Problem, x):
    """Residual (n, nv) and diagnostic fields. Complex-step safe."""
    y = problem.y
    mu = problem.mu
    u, k, w, theta = expand(problem, x)
    omega = np.exp(w)
    rho = 1.0 / theta  # p = rho_w T_w with rho_w = 1  ->  rho = T_w/T = 1/theta
    dudy = nodal_gradient(y, u)
    if problem.couette:  # antisymmetric ghost u(delta+h) = 2 u(delta) - u(delta-h)
        dudy[-1] = (u[-1] - u[-2]) / (y[-1] - y[-2])
    dkdy = nodal_gradient(y, k)
    dwdy = nodal_gradient(y, omega)
    c = sst_closure(rho[1:], k[1:], omega[1:], mu, y[1:], dudy[1:], dkdy[1:], dwdy[1:])
    zero = np.zeros(1, dtype=c["mut"].dtype)
    mut = np.concatenate([zero, c["mut"]])  # k = 0 at the wall -> mu_t = 0
    sk = np.concatenate([zero, c["sigma_k"]])
    sw = np.concatenate([zero, c["sigma_w"]])
    vol = cv_widths(y)
    fu = face_flux(y, mu + mut, u)
    fk = face_flux(y, mu + sk * mut, k)
    fw = face_flux(y, mu + sw * mut, omega)
    res = [
        divergence(y, fu, vol, problem.tau_w if problem.couette else 0.0) + problem.force,
        divergence(y, fk, vol) + c["P_k"] - c["D_k"],
        divergence(y, fw, vol) + c["P_w"] - c["D_w"] + c["CD_w"],
    ]
    ft = None
    if problem.compressible:
        cond = GAS_GAMMA / (GAS_GAMMA - 1.0) * (mu / PRANDTL + mut / PRANDTL_T)
        ft = face_flux(y, cond, theta)
        # divide the energy equation by T_w: d/dy[(kappa+kappa_t) dtheta/dy] + Phi/T_w
        res.append(divergence(y, ft, vol) + (mu + mut[1:]) * dudy[1:] ** 2 / problem.t_wall)
    if problem.source is not None:
        for v in range(problem.nv):
            res[v] = res[v] + problem.source[:, v]
    res[2] = res[2] / omega[1:]  # row scaling only (pseudo-time: rho d(ln omega)/dt)
    r = np.stack(res, axis=1)
    diag = dict(u=u, k=k, omega=omega, theta=theta, rho=rho, mut=mut, dudy=dudy, dkdy=dkdy,
                dwdy=dwdy, closure=c, flux_u=fu, flux_t=ft, vol=vol)
    return r, diag


def residual(problem: Problem, x):
    return evaluate(problem, x)[0]


# --------------------------------------------------------------------------------------
# Jacobian (complex step, coloured) and block-tridiagonal solver
# --------------------------------------------------------------------------------------
_STENCIL = 2  # residual at node i depends on nodes i-2..i+2
_NCOLOR = 2 * _STENCIL + 1


def jacobian_blocks(problem: Problem, x):
    """Exact Jacobian dR/dx as block-tridiagonal blocks over node pairs.

    Returns (A, B, C): A[p] = dR_p/dx_{p-1}, B[p] = dR_p/dx_p, C[p] = dR_p/dx_{p+1}, where
    p indexes pairs of consecutive unknown nodes (n must be even), block size 2 nv.
    """
    n, nv = x.shape
    if n % 2:
        raise ValueError("number of unknown nodes must be even")
    m = n // 2
    b = 2 * nv
    A = np.zeros((m, b, b))
    B = np.zeros((m, b, b))
    C = np.zeros((m, b, b))
    xc = x.astype(complex)
    rows = np.arange(n)
    for color in range(_NCOLOR):
        cols = np.arange(color, n, _NCOLOR)
        for v in range(nv):
            xp = xc.copy()
            xp[cols, v] += 1j * _H
            dr = np.imag(residual(problem, xp)) / _H  # (n, nv)
            # attribute each row i to the perturbed column j with |i-j| <= 2
            owner = cols[np.clip(np.rint((rows - color) / _NCOLOR).astype(int), 0, len(cols) - 1)]
            ok = np.abs(rows - owner) <= _STENCIL
            i = rows[ok]
            j = owner[ok]
            pi, pj = i // 2, j // 2
            li = (i % 2) * nv
            lj = (j % 2) * nv + v
            for blk, sel in ((B, pi == pj), (A, pi == pj + 1), (C, pi == pj - 1)):
                for w in range(nv):
                    blk[pi[sel], li[sel] + w, lj[sel]] = dr[i[sel], w]
    return A, B, C


def jacobian_blocks_to_dense(A, B, C):
    m, b, _ = B.shape
    J = np.zeros((m * b, m * b))
    for p in range(m):
        J[p * b:(p + 1) * b, p * b:(p + 1) * b] = B[p]
        if p > 0:
            J[p * b:(p + 1) * b, (p - 1) * b:p * b] = A[p]
        if p < m - 1:
            J[p * b:(p + 1) * b, (p + 1) * b:(p + 2) * b] = C[p]
    return J


def block_tridiagonal_solve(A, B, C, r):
    """Block Thomas algorithm (LU-pivoted small solves). r has shape (m, b)."""
    m, b, _ = B.shape
    cp = np.zeros_like(C)
    rp = np.zeros_like(r)
    Bm = B[0]
    rm = r[0]
    for p in range(m):
        if p > 0:
            Bm = B[p] - A[p] @ cp[p - 1]
            rm = r[p] - A[p] @ rp[p - 1]
        sol = np.linalg.solve(Bm, np.column_stack([C[p], rm]))
        cp[p] = sol[:, :b]
        rp[p] = sol[:, b]
    xs = np.zeros_like(r)
    xs[-1] = rp[-1]
    for p in range(m - 2, -1, -1):
        xs[p] = rp[p] - cp[p] @ xs[p + 1]
    return xs


# --------------------------------------------------------------------------------------
# Newton / pseudo-transient continuation
# --------------------------------------------------------------------------------------
@dataclasses.dataclass
class NewtonInfo:
    iterations: int
    converged: bool
    residual_history: list
    final_update: float


def newton_solve(problem: Problem, x0, *, cfl0=1.0, max_iter=300, tol=1.0e-11,
                 verbose=False) -> tuple:
    """Pseudo-transient continuation with a local, diagonally scaled pseudo-time step:
    (J - |diag J|/CFL) dx = -R (R = dU/dt), CFL grown by switched evolution relaxation until pure Newton.
    """
    x = x0.copy()
    n, nv = x.shape
    m = n // 2
    b = 2 * nv
    r = residual(problem, x)
    r0 = np.maximum(np.linalg.norm(r, axis=0), 1e-300)
    rn_prev = float(np.sum(np.linalg.norm(r, axis=0) / r0))
    cfl = cfl0
    hist = [rn_prev]
    converged = False
    upd = np.inf
    it = 0
    idx = np.diag_indices(b)
    for it in range(1, max_iter + 1):
        A, B, C = jacobian_blocks(problem, x)
        if np.isfinite(cfl):
            for p in range(m):
                B[p][idx] -= np.abs(B[p][idx]) / cfl  # R = dU/dt: (J - D/cfl) dx = -R
        dx = block_tridiagonal_solve(A, B, C, -r.reshape(m, b)).reshape(n, nv)
        uscale = max(float(np.max(np.abs(x[:, 0]))), 1.0)
        alpha = min(1.0, 1.0 / max(np.max(np.abs(dx[:, 2])), 1e-300),
                    0.5 * uscale / max(np.max(np.abs(dx[:, 0])), 1e-300))
        if nv == 4:
            alpha = min(alpha, 0.2 / max(np.max(np.abs(dx[:, 3])), 1e-300))
        x = x + alpha * dx
        r = residual(problem, x)
        rn = float(np.sum(np.linalg.norm(r, axis=0) / r0))
        hist.append(rn)
        kscale = max(float(np.max(np.abs(x[:, 1]))), 1e-300)
        upd = max(float(np.max(np.abs(alpha * dx[:, 0]))) / uscale,
                  float(np.max(np.abs(alpha * dx[:, 1]))) / kscale,
                  float(np.max(np.abs(alpha * dx[:, 2]))))
        if nv == 4:
            upd = max(upd, float(np.max(np.abs(alpha * dx[:, 3]))))
        if verbose:
            print(f"  it {it:3d} cfl {cfl:9.2e} alpha {alpha:5.3f} |R| {rn:10.3e} upd {upd:9.2e}")
        if np.isfinite(cfl):
            ratio = rn_prev / max(rn, 1e-300)
            if alpha < 0.1 or ratio < 0.5:
                growth = 0.5
            elif alpha < 1.0 or ratio < 0.9:
                growth = 1.0
            else:
                growth = min(10.0, max(2.0, ratio))
            cfl = max(cfl * growth, 1e-3)
            if cfl > 1e10:
                cfl = np.inf
        rn_prev = rn
        if not np.isfinite(cfl) and alpha == 1.0 and upd < tol:
            converged = True
            break
    return x, NewtonInfo(it, converged, hist, upd)


# --------------------------------------------------------------------------------------
# initial guess
# --------------------------------------------------------------------------------------
def initial_guess(y: np.ndarray, re_tau: float, omega_wall: float, nv: int) -> np.ndarray:
    nu = 1.0 / re_tau
    yy = y[1:]
    yp = yy * re_tau
    u = (1.0 / KAPPA) * np.log1p(KAPPA * yp) + 7.8 * (
        1.0 - np.exp(-yp / 11.0) - yp / 11.0 * np.exp(-yp / 3.0))
    k = (1.0 / SQRT_BETA_STAR) * (1.0 - np.exp(-yp / 10.0)) ** 2 * (1.0 - 0.6 * yy)
    y0 = math.sqrt(6.0 * nu / (BETA1 * omega_wall))
    w_vis = 6.0 * nu / (BETA1 * (yy + y0) ** 2)
    w_log = 1.0 / (SQRT_BETA_STAR * KAPPA * yy)
    omega = np.sqrt(w_vis**2 + w_log**2)
    x = np.zeros((len(yy), nv))
    x[:, 0] = u
    x[:, 1] = k
    x[:, 2] = np.log(omega)
    if nv == 4:
        x[:, 3] = 1.0
    return x


# --------------------------------------------------------------------------------------
# solution container and public API
# --------------------------------------------------------------------------------------
@dataclasses.dataclass
class ChannelSolution:
    re_tau: float
    variant: str
    compressible: bool
    mach_bulk: Optional[float]
    y: np.ndarray  # y/delta, wall to centreline
    y_plus: np.ndarray
    u: np.ndarray  # u/u_tau (= u+)
    k: np.ndarray  # k/u_tau^2 (= k+)
    omega: np.ndarray  # omega delta/u_tau
    omega_plus: np.ndarray  # omega nu_w/u_tau^2
    mut_over_mu: np.ndarray
    F1: np.ndarray
    F2: np.ndarray
    total_shear: np.ndarray  # nodal (mu+mu_t) du/dy / tau_w
    rho: np.ndarray  # rho/rho_w
    T: np.ndarray  # T/T_w
    y_face: np.ndarray
    face_shear: np.ndarray  # discrete face flux (mu+mu_t) du/dy / tau_w
    tau_w: float
    tau_w_wall_gradient: float  # mu du/dy at the wall, one-sided 2nd order (check only)
    u_tau: float
    nu_wall: float
    U_b: float  # bulk velocity / u_tau (mass-flux weighted if compressible)
    rho_b: float  # bulk density / rho_w
    re_b: float  # rho_b U_b (2 delta)/mu
    cf: float  # tau_w / (0.5 rho_b U_b^2)
    u_centre_plus: float
    delta_d1: Optional[float]  # y/delta units, or None when omega_wall was given directly
    omega_wall: float  # outer units
    omega_wall_plus: float
    omega_wall_mode: str
    t_wall: float
    n: int
    stretch: float
    newton: NewtonInfo
    limiter_fraction: float  # fraction of nodes with Omega F2 > a1 omega
    production_limited_count: int
    k_clipped_count: int
    couette: bool = False
    u_wall: float = 0.0  # Couette: top-wall velocity / u_tau (= 2 u(delta))
    limiter_ratio: Optional[np.ndarray] = None  # Omega F2 / (a1 omega), nodal (wall node 0)

    def header_lines(self) -> list:
        if self.couette:
            return self._couette_header_lines()
        lines = [
            "sst_channel_1d: fully developed channel, exact 1D reference (tools/sst_channel_1d.py)",
            f"variant = {self.variant}",
            "note = div(u)=0 in fully developed 1D flow, so P = tau_ij du_i/dx_j = mu_t Omega^2:"
            " SST and SST-Vm coincide",
            "closure = TMR constants, computed gamma, P_k = min(P, 20 beta* rho omega k),"
            " unlimited P in omega, CDkw floor 1e-20, D7 k_bar = max(k,0)",
            f"formulation = {'compressible (ideal gas, isothermal walls, constant mu, Pr 0.72, Pr_t 0.9, f.u work)' if self.compressible else 'constant property (incompressible)'}",
            "domain = half channel 0 <= y <= delta (wall at 0, symmetry at delta); wall distance d = y",
            "units = delta = 1, u_tau = 1, rho_wall = 1, nu_wall = 1/Re_tau, body force f = 1",
            f"Re_tau = {self.re_tau:.10g}",
            f"Re_b = {self.re_b:.10g}   (rho_b U_b 2 delta / mu)",
            f"U_b_plus = {self.U_b:.12g}",
            f"rho_b_over_rho_w = {self.rho_b:.12g}",
            f"cf = {self.cf:.12g}   (tau_w / (0.5 rho_b U_b^2))",
            f"tau_w = {self.tau_w:.12g}   (= f delta; wall-gradient estimate {self.tau_w_wall_gradient:.10g})",
            f"u_centre_plus = {self.u_centre_plus:.12g}",
            f"omega_wall_mode = {self.omega_wall_mode}",
            f"delta_d1 = {self.delta_d1 if self.delta_d1 is not None else 'n/a'}   (y/delta)",
            f"delta_d1_plus = {self.delta_d1 * self.re_tau if self.delta_d1 is not None else 'n/a'}",
            f"omega_wall = {self.omega_wall:.12g}   (outer units u_tau/delta); omega_wall_plus = {self.omega_wall_plus:.12g}",
            f"grid = {self.n} intervals, tanh stretching {self.stretch}, first y+ = {self.y_plus[1]:.4g}",
            f"newton = {self.newton.iterations} iterations, converged = {self.newton.converged}, last update {self.newton.final_update:.3g}",
            f"limiter_fraction = {self.limiter_fraction:.4f}   (nodes with Omega F2 > a1 omega)",
            f"production_limited_nodes = {self.production_limited_count}; k_clipped_nodes = {self.k_clipped_count}",
        ]
        if self.compressible:
            lines.append(f"mach_bulk = {self.mach_bulk}   (U_b / sqrt(gamma R T_w)); T_w = {self.t_wall:.12g}")
        return lines

    def _couette_header_lines(self) -> list:
        lines = [
            "sst_couette_1d: turbulent plane Couette, exact 1D reference (tools/sst_couette_1d.py)",
            "case = couette",
            f"variant = {self.variant}",
            "closure = TMR constants, computed gamma, P_k = min(P, 20 beta* rho omega k),"
            " unlimited P in omega, CDkw floor 1e-20, D7 k_bar = max(k,0)",
            f"formulation = {'compressible (ideal gas, isothermal walls, constant mu, Pr 0.72, Pr_t 0.9)' if self.compressible else 'constant property (incompressible)'}",
            "domain = half gap 0 <= y <= delta (wall at rest at 0, gap centre at delta); full gap"
            " [0, 2 delta] by u(2delta-y) = U_w - u(y), k/omega/rho/T mirrored; wall distance d = y",
            "units = delta = 1, u_tau = 1, rho_wall = 1, nu_wall = 1/Re_tau, no body force,"
            " (mu+mu_t) du/dy = tau_w = 1 (constant)",
            f"Re_tau = {self.re_tau:.10g}",
            f"U_w_plus = {self.u_wall:.12g}   (top-wall velocity / u_tau, bottom wall at rest)",
            f"Re_w = {self.u_wall * 2.0 / self.nu_wall:.10g}   (U_w 2 delta / nu_w)",
            f"cf_w = {self.tau_w / (0.5 * self.u_wall ** 2):.12g}   (tau_w / (0.5 rho_w U_w^2))",
            f"tau_w = {self.tau_w:.12g}   (prescribed; wall-gradient estimate {self.tau_w_wall_gradient:.10g})",
            f"u_centre_plus = {self.u_centre_plus:.12g}   (= U_w/2)",
            f"omega_wall_mode = {self.omega_wall_mode}",
            f"delta_d1 = {self.delta_d1 if self.delta_d1 is not None else 'n/a'}   (y/delta)",
            f"delta_d1_plus = {self.delta_d1 * self.re_tau if self.delta_d1 is not None else 'n/a'}",
            f"omega_wall = {self.omega_wall:.12g}   (outer units u_tau/delta); omega_wall_plus = {self.omega_wall_plus:.12g}",
            f"grid = {self.n} intervals, tanh stretching {self.stretch}, first y+ = {self.y_plus[1]:.4g}",
            f"newton = {self.newton.iterations} iterations, converged = {self.newton.converged}, last update {self.newton.final_update:.3g}",
            f"limiter_fraction = {self.limiter_fraction:.4f}   (nodes with Omega F2 > a1 omega)",
            f"production_limited_nodes = {self.production_limited_count}; k_clipped_nodes = {self.k_clipped_count}",
            f"face_shear_max_dev = {float(np.max(np.abs(self.face_shear - 1.0))):.3e}   (Couette identity, discrete)",
        ]
        if self.compressible:
            lines.append(f"mach_wall = {self.mach_bulk}   (U_w / sqrt(gamma R T_w)); T_w = {self.t_wall:.12g}")
        return lines


def omega_wall_from_delta_d1(delta_d1: float, nu: float) -> float:
    """TMR: omega_wall = 10 * 6 nu / (beta1 Delta_d1^2)."""
    return 10.0 * 6.0 * nu / (BETA1 * delta_d1**2)


def _bulk(y, a):
    return float(np.sum(0.5 * (a[1:] + a[:-1]) * np.diff(y)))


def _package(problem, x, info, re_tau, mach, delta_d1, mode, stretch):
    r, dg = evaluate(problem, x)
    c = dg["closure"]
    y = problem.y
    mu = problem.mu
    u = dg["u"]
    rho = dg["rho"]
    theta = dg["theta"]
    rho_b = _bulk(y, rho)
    ub = _bulk(y, rho * u) / rho_b
    tau_w = problem.tau_w if problem.couette else problem.force * 1.0
    # one-sided second-order wall gradient (check only)
    h1, h2 = y[1], y[2]
    dudy0 = (-(h2**2) * 0.0 + h2**2 * u[1] - h1**2 * u[2]) / (h1 * h2 * (h2 - h1))
    tot = (mu + dg["mut"]) * dg["dudy"]
    tot[0] = mu * dudy0
    zero = np.zeros(1)
    F1 = np.concatenate([[1.0], np.real(c["F1"])])
    F2 = np.concatenate([[1.0], np.real(c["F2"])])
    return ChannelSolution(
        re_tau=re_tau, variant=VARIANT_NAME, compressible=problem.compressible,
        mach_bulk=mach if problem.compressible else None,
        y=y.copy(), y_plus=y * re_tau, u=u.copy(), k=dg["k"].copy(), omega=dg["omega"].copy(),
        omega_plus=dg["omega"] * mu, mut_over_mu=dg["mut"] / mu, F1=F1, F2=F2,
        total_shear=tot / tau_w, rho=rho.copy(), T=theta.copy(),
        y_face=0.5 * (y[1:] + y[:-1]), face_shear=dg["flux_u"] / tau_w,
        tau_w=tau_w, tau_w_wall_gradient=mu * dudy0, u_tau=1.0, nu_wall=mu,
        U_b=ub, rho_b=rho_b, re_b=rho_b * ub * 2.0 / mu, cf=tau_w / (0.5 * rho_b * ub * ub),
        u_centre_plus=float(u[-1]), delta_d1=delta_d1, omega_wall=problem.omega_wall,
        omega_wall_plus=problem.omega_wall * mu, omega_wall_mode=mode,
        t_wall=problem.t_wall, n=problem.n, stretch=stretch, newton=info,
        limiter_fraction=float(np.mean(c["limiter_active"])),
        production_limited_count=int(np.sum(c["production_limited"])),
        k_clipped_count=int(np.sum(c["k_clipped"])),
        couette=problem.couette, u_wall=2.0 * float(u[-1]) if problem.couette else 0.0,
        limiter_ratio=np.concatenate([[0.0], np.real(cabs(dg["dudy"][1:]) * c["F2"] / (A1 * omega_nodes(dg)))]),
    )


def omega_nodes(dg):
    return dg["omega"][1:]


def solve_channel(re_tau: float = 550.0, *, n: int = 4000, stretch: float = 3.5,
                  delta_d1_plus: Optional[float] = DEFAULT_DELTA_D1_PLUS, delta_d1: Optional[float] = None,
                  omega_wall: Optional[float] = None, omega_wall_menter: bool = False,
                  compressible: bool = False, mach: float = 0.1, verbose: bool = False,
                  x0: Optional[np.ndarray] = None, case: str = "channel") -> ChannelSolution:
    """Solve the fully developed channel. Returns a ChannelSolution (half channel).

    Wall omega, in priority order: omega_wall (outer units u_tau/delta); omega_wall_menter
    (Delta_d1 = the reference grid's own first spacing); delta_d1 (y/delta); delta_d1_plus.
    """
    if n % 2:
        raise ValueError("n must be even")
    y = make_grid(n, stretch)
    mu = 1.0 / re_tau
    if omega_wall is not None:
        ow, dd1, mode = float(omega_wall), None, "given omega_wall"
    elif omega_wall_menter:
        dd1 = float(y[1])
        ow, mode = omega_wall_from_delta_d1(dd1, mu), "Menter: Delta_d1 = reference grid first spacing (fine limit)"
    else:
        dd1 = float(delta_d1) if delta_d1 is not None else float(delta_d1_plus) / re_tau
        ow, mode = omega_wall_from_delta_d1(dd1, mu), "TMR 10*6nu/(beta1 Delta_d1^2), fixed mesh-independent Delta_d1 (D6)"
    if case not in ("channel", "couette"):
        raise ValueError("case must be channel or couette")
    couette = case == "couette"
    force = 0.0 if couette else 1.0
    base = Problem(y=y, mu=mu, omega_wall=ow, force=force, couette=couette)
    xi = initial_guess(y, re_tau, ow, 3) if x0 is None else x0[:, :3].copy()
    x, info = newton_solve(base, xi, verbose=verbose)
    if not compressible:
        return _package(base, x, info, re_tau, None, dd1, mode, stretch)
    # compressible: iterate T_w so that U_b / sqrt(gamma T_w) = mach
    ub = 2.0 * float(x[-1, 0]) if couette else _bulk(y, x_full_u(x))
    xc = np.concatenate([x, np.ones((n, 1))], axis=1)
    prob = None
    t_w = None
    total_it = info.iterations
    for outer in range(30):
        t_new = (ub / mach) ** 2 / GAS_GAMMA
        if t_w is not None and abs(t_new / t_w - 1.0) < 1e-13:
            break
        t_w = t_new
        prob = Problem(y=y, mu=mu, omega_wall=ow, compressible=True, t_wall=t_w, force=force,
                       couette=couette)
        # first solve ramps from CFL 10; later T_w updates are tiny -> pure Newton warm start
        xc, info = newton_solve(prob, xc, cfl0=10.0 if outer == 0 else np.inf, verbose=verbose)
        if not info.converged:
            raise RuntimeError(f"compressible Newton solve did not converge (outer {outer})")
        total_it += info.iterations
        _, dg = evaluate(prob, xc)
        rho = dg["rho"]
        ub = 2.0 * float(np.real(dg["u"][-1])) if couette else _bulk(y, rho * dg["u"]) / _bulk(y, rho)
    info = dataclasses.replace(info, iterations=total_it)  # incompressible start + all T_w updates
    return _package(prob, xc, info, re_tau, mach, dd1, mode, stretch)


def x_full_u(x):
    return np.concatenate([[0.0], x[:, 0]])


def interpolate_solution(sol: ChannelSolution, y_query, delta: float = 1.0):
    """Interpolate (u+, k+, omega [outer units], mu_t/mu, rho, T) at y in [0, 2 delta].

    Mirrors about the centreline. u and k are linear; omega is interpolated in ln(omega).
    Returns a dict of arrays in the solver's units (u_tau = 1, delta = 1).
    """
    yq = np.asarray(y_query, dtype=float) / delta
    yq = np.where(yq > 1.0, 2.0 - yq, yq)
    return dict(
        u=np.interp(yq, sol.y, sol.u),
        k=np.interp(yq, sol.y, sol.k),
        omega=np.exp(np.interp(yq, sol.y, np.log(sol.omega))),
        mut_over_mu=np.interp(yq, sol.y, sol.mut_over_mu),
        rho=np.interp(yq, sol.y, sol.rho),
        T=np.interp(yq, sol.y, sol.T),
    )


CSV_COLUMNS = ["y", "y_plus", "u", "u_plus", "k", "k_plus", "omega", "omega_plus",
               "mut_over_mu", "F1", "F2", "total_shear", "rho", "T"]


def write_csv(sol: ChannelSolution, path: str) -> None:
    data = np.column_stack([
        sol.y, sol.y_plus, sol.u, sol.u, sol.k, sol.k, sol.omega, sol.omega_plus,
        sol.mut_over_mu, sol.F1, sol.F2, sol.total_shear, sol.rho, sol.T])
    with open(path, "w") as fh:
        for line in sol.header_lines():
            fh.write("# " + line + "\n")
        fh.write("# columns: y/delta, y+, u/u_tau, u+, k/u_tau^2, k+, omega delta/u_tau, "
                 "omega nu_w/u_tau^2, mu_t/mu, F1, F2, (mu+mu_t)du/dy/tau_w (nodal), "
                 "rho/rho_w, T/T_w\n")
        fh.write(",".join(CSV_COLUMNS) + "\n")
        np.savetxt(fh, data, delimiter=",", fmt="%.12e")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--re-tau", type=float, default=550.0)
    ap.add_argument("--n", type=int, default=4000, help="grid intervals (even)")
    ap.add_argument("--stretch", type=float, default=3.5, help="tanh clustering parameter")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--delta-d1", type=float, help="Delta_d1 in y/delta units (D6)")
    g.add_argument("--delta-d1-plus", type=float, default=DEFAULT_DELTA_D1_PLUS,
                   help=f"Delta_d1 in wall units (default {DEFAULT_DELTA_D1_PLUS}, decision D6)")
    g.add_argument("--omega-wall", type=float, help="omega_wall in u_tau/delta units")
    g.add_argument("--omega-wall-menter", action="store_true",
                   help="Delta_d1 = reference grid first spacing (fine/omega_wall->inf limit)")
    ap.add_argument("--compressible", action="store_true")
    ap.add_argument("--mach", type=float, default=0.1, help="bulk Mach U_b/sqrt(gamma T_w)")
    ap.add_argument("--out", type=str, default=None, help="CSV output path")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args(argv)
    sol = solve_channel(a.re_tau, n=a.n, stretch=a.stretch, delta_d1_plus=a.delta_d1_plus,
                        delta_d1=a.delta_d1, omega_wall=a.omega_wall,
                        omega_wall_menter=a.omega_wall_menter, compressible=a.compressible,
                        mach=a.mach, verbose=a.verbose)
    for line in sol.header_lines():
        print(line)
    if a.out:
        write_csv(sol, a.out)
        print(f"wrote {a.out}")
    return 0 if sol.newton.converged else 1


if __name__ == "__main__":
    sys.exit(main())
