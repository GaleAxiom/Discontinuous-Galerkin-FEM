#!/usr/bin/env python3
"""Exact 1D reference solver: fully developed channel / plane Couette flow, SA-neg.

Closure: SA-neg exactly as dgfem/src/turbulence/sa_neg_model.cpp (TMR "SA" + "SA-neg",
Allmaras, Johnson & Spalart 2012), default ft2 OFF ("SA-neg-noft2", as the C++ default):
  * cb1 0.1355, sigma 2/3, cb2 0.622, kappa 0.41, cw2 0.3, cw3 2, cv1 7.1, ct3 1.2, ct4 0.5,
    cn1 16, cv2 0.7, cv3 0.9, cw1 = cb1/kappa^2 + (1+cb2)/sigma;
  * nu~ >= 0: chi = nu~/nu, fv1 = chi^3/(chi^3+cv1^3), fv2 = 1 - chi/(1+chi fv1),
    Sbar = nu~ fv2/(kappa^2 d^2), S~ = Omega + Sbar if Sbar >= -cv2 Omega, else
    Omega + Omega (cv2^2 Omega + cv3 Sbar)/((cv3-2cv2) Omega - Sbar);
    r = min(nu~/(S~ kappa^2 d^2), 10) (r = 10 if S~ <= 0), g = r + cw2 (r^6-r),
    fw = g[(1+cw3^6)/(g^6+cw3^6)]^(1/6), P = cb1 (1-ft2) S~ nu~,
    D = (cw1 fw - cb1 ft2/kappa^2)(nu~/d)^2, fn = 1, nu_t = nu~ fv1;
  * nu~ < 0: P = cb1 (1-ct3) Omega nu~, D = -cw1 (nu~/d)^2, fn = (cn1+chi^3)/(cn1-chi^3),
    nu_t = 0.

1D incompressible, constant-density form (rho = 1, nu = 1/Re_tau), Omega = |du/dy|, d = y:
    0 = d/dy[(nu + nu_t) du/dy] + f
    0 = (1/sigma) d/dy[(nu + nu~ fn) dnu~/dy] + (cb2/sigma)(dnu~/dy)^2 + P - D
with u = 0, nu~ = 0 at the wall y = 0. Units: delta = 1, u_tau = 1, f = u_tau^2/delta = 1, so
tau_w = f delta = 1 and wall units y+ = y Re_tau, u+ = u, nu_t/nu = nu_t Re_tau.

Channel: walls at y = 0 and 2 delta; solved on the half channel 0 <= y <= delta with symmetry
(zero fluxes) at y = delta, exactly as tools/sst_channel_1d.py.
Couette (mirrors tools/sst_couette_1d.py): walls at y = 0 (rest) and 2 delta (U_w), f = 0; half
gap with antisymmetric u (prescribed centreline shear flux tau_w = 1), nu~ symmetric, wall
distance d = y; U_w = 2 u(delta) is an output. The discrete face fluxes then satisfy
(nu+nu_t) du/dy = tau_w (channel: tau_w (1 - y/delta)) exactly.

Discretisation, grid (tanh wall clustering), coloured complex-step Jacobian, block-tridiagonal
solver and pseudo-transient Newton are those of tools/sst_channel_1d.py (imported).

Run:  python3 tools/sa_channel_1d.py --re-tau 180 --out sa_channel_180.csv
      python3 tools/sa_channel_1d.py --couette --re-tau 180
"""

from __future__ import annotations

import argparse
import dataclasses
import math
import os
import sys
from typing import Optional

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sst_channel_1d as sc  # noqa: E402

CB1 = 0.1355
SIGMA = 2.0 / 3.0
CB2 = 0.622
KAPPA = 0.41
CW2 = 0.3
CW3 = 2.0
CV1 = 7.1
CT3 = 1.2
CT4 = 0.5
CN1 = 16.0
CV2 = 0.7
CV3 = 0.9
CW1 = CB1 / KAPPA**2 + (1.0 + CB2) / SIGMA
R_CLIP = 10.0
MIN_WALL_DISTANCE = 1.0e-12

_H = 1.0e-30
_STENCIL = 2
_NCOLOR = 2 * _STENCIL + 1

cmax, cmin, cabs = sc.cmax, sc.cmin, sc.cabs


# --------------------------------------------------------------------------------------
# closure (mirrors SANegModel::evaluate, kinematic, rho = 1); complex-step safe
# --------------------------------------------------------------------------------------
def sa_neg_closure(nt, nu, d, dudy, include_ft2=False):
    nt = np.asarray(nt)
    omega = cabs(np.asarray(dudy) + 0.0 * nt)
    d = cmax(np.asarray(d) + 0.0 * nt, MIN_WALL_DISTANCE)
    chi = nt / nu
    chi3 = chi**3
    kd2 = KAPPA**2 * d * d
    nt_d2 = (nt / d) ** 2
    pos = np.real(nt) >= 0.0

    fv1 = chi3 / (chi3 + CV1**3)
    fv2 = 1.0 - chi / (1.0 + chi * fv1)
    ft2 = CT3 * np.exp(-CT4 * chi * chi) if include_ft2 else 0.0 * chi
    sbar = nt * fv2 / kd2
    alt_den = (CV3 - 2.0 * CV2) * omega - sbar
    alt_den = np.where(np.real(sbar) >= np.real(-CV2 * omega), 1.0 + 0.0 * alt_den, alt_den)
    s_alt = omega + omega * (CV2 * CV2 * omega + CV3 * sbar) / alt_den
    s_tilde = np.where(np.real(sbar) >= np.real(-CV2 * omega), omega + sbar, s_alt)
    denom = s_tilde * kd2
    use_r = (np.real(denom) > 0.0) & (np.real(nt) < np.real(R_CLIP * denom))
    safe_den = np.where(use_r, denom, 1.0 + 0.0 * denom)
    r = np.where(use_r, nt / safe_den, R_CLIP + 0.0 * nt)
    g = r + CW2 * (r**6 - r)
    fw = g * ((1.0 + CW3**6) / (g**6 + CW3**6)) ** (1.0 / 6.0)
    P_pos = CB1 * (1.0 - ft2) * s_tilde * nt
    D_pos = (CW1 * fw - CB1 * ft2 / KAPPA**2) * nt_d2

    fn_neg = (CN1 + chi3) / (CN1 - chi3)
    P_neg = CB1 * (1.0 - CT3) * omega * nt
    D_neg = -CW1 * nt_d2

    P = np.where(pos, P_pos, P_neg)
    D = np.where(pos, D_pos, D_neg)
    fn = np.where(pos, 1.0 + 0.0 * chi, fn_neg)
    nut = np.where(np.real(nt) > 0.0, nt * fv1, 0.0 * nt)
    return dict(P=P, D=D, fn=fn, nut=nut, chi=chi, S_tilde=s_tilde, fw=fw, r=r)


# --------------------------------------------------------------------------------------
# problem / residual
# --------------------------------------------------------------------------------------
@dataclasses.dataclass
class SAProblem:
    y: np.ndarray
    nu: float
    force: float = 1.0
    couette: bool = False
    tau_w: float = 1.0
    include_ft2: bool = False

    @property
    def n(self) -> int:
        return len(self.y) - 1


def evaluate(problem: SAProblem, x):
    y = problem.y
    nu = problem.nu
    zero = np.zeros(1, dtype=x.dtype)
    u = np.concatenate([zero, x[:, 0]])
    nt = np.concatenate([zero, x[:, 1]])
    dudy = sc.nodal_gradient(y, u)
    if problem.couette:
        dudy[-1] = (u[-1] - u[-2]) / (y[-1] - y[-2])
    dntdy = sc.nodal_gradient(y, nt)
    c = sa_neg_closure(nt[1:], nu, y[1:], dudy[1:], problem.include_ft2)
    nut = np.concatenate([zero, c["nut"]])
    fn = np.concatenate([1.0 + zero, c["fn"]])
    vol = sc.cv_widths(y)
    fu = sc.face_flux(y, nu + nut, u)
    fnt = sc.face_flux(y, (nu + nt * fn) / SIGMA, nt)
    ru = sc.divergence(y, fu, vol, problem.tau_w if problem.couette else 0.0) + problem.force
    rn = sc.divergence(y, fnt, vol) + CB2 / SIGMA * dntdy[1:] ** 2 + c["P"] - c["D"]
    r = np.stack([ru, rn], axis=1)
    return r, dict(u=u, nt=nt, nut=nut, dudy=dudy, flux_u=fu, closure=c)


def residual(problem, x):
    return evaluate(problem, x)[0]


def jacobian_blocks(problem, x):
    """Coloured complex-step Jacobian in sst_channel_1d's node-pair block-tridiagonal layout."""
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
            dr = np.imag(residual(problem, xp)) / _H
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


def newton_solve(problem, x0, *, cfl0=1.0, max_iter=400, tol=1.0e-11, verbose=False):
    """Pseudo-transient Newton (SER CFL growth), as sst_channel_1d.newton_solve."""
    x = x0.copy()
    n, nv = x.shape
    m, b = n // 2, 2 * nv
    r = residual(problem, x)
    r0 = np.maximum(np.linalg.norm(r, axis=0), 1e-300)
    rn_prev = float(np.sum(np.linalg.norm(r, axis=0) / r0))
    hist = [rn_prev]
    cfl = cfl0
    converged = False
    upd = np.inf
    it = 0
    idx = np.diag_indices(b)
    for it in range(1, max_iter + 1):
        A, B, C = jacobian_blocks(problem, x)
        if np.isfinite(cfl):
            for p in range(m):
                B[p][idx] -= np.abs(B[p][idx]) / cfl
        dx = sc.block_tridiagonal_solve(A, B, C, -r.reshape(m, b)).reshape(n, nv)
        uscale = max(float(np.max(np.abs(x[:, 0]))), 1.0)
        ntscale = max(float(np.max(np.abs(x[:, 1]))), problem.nu)
        alpha = min(1.0, 0.5 * uscale / max(np.max(np.abs(dx[:, 0])), 1e-300),
                    0.5 * ntscale / max(np.max(np.abs(dx[:, 1])), 1e-300))
        x = x + alpha * dx
        r = residual(problem, x)
        rn = float(np.sum(np.linalg.norm(r, axis=0) / r0))
        hist.append(rn)
        upd = max(float(np.max(np.abs(alpha * dx[:, 0]))) / uscale,
                  float(np.max(np.abs(alpha * dx[:, 1]))) / ntscale)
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
    return x, sc.NewtonInfo(it, converged, hist, upd)


def initial_guess(y, re_tau, couette=False):
    """nu~ ~ kappa y (1 - y/2) (outer-damped log layer); u integrated from the shear balance."""
    nu = 1.0 / re_tau
    nt = KAPPA * y * (1.0 - 0.5 * y) * (1.0 - np.exp(-y * re_tau / 20.0))
    chi = nt / nu
    nut = nt * chi**3 / (chi**3 + CV1**3)
    tau = np.ones_like(y) if couette else 1.0 - y
    dudy = tau / (nu + nut)
    u = np.concatenate([[0.0], np.cumsum(0.5 * (dudy[1:] + dudy[:-1]) * np.diff(y))])
    return np.stack([u[1:], nt[1:]], axis=1)


# --------------------------------------------------------------------------------------
# solution
# --------------------------------------------------------------------------------------
@dataclasses.dataclass
class SASolution:
    re_tau: float
    couette: bool
    y: np.ndarray
    y_plus: np.ndarray
    u: np.ndarray  # = u+
    nu_tilde: np.ndarray  # nu~/(u_tau delta)
    nu_t_over_nu: np.ndarray
    total_shear: np.ndarray  # nodal (nu+nu_t) du/dy / tau_w
    face_shear: np.ndarray  # discrete face flux / tau_w
    y_face: np.ndarray
    tau_w: float
    tau_w_wall_gradient: float
    U_b: float
    u_centre_plus: float
    u_wall: float
    cf: float
    n: int
    stretch: float
    include_ft2: bool
    newton: sc.NewtonInfo

    @property
    def u_plus(self):
        return self.u

    def u_plus_at(self, yp):
        return float(np.interp(yp, self.y_plus, self.u))

    def header_lines(self):
        name = "sa_couette" if self.couette else "sa_channel"
        lines = [
            f"{name}_1d: {'turbulent plane Couette' if self.couette else 'fully developed channel'},"
            " exact 1D reference (tools/sa_channel_1d.py)",
            f"case = {'couette' if self.couette else 'channel'}",
            f"variant = SA-neg ({'with' if self.include_ft2 else 'no'} ft2), TMR constants,"
            " mirrors dgfem/src/turbulence/sa_neg_model.cpp",
            "formulation = constant property (incompressible), Omega = |du/dy|, d = y",
            "domain = half " + ("gap, antisymmetric u, symmetric nu~" if self.couette
                                else "channel 0 <= y <= delta, symmetry at delta"),
            "units = delta = 1, u_tau = 1, nu = 1/Re_tau, "
            + ("no body force, (nu+nu_t) du/dy = tau_w = 1" if self.couette else "body force f = 1"),
            f"Re_tau = {self.re_tau:.10g}",
            f"tau_w = {self.tau_w:.12g}   (wall-gradient estimate {self.tau_w_wall_gradient:.10g})",
            f"U_b_plus = {self.U_b:.12g}",
            f"u_centre_plus = {self.u_centre_plus:.12g}",
        ]
        if self.couette:
            lines.append(f"U_w_plus = {self.u_wall:.12g}")
        else:
            lines.append(f"Re_b = {self.U_b * 2.0 * self.re_tau:.10g}   (U_b 2 delta / nu)")
            lines.append(f"cf = {self.cf:.12g}")
        lines += [
            f"max nu_t/nu = {float(np.max(self.nu_t_over_nu)):.8g}",
            f"grid = {self.n} intervals, tanh stretching {self.stretch}, first y+ = {self.y_plus[1]:.4g}",
            f"newton = {self.newton.iterations} iterations, converged = {self.newton.converged},"
            f" last update {self.newton.final_update:.3g}",
        ]
        return lines


def solve(re_tau=180.0, *, n=1000, stretch=3.5, couette=False, include_ft2=False, x0=None,
          verbose=False) -> SASolution:
    y = sc.make_grid(n, stretch)
    nu = 1.0 / re_tau
    prob = SAProblem(y=y, nu=nu, force=0.0 if couette else 1.0, couette=couette,
                     include_ft2=include_ft2)
    if x0 is None:
        x0 = initial_guess(y, re_tau, couette)
    x, info = newton_solve(prob, x0, verbose=verbose)
    _, dg = evaluate(prob, x)
    u, nt, nut = dg["u"], dg["nt"], dg["nut"]
    # one-sided second-order wall gradient
    h1, h2 = y[1], y[2]
    dudy0 = (u[1] * h2**2 - u[2] * h1**2) / (h1 * h2 * (h2 - h1))
    ub = float(np.sum(0.5 * (u[1:] + u[:-1]) * np.diff(y)))
    dudy = dg["dudy"]
    tau = 1.0 if couette else 1.0
    return SASolution(
        re_tau=re_tau, couette=couette, y=y, y_plus=y * re_tau, u=u, nu_tilde=nt,
        nu_t_over_nu=nut / nu, total_shear=(nu + nut) * dudy / tau, face_shear=dg["flux_u"] / tau,
        y_face=0.5 * (y[1:] + y[:-1]), tau_w=1.0, tau_w_wall_gradient=nu * dudy0, U_b=ub,
        u_centre_plus=float(u[-1]), u_wall=2.0 * float(u[-1]) if couette else 0.0,
        cf=1.0 / (0.5 * ub**2), n=n, stretch=stretch, include_ft2=include_ft2, newton=info)


def solve_channel(re_tau=180.0, **kw):
    return solve(re_tau, couette=False, **kw)


def solve_couette(re_tau=180.0, **kw):
    return solve(re_tau, couette=True, **kw)


CSV_COLUMNS = ["y", "y_plus", "u", "u_plus", "nu_t_over_nu", "nu_tilde", "nu_tilde_plus",
               "total_shear"]


def write_csv(sol: SASolution, path: str) -> None:
    data = np.column_stack([sol.y, sol.y_plus, sol.u, sol.u, sol.nu_t_over_nu, sol.nu_tilde,
                            sol.nu_tilde * sol.re_tau, sol.total_shear])
    with open(path, "w") as fh:
        for line in sol.header_lines():
            fh.write("# " + line + "\n")
        fh.write("# columns: y/delta, y+, u/u_tau, u+, nu_t/nu, nu~/(u_tau delta), nu~/nu,"
                 " (nu+nu_t)du/dy/tau_w (nodal)\n")
        fh.write(",".join(CSV_COLUMNS) + "\n")
        np.savetxt(fh, data, delimiter=",", fmt="%.12e")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--re-tau", type=float, default=180.0)
    ap.add_argument("--n", type=int, default=1000, help="grid intervals (even)")
    ap.add_argument("--stretch", type=float, default=3.5, help="tanh clustering parameter")
    ap.add_argument("--couette", action="store_true", help="plane Couette instead of channel")
    ap.add_argument("--ft2", action="store_true", help="include ft2 (C++ default: off)")
    ap.add_argument("--out", type=str, default=None, help="CSV output path")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args(argv)
    sol = solve(a.re_tau, n=a.n, stretch=a.stretch, couette=a.couette, include_ft2=a.ft2,
                verbose=a.verbose)
    for line in sol.header_lines():
        print(line)
    print("u+ / nu_t/nu vs y+:")
    for yp in (1, 5, 10, 30, 100, sol.re_tau):
        print(f"  y+ {yp:7.2f}  u+ {sol.u_plus_at(yp):9.5f}"
              f"  nu_t/nu {float(np.interp(yp, sol.y_plus, sol.nu_t_over_nu)):9.4f}")
    if a.out:
        write_csv(sol, a.out)
        print(f"wrote {a.out}")
    return 0 if sol.newton.converged else 1


if __name__ == "__main__":
    sys.exit(main())
