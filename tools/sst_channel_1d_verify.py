#!/usr/bin/env python3
"""Verification helpers for tools/sst_channel_1d.py (used by the tests and the plot script).

* Method of manufactured solutions on the 1D BVP (all three equations, same discrete operator
  and closure as the channel solve, sources derived exactly by complex-step differentiation
  of the continuous flux).
* Total-shear identity, log-law fit, near-wall omega behaviour, omega_wall sensitivity,
  grid independence.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sst_channel_1d as sc  # noqa: E402

# --------------------------------------------------------------------------------------
# MMS
# --------------------------------------------------------------------------------------
# Smooth fields on [0, 1] that satisfy u = k = 0, omega = omega_wall at y = 0 and have zero
# derivatives at the symmetry line y = 1; k has an interior peak, so dk/dy dw/dy changes sign
# (CDkw floor in the inner region, positive CDkw and non-zero cross-diffusion outside).
#
# MMS_SMOOTH: F1 from 1 (wall) to ~7e-4 (centre), CDkw floor on ~79 % of the nodes, mu_t
#   limiter inactive. Every term of the closure is smooth where it matters: clean 2nd order.
# MMS_LIMITER: additionally the mu_t limiter max(a1 omega, Omega F2) switches branch (active on
#   ~22 % of the nodes). The switch puts kinks into the flux (jumps in its derivative), so the
#   observed order oscillates (the kinks move relative to the nodes) around ~1.8.
# Not covered: the k-production limiter min(P, 20 beta* rho omega k). Where it is active P_k
#   no longer depends on du/dy, the manufactured problems we tried became ill-conditioned and
#   Newton did not converge on coarse grids. It is inactive in the channel solutions anyway.
MMS_SMOOTH = dict(mu=0.01, U0=15.0, K0=0.5, A=4.0, W1=20.0, WA=200.0)
MMS_LIMITER = dict(mu=0.05, U0=30.0, K0=3.0, A=8.0, W1=5.0, WA=200.0)
MMS = MMS_SMOOTH


def mms_fields(y, p=MMS):
    """(u, u', k, k', omega, omega') of the manufactured solution; complex-safe."""
    a = 0.5 * math.pi
    s, c = np.sin(a * y), np.cos(a * y)
    u = p["U0"] * s
    du = p["U0"] * a * c
    k = p["K0"] * s * s * (1.0 + p["A"] * c * c)
    # d/dy[s^2 (1 + A c^2)] with ds/dy = a c, dc/dy = -a s
    dk = p["K0"] * (2.0 * a * s * c * (1.0 + p["A"] * c * c) - 2.0 * p["A"] * a * s**3 * c)
    w = p["W1"] + p["WA"] * c * c
    dw = -2.0 * p["WA"] * a * c * s
    return u, du, k, dk, w, dw


def _mms_closure_fluxes(yy, p):
    u, du, k, dk, w, dw = mms_fields(yy, p)
    c = sc.sst_closure(1.0, k, w, p["mu"], yy, du, dk, dw)
    fl = ((p["mu"] + c["mut"]) * du,
          (p["mu"] + c["sigma_k"] * c["mut"]) * dk,
          (p["mu"] + c["sigma_w"] * c["mut"]) * dw)
    return fl, c


def _mms_point_sources(yy, p):
    _, c = _mms_closure_fluxes(yy, p)
    return (np.zeros_like(np.real(c["P_k"])), np.real(c["P_k"] - c["D_k"]),
            np.real(c["P_w"] - c["D_w"] + c["CD_w"])), c


def mms_continuous_operator(y, p=MMS):
    """Pointwise L_v(exact)(y) for v = u, k, omega: d/dy(Gamma phi') + sources.

    The flux derivative is taken by complex step in y, exact to rounding for these analytic
    fields (the closure's min/max branches compare real parts)."""
    h = 1e-30
    yc = np.asarray(y, dtype=float) + 1j * h
    fl, _ = _mms_closure_fluxes(yc, p)
    dfl = [np.imag(f) / h for f in fl]
    (s0, s1, s2), c = _mms_point_sources(np.asarray(y, dtype=float), p)
    return dfl[0] + s0, dfl[1] + s1, dfl[2] + s2, c


_GAUSS_X, _GAUSS_W = np.polynomial.legendre.leggauss(4)


def mms_cell_averaged_operator(y, p=MMS, subintervals=8):
    """Control-volume average of L_v(exact) over each unknown node's CV [y_{i-1/2}, y_{i+1/2}]
    (half cell [y_{n-1/2}, 1] at the symmetry node): the flux part is exact,
    (F(y_{i+1/2}) - F(y_{i-1/2}))/V_i, and the point sources are averaged with composite
    4-point Gauss. This is the source a finite-volume scheme is consistent with; unlike the
    pointwise source it has no O(1) truncation error next to the kinks that the closure's
    min/max branches put into the manufactured flux derivative."""
    y = np.asarray(y, dtype=float)
    yf = 0.5 * (y[1:] + y[:-1])  # faces i+1/2, i = 0..n-1
    lo = yf  # CV of node i (1..n) starts at face i-1/2 = yf[i-1]
    hi = np.concatenate([yf[1:], [1.0]])
    fl_lo, _ = _mms_closure_fluxes(lo, p)
    fl_hi, _ = _mms_closure_fluxes(hi, p)
    fl_hi = [np.where(np.arange(len(hi)) == len(hi) - 1, 0.0, f) for f in fl_hi]  # symmetry
    vol = hi - lo
    out = []
    edges = lo[:, None] + (hi - lo)[:, None] * np.linspace(0.0, 1.0, subintervals + 1)[None, :]
    a, b = edges[:, :-1], edges[:, 1:]
    pts = 0.5 * (a + b)[..., None] + 0.5 * (b - a)[..., None] * _GAUSS_X
    wts = 0.5 * (b - a)[..., None] * _GAUSS_W
    srcs, _ = _mms_point_sources(pts.reshape(-1), p)
    for v in range(3):
        avg = np.sum(srcs[v].reshape(pts.shape) * wts, axis=(1, 2)) / vol
        out.append((fl_hi[v] - fl_lo[v]) / vol + avg)
    return out


def mms_problem(n, stretch=2.0, p=MMS, cell_average=True):
    y = sc.make_grid(n, stretch)
    if cell_average:
        lu, lk, lw = mms_cell_averaged_operator(y, p)
    else:
        lu, lk, lw, _ = mms_continuous_operator(y[1:], p)
    src = np.column_stack([-lu, -lk, -lw])
    w_wall = mms_fields(0.0, p)[4]
    return sc.Problem(y=y, mu=p["mu"], omega_wall=float(w_wall), force=0.0, source=src)


def mms_solve(n, stretch=2.0, p=MMS, cell_average=True):
    prob = mms_problem(n, stretch, p, cell_average)
    y = prob.y
    u, _, k, _, w, _ = mms_fields(y[1:], p)
    exact = np.column_stack([u, k, np.log(w)])
    # Pure Newton from the sampled exact solution: MMS measures the discretisation error of the
    # discrete solution nearest the manufactured one. (With the manufactured sources fixed, the
    # forced steady state need not be dynamically stable, so a pseudo-time transient may drift
    # to another steady branch; that says nothing about the discretisation.)
    x, info = sc.newton_solve(prob, exact.copy(), cfl0=np.inf)
    err = dict(
        u=float(np.max(np.abs(x[:, 0] - u)) / np.max(np.abs(u))),
        k=float(np.max(np.abs(x[:, 1] - k)) / np.max(np.abs(k))),
        omega=float(np.max(np.abs(np.exp(x[:, 2]) - w)) / np.max(np.abs(w))),
    )
    return err, info


def mms_study(levels=(16, 32, 64, 128, 256, 512, 1024), stretch=2.0, p=MMS, cell_average=True):
    """Returns rows (n, h_max, err_u, err_k, err_w, converged) and observed rates."""
    rows = []
    for n in levels:
        err, info = mms_solve(n, stretch, p, cell_average)
        h = float(np.max(np.diff(sc.make_grid(n, stretch))))
        rows.append((n, h, err["u"], err["k"], err["omega"], info.converged))
    rates = []
    for a, b in zip(rows[:-1], rows[1:]):
        r = math.log(b[0] / a[0])
        rates.append(tuple(math.log(a[i] / b[i]) / r for i in (2, 3, 4)))
    return rows, rates


def mms_branch_coverage(n=512, stretch=2.0, p=MMS):
    """Fractions of nodes where each closure branch is active for the manufactured fields."""
    y = sc.make_grid(n, stretch)[1:]
    _, _, _, c = mms_continuous_operator(y, p)
    F1 = np.real(c["F1"])
    return dict(
        F1_min=float(F1.min()), F1_max=float(F1.max()),
        limiter_fraction=float(np.mean(c["limiter_active"])),
        cd_floor_fraction=float(np.mean(c["cd_floored"])),
        production_limited_fraction=float(np.mean(c["production_limited"])),
    )


def format_mms_table(rows, rates):
    lines = ["     n     h_max       err_u       err_k   err_omega   rate_u rate_k rate_w"]
    for i, r in enumerate(rows):
        rt = "" if i == 0 else "   %5.2f  %5.2f  %5.2f" % rates[i - 1]
        lines.append(f"{r[0]:6d}  {r[1]:.3e}  {r[2]:.3e}  {r[3]:.3e}  {r[4]:.3e}{rt}")
    return "\n".join(lines)


# --------------------------------------------------------------------------------------
# physics checks on channel solutions
# --------------------------------------------------------------------------------------
def total_shear_errors(sol):
    """(face identity error, nodal identity error): max |(mu+mu_t)du/dy/tau_w - (1-y)|."""
    face = float(np.max(np.abs(sol.face_shear - (1.0 - sol.y_face))))
    nodal = float(np.max(np.abs(sol.total_shear - (1.0 - sol.y))))
    return face, nodal


def fit_log_law(sol, yplus_min=30.0, yplus_max_frac=0.2):
    """Least-squares u+ = ln(y+)/kappa + B over yplus_min <= y+ <= yplus_max_frac Re_tau."""
    m = (sol.y_plus >= yplus_min) & (sol.y_plus <= yplus_max_frac * sol.re_tau)
    slope, intercept = np.polyfit(np.log(sol.y_plus[m]), sol.u[m], 1)
    return 1.0 / slope, intercept, int(m.sum())


def near_wall_omega_ratio(sol, yplus_max=1.0):
    """omega / (6 nu/(beta1 (y + y0)^2)) with y0 = sqrt(6 nu/(beta1 omega_wall)), for
    0 < y+ <= yplus_max; also omega / (6 nu/(beta1 y^2)) (the singular-limit form)."""
    nu = sol.nu_wall
    y0 = math.sqrt(6.0 * nu / (sc.BETA1 * sol.omega_wall))
    m = (sol.y_plus > 0.0) & (sol.y_plus <= yplus_max)
    y = sol.y[m]
    shifted = sol.omega[m] / (6.0 * nu / (sc.BETA1 * (y + y0) ** 2))
    singular = sol.omega[m] / (6.0 * nu / (sc.BETA1 * y**2))
    return sol.y_plus[m], shifted, singular, y0 / nu


def omega_wall_sensitivity(re_tau, delta_d1_plus_values=(3.0, 1.0, 0.3, 0.1, 0.03, 0.01),
                           n=4000, factor=10.0):
    """cf(Delta_d1+) and the relative cf change when omega_wall is multiplied by `factor`."""
    rows = []
    for d in delta_d1_plus_values:
        a = sc.solve_channel(re_tau, n=n, delta_d1_plus=d)
        b = sc.solve_channel(re_tau, n=n, omega_wall=factor * a.omega_wall)
        rows.append((d, a.omega_wall_plus, a.cf, b.cf, b.cf / a.cf - 1.0))
    fine = sc.solve_channel(re_tau, n=n, omega_wall_menter=True)
    return rows, fine


# --------------------------------------------------------------------------------------
# pointwise cross-check against the C++ closure (SSTFrozenMeanModel)
# --------------------------------------------------------------------------------------
CLOSURE_SNAPSHOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tests", "data",
                                "sst_closure_1d_cpp.csv")
# CSV column -> key of sc.sst_closure(); the SST (STRESS) columns are compared with the same
# Python values, since P = tau_ij du_i/dx_j = mu_t Omega^2 in 1D.
CLOSURE_COLUMNS = dict(
    k_bar="k_bar", F1="F1", F2="F2", sigma_k="sigma_k", sigma_w="sigma_w", beta="beta",
    gamma="gamma", mu_t="mut", P_raw="P_raw", P_k="P_k", D_k="D_k", P_w="P_w", D_w="D_w",
    CD_w="CD_w", CD_kw="CD_kw", P_raw_stress="P_raw", P_k_stress="P_k", P_w_stress="P_w")
CLOSURE_FLAGS = dict(limiter_active="limiter_active", production_limited="production_limited",
                     k_clipped="k_clipped")


def read_closure_snapshot(path=CLOSURE_SNAPSHOT):
    """dict column -> array (the 'case' column as a string array)."""
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip() and not ln.startswith("#")]
    header = lines[0].split(",")
    rows = [ln.split(",") for ln in lines[1:]]
    out = {}
    for j, name in enumerate(header):
        col = [r[j] for r in rows]
        out[name] = np.array(col) if name == "case" else np.array([float(v) for v in col])
    return out


def closure_crosscheck(path=CLOSURE_SNAPSHOT):
    """Evaluate the Python closure on the snapshot's inputs.

    Returns (rel, flags, snap, py): rel[column] = per-row |py - cpp| / |cpp| (0 where both are
    0), flags[column] = number of rows whose boolean flag differs."""
    snap = read_closure_snapshot(path)
    py = sc.sst_closure(snap["rho"], snap["k"], snap["omega"], snap["mu"], snap["d"],
                        snap["dudy"], snap["dkdy"], snap["dwdy"])
    rel = {}
    for col, key in CLOSURE_COLUMNS.items():
        a = np.asarray(np.real(py[key]), dtype=float) * np.ones_like(snap[col])
        b = snap[col]
        diff = np.abs(a - b)
        rel[col] = np.where(diff == 0.0, 0.0, diff / np.maximum(np.abs(b), 1e-300))
    flags = {col: int(np.sum(np.asarray(py[key], dtype=bool) != (snap[col] != 0.0)))
             for col, key in CLOSURE_FLAGS.items()}
    return rel, flags, snap, py
