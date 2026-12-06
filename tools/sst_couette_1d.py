#!/usr/bin/env python3
"""Exact 1D reference solver: turbulent plane Couette flow, TMR k-omega SST (W15).

Walls at y = 0 (at rest) and y = 2 delta (moving at U_w), no body force, no pressure gradient,
isothermal walls. Uses the closure, discretisation, D6 wall omega and Newton/PTC of
tools/sst_channel_1d.py unchanged (solve_channel(case="couette"), see the Couette paragraph of
that module's docstring): the half gap 0 <= y <= delta is solved with the antisymmetry
u(2 delta - y) = U_w - u(y), i.e. a prescribed centreline shear flux tau_w and u(delta) free.

Units as for the channel: delta = 1, u_tau = 1, rho_w = 1, mu = 1/Re_tau, so tau_w = 1 and the
total shear (mu+mu_t) du/dy = tau_w is constant across the gap; U_w = 2 u(delta) is an output.
--compressible --mach M sets T_w so that the WALL Mach number U_w/sqrt(gamma T_w) = M.
The CSV has the channel CSV columns (half gap), header keys U_w_plus, mach_wall, T_w.
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sst_channel_1d as sc  # noqa: E402


def solve_couette(re_tau: float = 180.0, **kw) -> sc.ChannelSolution:
    """Solve plane Couette (half gap). Keyword arguments as sst_channel_1d.solve_channel."""
    return sc.solve_channel(re_tau, case="couette", **kw)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--re-tau", type=float, default=180.0)
    ap.add_argument("--n", type=int, default=4000, help="grid intervals (even)")
    ap.add_argument("--stretch", type=float, default=3.5, help="tanh clustering parameter")
    ap.add_argument("--delta-d1-plus", type=float, default=sc.DEFAULT_DELTA_D1_PLUS,
                    help="Delta_d1 in wall units (D6)")
    ap.add_argument("--compressible", action="store_true")
    ap.add_argument("--mach", type=float, default=0.1, help="wall Mach U_w/sqrt(gamma T_w)")
    ap.add_argument("--out", type=str, default=None, help="CSV output path")
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args(argv)
    sol = solve_couette(a.re_tau, n=a.n, stretch=a.stretch, delta_d1_plus=a.delta_d1_plus,
                        compressible=a.compressible, mach=a.mach, verbose=a.verbose)
    for line in sol.header_lines():
        print(line)
    r = sol.limiter_ratio
    print("mu_t limiter ratio Omega F2/(a1 omega) vs y+ (1 = switch):")
    for yp in (1, 5, 10, 20, 30, 50, 70, 100, 130, 160, 180):
        i = int(np.argmin(np.abs(sol.y_plus - yp)))
        print(f"  y+ {sol.y_plus[i]:7.2f}  ratio {r[i]:.4f}  F2 {sol.F2[i]:.4f}")
    if a.out:
        sc.write_csv(sol, a.out)
        print(f"wrote {a.out}")
    return 0 if sol.newton.converged else 1


if __name__ == "__main__":
    sys.exit(main())
