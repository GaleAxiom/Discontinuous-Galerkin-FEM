#!/usr/bin/env python3
"""Verification of the 1D SST plane Couette reference (tools/sst_couette_1d.py), W15.

Standalone (`python tools/tests/test_sst_couette_1d.py`) or pytest. numpy only, ~10 s.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import sst_channel_1d as sc  # noqa: E402
import sst_couette_1d as scc  # noqa: E402


def test_constant_total_shear():
    """Discrete face shear flux (mu+mu_t) du/dy = tau_w to round-off; antisymmetry U_w = 2 u_c."""
    for compressible in (False, True):
        sol = scc.solve_couette(180.0, n=1000, compressible=compressible, mach=0.1)
        dev = float(np.max(np.abs(sol.face_shear - 1.0)))
        nodal = float(np.max(np.abs(sol.total_shear[1:] - 1.0)))
        print(f"  compressible={compressible}: U_w+ {sol.u_wall:.6f}  face shear dev {dev:.2e}"
              f"  nodal dev {nodal:.2e}  max mu_t/mu {sol.mut_over_mu.max():.2f}")
        assert sol.newton.converged and dev < 1e-10
        assert nodal < 1e-2 and sol.mut_over_mu.max() > 10.0
        assert abs(sol.u_wall - 2.0 * sol.u_centre_plus) < 1e-12


def test_laminar_limit_linear_profile():
    """k = 0 is an exact solution (mu_t = 0): u = tau_w y/mu, U_w = 2 Re_tau, to round-off."""
    re_tau, n = 50.0, 200
    y = sc.make_grid(n, 3.5)
    ow = sc.omega_wall_from_delta_d1(sc.DEFAULT_DELTA_D1_PLUS / re_tau, 1.0 / re_tau)
    x0 = sc.initial_guess(y, re_tau, ow, 3)
    x0[:, 1] = 0.0
    sol = scc.solve_couette(re_tau, n=n, x0=x0)
    err = float(np.max(np.abs(sol.u - re_tau * sol.y))) / re_tau
    print(f"  max |mu_t/mu| {np.abs(sol.mut_over_mu).max():.1e}  linear-profile error {err:.2e}"
          f"  U_w {sol.u_wall:.12g}")
    assert sol.newton.converged and np.abs(sol.mut_over_mu).max() < 1e-200
    assert err < 1e-12 and abs(sol.u_wall - 2.0 * re_tau) < 1e-9


def _run_all():
    tests = [(k, v) for k, v in globals().items() if k.startswith("test_") and callable(v)]
    failed = 0
    for name, fn in tests:
        print(f"\n=== {name}")
        try:
            fn()
            print("PASS")
        except AssertionError as e:
            failed += 1
            print(f"FAIL: {e!r}")
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    return failed


if __name__ == "__main__":
    sys.exit(1 if _run_all() else 0)
