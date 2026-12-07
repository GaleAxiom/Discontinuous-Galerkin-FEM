#!/usr/bin/env python3
"""Verification of the 1D SA-neg channel / Couette reference (tools/sa_channel_1d.py).

Standalone (`python tools/tests/test_sa_channel_1d.py`) or pytest. numpy only, a few seconds.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import sa_channel_1d as sa  # noqa: E402


def test_constants_match_cpp_defaults():
    assert sa.CB1 == 0.1355 and sa.CB2 == 0.622 and sa.KAPPA == 0.41
    assert abs(sa.SIGMA - 2.0 / 3.0) < 1e-15 and sa.CW2 == 0.3 and sa.CW3 == 2.0
    assert sa.CV1 == 7.1 and sa.CN1 == 16.0 and sa.CV2 == 0.7 and sa.CV3 == 0.9
    assert abs(sa.CW1 - (0.1355 / 0.41**2 + 1.622 * 1.5)) < 1e-14


def test_closure_log_layer_equilibrium():
    """nu~ = kappa y, du/dy = 1/(kappa y) (chi >> 1): r = 1, fw = 1, P - D + (cb2/sigma)
    (dnu~/dy)^2 + (1/sigma) d/dy(nu~ dnu~/dy) = 0 (SA log-layer calibration)."""
    nu, yv = 1e-8, np.array([0.1, 0.2])
    c = sa.sa_neg_closure(sa.KAPPA * yv, nu, yv, 1.0 / (sa.KAPPA * yv))
    assert np.allclose(c["r"], 1.0, atol=1e-6) and np.allclose(c["fw"], 1.0, atol=1e-6)
    bal = c["P"] - c["D"] + (1.0 + sa.CB2) / sa.SIGMA * sa.KAPPA**2
    assert np.max(np.abs(bal)) < 1e-6


def test_negative_branch():
    c = sa.sa_neg_closure(np.array([-1e-3]), 1e-3, np.array([0.1]), np.array([2.0]))
    assert c["nut"][0] == 0.0
    assert abs(c["P"][0] - sa.CB1 * (1 - sa.CT3) * 2.0 * -1e-3) < 1e-18
    assert abs(c["D"][0] + sa.CW1 * 1e-4) < 1e-18
    assert abs(c["fn"][0] - (16.0 - 1.0) / (16.0 + 1.0)) < 1e-14


def test_channel_converges_and_tau_w_balance():
    sol = sa.solve_channel(180.0, n=500)
    assert sol.newton.converged
    # discrete face shear (nu+nu_t) du/dy = tau_w (1 - y/delta) exactly; wall gradient ~ tau_w
    assert np.max(np.abs(sol.face_shear - (1.0 - sol.y_face))) < 1e-10
    assert abs(sol.tau_w_wall_gradient - 1.0) < 1e-3
    assert 17.5 < sol.u_centre_plus < 19.5 and 15.0 < sol.U_b < 17.0
    assert abs(sol.u_plus_at(1.0) - 1.0) < 0.01  # viscous sublayer u+ = y+


def test_grid_independence():
    a = sa.solve_channel(180.0, n=400)
    b = sa.solve_channel(180.0, n=1600)
    assert abs(a.u_centre_plus - b.u_centre_plus) < 5e-3
    assert abs(a.U_b - b.U_b) < 5e-3


def test_log_law_fit():
    sol = sa.solve_channel(2000.0, n=800)
    m = (sol.y_plus > 50) & (sol.y_plus < 300)
    slope, B = np.polyfit(np.log(sol.y_plus[m]), sol.u[m], 1)
    print(f"  kappa_fit {1 / slope:.4f}  B {B:.3f}")
    assert sol.newton.converged and abs(1 / slope - 0.41) < 0.015 and abs(B - 5.0) < 0.4


def test_couette_linear_stress():
    """Couette: (nu+nu_t) du/dy = tau_w constant (discrete identity), U_w = 2 u_c."""
    sol = sa.solve_couette(180.0, n=500)
    assert sol.newton.converged
    assert np.max(np.abs(sol.face_shear - 1.0)) < 1e-10
    assert np.max(np.abs(sol.total_shear[1:] - 1.0)) < 1e-2
    assert abs(sol.u_wall - 2.0 * sol.u_centre_plus) < 1e-12
    assert sol.nu_t_over_nu.max() > 10.0


def test_csv_columns(tmp_path=None):
    import tempfile
    sol = sa.solve_channel(180.0, n=200)
    d = tmp_path or tempfile.mkdtemp()
    p = os.path.join(str(d), "sa.csv")
    sa.write_csv(sol, p)
    lines = [ln for ln in open(p) if not ln.startswith("#")]
    assert lines[0].strip().split(",") == sa.CSV_COLUMNS
    data = np.loadtxt(lines[1:], delimiter=",")
    assert data.shape == (201, len(sa.CSV_COLUMNS))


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
