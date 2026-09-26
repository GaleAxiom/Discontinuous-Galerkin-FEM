#!/usr/bin/env python3
"""Verification of the 1D SST channel reference (tools/sst_channel_1d.py).

Runs with pytest (`python -m pytest tools/tests/test_sst_channel_1d.py -s`) or standalone
(`python tools/tests/test_sst_channel_1d.py`), which prints every table. numpy only.
Total runtime: about 1-2 minutes on one core.

Physics numbers (log-law kappa/B, omega_wall sensitivity, compressibility effect) are
REPORTED; the asserts only guard the numerics (convergence rates, identities, tolerances)
and loose sanity bounds.
"""

from __future__ import annotations

import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.dirname(HERE)
REPO = os.path.dirname(TOOLS)
sys.path.insert(0, TOOLS)

import sst_channel_1d as sc  # noqa: E402
import sst_channel_1d_verify as sv  # noqa: E402

_CACHE = {}


def _solution(re_tau, **kw):
    key = (re_tau, tuple(sorted(kw.items())))
    if key not in _CACHE:
        _CACHE[key] = sc.solve_channel(re_tau, **kw)
    return _CACHE[key]


# --------------------------------------------------------------------------------------
# model constants: must match the C++ closure
# --------------------------------------------------------------------------------------
def test_constants_match_cpp_model():
    hpp = os.path.join(REPO, "dgfem/include/dgfem/turbulence/sst_frozen_mean_model.hpp")
    text = open(hpp).read()

    def cpp(name):
        m = re.search(name + r"\(\) noexcept \{ return ([0-9.eE+-]+); \}", text)
        assert m, name
        return float(m.group(1))

    pairs = dict(beta_star=sc.BETA_STAR, a1=sc.A1, sigma_k_inner=sc.SIGMA_K1,
                 sigma_k_outer=sc.SIGMA_K2, sigma_omega_inner=sc.SIGMA_W1,
                 sigma_omega_outer=sc.SIGMA_W2, beta_inner=sc.BETA1, beta_outer=sc.BETA2,
                 kappa=sc.KAPPA, production_limiter_factor=sc.PRODUCTION_LIMITER,
                 sqrt_beta_star=sc.SQRT_BETA_STAR)
    for name, val in pairs.items():
        assert cpp(name) == val, (name, cpp(name), val)
    assert abs(sc.GAMMA1 - 0.5531666666666667) < 1e-15
    assert abs(sc.GAMMA2 - 0.4403546666666667) < 1e-15
    # the C++ closure evaluates gamma the same way (beta/beta* - sigma_w kappa^2/sqrt(beta*))
    assert "beta_inner() / beta_star() -" in text and "beta_outer() / beta_star() -" in text
    src = open(os.path.join(REPO, "dgfem/src/turbulence/sst_frozen_mean_model.cpp")).read()
    assert "1.0e-20" in src  # CDkw floor
    print(f"gamma1 = {sc.GAMMA1:.10f}, gamma2 = {sc.GAMMA2:.10f} (constants match the C++ header)")


# --------------------------------------------------------------------------------------
# numerics of the solver
# --------------------------------------------------------------------------------------
def test_jacobian_matches_finite_differences():
    y = sc.make_grid(20, 3.0)
    re_tau = 180.0
    ow = sc.omega_wall_from_delta_d1(1.0 / re_tau, 1.0 / re_tau)
    for comp in (False, True):
        prob = sc.Problem(y=y, mu=1.0 / re_tau, omega_wall=ow, compressible=comp, t_wall=500.0)
        x = sc.initial_guess(y, re_tau, ow, prob.nv)
        if comp:
            x[:, 3] = 1.0 + 0.01 * y[1:] * (2.0 - y[1:])
        J = sc.jacobian_blocks_to_dense(*sc.jacobian_blocks(prob, x))
        n, nv = x.shape
        r0 = sc.residual(prob, x).ravel()
        Jf = np.zeros_like(J)
        for j in range(n * nv):
            xp = x.copy().ravel()
            h = 1e-7 * max(1.0, abs(xp[j]))
            xp[j] += h
            Jf[:, j] = (sc.residual(prob, xp.reshape(n, nv)).ravel() - r0) / h
        rel = np.max(np.abs(J - Jf)) / np.max(np.abs(J))
        print(f"complex-step vs forward-difference Jacobian (compressible={comp}): {rel:.2e}")
        assert rel < 1e-5
        rhs = np.random.default_rng(0).random(n * nv)
        xs = sc.block_tridiagonal_solve(*sc.jacobian_blocks(prob, x),
                                        rhs.reshape(n // 2, 2 * nv)).ravel()
        assert np.max(np.abs(xs - np.linalg.solve(J, rhs))) < 1e-10 * np.max(np.abs(xs))


def test_mms_smooth_second_order():
    cov = sv.mms_branch_coverage(512, 2.0, sv.MMS_SMOOTH)
    rows, rates = sv.mms_study((16, 32, 64, 128, 256, 512, 1024), 2.0, sv.MMS_SMOOTH)
    print("MMS (smooth set, cell-averaged sources), max-norm relative errors:")
    print("branch coverage:", {k: round(v, 4) for k, v in cov.items()})
    print(sv.format_mms_table(rows, rates))
    assert all(r[5] for r in rows)
    assert cov["F1_min"] < 0.01 and cov["F1_max"] > 0.99 and 0.2 < cov["cd_floor_fraction"] < 0.9
    for rt in rates[-3:]:
        assert all(abs(x - 2.0) < 0.05 for x in rt), rt


def test_mms_limiter_branch():
    cov = sv.mms_branch_coverage(512, 2.0, sv.MMS_LIMITER)
    levels = (16, 32, 64, 128, 256, 512, 1024, 2048)
    rows, rates = sv.mms_study(levels, 2.0, sv.MMS_LIMITER)
    print("MMS (mu_t-limiter set, cell-averaged sources), max-norm relative errors:")
    print("branch coverage:", {k: round(v, 4) for k, v in cov.items()})
    print(sv.format_mms_table(rows, rates))
    overall = [math.log(rows[0][i] / rows[-1][i]) / math.log(levels[-1] / levels[0])
               for i in (2, 3, 4)]
    print("overall rate 16 -> 2048 (u, k, omega): " + ", ".join(f"{x:.2f}" for x in overall))
    assert all(r[5] for r in rows)
    assert cov["limiter_fraction"] > 0.15
    assert all(x > 1.6 for x in overall)


def test_total_shear_identity():
    for re_tau in (180.0, 550.0):
        sol = _solution(re_tau)
        face, nodal = sv.total_shear_errors(sol)
        print(f"Re_tau {re_tau:.0f}: total shear identity max error, discrete face fluxes "
              f"{face:.2e}, nodal 3-point gradient {nodal:.2e}; wall-gradient tau_w "
              f"{sol.tau_w_wall_gradient:.8f}")
        assert face < 1e-10
        assert nodal < 1e-3
        assert abs(sol.tau_w_wall_gradient - 1.0) < 1e-4


def test_grid_independence():
    for re_tau in (180.0, 550.0):
        a = _solution(re_tau, n=4000)
        b = _solution(re_tau, n=8000)
        c = _solution(re_tau, n=2000)
        d_ab = b.cf / a.cf - 1.0
        d_ca = a.cf / c.cf - 1.0
        print(f"Re_tau {re_tau:.0f}: cf(n=2000) {c.cf:.10e}, cf(4000) {a.cf:.10e}, "
              f"cf(8000) {b.cf:.10e}; rel diff 2000->4000 {d_ca:+.2e}, 4000->8000 {d_ab:+.2e}; "
              f"observed order {math.log(abs(d_ca / d_ab)) / math.log(2):.2f}")
        assert abs(d_ab) < 2e-6


def test_log_law_fit():
    """Report only: the fitted kappa/B depend strongly on the fit window at these Re_tau,
    because SST's buffer layer joins the log law slowly (see test_high_re_log_layer)."""
    for re_tau in (180.0, 550.0):
        for label, kw in (("Delta_d1+ = 1", {}), ("fine limit", dict(omega_wall_menter=True))):
            sol = _solution(re_tau, **kw)
            kappa, B, npts = sv.fit_log_law(sol)
            m = (sol.y_plus >= 30.0) & (sol.y_plus <= 0.2 * re_tau)
            b041 = float(np.mean(sol.u[m] - np.log(sol.y_plus[m]) / 0.41))
            print(f"Re_tau {re_tau:.0f} ({label}): fit over 30 <= y+ <= {0.2 * re_tau:.0f} "
                  f"({npts} pts): kappa = {kappa:.4f}, B = {B:.4f}; with kappa fixed at 0.41: "
                  f"B = {b041:.4f}")
            if re_tau == 550.0:
                assert 0.25 < kappa < 0.55 and 0.0 < B < 8.0


def test_high_re_log_layer():
    """Model property independent of any data: with dk/dy = 0 and P = eps the SST coefficient
    sets give kappa = 0.41 exactly for any F1, and k+ = 1/sqrt(beta*). Checked at
    Re_tau = 1e6 in 1e3 <= y+ <= 1e4 (y/delta <= 0.01)."""
    sol = _solution(1.0e6, n=8000, stretch=5.0, omega_wall_menter=True)
    xi = sol.y_plus * np.gradient(sol.u, sol.y_plus)
    print("Re_tau 1e6 (fine limit): y+, local kappa = 1/(y+ du+/dy+), B = u+ - ln(y+)/0.41, k+")
    for target in (30.0, 100.0, 300.0, 1e3, 3e3, 1e4, 3e4):
        i = int(np.argmin(np.abs(sol.y_plus - target)))
        print(f"  {sol.y_plus[i]:9.0f}  {1.0 / xi[i]:.4f}  {sol.u[i] - math.log(sol.y_plus[i]) / 0.41:.4f}"
              f"  {sol.k[i]:.4f}")
    m = (sol.y_plus >= 1e3) & (sol.y_plus <= 1e4)
    assert np.max(np.abs(1.0 / xi[m] - 0.41)) < 0.01
    assert np.max(np.abs(sol.k[m] - 1.0 / sc.SQRT_BETA_STAR)) < 0.05


def test_near_wall_omega():
    """omega -> 6 nu/(beta1 (y + y0)^2), y0 = sqrt(6 nu/(beta1 omega_wall)), when k -> 0."""
    for d, n, tol in ((0.1, 4000, 2e-3), (0.01, 16000, 1e-2)):
        sol = _solution(550.0, n=n, delta_d1_plus=d)
        yp, shifted, singular, y0p = sv.near_wall_omega_ratio(sol, yplus_max=1.0)
        print(f"Re_tau 550, Delta_d1+ = {d} (omega_wall+ = {sol.omega_wall_plus:.3g}, "
              f"y0+ = {y0p:.4f}, n = {n}, first y+ = {sol.y_plus[1]:.2e}):")
        print("      y+     omega/[6nu/(b1 (y+y0)^2)]   omega/[6nu/(b1 y^2)]")
        for target in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
            i = int(np.argmin(np.abs(yp - target)))
            print(f"  {yp[i]:8.4f}   {shifted[i]:.5f}                    {singular[i]:.5f}")
        m = yp <= 0.5
        print(f"  max |ratio - 1| for y+ <= 0.5: {np.max(np.abs(shifted[m] - 1.0)):.2e}")
        assert np.max(np.abs(shifted[m] - 1.0)) < tol
    fine = _solution(550.0, omega_wall_menter=True)
    yp, shifted, singular, y0p = sv.near_wall_omega_ratio(fine, yplus_max=1.0)
    # Menter's rule puts y0 = Delta_y1/sqrt(10) below the first node, so the first few cells do
    # not resolve omega; the singular form is checked where it is resolved.
    m0 = (yp >= 0.01) & (yp <= 0.1)
    m = (yp >= 0.1) & (yp <= 0.5)
    print(f"Menter wall value on the reference grid (omega_wall+ = {fine.omega_wall_plus:.3g}, "
          f"first y+ = {fine.y_plus[1]:.2e}): omega/[6nu/(b1 y^2)] in 0.01 <= y+ <= 0.1 within "
          f"[{singular[m0].min():.4f}, {singular[m0].max():.4f}], in 0.1 <= y+ <= 0.5 within "
          f"[{singular[m].min():.4f}, {singular[m].max():.4f}]")
    assert np.max(np.abs(singular[m] - 1.0)) < 0.05


def test_omega_wall_sensitivity():
    for re_tau in (180.0, 550.0):
        rows, fine = sv.omega_wall_sensitivity(re_tau, (3.0, 1.0, 0.3, 0.1), n=4000)
        print(f"Re_tau {re_tau:.0f}: cf vs Delta_d1+ (omega_wall = 10*6nu/(beta1 Delta_d1^2)); "
              f"fine limit (Menter, own grid) cf = {fine.cf:.8e}")
        print("  Delta_d1+  omega_wall+        cf      cf(omega_wall x10)  change   vs fine")
        for d, owp, cf, cf10, ch in rows:
            print(f"  {d:8.3f}  {owp:11.4g}  {cf:.6e}  {cf10:.6e}   {100 * ch:+6.3f}%  "
                  f"{100 * (cf / fine.cf - 1):+6.3f}%")
        changes = [abs(r[4]) for r in rows]
        assert all(a > b for a, b in zip(changes[:-1], changes[1:]))  # monotone in Delta_d1
        assert changes[-1] < 0.005  # Delta_d1+ = 0.1 meets the D6 target


def test_compressible_low_mach():
    for re_tau in (180.0, 550.0):
        inc = _solution(re_tau, n=2000)
        for mach in (0.1, 0.2):
            c = _solution(re_tau, n=2000, compressible=True, mach=mach)
            face, _ = sv.total_shear_errors(c)
            mb = c.U_b / math.sqrt(sc.GAS_GAMMA * c.t_wall)
            du = np.max(np.abs(c.u - inc.u))
            print(f"Re_tau {re_tau:.0f} M_b {mach}: cf {c.cf:.6e} vs const-prop {inc.cf:.6e} "
                  f"({100 * (c.cf / inc.cf - 1):+.3f}%), U_b+ {c.U_b:.5f} vs {inc.U_b:.5f}, "
                  f"max|du+| {du:.4f}, T_c/T_w {c.T[-1]:.5f}, rho_b/rho_w {c.rho_b:.5f}, "
                  f"shear identity {face:.1e}")
            assert c.newton.converged and abs(mb - mach) < 1e-10 and face < 1e-10
            assert abs(c.cf / inc.cf - 1.0) < 0.02


def test_interpolation_mirrors_centreline():
    sol = _solution(180.0, n=2000)
    yq = np.array([0.1, 0.5, 1.0, 1.5, 1.9])
    f = sc.interpolate_solution(sol, yq)
    assert np.allclose(f["u"][:2], f["u"][:-3:-1]) and np.allclose(f["k"][:2], f["k"][:-3:-1])
    assert abs(f["u"][2] - sol.u_centre_plus) < 1e-12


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
