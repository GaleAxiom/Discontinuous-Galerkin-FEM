#!/usr/bin/env python3
"""Plot the SST decaying-homogeneous-turbulence verification (sst_decaying_turbulence output).

Usage: python3 plot_sst_decay.py <out_dir>

Reads sst_decay_{inner,outer}_{ssprk3,point_implicit}.csv (and sst_decay_convergence.csv if
present) from <out_dir> and writes sst_decay.png there: k(t) and omega(t) on log-log axes, DG
domain means as markers, analytic solutions as lines, for both blending variants (F1 -> 1 with
beta1, F1 -> 0 with beta2), plus the relative errors and the temporal-convergence ladder.
Requires matplotlib (e.g. /opt/homebrew/bin/python3.13 on this machine).
"""

import csv
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BETA_STAR = 0.09
VARIANTS = [("inner", "F1 -> 1 (beta1 = 0.075)", "#1f77b4"),
            ("outer", "F1 -> 0 (beta2 = 0.0828)", "#d62728")]
INTEGRATORS = [("ssprk3", "SSPRK3", "o"), ("point_implicit", "point-implicit SSPRK3", "x")]


def read_csv(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    return {key: [float(row[key]) if row[key] not in ("nan", "") else float("nan")
                  for row in rows] for key in rows[0]} if rows else {}


def main():
    out_dir = sys.argv[1] if len(sys.argv) > 1 else "."
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    ax_k, ax_w, ax_err, ax_conv = axes.ravel()

    for variant, label, color in VARIANTS:
        for integrator, integ_label, marker in INTEGRATORS:
            path = os.path.join(out_dir, f"sst_decay_{variant}_{integrator}.csv")
            if not os.path.exists(path):
                continue
            data = read_csv(path)
            t = data["t"]
            # Log axes: drop t = 0; ~25 log-spaced markers so the analytic line stays visible.
            idx = [i for i in range(len(t)) if t[i] > 0.0]
            mk, next_t = [], 0.0
            for i in idx:
                if t[i] >= next_t:
                    mk.append(i)
                    next_t = t[i] * 10 ** (math.log10(t[idx[-1]] / t[idx[0]]) / 25.0)
            if integrator == "ssprk3":
                ax_k.plot([t[i] for i in idx], [data["k_exact"][i] for i in idx], "-",
                          color=color, lw=1.5, label=f"analytic, {label}")
                ax_w.plot([t[i] for i in idx], [data["omega_exact"][i] for i in idx], "-",
                          color=color, lw=1.5, label=f"analytic, {label}")
            ax_k.plot([t[i] for i in mk], [data["k_num"][i] for i in mk], marker, ls="none",
                      mfc="none" if marker == "o" else None, color=color, ms=6,
                      label=f"DG {integ_label}, {variant}")
            ax_w.plot([t[i] for i in mk], [data["omega_num"][i] for i in mk], marker, ls="none",
                      mfc="none" if marker == "o" else None, color=color, ms=6,
                      label=f"DG {integ_label}, {variant}")
            ax_err.semilogy([t[i] for i in idx], [abs(data["k_rel_error"][i]) + 1e-300 for i in idx],
                            "-" if integrator == "ssprk3" else "--", color=color,
                            label=f"|rel err k|, {integ_label}, {variant}")
            ax_err.semilogy([t[i] for i in idx],
                            [abs(data["omega_rel_error"][i]) + 1e-300 for i in idx],
                            ":" if integrator == "ssprk3" else "-.", color=color, alpha=0.7,
                            label=f"|rel err omega|, {integ_label}, {variant}")

    for ax, name in ((ax_k, "k"), (ax_w, "omega")):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("t")
        ax.set_ylabel(name)
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)
    ax_k.set_title("k(t) = k0 (1 + beta omega0 t)^(-beta*/beta)")
    ax_w.set_title("omega(t) = omega0 / (1 + beta omega0 t)")
    ax_err.set_xlabel("t")
    ax_err.set_ylabel("relative error of domain mean")
    ax_err.set_title("relative error vs analytic (base dt)")
    ax_err.grid(True, which="both", alpha=0.3)
    ax_err.legend(fontsize=6)

    conv_path = os.path.join(out_dir, "sst_decay_convergence.csv")
    if os.path.exists(conv_path):
        with open(conv_path, newline="") as handle:
            rows = list(csv.DictReader(handle))
        for variant, label, color in VARIANTS:
            for integrator, integ_label, marker in INTEGRATORS:
                sel = [r for r in rows if r["variant"] == variant and r["integrator"] == integrator]
                if not sel:
                    continue
                dt = [float(r["dt"]) for r in sel]
                ax_conv.loglog(dt, [abs(float(r["k_rel_error"])) for r in sel], marker + "-",
                               color=color, label=f"k, {integ_label}, {variant}")
                ax_conv.loglog(dt, [abs(float(r["omega_rel_error"])) for r in sel],
                               marker + "--", color=color, alpha=0.6,
                               label=f"omega, {integ_label}, {variant}")
        ref = [float(r["dt"]) for r in rows if r["variant"] == "inner"
               and r["integrator"] == "ssprk3"]
        if ref:
            e0 = abs(float([r for r in rows if r["variant"] == "inner"
                            and r["integrator"] == "ssprk3"][0]["k_rel_error"]))
            ax_conv.loglog(ref, [e0 * (d / ref[0]) ** 3 for d in ref], "k:", label="slope 3")
            e1 = abs(float([r for r in rows if r["variant"] == "inner"
                            and r["integrator"] == "point_implicit"][0]["k_rel_error"]))
            ax_conv.loglog(ref, [e1 * (d / ref[0]) ** 1 for d in ref], "k-.", label="slope 1")
        ax_conv.set_xlabel("dt")
        ax_conv.set_ylabel("|relative error| at t_final")
        ax_conv.set_title("temporal convergence at fixed t_final")
        ax_conv.grid(True, which="both", alpha=0.3)
        ax_conv.legend(fontsize=6)

    fig.suptitle("SST decaying homogeneous turbulence (uniform periodic state, (u,v) = (0.3,0.1))")
    fig.tight_layout()
    png = os.path.join(out_dir, "sst_decay.png")
    fig.savefig(png, dpi=130)
    print(f"wrote {png}")


if __name__ == "__main__":
    main()
