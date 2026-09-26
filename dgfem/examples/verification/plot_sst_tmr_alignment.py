#!/usr/bin/env python3
"""Before/after plot for the TMR SST alignment driver (sst_tmr_alignment).

Usage: plot_sst_tmr_alignment.py <verification_dir> [x_station]

Reads <dir>/before/sst_tmr_alignment.csv and <dir>/after/sst_tmr_alignment_{SST,SST-Vm}.csv
(whichever exist) and writes <dir>/sst_tmr_alignment.png: profiles along y at one x station
of the raw and limited k production, the omega production, the net k/omega sources, F1 and
mu_t/mu, plus the limiter-active region over the whole (x, y) field for each run.
"""

import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def load(path):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    return {key: np.array([float(r[key]) for r in rows]) for key in rows[0]}


def main():
    root = sys.argv[1]
    x_station = float(sys.argv[2]) if len(sys.argv) > 2 else 0.75
    runs = []
    for label, rel in (
        ("before", "before/sst_tmr_alignment.csv"),
        ("after SST", "after/sst_tmr_alignment_SST.csv"),
        ("after SST-Vm", "after/sst_tmr_alignment_SST-Vm.csv"),
    ):
        path = os.path.join(root, rel)
        if os.path.exists(path):
            runs.append((label, load(path)))
    if not runs:
        raise SystemExit("no CSV found under " + root)

    panels = [
        ("P_raw", "raw production P"),
        ("P_k", "k production (limited)"),
        ("P_omega", "omega production"),
        ("S_k", "net k source"),
        ("S_omega", "net omega source"),
        ("F1", "F1"),
        ("mu_t_over_mu", "mu_t / mu"),
        ("P_ratio", "P / (beta* rho k omega)"),
    ]
    styles = {"before": "k-", "after SST": "C0--", "after SST-Vm": "C3:"}
    fig, axes = plt.subplots(3, 4, figsize=(17, 11))
    for ax, (key, title) in zip(axes.flat[:8], panels):
        window = (0.0, 1.0) if key in ("F1", "mu_t_over_mu") else (0.3, 0.7)
        lo, hi = np.inf, -np.inf
        for label, data in runs:
            xs = np.unique(data["x"])
            xi = xs[np.argmin(np.abs(xs - x_station))]
            mask = np.isclose(data["x"], xi)
            y, f = data["y"][mask], data[key][mask]
            ax.plot(y, f, styles[label], lw=1.6, label=label)
            inside = (y >= window[0]) & (y <= window[1])
            lo, hi = min(lo, f[inside].min()), max(hi, f[inside].max())
        pad = 0.05 * (hi - lo if hi > lo else 1.0)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_xlim(*window)
        ax.set_title(f"{title} at x={x_station:g}")
        ax.set_xlabel("y")
        ax.grid(alpha=0.3)
    axes.flat[7].axhline(10.0, color="0.5", lw=0.8)
    axes.flat[7].axhline(20.0, color="0.5", lw=0.8)
    axes.flat[0].legend()

    for ax, (label, data) in zip(axes.flat[8:], runs):
        xs = np.unique(data["x"])
        ys = np.unique(data["y"])
        active = data["limiter_active"].reshape(len(ys), len(xs))
        ax.pcolormesh(xs, ys, active, shading="auto", cmap="Greys", vmin=0, vmax=1)
        ax.set_ylim(0.3, 0.7)
        ax.set_title(f"limiter active ({label}): {int(active.sum())} pts")
        ax.set_xlabel("x  (shear amplitude a = 0.25 + 2x)")
        ax.set_ylabel("y")
    for ax in axes.flat[8 + len(runs):]:
        ax.axis("off")
    fig.tight_layout()
    out = os.path.join(root, "sst_tmr_alignment.png")
    fig.savefig(out, dpi=110)
    print("wrote", out)


if __name__ == "__main__":
    main()
