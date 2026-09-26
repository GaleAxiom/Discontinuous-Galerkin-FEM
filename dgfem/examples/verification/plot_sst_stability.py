#!/usr/bin/env python3
"""Plot sst_stability_study results: measured dt_crit vs mu_t, before vs after, with estimates.

Usage: plot_sst_stability.py <before/dt_crit.csv> <after/dt_crit.csv> <out.png>

One panel per (h, p). Markers: measured dt_crit (before: orange squares, after: blue circles).
Lines: laminar-form estimate 1/(acoustic + viscous + source) with mu+mu_t (grey dashed, the
harness's analytic column) and SSTCoupledSolver::max_stable_dt at cfl = 1 (grey solid, after
CSV only). Both axes logarithmic.
"""

import csv
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE = "#2a78d6"
ORANGE = "#eb6834"
GREY = "#52514e"
GRID = "#e4e3df"


def load(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def select(rows, dx, order):
    out = [r for r in rows if float(r["dx"]) == dx and int(r["order"]) == order]
    return sorted(out, key=lambda r: float(r["mu_t"]))


def column(rows, name):
    return [float(r[name]) for r in rows]


def main():
    before, after, out_png = load(sys.argv[1]), load(sys.argv[2]), sys.argv[3]
    keys = sorted({(float(r["dx"]), int(r["order"])) for r in after}, key=lambda k: (-k[0], k[1]))
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), sharex=True)
    for ax, (dx, order) in zip(axes.flat, keys):
        b, a = select(before, dx, order), select(after, dx, order)
        ax.plot(column(a, "mu_t"), column(a, "dt_estimate"), color=GREY, lw=1.5, ls="--",
                label="estimate, laminar form (mu+mu_t)")
        solver = [r for r in a if r["dt_solver_estimate"] not in ("nan", "")]
        if solver:
            ax.plot(column(solver, "mu_t"), column(solver, "dt_solver_estimate"), color=GREY,
                    lw=2, label="SSTCoupledSolver::max_stable_dt (cfl 1)")
        ax.plot(column(b, "mu_t"), column(b, "dt_crit"), color=ORANGE, lw=2, marker="s", ms=8,
                label="measured dt_crit, before")
        ax.plot(column(a, "mu_t"), column(a, "dt_crit"), color=BLUE, lw=2, marker="o", ms=8,
                label="measured dt_crit, after")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(f"h = {dx:g}, p = {order}", fontsize=11)
        ax.grid(True, which="major", color=GRID, lw=0.8)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("mu_t = rho k0 / omega0  (mu = 1e-3)")
    for ax in axes[:, 0]:
        ax.set_ylabel("SSPRK3 dt")
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False)
    fig.suptitle("Coupled SST explicit stability limit, decaying-turbulence state", fontsize=12)
    fig.tight_layout(rect=(0, 0.07, 1, 0.96))
    fig.savefig(out_png, dpi=150)
    print(f"wrote {out_png}")


if __name__ == "__main__":
    main()
