#!/usr/bin/env python3
"""Plot sst_freestream_r1 output: specific-scalar rates vs density, before vs after the R1 fix.

Usage: plot_sst_freestream_r1.py <before_dir> <after_dir> <out.png>

Rows: periodic / far-field mesh. Columns: dk/dt and d(phi5)/dt at every volume quadrature point,
plotted against the local density. The exact rates are uniform (horizontal grey line), so any
spread with rho is the inconsistency R1 removes.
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


def col(rows, name):
    return [float(r[name]) for r in rows]


def main():
    before_dir, after_dir, out_png = sys.argv[1], sys.argv[2], sys.argv[3]
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for row, case in enumerate(["periodic", "far_field"]):
        before = load(f"{before_dir}/{case}_points.csv")
        after = load(f"{after_dir}/{case}_points.csv")
        for c, (rate, exact, label) in enumerate(
            [("k_rate", "k_rate_exact", "dk/dt"), ("phi5_rate", "phi5_rate_exact", "d(omega)/dt")]
        ):
            ax = axes[row][c]
            ax.axhline(float(after[0][exact]), color=GREY, lw=1.5, ls="--", label="exact (uniform)")
            ax.plot(col(before, "rho"), col(before, rate), ls="none", marker="s", ms=8,
                    color=ORANGE, label="before (scalar Lax-Friedrichs flux)")
            ax.plot(col(after, "rho"), col(after, rate), ls="none", marker="o", ms=8,
                    markeredgecolor="white", markeredgewidth=1.5, color=BLUE,
                    label="after (mass flux x upwind scalar)")
            ax.set_xlabel("local density rho")
            ax.set_ylabel(label)
            ax.set_title(f"{case.replace('_', '-')}: {label} at volume quadrature points",
                         fontsize=11)
            ax.grid(True, color=GRID, lw=0.8)
            for spine in ("top", "right"):
                ax.spines[spine].set_visible(False)
            if row == 0 and c == 0:
                ax.legend(frameon=False, fontsize=9, loc="lower left")
    fig.suptitle("R1: uniform k, omega with varying rho (p = 2, 4x4 quads)", fontsize=12)
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)


if __name__ == "__main__":
    main()
