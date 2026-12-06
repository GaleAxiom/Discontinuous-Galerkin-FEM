#!/usr/bin/env python3
"""Plot W5b pseudo-transient Newton residual histories (sst_implicit_steady output).

Usage: plot_sst_implicit.py <out_dir> [explicit_dir]

Reads <out_dir>/channel_history.csv (PTC), optionally channel_fixed_dt_history.csv (the pre-W5b
fixed-dt backward Euler path from the same start), mms_ptc_history.csv and
mms_explicit_history.csv, and writes <out_dir>/residual_history.png: max normalised
per-equation residual (max_v r_v / r_v(0)) against pseudo-step / iteration, plus the CFL.
If channel_kclip.csv exists, also writes <out_dir>/k_clipped.png: D7 k<0 clip counts per PTC step
(all closure evaluations of the step incl. Jacobian probes; one residual evaluation at the
accepted state) and the number of closure points with k < 0 in the accepted state.
If explicit_dir (a channel_explicit run) is given, also writes <out_dir>/ptc_vs_explicit.png:
max relative residual of PTC (per pseudo-step) and of explicit SSPRK3 with local dt (per step).
"""

import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE = "#2a78d6"
ORANGE = "#eb6834"
GREEN = "#2f9e6e"
GREY = "#52514e"
GRID = "#e4e3df"


def load(path):
    if not os.path.exists(path):
        return None
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def col(rows, name):
    return [float(r[name]) for r in rows]


def main():
    out = sys.argv[1]
    ch = load(os.path.join(out, "channel_history.csv"))
    fixed = load(os.path.join(out, "channel_fixed_dt_history.csv"))
    mp = load(os.path.join(out, "mms_ptc_history.csv"))
    me = load(os.path.join(out, "mms_explicit_history.csv"))
    panels = [p for p in (ch, mp) if p]
    fig, axes = plt.subplots(1, len(panels), figsize=(6 * len(panels), 4.5), squeeze=False)
    k = 0
    if ch:
        ax = axes[0][k]
        k += 1
        ax.semilogy(col(ch, "step"), col(ch, "max_relative"), color=BLUE, lw=2, marker="o",
                    ms=4, label="PTC Newton (W5b)")
        if fixed:
            ax.semilogy(col(fixed, "iteration"), col(fixed, "max_relative"), color=ORANGE, lw=2,
                        marker="s", ms=4, label="fixed-dt backward Euler (pre-W5b)")
        ax2 = ax.twinx()
        ax2.semilogy(col(ch, "step"), col(ch, "cfl"), color=GREY, lw=1, ls="--", label="CFL")
        ax2.set_ylabel("pseudo-CFL", color=GREY)
        ax.set_title("SST channel strip: max_v r_v / r_v(0)")
        ax.set_xlabel("pseudo-step")
        ax.grid(True, which="major", color=GRID)
        ax.legend(loc="lower left")
    if mp:
        ax = axes[0][k]
        ax.semilogy(col(mp, "step"), col(mp, "max_relative"), color=BLUE, lw=2, marker="o",
                    ms=4, label="PTC Newton")
        if me:
            ax.semilogy(col(me, "iteration"), col(me, "max_relative"), color=GREEN, lw=1.5,
                        label="explicit SSPRK3 (local dt)")
            ax.set_xscale("symlog", linthresh=10)
        ax.set_title("SST MMS box (steady forcing): max_v r_v / r_v(0)")
        ax.set_xlabel("pseudo-step / explicit step")
        ax.grid(True, which="major", color=GRID)
        ax.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "residual_history.png"), dpi=130)

    if len(sys.argv) > 2:
        ex = load(os.path.join(sys.argv[2], "channel_explicit_history.csv"))
        if ch and ex:
            fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
            axes[0].semilogy(col(ch, "step"), col(ch, "max_relative"), color=BLUE, lw=2,
                             marker="o", ms=4)
            axes[0].set_xlabel("PTC pseudo-step")
            axes[0].set_title("PTC Newton: max_v r_v / r_v(0)")
            axes[1].semilogy(col(ex, "step"), col(ex, "max_relative"), color=GREEN, lw=1.5)
            axes[1].set_xlabel("explicit SSPRK3 step (local dt)")
            axes[1].set_title("explicit: max_v r_v / r_v(0)")
            for ax in axes:
                ax.grid(True, which="major", color=GRID)
            fig.tight_layout()
            fig.savefig(os.path.join(out, "ptc_vs_explicit.png"), dpi=130)

    kc = load(os.path.join(out, "channel_kclip.csv"))
    if kc:
        fig, ax = plt.subplots(figsize=(7, 4.5))
        steps = col(kc, "step")
        floor = 0.5  # zero counts drawn at 0.5 on the log axis
        ax.semilogy(steps, [max(v, floor) for v in col(kc, "solver_k_clipped")], color=BLUE,
                    lw=2, marker="o", ms=4, label="k_clipped, all evaluations of the step")
        ax.semilogy(steps, [max(v, floor) for v in col(kc, "single_eval_k_clipped")],
                    color=ORANGE, lw=2, marker="s", ms=4,
                    label="k_clipped, one evaluation at accepted state")
        ax.semilogy(steps, [max(a + b, floor) for a, b in
                            zip(col(kc, "n_vol_neg"), col(kc, "n_face_neg"))],
                    color=GREEN, lw=1.5, ls="--", label="points with k<0 (vol + face traces)")
        ax.set_xlabel("pseudo-step")
        ax.set_ylabel("count (0 drawn at 0.5)")
        ax.set_title("SST channel strip: D7 k clipping per PTC step")
        ax.grid(True, which="major", color=GRID)
        ax.legend(loc="center right")
        fig.tight_layout()
        fig.savefig(os.path.join(out, "k_clipped.png"), dpi=130)


if __name__ == "__main__":
    main()
