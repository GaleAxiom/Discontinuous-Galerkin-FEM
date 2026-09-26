#!/usr/bin/env python3
"""Plot the W4 log-omega verification (sst_logomega_verification output).

Usage: plot_sst_logomega.py <out_root>   (out_root = output/verification/sst_logomega)

near_wall/near_wall_profiles.png     omega and log(omega) vs y, numerical (p = 2, N = 2 with
                                      h1 > y0 and N = 16 with h1 < y0) vs exact
                                      6 nu/(beta (y + y0)^2), both O8 variants
near_wall/near_wall_convergence.png  L2(log omega) error vs first-element height h1, p = 1..3,
                                      log path (BR2), log path (broken gradient), rho*omega path
equivalence/equivalence.png           ||omega_log - omega_rho_omega|| (and errors vs the exact
                                      solution) vs h
"""

import csv
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE = "#2a78d6"
ORANGE = "#eb6834"
GREEN = "#1a9e77"
GREY = "#52514e"
GRID = "#e4e3df"
VAR_STYLE = {
    "log": (BLUE, "o", "-", "log omega, BR2 gradient"),
    "log_broken": (ORANGE, "s", "--", "log omega, broken gradient"),
    "rho_omega": (GREEN, "^", ":", "rho*omega path"),
}
VARIANTS = [("F1_literal_0_beta2", "F1 = 0 (literal, beta2)"),
            ("F1_forced_1_beta1", "F1 = 1 (forced, beta1)")]


def load(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def style(ax):
    ax.grid(True, which="major", color=GRID, lw=0.8)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def near_wall(root):
    d = os.path.join(root, "near_wall")
    rows = load(os.path.join(d, "rates.csv"))
    # Profiles: p = 2 at a coarse (h1 > y0) and a fine (h1 < y0) mesh.
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    for col, (variant, title) in enumerate(VARIANTS):
        for n, color, z in ((16, BLUE, 2), (2, ORANGE, 3)):
            path = os.path.join(d, f"profile_{variant}_log_p2_n{n}.csv")
            if not os.path.exists(path):
                continue
            prof = load(path)
            y = [float(r["y"]) for r in prof]
            axes[0][col].plot(y, [float(r["log_omega"]) for r in prof], ls="none", marker="o",
                              ms=8, color=color, markeredgecolor="white", markeredgewidth=1.0,
                              zorder=z, label=f"log path p=2 N={n}")
            axes[1][col].plot(y, [float(r["omega"]) for r in prof], ls="none", marker="o", ms=8,
                              color=color, markeredgecolor="white", markeredgewidth=1.0,
                              zorder=z, label=f"log path p=2 N={n}")
        prof = load(os.path.join(d, f"profile_{variant}_log_p2_n64.csv"))
        y = [float(r["y"]) for r in prof]
        axes[0][col].plot(y, [float(r["log_omega_exact"]) for r in prof], color=GREY, lw=2,
                          label="exact")
        axes[1][col].plot(y, [float(r["omega_exact"]) for r in prof], color=GREY, lw=2,
                          label="exact 6 nu/(beta (y+y0)^2)")
        y0 = float([r for r in rows if r["variant"] == variant][0]["y0"])
        for ax in (axes[0][col], axes[1][col]):
            ax.set_xscale("log")
            ax.axvline(y0, color=GREY, lw=1, ls=":")
            ax.set_xlabel("y (dotted: y0)")
            style(ax)
            ax.legend(frameon=False, fontsize=9)
        axes[1][col].set_yscale("log")
        axes[0][col].set_ylabel("ln(omega/omega_ref)")
        axes[1][col].set_ylabel("omega")
        axes[0][col].set_title(title, fontsize=11)
    fig.suptitle("T4 near-wall exact solution (quadrature-point values)", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "near_wall_profiles.png"), dpi=120)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    for ax, (variant, title) in zip(axes, VARIANTS):
        sub = [r for r in rows if r["variant"] == variant]
        y0 = float(sub[0]["y0"])
        for var, (color, marker, ls, label) in VAR_STYLE.items():
            for p in sorted({int(r["order"]) for r in sub}):
                pts = [r for r in sub if r["variable"] == var and int(r["order"]) == p]
                if not pts:
                    continue
                h = [float(r["h1"]) for r in pts]
                e = [float(r["l2_err_log_omega"]) for r in pts]
                ax.plot(h, e, color=color, marker=marker, ms=7, ls=ls, lw=1.5,
                        label=f"{label}" if p == 1 else None)
                last_rate = pts[-1]["rate_log_omega"]
                ax.annotate(f"p={p}: {float(last_rate):.2f}", (h[-1], e[-1]), fontsize=8,
                            color=color, xytext=(4, -4 if var != "log" else 4),
                            textcoords="offset points")
        ax.axvline(y0, color=GREY, lw=1, ls=":")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("first-element height h1 (dotted: y0); labels = last observed rate")
        ax.set_title(title, fontsize=11)
        style(ax)
        ax.legend(frameon=False, fontsize=9, loc="lower right")
    axes[0].set_ylabel("L2 error of ln(omega)")
    fig.suptitle("T4 near-wall convergence, p = 1, 2, 3 (expected p+1 once h1 < y0)", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "near_wall_convergence.png"), dpi=120)
    plt.close(fig)


def equivalence(root):
    d = os.path.join(root, "equivalence")
    rows = load(os.path.join(d, "equivalence.csv"))
    cases = [("advection_decay", "advection + decay (exact solution)"),
             ("full", "full transport (k, mu_t, cross diffusion)")]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, (case, title) in zip(axes, cases):
        for p, color in ((1, BLUE), (2, ORANGE)):
            pts = [r for r in rows if r["case"] == case and int(r["order"]) == p]
            if not pts:
                continue
            h = [float(r["h"]) for r in pts]
            diff = [float(r["omega_difference"]) for r in pts]
            ax.plot(h, diff, color=color, marker="o", ms=8, lw=2,
                    label=f"p={p} |omega_log - omega_rho_omega|")
            ax.annotate(f"rate {float(pts[-1]['rate_difference']):.2f}", (h[-1], diff[-1]),
                        fontsize=9, color=color, xytext=(4, 4), textcoords="offset points")
            if case == "advection_decay":
                ax.plot(h, [float(r["omega_error_log"]) for r in pts], color=color, ls="--",
                        marker="s", ms=6, lw=1, label=f"p={p} error, log path")
                ax.plot(h, [float(r["omega_error_rho_omega"]) for r in pts], color=color,
                        ls=":", marker="^", ms=6, lw=1, label=f"p={p} error, rho*omega path")
            else:
                ax.plot(h, [float(r["k_difference"]) for r in pts], color=color, ls="--",
                        marker="s", ms=6, lw=1, label=f"p={p} |k_log - k_rho_omega|")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("h")
        ax.set_ylabel("relative L2 norm at t_final")
        ax.set_title(title, fontsize=11)
        style(ax)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("T3 log-omega vs rho*omega (same mesh, p, dt; SSPRK3 to t = 0.25)",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "equivalence.png"), dpi=120)
    plt.close(fig)


def main():
    root = sys.argv[1]
    if os.path.exists(os.path.join(root, "near_wall", "rates.csv")):
        near_wall(root)
    if os.path.exists(os.path.join(root, "equivalence", "equivalence.csv")):
        equivalence(root)


if __name__ == "__main__":
    main()
