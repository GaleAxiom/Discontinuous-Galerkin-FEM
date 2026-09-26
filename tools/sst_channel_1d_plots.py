#!/usr/bin/env python3
"""Plots and CSVs for the 1D SST channel reference (tools/sst_channel_1d.py).

Writes into --out-dir (default: <main repo>/output/verification/sst_channel_1d):
  profiles.png                 u+(y+) with log law and DNS, k+, mu_t/mu, limiter/F1/F2
  mms_convergence.png          MMS error vs grid size (smooth and mu_t-limiter sets)
  omega_wall_sensitivity.png   cf vs Delta_d1+ and the cf change for omega_wall x10
  sst_channel_1d_Re{180,550}.csv, ..._compressible_M{0.1,0.2}.csv, ..._fine_limit.csv,
  mms_convergence.csv, omega_wall_sensitivity.csv, summary.txt
DNS data: data/reference/mkm1999_chan180_means.csv, plus any Lee & Moser
LM_Channel_XXXX_mean_prof.dat / LM_Channel_XXXX_vel_fluc_prof.dat placed in data/reference/.
"""

from __future__ import annotations

import argparse
import glob
import math
import os
import sys

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import sst_channel_1d as sc  # noqa: E402
import sst_channel_1d_verify as sv  # noqa: E402

DEFAULT_OUT = "/Users/florentdistree/Documents/Uni/Discontinuous-Galerkin-FEM/output/verification/sst_channel_1d"

# categorical slots 1-3 of the default validated palette; gray for reference lines
C_RE = {180: "#2a78d6", 550: "#eb6834"}
C_VAR = {"u": "#2a78d6", "k": "#eb6834", "omega": "#1baf7a"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dc"

plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "lines.linewidth": 2.0,
})


def load_dns():
    """{re_tau_nominal: dict(label, y_plus, u_plus, [k_plus])}."""
    out = {}
    mkm = os.path.join(REPO, "data/reference/mkm1999_chan180_means.csv")
    if os.path.exists(mkm):
        d = np.genfromtxt(mkm, delimiter=",", comments="#", skip_header=5)
        out[180] = dict(label="DNS MKM 1999 (Re_tau 178)", y_plus=d[:, 0], u_plus=d[:, 1])
    for f in sorted(glob.glob(os.path.join(REPO, "data/reference/LM_Channel_*_mean_prof.dat"))):
        re_nom = int(os.path.basename(f).split("_")[2])
        d = np.loadtxt(f, comments="%")
        entry = dict(label=f"DNS Lee & Moser 2015 (Re_tau {re_nom})", y_plus=d[:, 1], u_plus=d[:, 2])
        fl = f.replace("mean_prof", "vel_fluc_prof")
        if os.path.exists(fl):
            e = np.loadtxt(fl, comments="%")
            entry["k_plus"] = 0.5 * (e[:, 2] + e[:, 3] + e[:, 4])
            entry["k_y_plus"] = e[:, 1]
        out[re_nom] = entry  # Lee & Moser supersedes MKM at the same nominal Re_tau
    return out


def plot_profiles(sols, fine, dns, path):
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.2))
    ax = axes[0, 0]
    for re, s in sols.items():
        m = s.y_plus > 0
        ax.semilogx(s.y_plus[m], s.u[m], color=C_RE[re], label=f"SST, Re_tau {re} (Delta_d1+ = {sc.DEFAULT_DELTA_D1_PLUS:g}, D6)")
        f = fine[re]
        ax.semilogx(f.y_plus[m], f.u[m], color=C_RE[re], lw=1.0, ls=":",
                    label=f"SST, Re_tau {re}, fine omega_wall limit")
        if re in dns:
            d = dns[re]
            ax.semilogx(d["y_plus"][1:], d["u_plus"][1:], "o", ms=4, mfc="none", mec=C_RE[re],
                        mew=1.0, label=d["label"])
    yp = np.logspace(0, math.log10(600), 100)
    ax.semilogx(yp[yp > 20], np.log(yp[yp > 20]) / 0.41 + 5.2, color=MUTED, lw=1.0, ls="--",
                label="log law, kappa 0.41, B 5.2")
    ax.semilogx(yp[yp < 15], yp[yp < 15], color=MUTED, lw=1.0, ls="-.", label="u+ = y+")
    ax.set_xlim(0.1, 700)
    ax.set_ylim(0, 23)
    ax.set_xlabel("y+")
    ax.set_ylabel("u+")
    ax.set_title("Mean velocity", loc="left", color=INK)
    ax.legend(fontsize=7.5, loc="upper left")

    ax = axes[0, 1]
    for re, s in sols.items():
        m = s.y_plus > 0
        ax.semilogx(s.y_plus[m], s.k[m], color=C_RE[re], label=f"SST, Re_tau {re}")
        if re in dns and "k_plus" in dns[re]:
            d = dns[re]
            ax.semilogx(d["k_y_plus"][1:], d["k_plus"][1:], "o", ms=3, mfc="none", mec=C_RE[re],
                        label=d["label"])
    ax.axhline(1.0 / sc.SQRT_BETA_STAR, color=MUTED, lw=1.0, ls="--", label="1/sqrt(beta*)")
    ax.set_xlim(0.1, 700)
    ax.set_xlabel("y+")
    ax.set_ylabel("k+")
    ax.set_title("Turbulent kinetic energy" + ("" if any("k_plus" in d for d in dns.values())
                                                else " (no DNS k+ in the repository)"),
                 loc="left", color=INK)
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    for re, s in sols.items():
        m = s.y_plus > 0
        ax.semilogx(s.y_plus[m], s.mut_over_mu[m], color=C_RE[re], label=f"Re_tau {re}")
    ax.set_xlim(0.1, 700)
    ax.set_xlabel("y+")
    ax.set_ylabel("mu_t / mu")
    ax.set_title("Eddy viscosity", loc="left", color=INK)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    notes = []
    for re, s in sols.items():
        m = s.y_plus > 0
        dudy = np.gradient(s.u, s.y)
        ratio = np.abs(dudy) * s.F2 / (sc.A1 * s.omega)
        ax.semilogx(s.y_plus[m], ratio[m], color=C_RE[re], label=f"Re_tau {re}")
        notes.append(f"Re_tau {re}: min F1 = {s.F1.min():.5f}, min F2 = {s.F2.min():.6f}")
    ax.axhline(1.0, color=MUTED, lw=1.0, ls="--")
    ax.text(0.12, 1.03, "limiter active above (mu_t = rho a1 k/(Omega F2))", fontsize=7.5,
            color=MUTED, va="bottom")
    ax.text(0.12, 0.08, "\n".join(notes), fontsize=7.5, color=INK, va="bottom")
    ax.set_xlim(0.1, 700)
    ax.set_ylim(0.0, 1.3)
    ax.set_xlabel("y+")
    ax.set_ylabel("Omega F2 / (a1 omega)")
    ax.set_title("Eddy-viscosity limiter (F1, F2 stay ~1 across the channel)", loc="left",
                 color=INK)
    ax.legend(fontsize=8, loc="upper right")

    fig.suptitle(f"1D fully developed channel, {sc.VARIANT_NAME}", color=INK, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_mms(results, path):
    fig, ax = plt.subplots(figsize=(7, 5.2))
    styles = {"smooth": ("-", "o"), "limiter": ("--", "s")}
    for name, (rows, _) in results.items():
        h = np.array([r[1] for r in rows])
        for j, var in ((2, "u"), (3, "k"), (4, "omega")):
            e = np.array([r[j] for r in rows])
            ls, mk = styles[name]
            ax.loglog(h, e, ls=ls, marker=mk, ms=5, color=C_VAR[var], lw=1.6,
                      label=f"{var}, {name} set")
    rows = results["smooth"][0]
    h = np.array([r[1] for r in rows])
    ax.loglog(h, 0.5 * rows[-1][3] * (h / h[-1]) ** 2, color=MUTED, lw=1.0, ls=":", label="slope 2")
    ax.set_xlabel("h_max (y/delta)")
    ax.set_ylabel("max-norm relative error")
    ax.set_title("MMS on the 1D SST channel BVP (cell-averaged sources)", loc="left", color=INK)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_sensitivity(sens, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    for re, (rows, fine) in sens.items():
        d = np.array([r[0] for r in rows])
        cf = np.array([r[2] for r in rows])
        ch = np.array([r[4] for r in rows])
        axes[0].semilogx(d, 100 * (cf / fine.cf - 1), "o-", ms=5, color=C_RE[re], label=f"Re_tau {re}")
        axes[1].semilogx(d, 100 * np.abs(ch), "o-", ms=5, color=C_RE[re], label=f"Re_tau {re}")
    d6 = sc.DEFAULT_DELTA_D1_PLUS
    for ax in axes:
        ax.axvline(d6, color=MUTED, lw=1.0, ls="--")
        ax.text(d6 * 1.12, ax.get_ylim()[1] * 0.97,
                f"<- D6 default\nDelta_d1+ = {d6:g}", fontsize=7.5, color=MUTED, va="top",
                ha="left")
        ax.set_xlabel("Delta_d1+  (omega_wall = 10*6nu/(beta1 Delta_d1^2))")
        ax.legend(fontsize=8)
    axes[1].axhline(0.5, color=MUTED, lw=1.0, ls=":")
    axes[1].text(0.012, 0.6, "D6 target 0.5 %", fontsize=7.5, color=MUTED)
    axes[0].set_ylabel("cf / cf(fine limit) - 1  [%]")
    axes[0].set_title("cf relative to the omega_wall -> inf limit", loc="left", color=INK)
    axes[1].set_ylabel("|cf change| for omega_wall x10  [%]")
    axes[1].set_title("Sensitivity to omega_wall x10", loc="left", color=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=DEFAULT_OUT)
    ap.add_argument("--n", type=int, default=4000)
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    o = lambda f: os.path.join(a.out_dir, f)  # noqa: E731

    sols, fine, comp = {}, {}, {}
    for re in (180, 550):
        sols[re] = sc.solve_channel(re, n=a.n)
        sc.write_csv(sols[re], o(f"sst_channel_1d_Re{re}.csv"))
        fine[re] = sc.solve_channel(re, n=a.n, omega_wall_menter=True)
        sc.write_csv(fine[re], o(f"sst_channel_1d_Re{re}_fine_limit.csv"))
        for mach in (0.1, 0.2):
            comp[(re, mach)] = sc.solve_channel(re, n=a.n, compressible=True, mach=mach)
            sc.write_csv(comp[(re, mach)], o(f"sst_channel_1d_Re{re}_compressible_M{mach}.csv"))
    dns = load_dns()
    plot_profiles(sols, fine, dns, o("profiles.png"))

    mms = {"smooth": sv.mms_study((16, 32, 64, 128, 256, 512, 1024), 2.0, sv.MMS_SMOOTH),
           "limiter": sv.mms_study((16, 32, 64, 128, 256, 512, 1024, 2048), 2.0, sv.MMS_LIMITER)}
    with open(o("mms_convergence.csv"), "w") as fh:
        fh.write("set,n,h_max,err_u,err_k,err_omega,converged\n")
        for name, (rows, _) in mms.items():
            for r in rows:
                fh.write(f"{name},{r[0]},{r[1]:.6e},{r[2]:.6e},{r[3]:.6e},{r[4]:.6e},{r[5]}\n")
    plot_mms(mms, o("mms_convergence.png"))

    sens = {re: sv.omega_wall_sensitivity(re, (3.0, 1.0, 0.3, 0.1, 0.03, 0.01), n=a.n)
            for re in (180, 550)}
    with open(o("omega_wall_sensitivity.csv"), "w") as fh:
        fh.write("re_tau,delta_d1_plus,omega_wall_plus,cf,cf_omega_wall_x10,rel_change,cf_fine_limit\n")
        for re, (rows, f) in sens.items():
            for r in rows:
                fh.write(f"{re},{r[0]},{r[1]:.6e},{r[2]:.10e},{r[3]:.10e},{r[4]:.6e},{f.cf:.10e}\n")
    plot_sensitivity(sens, o("omega_wall_sensitivity.png"))

    d6 = sc.DEFAULT_DELTA_D1_PLUS
    lines = [f"omega_wall = 10*6 nu_w/(beta1 Delta_d1^2), fixed mesh-independent Delta_d1 = "
             f"{d6:g} nu_w/u_tau (decision D6, revised); grid n = {a.n}"]
    for re in (180, 550):
        s, f = sols[re], fine[re]
        row = [r for r in sens[re][0] if abs(r[0] - d6) < 1e-12]
        if row:
            lines.append(f"Re_tau {re} D6 check: cf / cf(fine limit) - 1 = {100 * (s.cf / f.cf - 1):+.3f}%,"
                         f" cf change for omega_wall x10 = {100 * row[0][4]:+.3f}% (target |.| < 0.5%)")
        lines.append(f"Re_tau {re} (Delta_d1+ = {s.delta_d1 * re:.3g}, D6 default): cf {s.cf:.6e}  U_b+ {s.U_b:.5f}  Re_b {s.re_b:.1f}"
                     f"  u_c+ {s.u_centre_plus:.4f}  tau_w {s.tau_w}")
        lines.append(f"Re_tau {re} (fine limit):   cf {f.cf:.6e}  U_b+ {f.U_b:.5f}  Re_b {f.re_b:.1f}"
                     f"  u_c+ {f.u_centre_plus:.4f}")
        for mach in (0.1, 0.2):
            c = comp[(re, mach)]
            lines.append(f"Re_tau {re} compressible M_b {mach}: cf {c.cf:.6e} ({100 * (c.cf / s.cf - 1):+.3f}%)"
                         f"  U_b+ {c.U_b:.5f}  Re_b {c.re_b:.1f}  u_c+ {c.u_centre_plus:.4f}"
                         f"  T_c/T_w {c.T[-1]:.5f}")
        if re in dns:
            d = dns[re]
            yd = d["y_plus"]
            re_dns = yd[-1]
            ub_dns = np.trapezoid(d["u_plus"], yd) / re_dns
            cf_dns = 2.0 / ub_dns**2
            lines.append(f"  vs {d['label']}: U_b+ {ub_dns:.4f} (SST {100 * (s.U_b / ub_dns - 1):+.2f}%, fine "
                         f"{100 * (f.U_b / ub_dns - 1):+.2f}%), cf {cf_dns:.6e} (SST {100 * (s.cf / cf_dns - 1):+.2f}%, "
                         f"fine {100 * (f.cf / cf_dns - 1):+.2f}%), u_c+ {d['u_plus'][-1]:.3f} "
                         f"(SST {s.u_centre_plus - d['u_plus'][-1]:+.3f}, fine {f.u_centre_plus - d['u_plus'][-1]:+.3f})")
    with open(o("summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"wrote {a.out_dir}")


if __name__ == "__main__":
    main()
