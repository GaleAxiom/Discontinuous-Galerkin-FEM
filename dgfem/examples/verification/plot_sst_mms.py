#!/usr/bin/env python3
"""W7b: convergence plots and rate tables of the steady SST MMS sweeps (sst_mms_study).

Usage: plot_sst_mms.py <out_root>   (reads <out_root>/gate3/*.csv and <out_root>/gate5/*.csv)

Writes <out_root>/gate3_convergence.png, gate5_convergence_<variable>.png and rates.csv
(observed rate between consecutive meshes, log2(e_coarse/e_fine)/log2(h_coarse/h_fine)).
Duplicate (case, variable, order, n_cells) rows keep the last one.
"""
import csv
import glob
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

GATE5_COLUMNS = ["err_rho", "err_rho_u", "err_rho_v", "err_rho_E", "err_rho_k", "err_rho_5",
                 "err_k", "err_phi5"]
LABELS = {"err_rho": r"$\rho$", "err_rho_u": r"$\rho u$", "err_rho_v": r"$\rho v$",
          "err_rho_E": r"$\rho E$", "err_rho_k": r"$\rho k$", "err_rho_5": r"$\rho\phi_5$",
          "err_k": r"$k$", "err_phi5": r"$\phi_5$"}
COLORS = {1: "#1f77b4", 2: "#d62728", 3: "#2ca02c"}


def load(directory):
    rows = {}
    for path in sorted(glob.glob(os.path.join(directory, "*.csv"))):
        if os.path.basename(path).startswith("history_"):
            continue
        with open(path) as handle:
            for row in csv.DictReader(handle):
                key = (row["case"], row["variable"], int(row["order"]), int(row["n_cells"]))
                rows[key] = row
    return rows


def series(rows, case, variable, order, column):
    pts = sorted((int(k[3]), float(r["h"]), float(r[column]), r) for k, r in rows.items()
                 if k[0] == case and k[1] == variable and k[2] == order)
    return [(p[1], p[2], p[3]) for p in pts]


def rates(points):
    out = []
    for (h0, e0, _), (h1, e1, _) in zip(points, points[1:]):
        out.append(math.log(e0 / e1) / math.log(h0 / h1) if e0 > 0 and e1 > 0 else float("nan"))
    return out


def reference_slope(ax, points, order, color):
    h = [p[0] for p in points]
    e = [p[1] for p in points]
    ref = [e[-1] * (hh / h[-1]) ** (order + 1) for hh in h]
    ax.loglog(h, ref, ":", color=color, lw=1)


def main():
    root = sys.argv[1]
    table = []
    # Gate 3: k alone (err_k) and omega alone (err_phi5), log and rho paths.
    rows3 = load(os.path.join(root, "gate3"))
    if rows3:
        fig, axes = plt.subplots(2, 2, figsize=(11, 9), sharex=True)
        for col, (case, column) in enumerate([("k_only", "err_k"), ("omega_only", "err_phi5")]):
            for row_index, variable in enumerate(["log", "rho"]):
                ax = axes[row_index][col]
                for order in (1, 2, 3):
                    pts = series(rows3, case, variable, order, column)
                    if len(pts) < 2:
                        continue
                    r = rates(pts)
                    ax.loglog([p[0] for p in pts], [p[1] for p in pts], "o-",
                              color=COLORS[order],
                              label=f"p={order} (last rate {r[-1]:.2f})")
                    reference_slope(ax, pts, order, COLORS[order])
                    for (h, e, row), rate in zip(pts[1:], r):
                        table.append(["gate3", case, variable, order, row["n_cells"], column,
                                      e, rate, row["converged"], row["plateau"], row["normalised_residual"],
                                      row.get("iteration_error_ratio", ""), row["wall_seconds"]])
                    table.append(["gate3", case, variable, order, pts[0][2]["n_cells"], column,
                                  pts[0][1], "", pts[0][2]["converged"], pts[0][2]["plateau"],
                                  pts[0][2]["normalised_residual"],
                                  pts[0][2].get("iteration_error_ratio", ""),
                                  pts[0][2]["wall_seconds"]])
                name = "k" if case == "k_only" else ("ln(omega)" if variable == "log" else "omega")
                ax.set_title(f"Gate 3 {case}, {variable} path: ||{name}_h - {name}||")
                ax.grid(True, which="both", alpha=0.3)
                ax.legend(fontsize=8)
                ax.set_xlabel("h")
                ax.set_ylabel("L2 error")
        fig.suptitle("Steady SST MMS, Gate 3 (dotted: slope p+1)")
        fig.tight_layout()
        fig.savefig(os.path.join(root, "gate3_convergence.png"), dpi=130)
        plt.close(fig)

    rows5 = load(os.path.join(root, "gate5"))
    for variable in ("log", "rho"):
        orders = sorted({k[2] for k in rows5 if k[1] == variable})
        if not orders:
            continue
        fig, axes = plt.subplots(2, 4, figsize=(17, 8.5), sharex=True)
        for index, column in enumerate(GATE5_COLUMNS):
            ax = axes[index // 4][index % 4]
            for order in orders:
                pts = series(rows5, "all", variable, order, column)
                if len(pts) < 2:
                    continue
                r = rates(pts)
                ax.loglog([p[0] for p in pts], [p[1] for p in pts], "o-", color=COLORS[order],
                          label=f"p={order} ({r[-1]:.2f})")
                reference_slope(ax, pts, order, COLORS[order])
                for (h, e, row), rate in zip(pts[1:], r):
                    table.append(["gate5", "all", variable, order, row["n_cells"], column, e,
                                  rate, row["converged"], row["plateau"], row["normalised_residual"],
                                  row.get("iteration_error_ratio", ""), row["wall_seconds"]])
                table.append(["gate5", "all", variable, order, pts[0][2]["n_cells"], column,
                              pts[0][1], "", pts[0][2]["converged"], pts[0][2]["plateau"],
                              pts[0][2]["normalised_residual"],
                              pts[0][2].get("iteration_error_ratio", ""),
                              pts[0][2]["wall_seconds"]])
            ax.set_title(LABELS[column])
            ax.grid(True, which="both", alpha=0.3)
            ax.legend(fontsize=8)
        fig.suptitle(f"Steady SST MMS, Gate 5 all six variables, {variable} path "
                     "(L2 error vs h; dotted: slope p+1)")
        fig.tight_layout()
        fig.savefig(os.path.join(root, f"gate5_convergence_{variable}.png"), dpi=130)
        plt.close(fig)

    with open(os.path.join(root, "rates.csv"), "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["gate", "case", "variable", "order", "n_cells", "quantity", "l2_error",
                         "rate_from_previous_mesh", "converged", "plateau", "normalised_residual",
                         "iteration_error_over_discretisation_error", "wall_seconds"])
        for row in sorted(table, key=lambda r: (r[0], r[1], r[2], r[3], r[5], int(r[4]))):
            writer.writerow(row)


if __name__ == "__main__":
    main()
