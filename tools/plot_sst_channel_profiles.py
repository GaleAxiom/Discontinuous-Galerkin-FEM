#!/usr/bin/env python3
"""Plot a DG SST channel profile beside its 1D reference profile."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt


def read_profile(path: Path) -> list[dict[str, float]]:
    with path.open(newline="") as handle:
        return [{key: float(value) for key, value in row.items()} for row in csv.DictReader(handle)]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("profile", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = read_profile(args.profile)
    if not rows:
        raise SystemExit(f"profile is empty: {args.profile}")

    y_plus = [row["y_plus"] for row in rows]
    panels = [
        ("u+", "u_plus", "reference_u_plus"),
        ("k+", "k_plus", "reference_k_plus"),
        ("omega", "omega", "reference_omega"),
        ("total shear / tau_w", "total_shear_over_tau_w", "reference_total_shear"),
    ]
    figure, axes = plt.subplots(2, 2, figsize=(10, 7), constrained_layout=True)
    for axis, (label, dg_key, reference_key) in zip(axes.flat, panels):
        axis.plot(y_plus, [row[dg_key] for row in rows], "o", ms=2.5, label="DG")
        axis.plot(y_plus, [row[reference_key] for row in rows], "-", lw=1.2, label="1D reference")
        axis.set_xlabel("y+")
        axis.set_ylabel(label)
        axis.grid(True, alpha=0.3)
        axis.legend()
    figure.suptitle("SST channel DG profile validation")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output, dpi=160)


if __name__ == "__main__":
    main()
