"""Plot the literature distance comparison and the epoch matching controls."""

import argparse
import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def number(row, key):
    return float(row[key] or "nan")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recovery", type=Path, required=True)
    parser.add_argument("--controls", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    recovery, controls = load(args.recovery), load(args.controls)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")

    raw = [number(row, "raw_sep_arcsec") for row in controls]
    propagated = [number(row, "propagated_sep_arcsec") for row in controls]
    pm_shift = [number(row, "shift_arcsec") for row in controls]
    left.scatter(pm_shift, raw, s=17, alpha=0.6, color="#a5573e", label="Gaia J2016.0")
    left.scatter(pm_shift, propagated, s=14, alpha=0.65, color="#1c5975", label="Propagated to J2015.5")
    left.set(xscale="log", yscale="log", xlabel="Expected epoch shift (arcsec)",
             ylabel="DESI − Gaia separation (arcsec)", title="DESI target position controls")
    left.axhline(1, color="#666666", linewidth=0.8, linestyle="--")
    left.legend(frameon=False, fontsize=8)

    values = np.array([
        [number(row, "blind_speed_gc_kms"), number(row, "speed_at_paper_distance_mws_rv_kms")]
        for row in recovery
    ])
    finite = np.all(np.isfinite(values), axis=1)
    upper = np.max(values[finite]) * 1.06
    right.plot([0, upper], [0, upper], color="#666666", linewidth=0.8, linestyle="--")
    right.scatter(*values[finite].T, s=22, alpha=0.65, color="#1c5975")
    for row, (x, y) in zip(recovery, values, strict=True):
        if row["label"] in {"DESI-HVS1", "DESI-312", "Bhat-01", "Bhat-28"}:
            right.annotate(row["label"], (x, y), xytext=(0, 6), textcoords="offset points",
                           ha="center", fontsize=8)
    right.set(xlim=(0, upper), ylim=(0, upper), aspect="equal",
              xlabel="Speed with SpecDis distance (km/s)",
              ylabel="Speed with literature distance (km/s)",
              title="Same Gaia proper motion and DESI RV")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(args.output, dpi=180)


if __name__ == "__main__":
    main()
