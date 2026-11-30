"""Plot the distance-dependent speeds and a strip of this scan's candidates."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

from .diagnostics import load, number

Y_SPEED = "speed_at_paper_distance_mws_rv_kms"
X_SPEED = "blind_speed_gc_kms"
STUDIES = (
    ("2601.19866", "Cavieres et al. · DESI-312", "#13795b", "s", 72),
    ("2604.21646", "Deng et al. · DESI-HVS1", "#ce6324", "^", 94),
    ("2608.30063", "Bhat et al.", "#246897", "o", 37),
)
LABELS = {"DESI-312": (9, -14), "DESI-HVS1": (9, 2),
          "Bhat-01": (9, 1), "Bhat-08": (-8, 12)}
NEW_COLOR = "#8c49a4"


def plot(recovery, examples, output):
    points = [(row, number(row, X_SPEED), number(row, Y_SPEED)) for row in recovery]
    points = [(row, x, y) for row, x, y in points if np.isfinite(x) and np.isfinite(y)]
    if not points:
        raise ValueError("No benchmarks with both speed estimates")
    upper = 100 * (int(max(max(x, y) for _, x, y in points) / 100) + 1)
    fig = plt.figure(figsize=(7.5, 8.95), facecolor="white")
    scatter = fig.add_axes([0.143, 0.228, 0.808, 0.808 * 7.5 / 8.95])
    strip = fig.add_axes([0.143, 0.118, 0.808, 0.063], sharex=scatter)

    fig.text(0.143, 0.982, "Galactocentric speeds from two distance estimates",
             ha="left", va="top", fontsize=13.4, fontweight="bold", color="#18303b")
    fig.text(0.143, 0.951, "Gaia DR3 proper motions and DESI DR1 radial velocities held fixed",
             ha="left", va="top", fontsize=9, color="#4e6069")

    scatter.plot([0, upper], [0, upper], color="#8a9da6", linewidth=1, linestyle=(0, (4, 4)),
                 zorder=1)
    scatter.text(upper * 0.896, upper * 0.91, "Equal speeds", color="#5d717c",
                 fontsize=8, rotation=45, ha="right", va="bottom")
    for reference, label, color, marker, size in STUDIES:
        series = [(x, y) for row, x, y in points if reference in row["reference"]]
        if series:
            x, y = zip(*series)
            scatter.scatter(x, y, color=color, marker=marker, s=size,
                            linewidths=0.7, edgecolors="white", alpha=0.9,
                            zorder=4 if size > 40 else 3, label=label)
    for row, x, y in points:
        label = row["label"]
        if label in LABELS:
            offset = LABELS[label]
            scatter.annotate(label, (x, y), xytext=offset, textcoords="offset points",
                             ha="right" if offset[0] < 0 else "left", va="center",
                             fontsize=8.5, color="#24323a")
    scatter.set(xlim=(0, upper), ylim=(0, upper),
                ylabel="Speed at literature distance (km/s)")
    scatter.tick_params(axis="x", labelbottom=False, length=0)
    scatter.yaxis.set_major_locator(MultipleLocator(200))
    scatter.legend(loc="upper left", frameon=False, borderaxespad=0.6, fontsize=9)
    scatter.set_axisbelow(True)
    scatter.grid(color="#e7edf0", linewidth=0.7)

    velocities = [number(row, "speed_gc_kms") for row in examples]
    if not velocities or any(not 0 <= v <= upper for v in velocities):
        raise ValueError("The example speeds must fall within the comparison axis")
    strip.set_facecolor("#f5eff8")
    strip.scatter(velocities, np.resize([0.34, 0.68], len(velocities)), s=49, marker="D",
                  color=NEW_COLOR, linewidths=0.8, edgecolors="white", zorder=3)
    strip.set(ylim=(0, 1), yticks=[], xlabel="Speed at SpecDis v2.1 distance (km/s)")
    strip.text(0, 1.22, f"This scan · {len(velocities)} follow-up examples outside the benchmark",
               transform=strip.transAxes, color=NEW_COLOR, fontsize=9, fontweight="semibold")
    strip.xaxis.set_major_locator(MultipleLocator(200))
    strip.set_axisbelow(True)
    strip.grid(axis="x", color="#e9deed", linewidth=0.7)
    for axis in (strip, scatter):
        axis.spines[["top", "right"]].set_visible(False)
        axis.spines[["bottom", "left"]].set_color("#a8b6bf")
        axis.tick_params(labelsize=9, colors="#354852")
        axis.yaxis.label.set_color("#253944")
        axis.xaxis.label.set_color("#253944")
    strip.spines["left"].set_visible(False)
    fig.text(0.143, 0.027, "Purple diamonds show SpecDis speeds only. These stars have no literature distance in this comparison.",
             fontsize=8.1, color="#4e6069")
    fig.savefig(output, dpi=210)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recovery", type=Path, required=True)
    parser.add_argument("--examples", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    plot(load(args.recovery), load(args.examples), args.output)


if __name__ == "__main__":
    main()
