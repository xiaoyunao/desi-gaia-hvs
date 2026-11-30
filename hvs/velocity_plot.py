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
    ("2608.30063", "Bhat et al.", "#0072B2", "o", 22),
    ("2601.19866", "Cavieres et al.", "#009E73", "s", 36),
    ("2604.21646", "Deng et al.", "#D55E00", "^", 44),
)
LABELS = {
    "DESI-312": (7, -11),
    "DESI-HVS1": (7, 10),
    "Bhat-01": (-6, -8),
    "Bhat-08": (7, 3),
    "Bhat-11": (7, 2),
}
NEW_COLOR = "#A64D97"
FIGURE_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 10,
    "axes.linewidth": 0.9,
    "axes.labelpad": 5,
    "xtick.major.width": 0.85,
    "ytick.major.width": 0.85,
    "xtick.major.size": 4,
    "ytick.major.size": 4,
    "xtick.major.pad": 4,
    "ytick.major.pad": 4,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "pdf.fonttype": 42,
}


def next_hundred(value):
    return 100 * (int(value / 100) + 1)


@plt.rc_context(FIGURE_STYLE)
def plot(recovery, examples, output):
    points = [(row, number(row, X_SPEED), number(row, Y_SPEED)) for row in recovery]
    points = [(row, x, y) for row, x, y in points if np.isfinite(x) and np.isfinite(y)]
    velocities = [number(row, "speed_gc_kms") for row in examples]
    if not points or not velocities or not np.all(np.isfinite(velocities)):
        raise ValueError("The plot requires comparable benchmarks and finite example speeds")
    xmax = next_hundred(max(max(x for _, x, _ in points), max(velocities)))
    ymax = next_hundred(max(y for _, _, y in points))
    diagonal = min(xmax, ymax)

    fig, (scatter, strip) = plt.subplots(
        2, 1, sharex=True, figsize=(136 / 25.4, 124 / 25.4),
        gridspec_kw={"height_ratios": [1, 0.11]},
    )
    fig.subplots_adjust(left=0.175, right=0.97, top=0.96, bottom=0.135, hspace=0.20)
    scatter.plot([0, diagonal], [0, diagonal], color="#7B7B7B", linewidth=1.05,
                 linestyle=(0, (3, 2)), label="Equal speeds", zorder=1)
    for reference, label, color, marker, size in STUDIES:
        series = [(x, y) for row, x, y in points if reference in row["reference"]]
        if series:
            x, y = zip(*series)
            scatter.scatter(x, y, color=color, marker=marker, s=size, linewidths=0.5,
                            edgecolors="white", zorder=3 if marker == "o" else 4,
                            label=f"{label} (n = {len(series)})")
    for row, x, y in points:
        label = row["label"]
        if label in LABELS:
            offset = LABELS[label]
            scatter.annotate(label, (x, y), xytext=offset, textcoords="offset points",
                             ha="right" if offset[0] < 0 else "left", va="center",
                             fontsize=8.5)

    scatter.set(xlim=(0, xmax), ylim=(0, ymax),
                ylabel="Galactocentric speed at literature distance (km/s)")
    scatter.tick_params(axis="x", labelbottom=False)
    scatter.yaxis.set_major_locator(MultipleLocator(400))
    handles, labels = scatter.get_legend_handles_labels()
    scatter.legend(handles[1:] + handles[:1], labels[1:] + labels[:1], loc="upper left",
                   fontsize=9, frameon=False, handletextpad=0.5, labelspacing=0.55)

    strip.scatter(velocities, np.resize([0.27, 0.61], len(velocities)), s=32, marker="D",
                  color=NEW_COLOR, linewidths=0.5, edgecolors="white")
    strip.text(0, 0.98, "DR1 candidate", transform=strip.transAxes, fontsize=9, va="top")
    strip.set(ylim=(0, 1), yticks=[],
              xlabel="Galactocentric speed at SpecDis distance (km/s)")
    strip.xaxis.set_major_locator(MultipleLocator(200))
    strip.spines["left"].set_visible(False)
    for label, axis in zip(("a", "b"), (scatter, strip), strict=True):
        axis.spines[["top", "right"]].set_visible(False)
        axis.text(-0.16, 1.0, label, transform=axis.transAxes,
                  fontsize=11, fontweight="bold", va="top")

    fig.savefig(output, dpi=360, facecolor="white")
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
