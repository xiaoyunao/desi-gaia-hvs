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
    ("2608.30063", "Bhat et al.", "#0072B2", "o", 10),
    ("2601.19866", "Cavieres et al.", "#009E73", "s", 20),
    ("2604.21646", "Deng et al.", "#D55E00", "^", 24),
)
LABELS = {
    "DESI-312": (5, -8),
    "DESI-HVS1": (5, 2),
    "Bhat-01": (-5, -6),
    "Bhat-08": (6, 2),
    "Bhat-11": (6, 1),
}
NEW_COLOR = "#A64D97"
FIGURE_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7,
    "axes.linewidth": 0.55,
    "axes.labelpad": 4,
    "xtick.major.width": 0.55,
    "ytick.major.width": 0.55,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "xtick.major.pad": 3,
    "ytick.major.pad": 3,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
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
        gridspec_kw={"height_ratios": [1, 0.08]},
    )
    fig.subplots_adjust(left=0.15, right=0.97, top=0.965, bottom=0.105, hspace=0.23)
    scatter.plot([0, diagonal], [0, diagonal], color="#7B7B7B", linewidth=0.65,
                 linestyle=(0, (3, 2)), label="Equal speeds", zorder=1)
    for reference, label, color, marker, size in STUDIES:
        series = [(x, y) for row, x, y in points if reference in row["reference"]]
        if series:
            x, y = zip(*series)
            scatter.scatter(x, y, color=color, marker=marker, s=size, linewidths=0.35,
                            edgecolors="white", zorder=3 if marker == "o" else 4,
                            label=f"{label} ($n$ = {len(series)})")
    for row, x, y in points:
        label = row["label"]
        if label in LABELS:
            offset = LABELS[label]
            scatter.annotate(label, (x, y), xytext=offset, textcoords="offset points",
                             ha="right" if offset[0] < 0 else "left", va="center",
                             fontsize=6)

    scatter.set(xlim=(0, xmax), ylim=(0, ymax),
                ylabel="Galactocentric speed at literature distance (km s$^{-1}$)")
    scatter.tick_params(axis="x", labelbottom=False)
    scatter.yaxis.set_major_locator(MultipleLocator(400))
    handles, labels = scatter.get_legend_handles_labels()
    scatter.legend(handles[1:] + handles[:1], labels[1:] + labels[:1], loc="upper left",
                   fontsize=6.5, frameon=False, handletextpad=0.5, labelspacing=0.65)

    strip.scatter(velocities, np.resize([0.26, 0.53], len(velocities)), s=17, marker="D",
                  color=NEW_COLOR, linewidths=0.4, edgecolors="white")
    strip.text(0, 0.98, f"DR1 follow-up candidates ($n$ = {len(velocities)})",
               transform=strip.transAxes, fontsize=6.5, va="top")
    strip.set(ylim=(0, 1), yticks=[],
              xlabel="Galactocentric speed at SpecDis distance (km s$^{-1}$)")
    strip.xaxis.set_major_locator(MultipleLocator(200))
    strip.spines["left"].set_visible(False)
    for label, axis in zip(("a", "b"), (scatter, strip), strict=True):
        axis.spines[["top", "right"]].set_visible(False)
        axis.text(-0.135, 1.0, label, transform=axis.transAxes,
                  fontsize=8, fontweight="bold", va="top")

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
