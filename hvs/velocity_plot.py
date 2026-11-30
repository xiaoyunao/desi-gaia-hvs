"""Compare distance-dependent velocities and show the DR1 candidate densities."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from scipy.stats import gaussian_kde

from .diagnostics import load

STUDIES = (
    ("2608.30063", "Bhat et al.", "#0072B2", "o", 22),
    ("2601.19866", "Cavieres et al.", "#009E73", "s", 36),
    ("2604.21646", "Deng et al.", "#D55E00", "^", 44),
)
LABELS = {
    "DESI-312": (7, -11),
    "DESI-HVS1": (7, 18),
    "Bhat-01": (7, -9),
    "Bhat-08": (7, 7),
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


def get_interval(row, axis):
    interval = np.array([float(row[f"{axis}_{quantile}"]) for quantile in ("low", "med", "high")])
    if not np.all(np.isfinite(interval)) or not 0 <= interval[0] <= interval[1] <= interval[2]:
        raise ValueError(f"Invalid {axis} interval for {row['source_id']}")
    return interval


def errors(intervals):
    low, median, high = np.stack(intervals).T
    return np.array([median - low, high - median])


def plot_x_overflow(axis, x, y, limit, color):
    axis.plot(0.994 * limit, y, marker=">", color=color, alpha=0.7,
              markersize=4, linestyle="none", zorder=3)
    axis.annotate(f"{x[2]:.0f}", (limit, y), xytext=(-2, -5),
                  textcoords="offset points", ha="right", va="top", fontsize=7.5)


def plot_overflow(axis, row, x, y, limit, color):
    tail = limit * 0.94
    axis.errorbar(x[1], tail, xerr=errors([x]), fmt="none", color=color,
                  alpha=0.65, elinewidth=0.85, capsize=2, zorder=2)
    if y[0] < tail:
        axis.vlines(x[1], y[0], tail, color=color, alpha=0.65, linewidth=0.85)
        axis.plot(x[1], y[0], marker="_", color=color, alpha=0.65, markersize=4)
    axis.annotate("", (x[1], 0.993 * limit), xytext=(x[1], tail),
                  arrowprops={"arrowstyle": "-|>", "color": color, "linewidth": 1.1,
                              "shrinkA": 0, "shrinkB": 0},
                  zorder=4)
    upper, lower = y[2] - y[1], y[1] - y[0]
    label = f"{row['label']}\n{y[1]:.0f} (+{upper:.0f}/−{lower:.0f}) km/s"
    axis.annotate(label, (x[1], tail), xytext=(7, -5), textcoords="offset points",
                  ha="left", va="top", fontsize=8.5)


def plot_candidate_density(axis, limit, draws):
    grid = np.linspace(0, limit, 701)
    # Give each candidate unit area before combining their velocity densities.
    kernel_width_kms = 12
    density = np.array([
        gaussian_kde(speed, bw_method=kernel_width_kms / np.std(speed, ddof=1))(grid)
        for speed in draws
    ])
    pooled = density.mean(axis=0)
    peak = pooled.max()
    pooled /= peak
    contributions = density / (len(draws) * peak)
    q16, q84 = np.percentile(draws, [16, 84])
    band_x = np.r_[q16, grid[(grid > q16) & (grid < q84)], q84]
    axis.fill_between(band_x, np.interp(band_x, grid, pooled),
                      color=NEW_COLOR, alpha=0.20, linewidth=0)
    axis.plot(grid, contributions.T, color=NEW_COLOR, linewidth=0.85, alpha=0.32)
    axis.plot(grid, pooled, color=NEW_COLOR, linewidth=1.55)
    axis.text(0.012, 0.97, "DR1 candidate", transform=axis.transAxes, fontsize=9, va="top")
    axis.set(ylim=(0, 1.14), yticks=[0, 0.5, 1], ylabel="Relative density",
             xlabel="Galactocentric speed at SpecDis distance (km/s)")
    axis.xaxis.set_major_locator(MultipleLocator(200))


@plt.rc_context(FIGURE_STYLE)
def plot(rows, draws, output):
    points = [(row, get_interval(row, "x"), get_interval(row, "y"))
              for row in rows if row["group"] == "benchmark"]
    velocities = [get_interval(row, "x") for row in rows if row["group"] == "candidate"]
    if not points or not velocities:
        raise ValueError("The plot requires benchmarks and candidate examples")
    xmax = max(max(x[1] for _, x, _ in points), max(v[1] for v in velocities))
    limit = 200 * np.ceil((xmax + 200) / 200)

    width, height = 136, 164
    left, span = 0.175, 0.795
    fig = plt.figure(figsize=(width / 25.4, height / 25.4))
    scatter = fig.add_axes([left, 0.275, span, span * width / height])
    strip = fig.add_axes([left, 0.089, span, 0.145], sharex=scatter)
    scatter.plot([0, limit], [0, limit], color="#7B7B7B", linewidth=1.05,
                 linestyle=(0, (3, 2)), label="Equal speeds", zorder=1)
    for reference, label, color, marker, size in STUDIES:
        series = [(row, x, y) for row, x, y in points if reference in row["reference"]]
        visible = [(x, y) for _, x, y in series if y[1] <= limit]
        if visible:
            x, y = zip(*visible)
            x_med, y_med = np.stack(x)[:, 1], np.stack(y)[:, 1]
            scatter.errorbar(x_med, y_med, xerr=errors(x), yerr=errors(y), fmt="none",
                             color=color, alpha=0.55, elinewidth=0.85, capsize=1.6,
                             capthick=0.75, zorder=2)
            scatter.scatter(x_med, y_med, color=color, marker=marker, s=size, linewidths=0.5,
                            edgecolors="white", zorder=3 if marker == "o" else 4,
                            label=f"{label} (n = {len(series)})")
        for row, x, y in series:
            if y[1] > limit:
                plot_overflow(scatter, row, x, y, limit, color)
            elif x[2] > limit:
                plot_x_overflow(scatter, x, y[1], limit, color)
    for row, x, y in points:
        label = row["label"]
        if label in LABELS and y[1] <= limit:
            offset = LABELS[label]
            scatter.annotate(label, (x[1], y[1]), xytext=offset, textcoords="offset points",
                             ha="right" if offset[0] < 0 else "left", va="center",
                             fontsize=8.5)

    scatter.set(xlim=(0, limit), ylim=(0, limit), aspect="equal",
                ylabel="Galactocentric speed at literature distance (km/s)")
    scatter.tick_params(axis="x", labelbottom=False)
    scatter.yaxis.set_major_locator(MultipleLocator(200))
    handles, labels = scatter.get_legend_handles_labels()
    scatter.legend(handles[1:] + handles[:1], labels[1:] + labels[:1], loc="lower right",
                   fontsize=9, frameon=False, handletextpad=0.5, labelspacing=0.55)

    plot_candidate_density(strip, limit, draws)
    for label, axis in zip(("a", "b"), (scatter, strip), strict=True):
        axis.spines[["top", "right"]].set_visible(False)
        axis.text(-0.16, 1.0, label, transform=axis.transAxes,
                  fontsize=11, fontweight="bold", va="top")

    fig.savefig(output, dpi=360, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--intervals", type=Path, required=True)
    parser.add_argument("--candidate-samples", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = load(args.intervals)
    candidates = [row for row in rows if row["group"] == "candidate"]
    with np.load(args.candidate_samples) as data:
        if data["source_id"].tolist() != [row["source_id"] for row in candidates]:
            raise ValueError("The candidate draws and plotted source IDs differ")
        draws = data["speed_kms"]
    if (draws.ndim != 2 or len(draws) != len(candidates) or draws.shape[1] < 2
            or not np.all(np.isfinite(draws))
            or not np.allclose(np.percentile(draws, [16, 50, 84], axis=1).T,
                               [get_interval(row, "x") for row in candidates])):
        raise ValueError("The candidate draws do not reproduce the velocity intervals")
    plot(rows, draws, args.output)


if __name__ == "__main__":
    main()
