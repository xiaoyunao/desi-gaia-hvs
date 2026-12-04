"""Build and redraw six DESI × Gaia DR3 population diagrams from portable inputs."""
from dataclasses import dataclass
from pathlib import Path
import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class Panel:
    x: str
    y: str
    xlabel: str
    ylabel: str
    xlabel_unit: str
    ylabel_unit: str
    xlim: tuple
    ylim: tuple
    dynamics: bool = False


PANELS = {
    "CMD": Panel("intrinsic_bp_rp", "absolute_g", r"$(G_{\rm BP}-G_{\rm RP})_0$ (mag)",
                 r"$M_G$ (mag)", "mag", "mag", (-.3, 3.2), (12, -4)),
    "Kiel": Panel("teff", "logg", r"$T_{\rm eff}$ (K)", r"$\log g$ (cgs)", "K", "dex",
                  (7100, 3900), (5.55, .65)),
    "metallicity_vphi": Panel("calibrated_feh", "vphi_kms", r"Calibrated $[\mathrm{Fe/H}]$ (dex)",
                              r"$v_\phi$ (km s$^{-1}$)", "dex", "km/s", (-3, .8), (-530, 470), True),
    "Toomre": Panel("vphi_kms", "meridional_kms", r"$v_\phi$ (km s$^{-1}$)",
                    r"$(v_R^2+v_z^2)^{1/2}$ (km s$^{-1}$)", "km/s", "km/s", (-530, 500), (0, 610), True),
    "energy_Lz": Panel("Lz_scaled", "energy_scaled", r"$L_z$ ($10^3$ kpc km s$^{-1}$)",
                       r"$E$ ($10^5$ km$^2$ s$^{-2}$)", "1000 kpc km/s", "100000 (km/s)^2",
                       (-4.15, 4.75), (-1.95, .58), True),
    "Galactocentric_radial_tangential": Panel("vr_gc_kms", "vt_gc_kms", r"$v_{r,\rm GC}$ (km s$^{-1}$)",
                                             r"$v_{t,\rm GC}$ (km s$^{-1}$)", "km/s", "km/s",
                                             (-620, 575), (0, 615), True),
}
GROUPS = {
    "stellar_populations": ("CMD", "Kiel", "metallicity_vphi"),
    "Galactocentric_dynamics": ("Toomre", "energy_Lz", "Galactocentric_radial_tangential"),
}
# Circle/blue, square/green, purple and vermilion follow the original velocity panel.
MARKERS = {
    "unmatched_6D": ("#0072B2", "o", "Unmatched 6D", True),
    "matched_6D": ("#008464", "s", "Literature 6D", True),
    "unmatched_5D": ("#963782", "^", "Unmatched 5D", False),
    "matched_5D": ("#C04D20", "D", "Literature 5D", False),
}
SIX_D = "supported_6D_preliminary"
FIVE_D = "supported_5D_RV_conditional"
GRAY = LinearSegmentedColormap.from_list("reference_density", ["#F1F1F1", "#ACACAC", "#666666"])


def axis_values(frame):
    return frame.assign(meridional_kms=np.hypot(frame.vR_kms, frame.vz_kms),
                        Lz_scaled=frame.Lz_kpc_kms/1000, energy_scaled=frame.energy_v2_kms2/100000)


def select(frame, name, panel, candidates=False):
    ok = np.isfinite(frame[panel.x]) & np.isfinite(frame[panel.y])
    if name == "Kiel":
        ok &= frame.kiel_valid
    if candidates and panel.dynamics:
        ok &= frame.physical_status.eq(SIX_D)
    return frame.loc[ok]


def candidate_data(root):
    raw = pd.read_csv(root / "candidates.csv", dtype={"source_id": str, "targetids": str,
                                                      "chemistry_targetid": str})
    if not raw.source_id.is_unique or not raw.source_id.str.fullmatch(r"[1-9][0-9]{14,19}").all():
        raise ValueError("Candidate IDs must be complete decimal strings")
    if not raw.physical_status.isin([SIX_D, FIVE_D]).all():
        raise ValueError("Invalid candidate evidence class")
    vel = ["vR_kms","vphi_kms","vz_kms","energy_v2_kms2","Lz_kpc_kms","vr_gc_kms","vt_gc_kms"]
    if raw.loc[raw.physical_status.eq(FIVE_D), vel].notna().any().any():
        raise ValueError("A 5D source has a full velocity in the adopted report")
    q = axis_values(raw)
    q["series"] = (np.where(q.prior_HV_claim,"matched","unmatched") + pd.Series(
                   np.where(q.physical_status.eq(SIX_D),"_6D","_5D"), index=q.index))
    return q


def build_density(root, path):
    cols = """intrinsic_bp_rp absolute_g teff logg kiel_valid calibrated_feh vphi_kms
    vR_kms vz_kms Lz_kpc_kms energy_v2_kms2 vr_gc_kms vt_gc_kms""".split()
    reference = axis_values(pd.read_parquet(path, columns=cols))
    candidate = candidate_data(root)
    count_table = []
    grids = {}
    for name, panel in PANELS.items():
        bg = select(reference, name, panel)
        fg = select(candidate, name, panel, candidates=True)
        for side, key in [(panel.xlim, panel.x), (panel.ylim, panel.y)]:
            if not fg[key].between(*sorted(side)).all():
                raise ValueError(f"Plot range {name} would clip a candidate {key}")
        bx = np.linspace(*sorted(panel.xlim), 160)
        by = np.linspace(*sorted(panel.ylim), 160)
        count = np.histogram2d(bg[panel.x], bg[panel.y], bins=(bx, by))[0].astype(np.uint32)
        grids[f"{name}_xedges"] = bx
        grids[f"{name}_yedges"] = by
        grids[f"{name}_counts"] = count
        count_table.append(dict(
            panel=name,x=panel.x,y=panel.y,x_unit=panel.xlabel_unit,y_unit=panel.ylabel_unit,
            x_left=panel.xlim[0],x_right=panel.xlim[1],y_bottom=panel.ylim[0],y_top=panel.ylim[1],
            reference_total=len(reference),reference_valid=len(bg),reference_in_axes=int(count.sum()),
            reference_outside_axes=len(bg)-int(count.sum()),candidate_valid=len(fg),
            **{f"candidates_{k}":int(fg.series.eq(k).sum()) for k in MARKERS}))
    np.savez_compressed(root / "density_grids.npz", **grids)
    pd.DataFrame(count_table).to_csv(root / "panel_counts.csv", index=False)


def draw(axis, name, candidate, grids, counts):
    panel = PANELS[name]
    density = grids[f"{name}_counts"].T
    if density.any():
        level = max(3., np.percentile(density[density > 0], 99.8))
        axis.pcolormesh(grids[f"{name}_xedges"], grids[f"{name}_yedges"],
                        np.ma.masked_equal(density, 0), cmap=GRAY, norm=LogNorm(1, level, clip=True),
                        shading="flat", rasterized=True, zorder=1)
    fg = select(candidate, name, panel, candidates=True)
    handles = []
    for series, (color, marker, label, fill) in MARKERS.items():
        sources = fg[fg.series.eq(series)]
        if sources.empty:
            continue
        axis.scatter(sources[panel.x], sources[panel.y], s=36 if fill else 49, marker=marker,
                     color=color, facecolors=color if fill else "white",
                     edgecolors="white" if fill else color, linewidths=.55 if fill else 1.15,
                     zorder=3 if fill else 4)
        handles.append(Line2D([], [], marker=marker, linestyle="", markerfacecolor=color if fill else "white",
                              markeredgecolor=color, markersize=6, label=f"{label} ({len(sources)})"))
    if name == "energy_Lz":
        axis.axhline(0, color="#262626", linestyle=(0, (3, 2)), lw=.8, zorder=2)
    axis.set(xlim=panel.xlim, ylim=panel.ylim, xlabel=panel.xlabel, ylabel=panel.ylabel)
    axis.set_box_aspect(1)
    axis.xaxis.set_major_locator(MaxNLocator(6))
    axis.yaxis.set_major_locator(MaxNLocator(6))
    reference = int(counts.loc[name, "reference_in_axes"])
    handles.append(Patch(facecolor="#BBBBBB", linewidth=0, label=f"DESI reference ({reference:,})"))
    return handles


def save(figure, root, name):
    for extension in ("png", "pdf", "svg"):
        figure.savefig(root / f"{name}.{extension}", dpi=300)
    plt.close(figure)


def plot(root, style):
    c = candidate_data(root)
    counts = pd.read_csv(root / "panel_counts.csv").set_index("panel")
    plots = root / "figures"
    plots.mkdir(exist_ok=True)
    with np.load(root / "density_grids.npz") as density, plt.style.context(style):
        for name in PANELS:
            fig, ax = plt.subplots(figsize=(6.4, 6.4))
            fig.subplots_adjust(left=.155, right=.96, top=.960, bottom=.235)
            keys = draw(ax, name, c, density, counts)
            fig.legend(handles=keys, loc="lower center", bbox_to_anchor=(.54,.026),
                       ncol=2, columnspacing=1.6, handletextpad=.45)
            save(fig, plots, name)
        for group, names in GROUPS.items():
            fig, axes = plt.subplots(1, 3, figsize=(16.8, 6.2))
            fig.subplots_adjust(left=.063, right=.986, top=.955, bottom=.223, wspace=.28)
            for letter, ax, name in zip("abc", axes, names, strict=True):
                keys = draw(ax, name, c, density, counts)
                ax.text(.025,.965,letter,transform=ax.transAxes,fontweight="bold",va="top",fontsize=13,zorder=6)
                ax.legend(handles=keys, loc="upper center", bbox_to_anchor=(.5,-.168), ncol=2,
                          fontsize=9.2, columnspacing=1.05, handletextpad=.4)
            save(fig, plots, group)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="Use the Perlmutter parquet to build the density inputs")
    parser.add_argument("--density-only", action="store_true")
    parser.add_argument("--style", type=Path, default=Path(__file__).with_name("dr3_population.mplstyle"))
    args = parser.parse_args()
    if args.reference:
        build_density(args.root, args.reference)
    if not args.density_only:
        plot(args.root, args.style)


if __name__ == "__main__":
    main()
