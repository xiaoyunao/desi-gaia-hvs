"""Make discussion figures and retain their quantitative backing tables."""

import argparse
from collections import defaultdict
from pathlib import Path

import astropy.units as u
import healpy as hp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
import numpy as np

from .distance_review import number
from .full_rvs_summary import FOCUS
from .orbits import milky_way_models
from .recovery import dump_csv, read_csv
from .velocity_plot import FIGURE_STYLE

COLORS = {"iron": "#394B56", "loa": "#009E73", "matterhorn": "#0072B2", "internal": "#0072B2",
          "new": "#AA4499", "known": "#D55E00"}
MODEL = {"survey_fixed": ("Fixed survey distance", "#0072B2", "o"),
         "Bailer_Jones_geo_fixed": ("Gaia geometric", "#7A5195", "s"),
         "Bailer_Jones_photogeo_fixed": ("Gaia photogeometric", "#009E73", "D"),
         "Gaia_EDSD_1.35kpc": ("Gaia likelihood, 1.35 kpc prior", "#D55E00", "v"),
         "Gaia_EDSD_5kpc": ("Gaia likelihood, 5 kpc prior", "#CC79A7", "^"),
         "Gaia_plus_nonparallax_NN_modulus": ("Gaia + spectrophotometric", "#333333", "P")}


def save(fig, out, label):
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{label}.{ext}", dpi=280, bbox_inches="tight")
    plt.close(fig)


def tidy(axes):
    for ax in np.atleast_1d(axes).flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(direction="out")


def footprint(run, out):
    data = read_csv(run / "coverage_bins.csv")
    bins = defaultdict(list)
    for row in data:
        if row["bin_left"] != "unknown":
            bins[row["cohort"], row["field"]].append(row)
    fig = plt.figure(figsize=(11.5, 4.9), layout="constrained")
    layout = fig.add_gridspec(2, 2, width_ratios=(1.5, 1))
    sky = fig.add_subplot(layout[:, 0], projection="mollweide")
    mag = fig.add_subplot(layout[0, 1])
    dist = fig.add_subplot(layout[1, 1])
    field = "sky_nside16_nested"
    parent = np.array([int(r["strict_6d"]) for r in bins["iron", field]])
    gain = np.sum([[int(r["desi_only_rv_6d"]) for r in bins[f"{p}:new_strict_6d_vs_iron", field]]
                   for p in ("matterhorn", "loa", "iron")], axis=0)
    ra, dec = hp.pix2ang(16, np.arange(len(gain)), nest=True, lonlat=True)
    lon = -np.radians((ra + 180) % 360 - 180)
    sky.scatter(lon[parent > 0], np.radians(dec[parent > 0]), c="#D7DBDF", marker="h", s=17,
                linewidths=0, label="DR1 6D footprint")
    i = gain > 0
    if np.any(i):
        image = sky.scatter(lon[i], np.radians(dec[i]), c=gain[i], cmap="viridis",
                            norm=LogNorm(vmin=1, vmax=max(2, gain[i].max())), s=18, marker="h", linewidths=0)
        bar = fig.colorbar(image, ax=sky, orientation="horizontal", pad=0.06, shrink=.73, aspect=23)
        bar.set_label("Additional 6D sources without Gaia RV per pixel")
    sky.grid(alpha=.2)
    ticks = np.arange(-150, 151, 30)
    sky.set_xticks(np.radians(ticks), labels=[f"{-tick % 360}°" for tick in ticks])
    sky.legend(loc="upper left", frameon=False, fontsize=8)
    sky.set_xlabel("ICRS right ascension")
    for ax, field, text in ((mag, "g", "Gaia $G$ (mag)"), (dist, "distance_kpc", "Distance (kpc)")):
        base = bins["iron", field]
        edges = np.array([float(r["bin_left"]) for r in base]+[float(base[-1]["bin_right"])])
        if field == "distance_kpc":
            edges[-1] = 100
            edges[0] = .1
            ax.set_xscale("log")
        y_iron = np.array([int(r["desi_only_rv_6d"]) for r in base])
        y_new = np.sum([[int(r["desi_only_rv_6d"]) for r in bins[f"{p}:new_strict_6d_vs_iron", field]]
                        for p in ("matterhorn", "loa", "iron")], axis=0)
        ax.stairs(np.maximum(y_iron, .8), edges, color=COLORS["iron"], lw=2, label="DR1")
        ax.stairs(np.maximum(y_new, .8), edges, color=COLORS["internal"], lw=2, label="Additional")
        ax.set_yscale("log")
        ax.set(xlabel=text, ylabel="Sources / bin")
        if field == "distance_kpc":
            ax.set_xticks((0.1, 1, 10, 80), labels=("0.1", "1", "10", "≥64"))
        if field == "g":
            ax.set_xlim(9, 22)
            ax.legend(loc="upper left", frameon=False, fontsize=9)
    tidy([mag, dist])
    save(fig, out, "01_coverage")


def density(run, out):
    rows = read_csv(run / "velocity_density.csv")
    rows = [r for r in rows if r["population"] == "normal_recommended"]
    if not rows:
        return
    r = np.geomspace(.18, 150, 65)
    v = np.linspace(0, 1800, 91)
    grid = np.zeros((64, 90))
    for row in rows:
        i = np.argmin(np.abs(r-float(row["r_lo_kpc"])))
        j = np.argmin(np.abs(v-float(row["v_lo_kms"])))
        grid[i, j] += int(row["coadds"])
    pos = np.column_stack((-r, r * 0, r * 0))
    fig, ax = plt.subplots(figsize=(7.7, 4.8), layout="constrained")
    hist = ax.pcolormesh(r, v, grid.T, shading="flat", cmap="Greys", norm=LogNorm(1, max(2, grid.max())),
                         rasterized=True)
    fig.colorbar(hist, ax=ax, label="Selected coadds / bin")
    for tag, potential in milky_way_models().items():
        escape = np.sqrt(-2 * potential.energy(pos.T * u.kpc).to_value((u.km/u.s)**2))
        ax.plot(r, escape, color="#0072B2", lw=1.8, ls="-" if tag == "v2" else "--",
                label=f"Escape speed, Gala {tag}")
    literature = {r["source_id_dr3"] for r in read_csv(run / "priority_literature_matches.csv")
                  if r["identity"] != "ambiguous_DR2_DR3_neighbourhood"}
    subset = []
    if (run / "posterior_kinematics.csv").exists():
        all_p = read_csv(run / "posterior_kinematics.csv")
        for row in all_p:
            if (row["scenario"] != "DR3_measured_errors" or row["cohort"] == "representative_parent"
                    or row["distance_model"] != "survey_fixed"):
                continue
            status = "known" if row["source_id_dr3"] in literature else "new"
            x, y = [number(row, f"{k}_p50") for k in ("r_gc_kpc", "speed_gc_kms")]
            xlo, xhi = [number(row, f"r_gc_kpc_p{q}") for q in (16, 84)]
            ylo, yhi = [number(row, f"speed_gc_kms_p{q}") for q in (16, 84)]
            subset.append(dict(row, literature_plot_class=status))
            if not .21 < x < 90:
                continue
            if y > 1300:
                ax.annotate("", (x, 1285), xytext=(x, 1195),
                            arrowprops={"arrowstyle": "-|>", "lw": 1.15, "color": COLORS[status]})
                continue
            ax.errorbar(x, y, xerr=[[x-xlo], [xhi-x]], yerr=[[y-ylo], [yhi-y]],
                        color=COLORS[status], fmt="D" if status == "known" else "o", ms=4.7,
                        lw=0.95, capsize=1.5, alpha=.80, zorder=4)
    dump_csv(out / "02_velocity_points.csv", subset)
    marks = [Line2D([], [], marker=m, color=COLORS[tag], ls="none", label=lab, markersize=6)
             for tag, m, lab in (("known", "D", "Catalog overlap"), ("new", "o", "Prior status under review"))]
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles + marks, labels + [handle.get_label() for handle in marks], frameon=False, fontsize=9)
    ax.set(xscale="log", xlim=(.22, 90), ylim=(0, 1300),
           xlabel="Galactocentric radius (kpc)", ylabel="Galactocentric speed (km/s)")
    tidy(ax)
    save(fig, out, "02_velocity_radius")


def recovery(run, out):
    table = read_csv(run / "known_source_recovery.csv")
    picked = {}
    for row in table:
        label = row.get("baseline_label","")
        if label and row.get("v_gc_at_paper_dist_kms") and row.get("v_gc"):
            picked.setdefault((label, row["production"]), row)
    if not picked:
        return
    fig, ax = plt.subplots(figsize=(6.3, 5.2), layout="constrained")
    marker = {"iron":"o", "loa":"s", "matterhorn":"^"}
    for p in ("iron", "loa", "matterhorn"):
        subset = [r for (_, name), r in picked.items() if name == p]
        ax.scatter([number(row, "v_gc_at_paper_dist_kms") for row in subset],
                   [number(row, "v_gc") for row in subset], s=50, marker=marker[p],
                   facecolor=COLORS[p], edgecolor="white", lw=.55, label=p.title(), alpha=.83)
    max_speed = np.nanmax([max(number(r, "v_gc_at_paper_dist_kms"), number(r, "v_gc")) for r in picked.values()])
    ax.axline((0, 0), slope=1, color="#707575", lw=1, ls=":")
    for i, label in enumerate(("DESI-312", "DESI-HVS1")):
        row = picked.get((label, "matterhorn")) or picked.get((label, "iron"))
        if row:
            ax.annotate(label, (number(row,"v_gc_at_paper_dist_kms"),number(row,"v_gc")),
                        xytext=(8, 9 if i else -13), textcoords="offset points", fontsize=9)
    ax.set(xlim=(0, max_speed*1.08), ylim=(0,max_speed*1.08), aspect="equal",
           xlabel="Recomputed speed at published distance (km/s)",
           ylabel="Recomputed speed at survey distance (km/s)")
    ax.legend(frameon=False)
    tidy(ax)
    dump_csv(out / "03_recovery_points.csv", list(picked.values()))
    save(fig, out, "03_known_recovery")


def distances_and_dr4(run, out):
    rows = read_csv(run/"posterior_kinematics.csv")
    focus = sorted(FOCUS)
    dr3 = [r for r in rows if r["scenario"]=="DR3_measured_errors"
           and r["cohort"] != "representative_parent" and int(r["source_id_dr3"]) in FOCUS
           and r["distance_model"] in MODEL]
    if dr3:
        fig, axes = plt.subplots(1,3,figsize=(11.6,4.2),layout="constrained",sharex=True,sharey=True)
        points = []
        for sid, ax in zip(focus, axes, strict=True):
            hits = [r for r in dr3 if int(r["source_id_dr3"])==sid]
            priority = next((p for p in ("matterhorn","loa","iron") if any(r["production"]==p for r in hits)), "")
            dedup = {r["distance_model"]:r for r in reversed(hits) if r["production"]==priority}
            for label, (lab,color,marker) in MODEL.items():
                row = dedup.get(label)
                if not row:
                    continue
                points.append(row)
                x,y = (number(row,k+"_p50") for k in ("distance_kpc","speed_gc_kms"))
                ex,ey = ([x-number(row,"distance_kpc_p16"),number(row,"distance_kpc_p84")-x],
                         [y-number(row,"speed_gc_kms_p16"),number(row,"speed_gc_kms_p84")-y])
                ax.errorbar(x,y,xerr=np.array(ex)[:,None],yerr=np.array(ey)[:,None], color=color, fmt=marker,
                            lw=1.45, ms=7.0, capsize=2,label=lab)
                ax.plot(x, number(row,"escape_v2_p50_kms"), "_", color="#60666D", alpha=.65, ms=8)
            ax.set(xlabel="Heliocentric distance (kpc)", title=f"Gaia DR3 …{str(sid)[-8:]}",
                   xscale="log", yscale="log")
            ax.set_xticks([1,2,4,8,16],labels=["1","2","4","8","16"])
            ax.set_yticks([400,600,1000,2000,5000,10000],labels=["400","600","1,000","2,000","5,000","10,000"])
        axes[0].set_ylabel("Galactocentric speed (km/s)")
        if points:
            for axis, field in (("x", "distance_kpc"), ("y", "speed_gc_kms")):
                low = min(number(row, f"{field}_p16") for row in points)
                high = max(number(row, f"{field}_p84") for row in points)
                getattr(axes[0], f"set_{axis}lim")(.8 * low, 1.15 * high)
        handles = [Line2D([],[],ls="none", marker=marker, color=color,label=lab)
                   for lab,color,marker in MODEL.values() if any(MODEL[r["distance_model"]][0]==lab for r in points)]
        if handles:
            handles.append(Line2D([],[],ls="none",marker="_",color="#60666D",label="Local escape speed"))
            fig.legend(handles=handles,frameon=False,fontsize=8,ncol=4,loc="upper center",
                       bbox_to_anchor=(.5,-.02))
        tidy(axes)
        dump_csv(out / "04_distance_points.csv", points)
        save(fig,out,"04_distance_dependence")
    sensitivity = read_csv(run / "dr4_sensitivity.csv")
    sample = [r for r in sensitivity if r["cohort"]=="representative_parent"]
    fig, axes = plt.subplots(1,2,figsize=(9.8,4.1),layout="constrained")
    bins = (0,15,17,18,19,20,30)
    summary = []
    display = ("survey_fixed","Gaia_EDSD_1.35kpc","Gaia_plus_nonparallax_NN_modulus")
    for lab in display:
        selected = [r for r in sample if r["distance_model"]==lab]
        for lo, hi in zip(bins[:-1],bins[1:],strict=True):
            group = [r for r in selected if lo<=number(r,"gaia_g")<hi]
            if not group:
                continue
            for field in ("speed_gc_kms","distance_kpc"):
                values = np.array([number(r,field+"_halfwidth_reduction") for r in group])
                group_count = defaultdict(int)
                for rr in group:
                    group_count[rr["production"],rr["stratum_code"]] += 1
                weights = np.array([number(rr,"stratum_n_objects")/
                                    group_count[rr["production"],rr["stratum_code"]] for rr in group])
                valid = np.isfinite(values) & (weights > 0)
                values, weights = values[valid], weights[valid]
                if not len(values):
                    continue
                idx = np.argsort(values)
                qs = np.interp([.16,.5,.84],np.cumsum(weights[idx])/np.sum(weights),values[idx])
                summary.append(dict(model=lab, field=field, g_left=lo,g_right=hi,n_drawn_sources=len(values),
                                    estimated_parent_weight=sum(weights), p16=qs[0],p50=qs[1],p84=qs[2]))
    for ax, field, axis_title in zip(axes,("speed_gc_kms","distance_kpc"),("Speed interval","Distance interval"),strict=True):
        for model in display:
            g = [r for r in summary if r["model"]==model and r["field"]==field]
            if not g:
                continue
            xs = [(max(12,r["g_left"])+min(22,r["g_right"]))/2 for r in g]
            med, a, b = [np.array([r[f"p{q}"] for r in g])*100 for q in (50,16,84)]
            label, color, marker = MODEL[model]
            ax.errorbar(xs,med,yerr=[med-a,b-med],label=label,color=color,lw=1.4,marker=marker,ms=6,capsize=2)
        ax.axhline(0,color="#80878D",lw=.8,ls=":")
        ax.set(xlabel="Gaia $G$ (mag)", ylabel=f"{axis_title} reduction (%)", xlim=(12.5,22))
    axes[0].legend(frameon=False,fontsize=8)
    tidy(axes)
    dump_csv(out / "05_dr4_precision_strata.csv",summary)
    if summary:
        save(fig,out,"05_dr4_error_reduction")
    else:
        plt.close(fig)


def epochs(run, out):
    path = run / "priority_rv_independent_epochs.csv"
    if not path.exists():
        return
    rows = [r for r in read_csv(path) if int(r["source_id_dr3"]) in FOCUS]
    if not rows:
        return
    fig, axes=plt.subplots(len(FOCUS),1,figsize=(7.6,6.1),layout="constrained",sharex=True)
    for sid, ax in zip(sorted(FOCUS),axes,strict=True):
        for p, marker in (("matterhorn","^"),("loa","s"),("iron","o")):
            subset = [r for r in rows if int(r["source_id_dr3"])==sid and r["production"]==p]
            for use in (True,False):
                keep = [r for r in subset if (r["strict_rv"]=="True")==use]
                x = [number(r,"MJD") for r in keep]
                if not np.any(np.isfinite(x)):
                    continue
                y,err=[[number(r,k) for r in keep] for k in ("VRAD","VRAD_ERR")]
                ax.errorbar(x,y,yerr=err,fmt=marker,ms=6.5,mfc=COLORS[p] if use else "white",
                            lw=1.25,capsize=2,color=COLORS[p],label=p.title())
        ax.text(.015,.92,f"Gaia DR3 …{str(sid)[-8:]}", transform=ax.transAxes,va="top",fontsize=9)
    axes[len(FOCUS)//2].set_ylabel("Heliocentric RV (km/s)")
    axes[-1].set_xlabel("Observation date (MJD)")
    tidy(axes)
    dump_csv(out/"06_rv_epoch_points.csv",rows)
    save(fig,out,"06_rv_epochs")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",type=Path,required=True)
    a=p.parse_args()
    out=a.run/"figures"
    out.mkdir(exist_ok=True)
    plt.rcParams.update(FIGURE_STYLE)
    for figure in (footprint,density,recovery):
        figure(a.run,out)
    if (a.run/"posterior_kinematics.csv").exists():
        distances_and_dr4(a.run,out)
    epochs(a.run,out)


if __name__=="__main__":
    main()
