"""Render the DESI–Gaia report plots from an extracted report bundle."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

BLUE, ORANGE, GREEN, PURPLE = "#0072B2", "#C54F14", "#008263", "#805591"
GRAY, BLACK = "#7A8086", "#22272C"
STUDIES = {
    "Bhat 2026": ("Bhat et al.", BLUE, "o"),
    "Cavieres 2026a": ("DESI-312", GREEN, "s"),
    "Deng 2026": ("DESI-HVS1", ORANGE, "^"),
    "Li 2021": ("Li et al. 2021", "#9B6616", "v"),
    "Li and Huang 2023": ("Li et al. 2023", PURPLE, "D"),
    "Liao 2024": ("Liao et al. 2024", "#AD4269", "P"),
}
WINDOW_LABELS = {"Hg":r"H$\gamma$", "Fe_blue":"Fe, blue arm", "Fe_red":"Fe, red arm",
                 "Mg":"Mg b", "CaH":"CaH", "TiO":"TiO", "NaI":"Na I", "CaT":"Ca II triplet"}

def bounds(row, stem):
    return [float(row.get(f"{stem}{q}", np.nan)) for q in (16, 50, 84)]

def interval_error(values):
    lo, med, hi = values
    if np.all(np.isfinite(values)) and lo <= med <= hi:
        return [[med - lo], [hi - med]]
    return None

def panel_labels(axes):
    for i, ax in enumerate(np.ravel(axes)):
        ax.text(-0.045, 1.115, chr(97 + i), transform=ax.transAxes,
                fontweight="bold", ha="right", va="top")

def save(fig, root, name, profile):
    dest = root / "figures" / ("slides" if profile == "slides" else "")
    dest.mkdir(exist_ok=True, parents=True)
    for extension in ("pdf", "svg", "png"):
        fig.savefig(dest / f"{name}.{extension}", dpi=180, facecolor="white")
    plt.close(fig)

def comparison(root, profile, control=False):
    filename="known_distance_swap_current" if control=="current" else "known_velocity_comparison"
    data = pd.read_csv(root / f"tables/{filename}.csv", dtype={"source_id":str})
    xs, ys = ("control_x", "control_y") if control else ("published_v", "current_v")
    rows = data[data[f"{xs}50"].notna() & data[f"{ys}50"].notna()].copy()
    max_v = float(rows[[f"{xs}50", f"{ys}50"]].max().max())
    limit = 1000 if max_v > 1000 else max(600, 100*np.ceil(max_v/100) + 100)
    fig, ax = plt.subplots(figsize=(7.7, 6.3) if profile == "slides" else (5.0, 4.5), layout="constrained")
    ax.plot([0, limit], [0, limit], "--", color=GRAY, lw=1)
    ax.axhline(400, color="#C5C9CD", lw=.8, zorder=0)
    ax.axvline(400, color="#C5C9CD", lw=.8, zorder=0)
    present=set()
    has_point_only=False
    for row in rows.to_dict("records"):
        x, y = bounds(row, xs), bounds(row, ys)
        label = str(row.get("label", ""))
        ref = row.get("reference")
        if control and (label.startswith("Bhat-") or label in ("DESI-312", "DESI-HVS1")):
            ref = "Bhat 2026" if label.startswith("Bhat-") else next(key for key, style in STUDIES.items() if style[0] == label)
        present.add(ref)
        _, color, marker = STUDIES.get(ref, ("Other", PURPLE, "D"))
        xerr, yerr = interval_error(x), interval_error(y)
        ax.errorbar(min(x[1], .996*limit), min(y[1], .996*limit),
                    xerr=xerr if x[1] < limit else None, yerr=yerr if y[1] < limit else None,
                    fmt=marker if y[1] < limit else "^", ms=6.0, mec=color, clip_on=y[1] < limit,
                    mfc=color if control or row.get("current_condition") == "adopted 6D" else "white",
                    ecolor=color, elinewidth=.9, capsize=2, alpha=.83, zorder=3)
        if not control and xerr is None:
            has_point_only=True
            ax.plot(x[1], min(y[1], .996*limit), ".", ms=2.0, color=color, zorder=5)
        if label in ("DESI-312","DESI-HVS1") or y[1] >= limit:
            if y[1] >= limit:
                shown = f"({x[1]:,.0f}, {y[1]:,.0f})" if x[1] >= limit else f"{y[1]:,.0f}"
                label = f"{label or row['source_id']}  {shown}"
            if y[1] >= limit:
                ax.annotate(label, (min(x[1],.996*limit),limit), xytext=(-5,-8),
                            textcoords="offset points", ha="right", va="top", color=color)
            else:
                ax.annotate(label, (x[1],y[1]), xytext=(8,-13 if label=="DESI-312" else 8),
                            textcoords="offset points", color=color)
    handles=[Line2D([],[],marker=marker,linestyle="",mfc=color if control else "white",mec=color,label=name)
             for key,(name,color,marker) in STUDIES.items() if key in present]
    if not control:
        handles.extend([Line2D([],[],marker="o",ls="",mfc=BLACK,mec=BLACK,label="Adopted 6D"),
                        Line2D([],[],marker="o",ls="",mfc="white",mec=BLACK,label="Distance-conditional replay")])
    if has_point_only:
        handles.append(Line2D([],[],marker=r"$\odot$",linestyle="",color=GRAY,label="Published point only"))
    ax.legend(handles=handles, loc="lower right", frameon=False, fontsize="small")
    if control:
        xlabel="Speed at current distance (km/s)" if control=="current" else "Speed at DR1 SpecDis distance (km/s)"
        ax.set(xlabel=xlabel, ylabel="Speed at published distance (km/s)")
    else:
        ax.set(xlabel="Published Galactocentric speed (km/s)",ylabel="Project Galactocentric speed (km/s)")
    ax.set(xlim=(0,limit),ylim=(0,limit),aspect="equal")
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    name="known_distance_swap_current" if control=="current" else ("known_distance_swap" if control else "known_speed_agreement")
    save(fig,root,name,profile)

def population(root,profile):
    a=pd.read_csv(root/"tables/candidate_catalogue_preliminary.csv",dtype={"source_id":str})
    bg=pd.read_parquet(root/"plot_data/background_CMD_and_dynamics.parquet")
    fig,ax=plt.subplots(2,2,figsize=(11,7) if profile=="slides" else (7.2,5.7),layout="constrained")
    fields=[("color050","MG50",r"$(G_{BP}-G_{RP})_0$ (mag)",r"$M_G$ (mag)"),
            ("teff","logg",r"$T_{\rm eff}$ (K)",r"$\log g$ (cgs)"),
            ("vphi50","meridional",r"$v_\phi$ (km/s)",r"$(v_R^2+v_z^2)^{1/2}$ (km/s)"),
            ("Lz50","E50",r"$L_z$ ($10^3$ kpc km/s)",r"$E_{\rm v2}$ ($10^5$ km$^2$/s$^2$)")]
    bg["meridional"]=np.hypot(bg.vR50,bg.vz50)
    a["adopted_meridional"]=np.hypot(a.adopted_vR50,a.adopted_vz50)
    for i,(x,y,xlab,ylab) in enumerate(fields):
        axis=ax.flat[i]
        xx,yy = ("adopted_"+x,"adopted_"+y) if i!=1 else (x,y)
        xscale,yscale=(1000,100000) if i==3 else (1,1)
        axis.scatter(bg[x]/xscale,bg[y]/yscale,s=3,c="#ABB2B9",alpha=.30,linewidths=0,rasterized=True)
        for prior,color,marker,category in [(False,BLUE,"o","Unmatched to checked HV lists"),(True,ORANGE,"D","Prior HV claim")]:
            m=a.prior_HV_claim.eq(prior)
            if i>=2:
                m &= a.physical_status.eq("supported_6D_preliminary")
            q=a.loc[m].dropna(subset=[xx,yy])
            base=q.physical_status.eq("supported_6D_preliminary")
            for use, face in [(base,color),(~base,"none")]:
                axis.scatter(q.loc[use,xx]/xscale,q.loc[use,yy]/yscale,s=17,
                             edgecolors=color,facecolors=face,marker=marker,linewidths=.7,alpha=.83)
        axis.set(xlabel=xlab,ylabel=ylab)
        axis.text(.99,.97,f"n = {len(a[[xx,yy]].dropna()) if i<2 else len(a[a.physical_status.eq('supported_6D_preliminary')][[xx,yy]].dropna())}",
                  transform=axis.transAxes,ha="right",va="top",color=GRAY)
    ax[0,0].invert_yaxis()
    ax[0,1].invert_xaxis()
    ax[0,1].invert_yaxis()
    ax[1,1].axhline(0,color=GRAY,lw=.8,ls="--")
    handles=[
        Line2D([],[],marker=marker,ls="",mfc=color,mec=color,label=label)
        for color,marker,label in [(BLUE,"o","Unmatched to checked HV lists"),(ORANGE,"D","Prior HV claim"),("#ABB2B9","o","Reference sample")]
    ]
    handles.append(Line2D([],[],marker="o",ls="",mfc="white",mec=BLACK,label="5D lower bound"))
    fig.legend(handles=handles,loc="outside upper center",ncol=2 if profile=="print" else 4,frameon=False)
    panel_labels(ax)
    save(fig,root,"sample_CMD_phase_space",profile)

def spectra(root,profile):
    showcase=pd.read_csv(root/"tables/showcase_sources.csv",dtype={"source_id":str}).set_index("source_id")
    for box in sorted((root/"plot_data").glob("source_*")):
        meta=json.loads((box/"model_and_measurement_provenance.json").read_text())
        s=meta["source_id"]
        row=showcase.loc[s]
        flux=pd.read_parquet(box/"residuals.parquet")
        flux=flux[flux.metric.eq("chi2")]
        first=flux.groupby("family").standardized_residual.apply(lambda z: (z.dropna()**2).sum()).idxmin()
        epochs=pd.read_csv(box/"epochs.csv")
        epoch_ok=epochs.mjd.notna() & epochs.vrad.notna() & epochs.rvs_warn.eq(0) & epochs.vrad_err.gt(0)
        fig=plt.figure(figsize=(12,6.5) if profile=="slides" else (7.2,4.9),layout="constrained")
        gs=fig.add_gridspec(2,6)
        axes=[fig.add_subplot(gs[0,i:i+2]) for i in (0,2,4)]
        if len(meta["windows"]) >= 4:
            axes.extend(fig.add_subplot(gs[1,i:i+2]) for i in (0,2,4))
        else:
            axes.extend([fig.add_subplot(gs[1,:3]),fig.add_subplot(gs[1,3:])])
        fig.suptitle("Gaia DR3 "+s, fontweight="bold")
        for i,w in enumerate(meta["windows"][:4]):
            ax=axes[i]
            frame=flux[flux.window.eq(w)].sort_values("wave")
            best=frame[frame.family.eq(first)]
            for family,t in frame.groupby("family"):
                good=t.used
                ax.plot(t.wave,(t.fit/t.continuum).where(good),color=ORANGE if family!=first else BLUE,
                        lw=1.10,ls="--" if family!=first else "-",alpha=.8)
            f=(best.flux/best.continuum).where(best.used)
            err=(best.error/best.continuum).where(best.used)
            ax.plot(best.wave,f,color=BLACK,lw=.9)
            ax.fill_between(best.wave,f-err,f+err,color=GRAY,alpha=.22,linewidth=0)
            if len(best):
                y=np.clip(best.standardized_residual.to_numpy(float),-5,5)
                ax2=ax.inset_axes([0,.025,1,.18])
                ax2.plot(best.wave,y,color=GRAY,lw=.55)
                ax2.axhline(0,color=GRAY,lw=.5)
                ax2.set(ylim=(-5,5),xlim=ax.get_xlim(),xticks=[],yticks=[])
                ax2.patch.set_alpha(0)
                ax2.spines[["top","bottom","left","right"]].set_visible(False)
                yl,yh=ax.get_ylim()
                ax.set_ylim(yl-.24*(yh-yl),yh)
            ax.set(title=WINDOW_LABELS.get(w,w),xlabel="Vacuum wavelength (Å)",ylabel="Normalized flux")
        ax=axes[-2]
        if epoch_ok.any():
            dates=epochs.loc[epoch_ok,"mjd"].to_numpy()
            starts=int(dates.min())
            ax.errorbar(dates-starts,epochs.loc[epoch_ok,"vrad"],yerr=epochs.loc[epoch_ok,"vrad_err"],
                        color=BLACK,marker="o",linestyle="",ms=4,capsize=2)
            if np.isfinite(row.adopted_RV):
                ax.axhline(row.adopted_RV,color=BLUE,lw=1.0)
            ax.set(xlabel=f"Days since MJD {starts}",ylabel="Heliocentric RV (km/s)",title="Independent exposures")
            if len(dates)==1:
                ax.set(xticks=[dates[0]-starts],xlim=(0,1))
        else:
            rv=pd.read_csv(box/"rv.csv")
            rv=rv[rv.preferred & rv.expid.eq(0) & ~rv.group.eq("all") & rv.informative]
            y=np.arange(len(rv))
            ax.errorbar(rv.rv,y,xerr=rv.error_curvature,color=GRAY,marker="o",linestyle="",capsize=2)
            ax.set(yticks=y,yticklabels=rv.group,xlabel="Heliocentric RV (km/s)",title="Coadd window fits")
        ax=axes[-1]
        with np.load(box/"joint_posterior.npz") as d:
            conditional="v" not in d.files
            v=d["floor"] if conditional else np.linalg.norm(d["v"],axis=-1)
            ax.hist(v,bins=38,weights=d["weight"],density=True,histtype="stepfilled",color=BLUE,alpha=.27)
            ax.hist(v,bins=38,weights=d["weight"],density=True,histtype="step",color=BLUE,lw=1.2)
        ax.axvline(400,color=GRAY,lw=1,ls="--")
        ax.set(xlabel="Galactocentric speed (km/s)",ylabel="Posterior density",title="RV-free floor" if conditional else "Adopted 6D speed")
        fig.legend(handles=[Line2D([],[],color=c,ls=style,label=name)
                            for c,style,name in [(BLACK,"-","DESI coadd"),(BLUE,"-","Preferred fit"),(ORANGE,"--","Alternative fit"),(GRAY,"-","Residual strip")]],
                   loc="outside lower center",ncol=2 if profile=="print" else 4,frameon=False)
        panel_labels(axes)
        save(fig,root,f"showcase_{s}",profile)

def apogee(root,profile):
    p=root/"plot_data"
    fit=pd.read_parquet(p/"apogee_global_native_fits.parquet")
    curve=pd.read_csv(p/"apogee_global_profile.csv")
    windows=pd.read_csv(root/"tables/apogee_window_contributions.csv")
    mask=pd.read_parquet(p/"apogee_native_masks.parquet")
    print_cols={c.lower():c for c in curve}
    rvcol=next(print_cols[c] for c in ("rv_kms","rv") if c in print_cols)
    chicol=next(print_cols[c] for c in ("chi2","chi2_profile","global_chi2","total_chi2") if c in print_cols)
    mode="optical-like"
    alt="near zero"
    score=windows[windows["mode"].isin([mode,alt])].pivot(index="window",columns="mode",values="chi2")
    key=(score[alt]-score[mode]).nlargest(2).index
    fig,ax=plt.subplots(1,3,figsize=(12,3.7) if profile=="slides" else (7.2,2.8),layout="constrained")
    ax[0].plot(curve[rvcol],curve[chicol]-curve[chicol].min(),color=BLACK,lw=1)
    for i,c in [(mode,BLUE),(alt,ORANGE)]:
        best=windows.loc[windows["mode"].eq(i),"rv_kms"].iloc[0]
        ax[0].axvline(best,color=c,lw=1.0,ls="--")
    ax[0].set(xlabel="Barycentric RV (km/s)",ylabel=r"$\Delta\chi^2$ from grid minimum",title="Global RV scan")
    for axis,j in zip(ax[1:],key,strict=True):
        r=fit[fit.window.eq(j)].sort_values("wave")
        t=r[r["mode"].eq(mode)]
        delta=(t.fit.to_numpy()-r[r["mode"].eq(alt)].fit.to_numpy())/t.error.to_numpy()
        smoothed=pd.Series(delta**2).rolling(19,center=True,min_periods=5).mean().to_numpy()
        center=t.wave.iloc[np.nanargmax(smoothed)]
        lo,hi=max(t.wave.min(),center-10),min(t.wave.max(),center+10)
        metadata=windows[(windows.window.eq(j))&(windows["mode"].eq(mode))].iloc[0]
        masked=mask[(mask.detector.eq(metadata.detector)) & ~mask.used & mask.wave.between(lo,hi)]
        axis.fill_between(t.wave,t.flux-t.error,t.flux+t.error,color=GRAY,alpha=.16,lw=0)
        axis.plot(t.wave,t.flux,".",color=BLACK,ms=2)
        ymin,ymax=np.nanpercentile(t.flux,[1,99])
        axis.plot(masked.wave,np.broadcast_to(ymin-.012,len(masked)),"|",ms=3,color=GRAY)
        for m,c in [(mode,BLUE),(alt,ORANGE)]:
            q=r[r["mode"].eq(m)]
            axis.plot(q.wave,q.fit,".",ms=1.9,color=c)
        axis.set(xlabel="Vacuum wavelength (Å)",ylabel="Normalized flux",xlim=(lo,hi),
                 title=f"Detector {metadata.detector+1} · window {j}")
        axis.xaxis.set_major_locator(MaxNLocator(4))
    fig.legend(handles=[Line2D([],[],color=c,label=l) for c,l in
                        [(BLACK,"APOGEE visit"),(BLUE,"Optical-like RV"),(ORANGE,"Near-zero RV"),(GRAY,"Masked pixels")]],
               loc="outside lower center",ncol=2 if profile=="print" else 4,frameon=False)
    panel_labels(ax)
    save(fig,root,"apogee_native_LSF",profile)

def sensitivity(root,profile):
    d=pd.read_csv(root/"tables/distance_sensitivity_display.csv",dtype={"source_id":str})
    fig,ax=plt.subplots(figsize=(9,5) if profile=="slides" else (7.1,4.4),layout="constrained")
    color={"comparison":GRAY,"supported":BLUE,"conditional":ORANGE}
    names=[]
    for y,row in enumerate(d.to_dict("records")):
        names.append(row["label"])
        ax.errorbar(row["v50"],y,xerr=interval_error(bounds(row,"v")),fmt="o",ms=5,
                    mfc="white" if row["decision"]=="conditional" else color[row["decision"]],
                    mec=color[row["decision"]],ecolor=color[row["decision"]],elinewidth=1.0,capsize=2)
    ax.axvline(400,color=GRAY,ls="--",lw=1)
    ax.set(yticks=np.arange(len(d)),yticklabels=names,xlabel="Galactocentric speed (km/s)")
    ax.invert_yaxis()
    save(fig,root,"distance_model_sensitivity",profile)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--profile",choices=("print","slides","both"),default="both")
    args=parser.parse_args()
    for profile in (("print","slides") if args.profile=="both" else (args.profile,)):
        size=10.5 if profile=="slides" else 7.5
        with plt.rc_context({"font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","Liberation Sans","DejaVu Sans"],
                             "font.size":size,"axes.spines.top":False,"axes.spines.right":False,
                             "axes.linewidth":.8,"xtick.major.width":.8,"ytick.major.width":.8,
                             "pdf.fonttype":42,"svg.fonttype":"none"}):
            comparison(args.root,profile)
            comparison(args.root,profile,control=True)
            comparison(args.root,profile,control="current")
            population(args.root,profile)
            spectra(args.root,profile)
            apogee(args.root,profile)
            sensitivity(args.root,profile)

if __name__=="__main__":
    main()
