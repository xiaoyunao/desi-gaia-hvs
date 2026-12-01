"""Render the full-population Gaia CMD and Galactocentric diagrams from portable results."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

CLASSES={"known":("s","#ae4c16","Literature fast star"),"ordinary":("o","#126599","DR3 candidate"),
         "wd":("D","#9365a5","WD / remnant"),"priority":("P","#197665","Follow-up target")}
PANELS={"cmd":("color","MG",r"$(G_{\rm BP}-G_{\rm RP})_0$ (mag)",r"$M_G$ (mag)"),
        "geo":("gcolor","gMG",r"$(G_{\rm BP}-G_{\rm RP})_0$ (mag)",r"$M_G$ (mag)"),
        "disk":("vR","vphi",r"$v_R$ (km s$^{-1}$)",r"$v_\phi$ (km s$^{-1}$)"),
        "chem":("Lz","feh",r"$L_z$ (kpc km s$^{-1}$)",r"Calibrated [Fe/H] (dex)"),
        "energy":("Lz","E",r"$L_z$ (kpc km s$^{-1}$)",r"$E$ ($10^5$ km$^2$ s$^{-2}$)"),
        "radial":("vr","vt",r"$v_r$ (km s$^{-1}$)",r"$v_t$ (km s$^{-1}$)")}

def render(out):
    plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","Helvetica","DejaVu Sans"],
        "font.size":12,"axes.labelsize":13,"axes.linewidth":1.1,"xtick.direction":"out","ytick.direction":"out",
        "xtick.major.size":5,"ytick.major.size":5,"pdf.fonttype":42,"ps.fonttype":42})
    data=pd.read_csv(out/"figure_candidates.csv.gz",dtype={"source_id":"string"})
    counts=pd.read_csv(out/"figure_population_counts.csv").set_index("panel")
    with np.load(out/"population_density.npz") as bg,np.load(out/"unresolved_density.npz") as un:
        for name,panels in [("01_Gaia_CMD",["cmd","geo"]),("02_phase_space",["disk","chem","energy","radial"])]:
            cmd=len(panels)==2
            fig,axes=plt.subplots(1 if cmd else 2,2,figsize=(11,6.1 if cmd else 9.3))
            fig.subplots_adjust(left=.095,right=.985,top=.80 if cmd else .87,bottom=.12 if cmd else .085,
                                hspace=.37,wspace=.28)
            for i,(ax,k) in enumerate(zip(axes.flat,panels)):
                xx,yy,xlabel,ylabel=PANELS[k]
                h=bg[k];xb,yb=bg[k+"_x"],bg[k+"_y"]
                ax.pcolormesh(xb,yb,np.ma.masked_less(h.T,1),norm=LogNorm(1,max(5,h.max())),cmap="Greys",rasterized=True)
                mass=gaussian_filter(un[k].astype(float),1.35)
                if mass.max()>0:
                    flat=np.sort(mass.ravel())[::-1];cum=np.cumsum(flat)/flat.sum()
                    levels=np.unique(np.array([flat[min(np.searchsorted(cum,p),len(flat)-1)] for p in (.85,.50)]))
                    lev=levels[(levels>0)&(levels<mass.max())]
                    if len(lev):ax.contour((xb[:-1]+xb[1:])/2,(yb[:-1]+yb[1:])/2,mass.T,
                        levels=lev,colors=["#778b9b"],linewidths=1.,linestyles="dashed",alpha=.85)
                for cl,(marker,color,label) in CLASSES.items():
                    sub=data[(data.group==cl)&np.isfinite(data[xx]+data[yy])]
                    hollow=cl in {"wd","priority"}
                    ax.scatter(sub[xx],sub[yy],s=34 if cl=="ordinary" else 42,marker=marker,
                        facecolors="none" if hollow else color,edgecolors=color if hollow else "white",
                        linewidths=1.05 if hollow else .55,alpha=.85,rasterized=len(sub)>500)
                for r in data[data.highlight.fillna("")!=""].to_dict("records"):
                    x,y=r[xx],r[yy]
                    if not np.isfinite(x+y):continue
                    if not (xb[0]<x<xb[-1] and yb[0]<y<yb[-1]):
                        if r["highlight"]=="H1" and not cmd:
                            xx0=np.clip(x,xb[0]+.03*np.ptp(xb),xb[-1]-.03*np.ptp(xb))
                            yy0=np.clip(y,yb[0]+.03*np.ptp(yb),yb[-1]-.03*np.ptp(yb))
                            ax.annotate("H1 off scale",(xx0,yy0),xytext=(0,-16),textcoords="offset points",
                                        ha="center",fontsize=9,arrowprops=dict(arrowstyle="-|>",color="#244963",lw=1.1))
                        continue
                    ax.annotate(r["highlight"],(x,y),xytext=(5,5),textcoords="offset points",fontsize=10,
                                color="#193c4b",bbox=dict(facecolor="white",alpha=.8,edgecolor="none",pad=.3))
                    if r.get(xx+"16",np.nan)<=x<=r.get(xx+"84",np.nan):
                        ax.plot([r[xx+"16"],r[xx+"84"]],[y,y],color="#285a4c",lw=1.35)
                    if r.get(yy+"16",np.nan)<=y<=r.get(yy+"84",np.nan):
                        ax.plot([x,x],[r[yy+"16"],r[yy+"84"]],color="#285a4c",lw=1.35)
                ax.set(xlim=(xb[0],xb[-1]),ylim=(yb[-1],yb[0]) if cmd else (yb[0],yb[-1]),xlabel=xlabel,ylabel=ylabel)
                if k=="energy":ax.axhline(0,color="#b44731",ls=":",lw=1.25)
                ax.spines[["top","right"]].set_visible(False)
                titles=dict(cmd="Distance and extinction available",geo="Geometric check · ϖ/σ > 10",
                            disk="Cylindrical velocities",chem="Chemistry and angular momentum",
                            energy="Orbital energy",radial="Spherical velocities")
                ax.set_title(f"{chr(97+i)}   {titles[k]}",loc="left",fontsize=13,pad=10,fontweight="medium")
                ax.text(.02,.025,f"Background  {counts.loc[k,'valid']:,}",transform=ax.transAxes,fontsize=10,
                        bbox=dict(facecolor="white",alpha=.85,edgecolor="none",pad=2))
            handles=[Line2D([],[],ls="none",marker=m,color=c,mfc="none" if cl in ("wd","priority") else c,
                markersize=7,label=label) for cl,(m,c,label) in CLASSES.items()]
            handles.append(Line2D([],[],color="#778b9b",ls="--",label="Under review (density)"))
            fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.53,.982),ncol=3,frameon=False,fontsize=11,handletextpad=.45,columnspacing=1.15)
            folder=out/"figures";folder.mkdir(exist_ok=True)
            for suffix in ("pdf","png"):fig.savefig(folder/(name+"."+suffix),dpi=230)
            plt.close(fig)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);render(p.parse_args().out)
