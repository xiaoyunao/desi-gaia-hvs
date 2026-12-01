"""Accumulate CMD and phase-space densities from every eligible preferred DR3 row."""
import argparse
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
from pathlib import Path
import multiprocessing as mp

import h5py
import healpy as hp
import numpy as np
import pandas as pd
from .science_dynamics import cartesian, observables, Potentials
from .full_rvs import directions

OUT=None
PHOTO=None
DUST=None
COEFF=None
POT=None
WIDTHS={"cmd":((-1.2,2.7,185),(-6,17,200)), "geo":((-1.2,2.7,185),(-6,17,200)),
        "disk":((-600,600,185),(-500,500,170)), "chem":((-5500,5500,185),(-3.5,.8,150)),
        "energy":((-5500,5500,185),(-2.1,.9,170)), "radial":((-700,700,195),(0,900,160))}
# ICRS to Galactic (Hipparcos IAU rotation).
ROT=np.array([[-.0548755604,-.8734370902,-.4838350155],
              [.4941094279,-.4448296300,.7469822445],[-.8676661490,-.1980763734,.4559837762]])
PHOTO_FIELDS="source_id ag_gspphot ebpminrp_gspphot distance_gspphot ag_gspphot_lower ag_gspphot_upper ebpminrp_gspphot_lower ebpminrp_gspphot_upper phot_variable_flag".split()

def load_gaia(path):
    with np.load(path) as f:return {k:f[k] for k in PHOTO_FIELDS}

class Dust:
    def __init__(self,path):
        with h5py.File(path) as f:
            self.pix=f["pixel_info"][:];self.dm=np.array(f["pixel_info"].attrs["DM_bin_edges"])
            self.best=f["best_fit"][:].reshape(len(self.pix),-1)
        self.levels={}
        for n in np.unique(self.pix["nside"]):
            rows=np.flatnonzero(self.pix["nside"]==n)
            rows=rows[np.argsort(self.pix["healpix_index"][rows])]
            self.levels[int(n)]=(rows,self.pix["healpix_index"][rows])
    def pixels(self,ra,dec):
        valid=np.isfinite(ra+dec);ans=np.full(len(ra),-1,dtype=int)
        vectors=directions(np.where(valid,ra,0),np.where(valid,dec,0))[0]@ROT.T
        for n,(rows,keys) in self.levels.items():
            pix=hp.vec2pix(n,*vectors.T,nest=True)
            i=np.searchsorted(keys,pix).clip(0,len(keys)-1);ok=valid&(keys[i]==pix)
            ans[ok]=rows[i[ok]]
        return ans
    def reddening(self,pix,d):
        dm=10+5*np.log10(d);j=np.searchsorted(self.dm,dm).clip(1,len(self.dm)-1)
        frac=(dm-self.dm[j-1])/(self.dm[j]-self.dm[j-1])
        native=(1-frac)*self.best[pix,j-1]+frac*self.best[pix,j]
        good=(pix>=0)&np.isfinite(dm)&(dm>=self.dm[0])&(dm<=self.dm[-1])&self.pix["converged"][pix]
        good&=(dm>=self.pix["DM_reliable_min"][pix])&(dm<=self.pix["DM_reliable_max"][pix])
        return np.where(good&np.isfinite(native)&(native>=0),.883*native,np.nan)


def bands(col,ebv,gravity):
    A=3.1*ebv;intrinsic=col.copy()
    def evaluate(band):
        value=np.full(len(col),np.nan)
        for giant,tab in COEFF.items():
            v=tab[band];x=intrinsic
            law=(v[0]+v[1]*x+v[2]*x*x+v[3]*x**3+v[4]*A+v[5]*A**2+v[6]*A**3+
                 v[7]*x*A+v[8]*A*x*x+v[9]*x*A*A)
            mask=(gravity<3.5)==giant
            value[mask]=A[mask]*law[mask]
        return value
    for _ in range(3):
        color_ex=evaluate("kBP")-evaluate("kRP")
        intrinsic=col-color_ex
    valid=(intrinsic>=-.05)&(intrinsic<=2.5)&(A<=5)&(A>=0)
    return np.where(valid,evaluate("kG"),np.nan),np.where(valid,color_ex,np.nan)


def native(v):
    return v.astype(v.dtype.newbyteorder("="),copy=False)

def proc(path):
    version=path.parent.name
    with np.load(OUT/"cache"/version/path.name) as f:a={k:native(f[k]) for k in f.files}
    with np.load(path) as f:s={k:native(f[k]) for k in f.files}
    dest=OUT/"population"/version;dest.mkdir(exist_ok=True,parents=True)
    ids=a["source_id"];keys=PHOTO["source_id"]
    loc=np.searchsorted(keys,ids).clip(0,len(keys)-1);matched=(keys[loc]==ids)&(ids>0)
    phot={k:np.where(matched,v[loc],np.nan) for k,v in PHOTO.items() if k not in ("source_id","phot_variable_flag")}
    variable=np.where(matched,PHOTO["phot_variable_flag"][loc].astype(str),"unknown")
    ordinary=np.char.startswith(s["stellar_class"],"ordinary")
    sn=s["parallax_corrected"]/np.hypot(a["parallax_error"],.02)
    dg=np.where(sn>10,1/s["parallax_corrected"],np.nan)
    d=s["base_d"];pix=DUST.pixels(a["ra"],a["dec"]);ebv=DUST.reddening(pix,d)
    ag,ex=bands(a["bp_rp"],ebv,a["logg"])
    ag=np.where(ordinary,ag,np.nan);ex=np.where(ordinary,ex,np.nan)
    use_gsp=(~np.isfinite(ag))&ordinary&(phot["ag_gspphot"]>=0)&(phot["ebpminrp_gspphot"]>=0)
    use_gsp &= (np.abs(np.log(d/(phot["distance_gspphot"]/1000)))<np.log(1.4)) & (phot["ag_gspphot_upper"]-phot["ag_gspphot_lower"]<.5)
    ag=np.where(use_gsp,phot["ag_gspphot"],ag);ex=np.where(use_gsp,phot["ebpminrp_gspphot"],ex)
    # The geometric check uses the external 3D map, removing Gaia's luminosity-dependent extinction fit.
    geo_ag,geo_ex=bands(a["bp_rp"],DUST.reddening(pix,dg),a["logg"])
    g=a["phot_g_mean_mag"];col=a["bp_rp"]
    clean=(a["phot_bp_mean_flux_over_error"]>5)&(a["phot_rp_mean_flux_over_error"]>5)&(a["phot_g_mean_flux_over_error"]>10)
    excess=a["phot_bp_rp_excess_factor"]
    clean&=(excess>1+.015*col**2)&(excess<1.3+.06*col**2)
    x,v=cartesian(a["ra"],a["dec"],a["pmra"],a["pmdec"],d,s["adopt_rv"])
    q=observables(x,v);E=POT.phi("v2",q["R"],q["z"])+.5*q["v"]**2
    rvok=np.isin(s["rv_status"],["consistent_Gaia_DESI","survey_single_coadd","RRL_phase_model","WD_line_RV_conditional","BHB_survey_RV_review"])
    bg=s["strict"]&rvok&np.isfinite(d)&(d>0)
    cmdx=np.where(clean,col-ex,np.nan);cmdy=g-ag-5*np.log10(d)-10
    gx=np.where(clean&ordinary,col-geo_ex,np.nan);gy=g-geo_ag-5*np.log10(dg)-10
    series=dict(cmd=(cmdx,cmdy),geo=(gx,gy),disk=(q["vR"],q["vphi"]),chem=(q["Lz"],s["calibrated_iron_feh"]),
                energy=(q["Lz"],E/1e5),radial=(q["vr"],q["vt"]))
    hists={};count=[]
    for key,(xx,yy) in series.items():
        # Each panel records exclusions against the full frozen strict parent.
        mask=bg&np.isfinite(xx+yy);xb,yb=(np.linspace(lo,hi,num+1) for lo,hi,num in WIDTHS[key])
        h=np.histogram2d(xx[mask],yy[mask],bins=[xb,yb])[0].astype("int64")
        hists[key]=h;count.append(dict(panel=key,strict=int(s["strict"].sum()),valid=int(mask.sum()),inside=int(h.sum()),
              outside=int(mask.sum()-h.sum()),missing=int(s["strict"].sum()-mask.sum())))
    keep=s["bits"]!=0
    dct={k:v[keep] for k,v in a.items() if k in ("object_key","source_id","targetid","product_row","association","flags","branch","ra","dec","pmra","pmdec","parallax","parallax_error","ruwe","duplicated_source","non_single_star","target_ra","target_dec","fiber_ref_epoch","fiber_coadd_numnight","vrad","vrad_err","sn_b","sn_r","sn_z","teff","logg","feh","feh_err","teff_err","logg_err","phot_g_mean_mag","phot_bp_mean_mag","phot_rp_mean_mag","bp_rp","radial_velocity","radial_velocity_error","fiber_ebv","survey","program","fiber_coadd_numexp","success","rvs_warn","rr_spectype")}
    dct.update({k:v[keep] for k,v in s.items()})
    for k,z in dict(cmd_color=cmdx,cmd_MG=cmdy,geo_color=gx,geo_MG=gy,ag=ag,color_excess=ex,
         bayestar_ebv=ebv,gspphot_ag=phot["ag_gspphot"],gspphot_ex=phot["ebpminrp_gspphot"],
         variable_flag=variable,extinction_source=np.select([use_gsp,np.isfinite(ag)],["Gaia_GSP_Phot","Bayestar19"],default="missing"),
         base_v=q["v"],base_vR=q["vR"],base_vphi=q["vphi"],base_Lz=q["Lz"],base_E=E,base_vr=q["vr"],base_vt=q["vt"]).items():dct[k]=z[keep]
    df=pd.DataFrame(dct);df["production"]=version
    df.to_parquet(dest/(path.stem+".parquet"),index=False)
    return hists,count


def main():
    global OUT,PHOTO,DUST,COEFF,POT
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);p.add_argument("bayestar",type=Path)
    p.add_argument("coeff",type=Path);p.add_argument("--workers",type=int,default=16);a=p.parse_args();OUT=a.out
    POT=Potentials(OUT/"potential_grid.npz");DUST=Dust(a.bayestar)
    print("dust",len(DUST.pix),DUST.dm[[0,-1]],flush=True)
    COEFF={}
    for giant,suffix in [(True,"HRDTop"),(False,"MainSequence")]:
        tab=pd.read_csv(a.coeff/f"Fitz19_EDR3_{suffix}.csv");tab=tab[tab.Xname=="BPRP"].set_index("Kname")
        COEFF[giant]={band:tab.loc[band].iloc[:10].to_numpy(float) for band in ("kBP","kRP","kG")}
    with ThreadPoolExecutor(12) as pool:parts=list(pool.map(load_gaia,sorted((OUT/"gaia_aux").glob("*.npz"))))
    PHOTO={k:np.concatenate([part[k] for part in parts]) for k in PHOTO_FIELDS};del parts
    if np.any(np.diff(PHOTO["source_id"])<=0):raise ValueError("Unsorted or overlapping Gaia auxiliary rows")
    print("Gaia per-source rows",len(PHOTO["source_id"]),flush=True)
    paths=sorted((OUT/"selection").glob("*/*.npz"));density={};counts=[]
    with ProcessPoolExecutor(a.workers,mp_context=mp.get_context("fork")) as pool:
        for h,c in pool.map(proc,paths):
            for k,v in h.items():density[k]=density.get(k,0)+v
            counts.extend(c)
    for k,axes in WIDTHS.items():
        for label,(lo,hi,n) in zip(("x","y"),axes):density[k+"_"+label]=np.linspace(lo,hi,n+1)
    np.savez_compressed(OUT/"population_density.npz",**density)
    counts=pd.DataFrame(counts).groupby("panel").sum();counts.to_csv(OUT/"figure_population_counts.csv")
    assert (counts.strict==counts.valid+counts.missing).all() and (counts.valid==counts.inside+counts.outside).all()
    print(counts,flush=True)

if __name__=="__main__":main()
