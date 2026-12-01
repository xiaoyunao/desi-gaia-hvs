"""Special-atmosphere posterior and photometry using published WD model constraints."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree
from hvs.science_selection import zero,zpt
from hvs.science_posterior import conditional
from hvs.science_dynamics import Potentials,cartesian,observables


def intervals(x):return dict(zip(("16","50","84"),np.quantile(x,[.16,.5,.84],axis=1)))
def value3(s):
    nums=re.findall(r"[-+]?[0-9]+(?:\.[0-9]+)?",s)
    return tuple(float(n) for n in nums)
def main(out):
    OUT=out
    zpt.load_tables();po=Potentials(OUT/"potential_grid.npz")
    df=pd.read_parquet(OUT/"dedicated_WD_catalog.parquet")
    rem=pd.read_csv(OUT/"remnant_controls.csv").set_index("source_id")
    at=pd.read_parquet(OUT/"wd_atmosphere_models.parquet")
    at=at[at.fitType=="joint"].drop_duplicates(["WDJname","model"],keep=False)
    df=df.merge(at[["WDJname","model","distance_lo","distance_hi","LOGG_lo","LOGG_hi","TEFF_lo","TEFF_hi"]],on=["WDJname","model"],how="left",validate="many_to_one")
    df["zpt"]=zero({k:df[k].to_numpy() for k in ("phot_g_mean_mag","nu_eff_used_in_astrometry","pseudocolour","ecl_lat","astrometric_params_solved")})
    df["parallax_corrected"]=df.parallax-df.zpt
    wdordinary=df.stellar_type=="WD_atmosphere"
    with np.load(OUT/"hot_band_extinction.npz") as f:
        bands={k:RegularGridInterpolator((f["temp"],f["ebv"]),f[k],bounds_error=False,fill_value=np.nan) for k in ["G","Gbp","Grp"]}
    pt=(df.TEFF,df.EBminusV)
    df["wd_color0"]=(df.bp_rp-(bands["Gbp"](pt)-bands["Grp"](pt))).where(wdordinary)
    df["wd_MG"]=(df.phot_g_mean_mag-bands["G"](pt)-5*np.log10(df.distance)+5).where(wdordinary)
    df["wd_geo_MG"]=(df.phot_g_mean_mag-bands["G"](pt)+5*np.log10(df.parallax_corrected)-10).where(wdordinary&(df.parallax_corrected>10*np.hypot(df.parallax_error,.02)))
    df["mass_mapping_valid"]=False
    rng=np.random.default_rng(4711)
    allresults=[];sample_ids=[];samples=[]
    for atm in df.model.dropna().unique():
        model=df.model==atm
        train=df[wdordinary&model&df.mass.between(.15,1.4)&df.LOGG.between(6.5,9.6)&df.TEFF.between(4000,110000)]
        if len(train)<10:continue
        train_xyz=np.column_stack((train.LOGG,np.log10(train.TEFF)*2))
        tree=cKDTree(train_xyz)
        good=(df.dedicated_rv_status=="DA_gravity_conditional")&df.parallax_corrected.notna() & (df.ruwe<1.4)&model
        good &= (df.distance_lo>0)&(df.distance_lo<df.distance)&(df.distance<df.distance_hi)&(df.LOGG_lo<df.LOGG)&(df.LOGG<df.LOGG_hi)
        good &= (df.TEFF_lo<df.TEFF)&(df.TEFF<df.TEFF_hi)&np.isfinite(df.parallax_pmdec_corr+df.parallax_pmra_corr+df.pmra_pmdec_corr)
        ix=np.flatnonzero(good)
        for start in range(0,len(ix),240):
            j=ix[start:start+240];a=df.iloc[j].to_dict("series");a={k:v.to_numpy() for k,v in a.items()}
            n=256
            def draw(key,log=False):
                mid=a[key][:,None];lo=a[key+"_lo"][:,None];hi=a[key+"_hi"][:,None]
                z=rng.normal(size=(len(mid),n))
                if log:return mid*np.exp(z*np.where(z<0,np.log(mid/lo),np.log(hi/mid)))
                return mid+z*np.where(z<0,mid-lo,hi-mid)
            d=draw("distance",True)/1000;logg=draw("LOGG");temp=draw("TEFF",True)
            pts=np.column_stack((logg.ravel(),np.log10(temp.ravel())*2))
            offset,neigh=tree.query(pts,k=4);weights=1/np.maximum(offset,.002)
            m=(np.sum(train.mass.to_numpy()[neigh]*weights,axis=1)/weights.sum(axis=1)).reshape(d.shape)
            # The conditional empirical cooling sequence couples M to the sampled gravity.
            gr=np.sqrt(1.3271645e26*m*10**logg)/2.99792458e15
            valid=np.quantile(offset[:,0].reshape(d.shape),.95,axis=1)<.12
            df.loc[j,"mass_mapping_valid"]=valid
            rv=a["RV"][:,None]-gr+a["RV_error"][:,None]*rng.normal(size=d.shape)
            pr,pd_,l11,l21,l22=conditional(a)
            z1,z2=rng.normal(size=(2,*d.shape));delta=1/d-a["parallax_corrected"][:,None]
            pmra=a["pmra"][:,None]+pr[:,None]*delta+l11[:,None]*z1
            pmdec=a["pmdec"][:,None]+pd_[:,None]*delta+l21[:,None]*z1+l22[:,None]*z2
            x,v=cartesian(a["ra"],a["dec"],pmra,pmdec,d,rv);q=observables(x,v)
            result={"source_id":a["source_id"],"WDJname":a["WDJname"],"model":"Swan_joint_DA_mass_radius","mass_domain":valid}
            for k,y in {**q,"d":d,"rv":rv,"gr":gr}.items():
                for label,num in intervals(y).items():result[k+label]=num
            for pn in ("v1","v2"):
                result["p_"+pn]=np.mean(po.phi(pn,q["R"],q["z"])+q["v"]**2/2>=0,axis=1)
            allresults.append(pd.DataFrame(result));hot=valid&(result["v50"]>350)
            if hot.any():
                sample_ids.extend(a["source_id"][hot]);samples.append(np.stack([t[hot,::4] for t in (d,pmra,pmdec,rv)],axis=-1))
    pd.concat(allresults,ignore_index=True).to_parquet(OUT/"dedicated_DA_posteriors.parquet",index=False)
    if samples:np.savez_compressed(OUT/"dedicated_DA_fast_draws.npz",source_id=np.array(sample_ids,dtype="int64"),joint=np.concatenate(samples).astype("f4"))
    df[["WDJname","source_id","wd_color0","wd_MG","wd_geo_MG","mass_mapping_valid"]].to_parquet(OUT/"wd_cmd.parquet",index=False)
    astro=pd.read_parquet(OUT/"WD_control_astrometry.parquet").set_index("source_id")
    rows=[]
    for sid,row in rem.iterrows():
        if sid not in astro.index:continue
        a=astro.loc[sid];rvpar=value3(row.rv_kms);dd=value3(row.d_kpc)
        if len(rvpar)<2 or len(dd)!=3:continue
        z=rng.normal(size=4096)
        d=dd[0]*np.exp(np.where(z>0,np.log((dd[0]+abs(dd[1]))/dd[0]),np.log(dd[0]/(dd[0]-abs(dd[2]))))*z)
        rv=rng.normal(rvpar[0],abs(rvpar[1]),len(z))
        pm=rng.multivariate_normal([a.pmra,a.pmdec],
            [[a.pmra_error**2,a.pmra_pmdec_corr*a.pmra_error*a.pmdec_error],[a.pmra_pmdec_corr*a.pmra_error*a.pmdec_error,a.pmdec_error**2]],len(z))
        x,v=cartesian(np.full(len(z),a.ra),np.full(len(z),a.dec),pm[:,0],pm[:,1],d,rv);q=observables(x,v)
        rows.append(dict(source_id=sid,name=row["name"],model="published_remnant_distance_RV_marginals",distance50=np.median(d),
            rv50=np.median(rv),speed16=np.quantile(q["v"],.16),speed50=np.median(q["v"]),speed84=np.quantile(q["v"],.84),
            p_v1=np.mean(po.phi("v1",q["R"],q["z"])+q["v"]**2/2>0),p_v2=np.mean(po.phi("v2",q["R"],q["z"])+q["v"]**2/2>0)))
    pd.DataFrame(rows).to_csv(OUT/"remnant_control_kinematics.csv",index=False)
    print("DA posterior rows",sum(map(len,allresults)),"remnant comparisons",len(rows))
if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    main(parser.parse_args().out)
