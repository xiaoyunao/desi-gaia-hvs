"""Chunked joint astrometric, distance and radial-velocity posterior calculations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing as mp
from pathlib import Path

import numpy as np
import pandas as pd
from .science_dynamics import cartesian,observables,Potentials

PHOT_MODELS = ("nn","spec_loa","spec_iron","spdist")
QUANTITIES = ("d","v","vr","vt","vR","vphi","Lz","R","z","E")
POT = None
OUT = None


def conditional(a):
    """Conditional proper-motion parameters for a true parallax drawn from its posterior."""
    sp,sr,sd=(a[k] for k in ("parallax_error","pmra_error","pmdec_error"))
    vp=sp**2+.02**2
    cr=sp*sr*a["parallax_pmra_corr"]
    cd=sp*sd*a["parallax_pmdec_corr"]
    vr=sr**2+.025**2-cr**2/vp
    vd=sd**2+.025**2-cd**2/vp
    rc=sr*sd*a["pmra_pmdec_corr"]-cr*cd/vp
    root=np.sqrt(vr)
    return cr/vp,cd/vp,root,rc/root,np.sqrt(vd-(rc/root)**2)


def draw_distance(grid,logweight,uniform):
    # Cell integrals of a continuous density expressed per unit log(distance).
    side=np.diff(grid,axis=1)
    y=np.exp(logweight-logweight.max(axis=1,keepdims=True))
    mass=.5*(y[:,1:]+y[:,:-1])*side
    cdf=np.column_stack((np.zeros(len(y)),mass.cumsum(axis=1)))
    cdf/=cdf[:,-1,None]
    offset=np.arange(len(y))[:,None]*2.
    j=np.searchsorted((cdf+offset).ravel(),uniform+offset,side="right")%grid.shape[1]
    j=j.clip(1,grid.shape[1]-1)
    i=np.arange(len(y))[:,None]
    fraction=(uniform-cdf[i,j-1])/(cdf[i,j]-cdf[i,j-1])
    return np.exp(grid[i,j-1]+fraction*(grid[i,j]-grid[i,j-1])),(cdf[:,1]+1-cdf[:,-2])


def joint_draws(a,s,model,n,rng):
    pi=s["parallax_corrected"];sigma=np.hypot(a["parallax_error"],.020)
    sn=pi/sigma
    grid=np.broadcast_to(np.linspace(np.log(.00005),np.log(3000),416),(len(pi),416))
    # Add nodes across the parallax likelihood for narrow nearby-star posteriors.
    varpi=pi[:,None]+sigma[:,None]*np.linspace(-9.,9.,129)
    local=-np.log(np.maximum(varpi,1/3000)).clip(-np.log(3000),-np.log(.00005))
    grid=np.sort(np.column_stack((grid,local)),axis=1)
    dist=np.exp(grid)
    length=1.35 if model=="geo_1.35" else 5.
    logp=3*grid-dist/length-.5*((1/dist-pi[:,None])/sigma[:,None])**2
    if model in PHOT_MODELS:
        delta=grid-np.log(s[model+"_d"])[:,None]
        es=s[model+"_sigln"][:,None]
        logp+=np.logaddexp(np.log(.98/es)-.5*(delta/es)**2,np.log(.02)-.5*delta**2)
    # Stratified uniform variates reduce MC noise while preserving posterior quantiles.
    unif=(np.arange(n)+rng.uniform(size=(len(pi),n)))/n
    d,edge=draw_distance(grid,logp,unif)
    pr,pd_,l11,l21,l22=conditional(a)
    z1,z2=rng.normal(size=(2,len(pi),n))
    delta=1/d-pi[:,None]
    pmra=a["pmra"][:,None]+pr[:,None]*delta+l11[:,None]*z1
    pmdec=a["pmdec"][:,None]+pd_[:,None]*delta+l21[:,None]*z1+l22[:,None]*z2
    rv=s["adopt_rv"][:,None]+np.hypot(s["adopt_erv"],1.)[:,None]*rng.normal(size=d.shape)
    xyz,v=cartesian(a["ra"],a["dec"],pmra,pmdec,d,rv)
    return d,pmra,pmdec,rv,xyz,v,edge


def summary(a,s,model,n,seed,store_draws=False):
    rng=np.random.default_rng(seed)
    d,pmra,pmdec,rv,x,v,edge=joint_draws(a,s,model,n,rng)
    q=observables(x,v);q["d"]=d
    result=dict(object_key=a["object_key"],model=model,draws=n,edge_mass=edge)
    for name in ("v1","v2"):
        E=POT.phi(name,q["R"],q["z"])+.5*q["v"]**2
        result["p_"+name]=np.mean(E>=0,axis=1)
        if name=="v2":q["E"]=E
    result["p_fast"]=np.mean(q["v"]>400,axis=1)
    for key in QUANTITIES:
        for k,arr in zip(("16","50","84"),np.quantile(q[key],[.16,.5,.84],axis=1)):
            result[key+k]=arr
    samples=None
    if store_draws:
        # Uniform spacing in the distance rank retains the distance/PM/RV association.
        take=np.floor((np.arange(64)+.5)*n/64).astype(int)
        samples=np.stack([z[:,take] for z in (d,pmra,pmdec,rv)],axis=-1).astype("f4")
    return pd.DataFrame(result),samples


def subset(rows,indices):
    return {k:v[indices] for k,v in rows.items()}


def process(path):
    dest=OUT/"posterior"/path.parent.name
    dest.mkdir(parents=True,exist_ok=True)
    name=path.stem
    final=dest/(name+".parquet")
    if final.exists():return
    with np.load(path) as f:
        sel={k:f[k] for k in f.files}
    with np.load(OUT/"cache"/path.parent.name/path.name) as f:
        ast={k:f[k] for k in ("source_id","object_key","ra","dec","parallax_error","pmra","pmdec",
             "pmra_error","pmdec_error","pmra_pmdec_corr","parallax_pmra_corr","parallax_pmdec_corr",
             "association","ruwe","duplicated_source")}
    # A cross-night velocity uses one measurement per independent exposure.
    epochs=EPOCHS.reindex(ast["object_key"])
    ordinary=np.char.startswith(sel["stellar_class"],"ordinary")
    stable=ordinary & (epochs.n_night.to_numpy()>=2) & (epochs.p_const.to_numpy()>=.01)
    stable &= np.isin(sel["rv_status"],["survey_single_coadd","consistent_Gaia_DESI"])
    mean=epochs.v_sys.to_numpy()
    stable &= np.abs(sel["adopt_rv"]-mean)<3*np.hypot(sel["adopt_erv"],np.hypot(epochs.v_sys_err.to_numpy(),1.))
    sel["adopt_rv"][stable]=mean[stable]
    sel["adopt_erv"][stable]=epochs.v_sys_err.to_numpy()[stable]
    par=conditional(ast)
    eligible=(sel["bits"]!=0)&(ast["association"]==4)&(ast["source_id"]>0)&(ast["ruwe"]>0)&(ast["ruwe"]<1.4)
    eligible&=~(ordinary & (epochs.p_const.to_numpy()<.01))
    eligible&=(ast["parallax_error"]>0)&(ast["pmra_error"]>0)&(ast["pmdec_error"]>0)
    eligible&=np.isfinite(sel["parallax_corrected"]+sel["adopt_rv"]+sel["adopt_erv"]+sum(par))
    eligible&=np.isin(sel["rv_status"],["survey_single_coadd","consistent_Gaia_DESI","RRL_phase_model",
        "WD_line_RV_conditional","BHB_survey_RV_review"])
    frames=[];sample_ids=[];sample_model=[];sample_draws=[]
    for im,model in enumerate(("geo_1.35","geo_5",*PHOT_MODELS)):
        valid=eligible.copy()
        if model in PHOT_MODELS:
            valid &= np.isfinite(sel[model+"_d"]+sel[model+"_sigln"])
        ids=np.flatnonzero(valid)
        for start in range(0,len(ids),192):
            j=ids[start:start+192];a,s=subset(ast,j),subset(sel,j)
            seed=int.from_bytes(hashlib.blake2b(f"{path.parent.name}/{name}/{model}/{start}".encode(),digest_size=8).digest(),"little")
            frame,draws=summary(a,s,model,128,seed,True)
            # Add draws when a probability near a reporting threshold has material MC uncertainty.
            refine=((abs(frame.p_v2-.5)<.12)|(abs(frame.p_v1-.5)<.12)|
                    (abs(frame.p_fast-.95)<.065)|(abs(frame.p_v2-.9)<.065)|
                    np.isin(a["source_id"],FOCUS))
            ii=np.flatnonzero(refine)
            for offset in range(0,len(ii),32):
                pick=ii[offset:offset+32]
                refined,extra=summary(subset(a,pick),subset(s,pick),model,2048,seed+1+offset,True)
                frame.iloc[pick]=refined.to_numpy();draws[pick]=extra
            frames.append(frame)
            sample_ids.append(a["object_key"]);sample_model.append(np.full(len(j),im,"u1"));sample_draws.append(draws)
    if frames:
        cat=pd.concat(frames,ignore_index=True);cat["object_key"]=cat.object_key.astype("int64")
        np.savez_compressed(dest/(name+"_samples.npz"),object_key=np.concatenate(sample_ids),
              model_code=np.concatenate(sample_model),joint=np.concatenate(sample_draws))
    else:
        cat=pd.DataFrame({"object_key":pd.Series(dtype="int64"),"model":pd.Series(dtype="str")})
    tmp=final.with_suffix(".partial.parquet");cat.to_parquet(tmp,index=False);tmp.replace(final)
    print(path.parent.name,name,len(cat),flush=True)


def main():
    global POT,OUT,FOCUS,EPOCHS
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);p.add_argument("base",type=Path)
    p.add_argument("--workers",type=int,default=36)
    args=p.parse_args();OUT=args.out;POT=Potentials(OUT/"potential_grid.npz")
    EPOCHS=pd.read_parquet(OUT/"rv_epoch_summary.parquet")
    FOCUS=pd.read_csv(args.base/"priority_candidates.csv",usecols=["source_id_dr3"]).source_id_dr3.unique()
    paths=sorted((OUT/"selection").glob("*/*.npz"))
    if not (OUT/"selection"/"complete.json").exists():raise RuntimeError("Full-parent selection incomplete")
    with ProcessPoolExecutor(args.workers,mp_context=mp.get_context("fork")) as pool:
        list(pool.map(process,paths))
    (OUT/"posterior"/"complete.txt").write_text(str(len(paths))+"\n")


if __name__=="__main__":
    main()
