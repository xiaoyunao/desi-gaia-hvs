"""Index per-exposure RVs by exact target and reduce repeated reductions to one epoch."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path

import fitsio
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .internal_rvs import block

KEYS=None
OUT=None

def extract(task):
    version,path=task
    dest=OUT/"epochs"/version/(path.stem+".parquet")
    dest.parent.mkdir(exist_ok=True,parents=True)
    if dest.exists():return dest
    frames=[]
    with fitsio.FITS(path) as f:
        h=f["RVTAB"]
        for i in range(0,h.get_nrows(),250000):
            a=block(h,("TARGETID","EXPID","SUCCESS","VRAD","VRAD_ERR","RVS_WARN","SN_R"),i,min(i+250000,h.get_nrows()))
            take=np.isin(a["TARGETID"],KEYS,kind="sort")&(a["EXPID"]>0)
            if np.any(take):
                frames.append(pd.DataFrame({k.lower():v[take].astype(v.dtype.newbyteorder("=")) for k,v in a.items()}))
    data=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
    temp=dest.with_suffix(".partial.parquet");data.to_parquet(temp,index=False);temp.replace(dest)
    return dest


def main():
    global OUT,KEYS
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path)
    p.add_argument("desi",type=Path);p.add_argument("--workers",type=int,default=12)
    args=p.parse_args();OUT=args.out
    targets=[]
    for path in sorted((OUT/"selection").glob("*/*.npz")):
        with np.load(path) as f,np.load(OUT/"cache"/path.parent.name/path.name) as a:
            mask=f["bits"]!=0
            targets.append(pd.DataFrame({"targetid":a["targetid"][mask],"object_key":a["object_key"][mask]}))
    ref=pd.concat(targets,ignore_index=True)
    ref=ref.drop_duplicates("targetid",keep=False)
    KEYS=np.sort(ref.targetid.to_numpy())
    vers=["matterhorn","loa","iron"]
    tasks=[]; dates=[]
    for v,version in zip(vers,["260704","241125","240521"]):
        root=args.desi/"science/mws/redux"/v/"rv_output"/version
        tasks += [(v,path) for path in sorted(root.glob("rvpix_exp-*.fits"))]
        meta=fitsio.read(args.desi/"spectro/redux"/v/f"exposures-{v}.fits",ext="EXPOSURES",columns=["EXPID","NIGHT"])
        dates.append(pd.DataFrame({k.lower():meta[k].astype("int64") for k in meta.dtype.names}))
    dates=pd.concat(dates).drop_duplicates("expid")
    with ProcessPoolExecutor(args.workers,mp_context=mp.get_context("fork")) as pool:
        paths=list(pool.map(extract,tasks))
    allrows=pd.concat([pd.read_parquet(p).assign(production=p.parent.name) for p in paths],ignore_index=True)
    allrows=allrows.merge(ref,on="targetid",validate="many_to_one").merge(dates,on="expid",how="left",validate="many_to_one")
    valid=(allrows.success&(allrows.rvs_warn==0)&(allrows.vrad_err>0)&(allrows.vrad_err<100)&np.isfinite(allrows.vrad)&(abs(allrows.vrad)<1400))
    chosen=allrows[valid].copy();chosen["rank"]=chosen.production.map({v:i for i,v in enumerate(vers)})
    chosen=chosen.sort_values(["object_key","expid","rank","sn_r"],ascending=[True,True,True,False]).drop_duplicates(["object_key","expid"])
    chosen.to_parquet(OUT/"independent_RV_epochs.parquet",index=False)
    chosen["weight"]=1/(1+chosen.vrad_err**2);chosen["weighted"]=chosen.vrad*chosen.weight
    grouped=chosen.groupby("object_key")
    s=grouped.agg(n_exp=("expid","size"),n_night=("night","nunique"),sum_w=("weight","sum"),sum_v=("weighted","sum"))
    s["v_sys"]=s.sum_v/s.sum_w
    chosen["chi"]=(chosen.vrad-chosen.object_key.map(s.v_sys))**2*chosen.weight
    s["p_const"]=chi2.sf(chosen.groupby("object_key").chi.sum(),s.n_exp-1)
    s["v_sys_err"]=np.sqrt(1/s.sum_w)
    s.drop(columns=["sum_w","sum_v"]).to_parquet(OUT/"rv_epoch_summary.parquet")
    print("product_files",[(v,sum(t[0]==v for t in tasks)) for v in vers],"raw",len(allrows),"unique_good",len(chosen),"sources",len(s),flush=True)

if __name__=="__main__":
    main()
