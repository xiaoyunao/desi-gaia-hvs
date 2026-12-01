"""Independently rematch all wide candidates in batches across Gaia HEALPix edges."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
from pathlib import Path

import fitsio
import healpy as hp
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .gaia import propagate
from .catalog import read_columns
from .full_rvs import directions

TARGETS=None
MIRROR=None
OUT=None
REFERENCE_EPOCH=2016.0
SCALE=180/np.pi*3600


def search_tile(task):
    tile,index=task
    dest=OUT/"neighbors"/f"{tile:05}.parquet"
    if dest.exists():return
    t=TARGETS.iloc[index]
    names=("ra","dec","ref_epoch","pmra","pmdec","parallax","parallax_error","radial_velocity",
           "ra_error","dec_error","pmra_error","pmdec_error","source_id","phot_g_mean_mag")
    with fitsio.FITS(MIRROR/f"healpix-{tile:05}.fits") as f:
        h=f["GAIAHPX"]
        raw=read_columns(h,["ra","dec"],None)
        ix=np.flatnonzero(np.isfinite(raw["ra"]+raw["dec"]))
        tree=cKDTree(directions(raw["ra"][ix],raw["dec"][ix])[0])
        xyz=directions(t.target_ra.to_numpy(),t.target_dec.to_numpy())[0]
        dt=np.abs(t.epoch.to_numpy()-REFERENCE_EPOCH)
        rad=1.+12.*dt+2. # 12 arcsec/year proper motion envelope and extra position uncertainty.
        groups=tree.query_ball_point(xyz,2*np.sin(rad/(2*SCALE)))
        num=np.fromiter(map(len,groups),dtype=int)
        if num.sum():
            ia=np.repeat(np.arange(len(t)),num)
            ib=ix[np.concatenate([np.asarray(v,int) for v in groups if len(v)])]
            uniq,back=np.unique(ib,return_inverse=True)
            cat=read_columns(h,names,uniq)
            cat={k:v[back].astype(v.dtype.newbyteorder("=")) for k,v in cat.items()}
            epoch=t.epoch.to_numpy()[ia]
            moved,pm,_=propagate(cat,epoch)
            new=directions(moved.ra.deg,moved.dec.deg)[0]
            sep=np.linalg.norm(new-xyz[ia],axis=1)*SCALE
            err=np.hypot(np.hypot(cat["ra_error"],cat["dec_error"]),
                         np.hypot(np.nan_to_num(cat["pmra_error"]),np.nan_to_num(cat["pmdec_error"]))*np.abs(epoch-cat["ref_epoch"]))/1000
            valid=sep<=np.maximum(1.,np.minimum(3.,5*np.nan_to_num(err)))
            result=pd.DataFrame(dict(object_key=t.object_key.to_numpy()[ia][valid],
                 neighbor=cat["source_id"][valid],sep=sep[valid],
                 raw_sep=np.linalg.norm(directions(cat["ra"][valid],cat["dec"][valid])[0]-xyz[ia[valid]],axis=1)*SCALE,
                 have_motion=pm[valid],g=cat["phot_g_mean_mag"][valid],sigma_pos_arcsec=err[valid]))
        else:
            result=pd.DataFrame(columns=["object_key","neighbor","sep","raw_sep","have_motion","g","sigma_pos_arcsec"])
    tmp=dest.with_suffix(".partial.parquet");result.to_parquet(tmp,index=False);tmp.replace(dest)


def main():
    global TARGETS,MIRROR,OUT,REFERENCE_EPOCH
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);p.add_argument("mirror",type=Path)
    p.add_argument("--workers",type=int,default=32)
    p.add_argument("--reference-epoch",type=float,default=2016.0,help="Reference epoch of the indexed Gaia release")
    args=p.parse_args();REFERENCE_EPOCH=args.reference_epoch;MIRROR=args.mirror;OUT=args.out;(OUT/"neighbors").mkdir(exist_ok=True)
    frames=[]
    for path in sorted((OUT/"selection").glob("*/*.npz")):
        with np.load(path) as f,np.load(OUT/"cache"/path.parent.name/path.name) as a:
            mask=f["bits"]!=0
            frames.append(pd.DataFrame({n:a[k][mask].astype(a[k].dtype.newbyteorder("=")) for n,k in
              [("object_key","object_key"),("source_id","source_id"),("target_ra","target_ra"),
               ("target_dec","target_dec"),("epoch","fiber_ref_epoch")]}))
    original=pd.concat(frames,ignore_index=True)
    date=original.epoch.between(1990,2030)&np.isfinite(original.target_ra+original.target_dec)
    TARGETS=original[date].reset_index(drop=True)
    tiles=hp.ang2pix(32,TARGETS.target_ra,TARGETS.target_dec,nest=True,lonlat=True)
    # At NSIDE=32 the largest sub-0.1 degree search lies in the central or adjacent cells.
    index=np.argsort(tiles);unique,first=np.unique(tiles[index],return_index=True)
    chunks={t:index[i:j] for t,i,j in zip(unique,first,np.r_[first[1:],len(index)])}
    tasks=[]
    for t in np.unique(np.r_[unique,hp.get_all_neighbours(32,unique,nest=True).ravel()]):
        if t<0:continue
        neighbors=np.r_[t,hp.get_all_neighbours(32,t,nest=True)]
        tasks.append((int(t),np.concatenate([chunks[x] for x in neighbors if x in chunks])))
    with ProcessPoolExecutor(args.workers,mp_context=mp.get_context("fork")) as pool:
        for i,_ in enumerate(pool.map(search_tile,tasks,chunksize=2)):
            if i%500==0:print(i,len(tasks),flush=True)
    parts=[]
    for t,_ in tasks:
        df=pd.read_parquet(OUT/"neighbors"/f"{t:05}.parquet")
        if len(df):parts.append(df)
    pairs=pd.concat(parts,ignore_index=True);pairs.to_parquet(OUT/"neighbor_alternatives.parquet",index=False)
    b=pairs.sort_values("sep").drop_duplicates("object_key").set_index("object_key")
    counts=pairs.groupby("object_key").size()
    original=original.set_index("object_key");original["alternatives"]=counts.reindex(original.index,fill_value=0)
    original["nearest_id"]=b.neighbor.astype("Int64").reindex(original.index)
    original["sep_arcsec"]=b.sep.reindex(original.index);original["raw_arcsec"]=b.raw_sep.reindex(original.index)
    discrete=original.nearest_id.eq(original.source_id).fillna(False).astype(bool)
    original["identity_status"]=np.select([~date.to_numpy(),original.alternatives==0,original.alternatives>1,
        ~discrete,~b.have_motion.reindex(original.index,fill_value=False).astype(bool)],
        ["unknown_epoch_or_position","no_match","multiple","different","missing_motion"],default="unique_same")
    original.to_parquet(OUT/"independent_identity.parquet")

if __name__=="__main__":
    main()
