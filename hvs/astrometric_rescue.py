"""Audit a frozen preferred-source cache for fast 5D motion, independently of its RV fit."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from .science_posterior import conditional
from .velocity_limits import transverse_lower_bound


def prescreen(a, pi):
    """Use a two-sigma box in parallax/PM and a 10 km/s margin below the decision."""
    pe = np.hypot(a['parallax_error'], .020)
    valid = ((a['source_id'] > 0) & (pi >= 5*pe) & (a['parallax_error'] > 0)
             & (a['pmra_error'] > 0) & (a['pmdec_error'] > 0))
    for key in ('pmra', 'pmdec', 'ra', 'dec', 'parallax_pmra_corr', 'parallax_pmdec_corr', 'pmra_pmdec_corr'):
        valid &= np.isfinite(a[key])
    ii = np.flatnonzero(valid)
    near, far = (1/(pi[ii]+sign*2*pe[ii]) for sign in (1,-1))
    # At fixed PM the norm is convex in distance. Its maximum is at an endpoint.
    args = [a[k][ii] for k in ('ra','dec','pmra','pmdec')]
    upper = np.maximum(*(transverse_lower_bound(*args,d)[1] for d in (near,far)))
    pm_error = np.hypot(np.hypot(a['pmra_error'][ii],.025), np.hypot(a['pmdec_error'][ii],.025))
    return valid, ii[upper+4.74047*far*2*pm_error >= 390]


def draws(a, n, rng):
    pi = a.pi.to_numpy()[:, None]
    pe = np.hypot(.020,a.parallax_error.to_numpy())[:, None]
    sampled = rng.normal(pi,pe,size=(len(a),n))
    while (sampled<=0).any():
        i,j = np.where(sampled<=0)
        sampled[i,j] = rng.normal(pi[i,0],pe[i,0])
    coeff = [np.asarray(col)[:, None] for col in conditional(a)]
    z1,z2 = rng.normal(size=(2,len(a),n))
    delta = sampled-pi
    pmra = a.pmra.to_numpy()[:,None]+coeff[0]*delta+coeff[2]*z1
    pmdec = a.pmdec.to_numpy()[:,None]+coeff[1]*delta+coeff[3]*z1+coeff[4]*z2
    return 1/sampled,pmra,pmdec


def estimate(a, n, rng):
    dist,u,v = draws(a,n,rng)
    floor = transverse_lower_bound(a.ra,a.dec,u,v,dist)[1]
    return np.column_stack([np.quantile(floor,[.16,.50,.84],axis=1).T,
                            np.mean(floor>400,axis=1),np.full(len(a),n)])


def process(path, root, dest):
    prod=path.parent.name
    with np.load(path) as f, np.load(root/'selection'/prod/path.name) as s:
        keys='source_id ra dec pmra pmdec parallax_error pmra_error pmdec_error parallax_pmra_corr parallax_pmdec_corr pmra_pmdec_corr'.split()
        a = {}
        for key in keys:
            values = f[key]
            a[key] = values.astype(values.dtype.newbyteorder('='), copy=False)
        pi=s['parallax_corrected']
        valid,idx=prescreen(a,pi)
        keys='object_key targetid product_row association flags branch teff logg sn_r ruwe bp_rp phot_g_mean_mag radial_velocity radial_velocity_error vrad vrad_err'.split()
        q=pd.DataFrame({k:v[idx] for k,v in a.items()})
        for k in keys:
            arr=f[k];q[k]=arr[idx].astype(arr.dtype.newbyteorder('='))
        for k in ('bits','rv_status','stellar_class'):q[k]=s[k][idx]
        q['pi']=pi[idx];q['production']=prod
    seed=int.from_bytes(hashlib.sha256((prod+path.name).encode()).digest()[:8],'big')
    rng=np.random.default_rng(seed)
    cols=['floor16','floor50','floor84','p_floor_fast','draws']
    for col in cols:
        q[col]=np.nan
    for n in (256,4096,32768):
        if n==256: take=q.index
        elif n==4096: take=q.index[(q.floor16>350)|(q.p_floor_fast>.15)]
        else: take=q.index[(abs(q.floor16-400)<8)|(abs(q.p_floor_fast-.95)<.025)]
        for start in range(0,len(take),max(1,262144//n)):
            jj=take[start:start+max(1,262144//n)]
            q.loc[jj,cols]=estimate(q.loc[jj],n,rng)
    out=dest/'shards'/prod;out.mkdir(parents=True,exist_ok=True)
    q.to_parquet(out/(path.stem+'.parquet'),index=False)
    return dict(production=prod,shard=path.stem,rows=len(pi),strong_with_inputs=valid.sum(),screened=len(q))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path);parser.add_argument('dest',type=Path)
    parser.add_argument('--workers',type=int,default=8);args=parser.parse_args()
    files=sorted((args.root/'cache').glob('*/*.npz'))
    if not files:raise ValueError('Empty preferred cache')
    with ProcessPoolExecutor(args.workers) as pool:
        stats=list(pool.map(partial(process,root=args.root,dest=args.dest),files))
    pd.DataFrame(stats).to_csv(args.dest/'shard_counts.csv',index=False)


if __name__ == '__main__':
    main()
