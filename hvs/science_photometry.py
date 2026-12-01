"""Fetch Gaia DR3 source-specific extinction quantiles from the existing HEALPix mirror."""
import argparse
import concurrent.futures
from pathlib import Path

import fitsio
import numpy as np

FIELDS = """SOURCE_ID AG_GSPPHOT AG_GSPPHOT_LOWER AG_GSPPHOT_UPPER EBPMINRP_GSPPHOT
EBPMINRP_GSPPHOT_LOWER EBPMINRP_GSPPHOT_UPPER DISTANCE_GSPPHOT DISTANCE_GSPPHOT_LOWER
DISTANCE_GSPPHOT_UPPER LIBNAME_GSPPHOT PHOT_VARIABLE_FLAG""".split()


def tile_lookup(task):
    tile, ids, mirror, dest = task
    path = dest / f"{tile:05d}.npz"
    if path.exists():
        return
    with fitsio.FITS(mirror / f"healpix-{tile:05d}.fits") as catalog:
        h = catalog["GAIAHPX"]
        anchors = h["SOURCE_ID"].read()
        ix = np.flatnonzero(np.isin(anchors, ids, kind="sort"))
        data = h.read(columns=FIELDS, rows=ix) if ix.size else np.empty(0, h.read(columns=FIELDS, rows=[0]).dtype)
    order = np.argsort(data["SOURCE_ID"])
    partial = path.with_suffix(".partial.npz")
    np.savez(partial, **{k.lower():data[k][order] for k in FIELDS})
    partial.replace(path)


def run(base, out, mirror, workers):
    dest = out / "gaia_aux"
    dest.mkdir(exist_ok=True)
    with np.load(base / "recommended_product_rows.npz") as sel:
        ids = np.concatenate([np.load(base / v / "parent.npy", mmap_mode="r")["source_id"][sel[v]]
                              for v in sel.files])
    ids = np.unique(ids[ids > 0])
    tile = ids >> 49
    values, start = np.unique(tile, return_index=True)
    with concurrent.futures.ProcessPoolExecutor(workers) as pool:
        jobs = ((int(t), ids[i:j], mirror, dest) for t,i,j in zip(values,start,np.r_[start[1:],len(ids)]))
        for i, _ in enumerate(pool.map(tile_lookup, jobs, chunksize=2)):
            if i % 500 == 0:
                print(i, "/", len(values), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("base","out","mirror"):
        p.add_argument(key,type=Path)
    p.add_argument("--workers",type=int,default=12)
    run(**vars(p.parse_args()))
