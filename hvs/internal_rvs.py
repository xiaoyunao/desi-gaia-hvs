"""Audit private DESI RVS products and extract a small set of measurement rows."""

import argparse
from collections import Counter
from pathlib import Path

import fitsio
import numpy as np

from .catalog import column_values, read_columns
from .recovery import dump_csv, read_csv

CORE = ("TARGETID", "VRAD", "VRAD_ERR", "RVS_WARN", "SUCCESS", "RR_SPECTYPE")
COADD = ("SURVEY", "PROGRAM", "PRIMARY", "TARGET_RA", "TARGET_DEC", "REF_CAT", "REF_ID")
EXPOSURE = ("EXPID", "NIGHT", "MJD", "TILEID")
COADD_TIME = ("REF_EPOCH", "COADD_NUMEXP", "COADD_NUMNIGHT", "MIN_MJD", "MAX_MJD")
DISTANCE = ("dist_mod", "dist_mod_err", "dist_mod_src", "dist_mod_plxprior", "dist_mod_plxprior_err")


def block(hdu, names, start, stop):
    actual = {name.casefold(): name for name in hdu.get_colnames()}
    data = hdu[[actual[name.casefold()] for name in names]][start:stop]
    return {name: column_values(hdu, data, actual[name.casefold()]) for name in names}


def increment(counter, values, prefix):
    for value, count in zip(*np.unique(values, return_counts=True), strict=True):
        counter[f"{prefix}{value}"] += int(count)


def audit(path, kind, targets, sources, tally, unique, selected, distance=None):
    with fitsio.FITS(path) as data:
        rv, fiber, gaia = (data[name] for name in ("RVTAB", "FIBERMAP", "GAIA"))
        if len({h.get_nrows() for h in (rv, fiber, gaia)}) != 1:
            raise ValueError(f"RVS product extensions not aligned in {path.name}")
        if distance is not None and distance.get_nrows() != rv.get_nrows():
            raise ValueError("Distance and RVS product row counts differ")
        names = (*CORE, *COADD) if kind == "coadd" else (*CORE, "EXPID")
        for start in range(0, rv.get_nrows(), 500_000):
            stop = min(start + 500_000, rv.get_nrows())
            row = block(rv, names, start, stop)
            sid = block(gaia, ("SOURCE_ID",), start, stop)["SOURCE_ID"]
            target = row["TARGETID"]
            ok = np.isfinite(row["VRAD"]) & np.isfinite(row["VRAD_ERR"]) & (row["VRAD_ERR"] > 0)
            success = row["SUCCESS"].astype(bool)
            usable = ok & success & (row["RVS_WARN"] == 0)
            tally.update(rows=len(target), finite_positive_error=np.count_nonzero(ok),
                         fit_success=np.count_nonzero(success), strict_rv=np.count_nonzero(usable),
                         strict_star=np.count_nonzero(usable & (row["RR_SPECTYPE"] == "STAR")),
                         gaia_rows=np.count_nonzero(sid > 0))
            increment(tally, row["RVS_WARN"], "warn_")
            unique["targetid"].append(np.unique(target[target > 0]))
            unique["gaia"].append(np.unique(sid[sid > 0]))
            unique["strict_targetid"].append(np.unique(target[usable & (target > 0)]))
            unique["strict_gaia"].append(np.unique(sid[usable & (sid > 0)]))
            indexes = np.flatnonzero(np.isin(target, targets) | np.isin(sid, sources))
            if kind == "exposure":
                unique["expid"].append(np.unique(row["EXPID"]))
            else:
                epoch_edges = block(fiber, ("MIN_MJD", "MAX_MJD"), start, stop)
                for key in ("MIN_MJD", "MAX_MJD"):
                    positive = epoch_edges[key][epoch_edges[key] > 0]
                    if positive.size:
                        extreme = float(np.min(positive) if key == "MIN_MJD" else np.max(positive))
                        previous = tally.get(key, extreme)
                        tally[key] = min(previous, extreme) if key == "MIN_MJD" else max(previous, extreme)
            if not len(indexes):
                continue
            total_rows = indexes + start
            cols = COADD_TIME if kind == "coadd" else EXPOSURE
            f = read_columns(fiber, ("TARGETID", *cols), total_rows)
            if np.any(f["TARGETID"] != target[indexes]):
                raise ValueError(f"FIBERMAP and RV rows disagree in {path.name}")
            if kind == "exposure" and np.any(f["EXPID"] != row["EXPID"][indexes]):
                raise ValueError(f"FIBERMAP and RV exposure IDs disagree in {path.name}")
            extras = (read_columns(rv, ("TARGET_RA", "TARGET_DEC", "REF_CAT", "REF_ID", "SN_R"), total_rows)
                      if kind == "exposure" else read_columns(rv, ("SN_R", "TEFF", "LOGG"), total_rows))
            if distance is not None:
                d = read_columns(distance, ("TARGETID", *DISTANCE), total_rows)
                if np.any(d.pop("TARGETID") != target[indexes]):
                    raise ValueError("Distance and RV row TARGETIDs differ")
                extras.update(d)
            for n, i in enumerate(indexes):
                record = {key: values[i] for key, values in row.items()}
                record.update({key: values[n] for key, values in f.items()})
                record.update({key: values[n] for key, values in extras.items()})
                selected.append(dict(file=path.name, product_row=start + i, source_id_dr3=sid[i], **record))
    print(path.name, len(selected), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--product", type=Path, required=True, nargs="+")
    parser.add_argument("--kind", choices=("coadd", "exposure"), required=True)
    parser.add_argument("--targets", type=Path, required=True)
    parser.add_argument("--benchmarks", type=Path)
    parser.add_argument("--distance", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.distance and (args.kind != "coadd" or len(args.product) != 1):
        parser.error("row-aligned distance input requires one coadd product")
    requested = read_csv(args.targets)
    controls = read_csv(args.benchmarks) if args.benchmarks else []
    targets = np.array([int(r["TARGETID"]) for r in requested], dtype=np.int64)
    sources = np.array([int(r["source_id_dr3"]) for r in requested] +
                       [int(r["source_id"]) for r in controls], dtype=np.int64)
    args.out.mkdir(parents=True, exist_ok=True)
    unique = {key: [] for key in ("targetid", "gaia", "strict_targetid", "strict_gaia", "expid")}
    tally, selected = Counter(), []
    distance = fitsio.FITS(args.distance) if args.distance else None
    try:
        for path in args.product:
            audit(path, args.kind, targets, sources, tally, unique, selected,
                  distance[1] if distance is not None else None)
    finally:
        if distance is not None:
            distance.close()
    for key, parts in unique.items():
        if parts:
            tally[f"unique_{key}"] = len(np.unique(np.concatenate(parts)))
    dump_csv(args.out / "inventory.csv", [{"kind": args.kind, "n_product_files": len(args.product),
                                          "distance_product": args.distance.name if args.distance else "",
                                          **dict(tally)}])
    dump_csv(args.out / "measurements.csv", selected)


if __name__ == "__main__":
    main()
