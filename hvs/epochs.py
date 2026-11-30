"""Retrieve public DESI exposure velocities for selected benchmark objects."""

import argparse
import json
from pathlib import Path

import fitsio
import numpy as np

from .catalog import read_columns
from .recovery import dump_csv, read_csv

LABELS = ("DESI-312", "DESI-HVS1", "Bhat-01", "Bhat-28", "M13-control")
FIELDS = (
    "label", "source_id", "targetid", "survey", "program", "expid", "night", "mjd",
    "vrad_kms", "vrad_error_kms", "rvs_warn",
)


def exposure_rows(path, target):
    with fitsio.FITS(path) as data:
        rv = data["RVTAB"]
        ids = read_columns(rv, ("TARGETID",), None)["TARGETID"]
        rows = np.flatnonzero(ids == target)
        if not rows.size:
            return []
        velocities = read_columns(rv, ("VRAD", "VRAD_ERR", "RVS_WARN"), rows)
        epoch_columns = ("EXPID", "NIGHT", "MJD")
        epoch_hdu = rv if set(epoch_columns) <= set(rv.get_colnames()) else data["FIBERMAP"]
        if epoch_hdu.get_nrows() != rv.get_nrows():
            raise ValueError(f"Exposure tables are not aligned in {path.name}")
        epoch = read_columns(epoch_hdu, epoch_columns, rows)
        return list(zip(*epoch.values(), *velocities.values(), strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mws", required=True, type=Path)
    parser.add_argument("--scan", required=True, type=Path)
    args = parser.parse_args()
    sources = {
        row["source_id"]: row["label"] for row in read_csv(args.scan / "literature_recovery.csv")
        if row["label"] in LABELS
    }
    raw = [row for row in read_csv(args.scan / "benchmark_rows.csv") if row["source_id"] in sources]
    root = args.mws.parent / "rv_output/240521/healpix"
    results = {label: [] for label in LABELS}
    seen = set()
    with fitsio.FITS(args.mws) as data:
        rv = data["RVTAB"]
        for row in raw:
            survey, program = (row[col].strip() for col in ("SURVEY", "PROGRAM"))
            pixel = int(read_columns(rv, ("HEALPIX",), [int(row["mws_row"])])["HEALPIX"][0])
            path = root / survey / program / str(pixel // 100) / str(pixel)
            path /= f"rvtab_spectra-{survey}-{program}-{pixel}.fits"
            if not path.exists():
                continue
            sid = row["source_id"]
            target = int(row["TARGETID"])
            label = sources[sid]
            for values in exposure_rows(path, target):
                key = (sid, int(values[0]))
                if key not in seen:
                    seen.add(key)
                    results[label].append(dict(zip(
                        FIELDS, (label, sid, target, survey, program, *values), strict=True
                    )))
    rows = [row for sample in results.values() for row in sample]
    dump_csv(args.scan / "rv_epochs.csv", rows, FIELDS)
    summary = {}
    for label, sample in results.items():
        good = [row for row in sample if row["rvs_warn"] == 0 and np.isfinite(row["vrad_kms"])]
        summary[label] = {
            "exposures": len(sample),
            "warning_free_rvs": len(good),
            "warning_free_nights": len({row["night"] for row in good}),
            "warning_free_rv_range_kms": (
                [float(min(r["vrad_kms"] for r in good)), float(max(r["vrad_kms"] for r in good))]
                if good else []
            ),
        }
    (args.scan / "rv_epochs.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
