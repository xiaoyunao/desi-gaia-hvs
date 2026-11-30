"""Select a public DR1 hot-star spectrum queue without literature IDs."""

import argparse
import json
from pathlib import Path

import fitsio
import numpy as np

from .catalog import read_columns
from .recovery import dump_csv

FIELDS = (
    "mws_row", "source_id", "targetid", "survey", "program", "bp_rp",
    "blue_photometry", "hot_spectrum", "rvs_teff_k", "rvs_rv_kms",
    "rvs_rv_error_kms", "median_arm_sn", "rvs_warn",
    "passes_hot_prefilter",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mws", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--photometry-only", action="store_true")
    args = parser.parse_args()
    with fitsio.FITS(args.mws) as mws:
        gaia = read_columns(mws["GAIA"], ("source_id", "bp_rp"), None)
        blue = np.isfinite(gaia["bp_rp"]) & (gaia["bp_rp"] < 0.1)
        hot = np.zeros(len(blue), dtype=bool)
        if not args.photometry_only:
            temps = read_columns(mws["RVTAB"], ("TEFF", "RVS_WARN", "RR_SPECTYPE"), None)
            hot = (
                (temps["TEFF"] >= 9500) & np.isfinite(temps["TEFF"])
                & (temps["RVS_WARN"] == 0) & (temps["RR_SPECTYPE"] == "STAR")
            )
        parent = np.flatnonzero((gaia["source_id"] > 0) & (blue | hot))
        rv = read_columns(
            mws["RVTAB"],
            ("TARGETID", "SURVEY", "PROGRAM", "TEFF", "VRAD", "VRAD_ERR", "RVS_WARN", "SN_B", "SN_R", "SN_Z"),
            parent,
        )
    median_sn = np.median([rv["SN_B"], rv["SN_R"], rv["SN_Z"]], axis=0)
    selected = (
        (median_sn > 10) & (np.abs(rv["VRAD"]) > 150) & np.isfinite(rv["VRAD"])
        & np.isfinite(rv["VRAD_ERR"]) & (rv["VRAD_ERR"] > 0)
    )
    output = [
        dict(zip(FIELDS, values, strict=True))
        for values in zip(
            parent, gaia["source_id"][parent], rv["TARGETID"], rv["SURVEY"], rv["PROGRAM"],
            gaia["bp_rp"][parent], blue[parent], hot[parent], rv["TEFF"],
            rv["VRAD"], rv["VRAD_ERR"], median_sn, rv["RVS_WARN"],
            selected, strict=True,
        )
    ]
    args.out.mkdir(parents=True, exist_ok=False)
    dump_csv(args.out / "hot_queue.csv", output, FIELDS)
    (args.out / "hot_queue.json").write_text(json.dumps({
        "blue_coadds": int(blue[parent].sum()),
        "blue_unique_gaia_sources": len(np.unique(gaia["source_id"][parent[blue[parent]]])),
        "hot_spectrum_coadds": int(hot[parent].sum()),
        "union_coadds": len(parent),
        "rv_sn_prefilter_coadds": int(selected.sum()),
        "rv_sn_prefilter_unique_gaia_sources": len(np.unique(gaia["source_id"][parent[selected]])),
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
