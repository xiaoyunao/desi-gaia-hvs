"""Compare fixed-cone and epoch-aware recovery on public DESI target positions."""

import argparse
import json
from pathlib import Path

import fitsio
import numpy as np

from .catalog import read_columns
from .gaia import GaiaDR3, sky
from .recovery import dump_csv


def choose_controls(path):
    rng = np.random.default_rng(2731)
    controls = []
    with fitsio.FITS(path) as mws:
        count = mws["RVTAB"].get_nrows()
        # Select rows spread over all RVTAB rows and oversample high proper motion.
        rows = np.sort(rng.choice(count, size=min(count, 125_000), replace=False))
        rv = read_columns(mws["RVTAB"], ("TARGETID", "REF_CAT", "PRIMARY"), rows)
        g = read_columns(mws["GAIA"], ("source_id", "pmra", "pmdec"), rows)
        pm = np.hypot(g["pmra"], g["pmdec"])
        eligible = (
            (np.char.strip(rv["REF_CAT"]) == "G2") & rv["PRIMARY"].astype(bool)
            & (g["source_id"] > 0) & np.isfinite(pm)
        )
        chosen = []
        for low, high in ((0, 20), (20, 100), (100, 300), (300, np.inf)):
            group = np.flatnonzero(eligible & (pm >= low) & (pm < high))
            chosen.extend(rng.choice(group, size=min(len(group), 36), replace=False))
        chosen = np.sort(chosen).astype(int)
        fiber = read_columns(
            mws["FIBERMAP"], ("TARGETID", "TARGET_RA", "TARGET_DEC", "REF_EPOCH"), rows[chosen],
        )
        if not np.array_equal(fiber["TARGETID"], rv["TARGETID"][chosen]):
            raise ValueError("RVTAB and FIBERMAP are not aligned")
        for i, j in enumerate(chosen):
            epoch = float(fiber["REF_EPOCH"][i])
            if epoch == 2015.5:
                controls.append({
                    "source_id": int(g["source_id"][j]),
                    "targetid": int(fiber["TARGETID"][i]),
                    "ra": float(fiber["TARGET_RA"][i]),
                    "dec": float(fiber["TARGET_DEC"][i]),
                    "epoch": epoch,
                    "pm_mas_yr": float(pm[j]),
                })
    return controls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mws", required=True, type=Path)
    parser.add_argument("--gaia", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    controls = choose_controls(args.mws)
    gaia = GaiaDR3(args.gaia)
    for row in controls:
        source = gaia.source(row["source_id"])
        raw = sky(row["ra"], row["dec"]).separation(sky(source["ra"], source["dec"]))
        row["raw_sep_arcsec"] = float(raw.arcsec)
        matches = gaia.candidates(row["ra"], row["dec"], row["epoch"])
        row["n_candidates"] = len(matches)
        truth = next((m for m in matches if m["source_id"] == row["source_id"]), None)
        row["propagated_sep_arcsec"] = truth["propagated_sep_arcsec"] if truth else None
        row["nearest_is_vac_id"] = bool(matches and matches[0]["source_id"] == row["source_id"])
        row["shift_arcsec"] = row["pm_mas_yr"] * abs(row["epoch"] - source["ref_epoch"]) / 1000
    args.out.mkdir(parents=True, exist_ok=False)
    dump_csv(args.out / "matches.csv", controls)
    summary = {
        "n_controls": len(controls),
        "raw_1arcsec": sum(row["raw_sep_arcsec"] <= 1 for row in controls),
        "raw_2arcsec": sum(row["raw_sep_arcsec"] <= 2 for row in controls),
        "propagated_1arcsec": sum(row["propagated_sep_arcsec"] is not None for row in controls),
        "nearest_propagated": sum(row["nearest_is_vac_id"] for row in controls),
        "multiple_candidates": sum(row["n_candidates"] > 1 for row in controls),
        "median_raw_sep_arcsec": float(np.median([r["raw_sep_arcsec"] for r in controls])),
        "median_matched_sep_arcsec": float(np.median([
            r["propagated_sep_arcsec"] for r in controls if r["propagated_sep_arcsec"] is not None
        ])),
    }
    (args.out / "matches.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
