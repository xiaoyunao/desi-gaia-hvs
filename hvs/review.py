"""Enrich the frozen DR1 examples and rank additional stars for follow-up."""

import argparse
import csv
import heapq
import json
import math
from pathlib import Path

import fitsio
import numpy as np

from .catalog import read_columns
from .recovery import dump_csv, read_csv

SCAN_FIELDS = (
    "ra", "dec", "target_ra", "target_dec", "REF_CAT", "REF_ID", "survey", "program",
    "mws_row", "VRAD", "VRAD_ERR", "distance_kpc", "distance_error_kpc",
    "speed_gc_kms", "radial_gc_kms", "rv_gsr_kms", "pmra", "pmdec",
    "pmra_error", "pmdec_error", "pmra_pmdec_corr", "parallax", "ruwe",
    "TEFF", "LOGG", "FEH", "SN_R", "RVS_WARN", "RR_SPECTYPE",
)
GAIA_FIELDS = (
    "source_id", "ref_epoch", "parallax_error", "astrometric_params_solved",
    "parallax_pmra_corr", "parallax_pmdec_corr", "phot_g_mean_mag", "bp_rp",
    "radial_velocity", "radial_velocity_error", "non_single_star",
    "ipd_frac_multi_peak", "visibility_periods_used",
)
FIBER_FIELDS = ("TARGETID", "REF_EPOCH", "COADD_NUMEXP", "COADD_NUMNIGHT",
                "MEAN_FIBER_RA", "MEAN_FIBER_DEC")


def pair(row):
    return int(row["source_id"]), int(row["TARGETID"])


def priority(row):
    """Conservative velocity-ranking proxy in km/s."""
    if (row["RR_SPECTYPE"] != "STAR" or row["RVS_WARN"] != "0"
            or int(row["source_id"]) <= 0 or not float(row["ruwe"]) < 1.4
            or row["PROGRAM"] == "backup" or not float(row["SN_R"]) >= 8):
        return None
    speed = float(row["speed_gc_kms"])
    d, de = float(row["distance_kpc"]), float(row["distance_error_kpc"])
    mu = math.hypot(float(row["pmra"]), float(row["pmdec"]))
    mu_error = math.hypot(float(row["pmra_error"]), float(row["pmdec_error"]))
    rv_error = float(row["VRAD_ERR"])
    if not (speed >= 500 and 0 < de <= 0.35 * d and 0 < rv_error < 30
            and math.isfinite(mu_error) and 0 < mu_error * 5 < mu):
        return None
    return speed - 4.74047 * math.hypot(mu * de, d * mu_error) - rv_error


def rv_priority(row):
    rv_error = float(row["VRAD_ERR"])
    if (row["RR_SPECTYPE"] == "STAR" and row["RVS_WARN"] == "0"
            and int(row["source_id"]) > 0 and float(row["ruwe"]) < 1.4
            and float(row["SN_R"]) >= 8 and 0 < rv_error < 30):
        significance = abs(float(row["rv_gsr_kms"])) - rv_error
        if significance >= 300:
            return significance
    return None


def enrich(mws_path, selected, intervals):
    rows = np.array([int(item[0]["mws_row"]) for item in selected], dtype=np.int64)
    with fitsio.FITS(mws_path) as mws:
        gaia = read_columns(mws["GAIA"], GAIA_FIELDS, rows)
        fiber = read_columns(mws["FIBERMAP"], FIBER_FIELDS, rows)
        rvs = read_columns(mws["RVTAB"], ("HEALPIX", "SUCCESS"), rows)
    for i, (scan, is_first12, score) in enumerate(selected):
        source, target = pair(scan)
        if source != gaia["source_id"][i] or target != fiber["TARGETID"][i]:
            raise ValueError(f"Misaligned MWS row {rows[i]}")
        record = {
            "source_id_dr3": source, "TARGETID": target, "is_first12": is_first12,
            "production": "iron", "gaia_ref_epoch": gaia["ref_epoch"][i],
            "target_ref_epoch": fiber["REF_EPOCH"][i], "healpix": rvs["HEALPIX"][i],
            "distance_source": "DR1 SpecDis v2.1",
            "selection_branches": "|".join(k.removesuffix("_branch") for k in (
                "speed_branch", "gc_branch", "gsr_branch") if scan[k] == "True"),
            "match_status": "MWS_DR3_association",
            "literature_status": "unchecked",
            "priority_proxy_kms": score,
        }
        record.update({k: scan.get(k, scan.get(k.upper(), "")) for k in SCAN_FIELDS})
        record.update({k: gaia[k][i] for k in GAIA_FIELDS if k not in ("source_id", "ref_epoch")})
        record.update({k: fiber[k][i] for k in FIBER_FIELDS if k not in ("TARGETID", "REF_EPOCH")})
        bounds = intervals.get((source, target), {})
        record.update({f"speed_p{q}": bounds.get(k, "") for q, k in
                       zip((16, 50, 84), ("x_low", "x_med", "x_high"), strict=True)})
        yield record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", required=True, type=Path)
    parser.add_argument("--mws", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--shortlist", type=int, default=36)
    parser.add_argument("--review-pool", action="store_true",
                        help="also export all eligible distance-ranked or high-GSR targets")
    args = parser.parse_args()
    if args.shortlist < 0:
        parser.error("shortlist must be non-negative")
    fixed = {(int(r["source_id"]), int(r["targetid"])): r
             for r in read_csv(args.scan / "velocity_plot_examples.csv")}
    if len(fixed) != 12:
        raise ValueError("Expected the original twelve unique frozen example keys")
    intervals = {(int(r["source_id"]), int(r["targetid"])): r
                 for r in read_csv(args.scan / "velocity_intervals.csv")}
    excluded = {source for source, _ in intervals}
    found, best, rv_best = {}, {}, {}
    eligible_rows = 0
    with (args.scan / "candidates.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = pair(row)
            if key in fixed and math.isclose(float(row["speed_gc_kms"]), float(fixed[key]["speed_gc_kms"])):
                if key in found:
                    raise ValueError(f"Duplicate frozen scan row {key}")
                found[key] = row
            if (args.shortlist or args.review_pool) and key[0] not in excluded:
                score = priority(row)
                if score is not None:
                    eligible_rows += 1
                    if key[0] not in best or score > best[key[0]][0]:
                        best[key[0]] = (score, row)
                if args.review_pool:
                    score = rv_priority(row)
                    if score is not None and (key[0] not in rv_best or score > rv_best[key[0]][0]):
                        rv_best[key[0]] = (score, row)
    if set(found) != set(fixed):
        raise ValueError(f"Missing frozen scan rows {set(fixed) - set(found)}")
    selected = [(found[key], True, "") for key in fixed]
    ranked = heapq.nlargest(args.shortlist, best.values(), key=lambda item: item[0])
    selected.extend((row, False, score) for score, row in ranked)
    result = list(enrich(args.mws, selected, intervals))
    args.output.mkdir(parents=True, exist_ok=True)
    dump_csv(args.output / "first12_candidates.csv", result[:12])
    dump_csv(args.output / "review_candidates.csv", result)
    if args.review_pool:
        # For targets passing both screens, retain the best direct RV row.
        pool = {**best, **rv_best}
        population = [(row, False, score) for score, row in pool.values()]
        dump_csv(args.output / "review_pool.csv", list(enrich(args.mws, population, intervals)))
    (args.output / "review_sampling.json").write_text(json.dumps({
        "additional_eligible_scan_records": eligible_rows,
        "additional_eligible_gaia_ids": len(best),
        "fixed_examples": 12, "additional_review_objects": len(ranked),
        "ranking": "nominal speed minus one tangential error proxy and one RV error",
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
