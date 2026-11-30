"""Audit literature objects after scanning the public catalog."""

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import fitsio
import numpy as np

from .catalog import read_columns
from .gaia import SOURCE_COLUMNS, GaiaDR3, sky
from .kinematics import phase_space

MATCH_FIELDS = (
    "label", "expected_source_id", "targetid", "epoch", "source_id",
    "raw_sep_arcsec", "propagated_sep_arcsec", "have_pm", "perspective",
    "phot_g_mean_mag",
)


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def dump_csv(path, records, fields=None):
    if fields is None:
        fields = list(dict.fromkeys(name for record in records for name in record))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def recovered_row(item, rows):
    if item["targetid"]:
        rows = [row for row in rows if row["TARGETID"] == item["targetid"]]
    if not rows:
        return None
    return max(rows, key=lambda row: (
        row["PRIMARY"] == "True", row["selected"] == "True",
        np.nan_to_num(float(row["SN_R"]), nan=-np.inf),
    ))


def speed(source, distance, rv):
    values = [float(source[name]) for name in ("ra", "dec", "pmra", "pmdec")]
    if not distance or not np.all(np.isfinite(values + [float(rv)])):
        return (None, None)
    position, velocity = phase_space(*values, float(distance), float(rv))
    return float(np.linalg.norm(position)), float(np.linalg.norm(velocity))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", required=True, type=Path)
    parser.add_argument("--benchmark", required=True, type=Path)
    parser.add_argument("--mws", required=True, type=Path)
    parser.add_argument("--gaia", required=True, type=Path)
    args = parser.parse_args()
    scan = json.loads((args.scan / "scan.json").read_text())
    benchmark = read_csv(args.benchmark)
    by_source = defaultdict(list)
    for row in read_csv(args.scan / "benchmark_rows.csv"):
        by_source[row["source_id"]].append(row)
    gaia = GaiaDR3(args.gaia)
    audit = []
    pairs = []
    sources = []
    counts = Counter()
    with fitsio.FITS(args.mws) as mws:
        if scan["counts"]["mws_rows"] != mws["RVTAB"].get_nrows():
            raise ValueError("A full scan is required for the literature coverage audit")
        for item in benchmark:
            label = item["label"]
            source_id = item["source_id"]
            source = gaia.source(int(source_id))
            sources.append(source)
            record = dict(item)
            rows = by_source[source_id]
            row = recovered_row(item, rows)
            record["mws_coadd_rows"] = len(rows)
            if row is None:
                record["status"] = "targetid_mismatch" if rows else "absent_from_mws_crossmatch"
            else:
                record.update({
                    "status": row["selection_status"],
                    "mws_row": row["mws_row"],
                    "desi_targetid": row["TARGETID"],
                    "survey": row["SURVEY"],
                    "program": row["PROGRAM"],
                    "rvs_warn": row["RVS_WARN"],
                    "rvs_teff": row["TEFF"],
                    "rr_spectype": row["RR_SPECTYPE"],
                    "rvs_feh": row["FEH"],
                    "rvs_rv_kms": row["VRAD"],
                    "rvs_rv_error_kms": row["VRAD_ERR"],
                    "specdis_kpc": row["distance_kpc"],
                    "specdis_error_kpc": row["distance_error_kpc"],
                    "specdis_status": row["distance_status"],
                    "blind_speed_gc_kms": row["speed_gc_kms"],
                    "blind_radial_gc_kms": row["radial_gc_kms"],
                    "blind_rv_gsr_kms": row["rv_gsr_kms"],
                    "speed_branch": row["speed_branch"],
                    "gc_branch": row["gc_branch"],
                    "gsr_branch": row["gsr_branch"],
                })
                sky_sep = sky(source["ra"], source["dec"]).separation(
                    sky(float(row["ra"]), float(row["dec"]))
                ).arcsec
                if sky_sep > 1e-4:
                    raise ValueError(f"Gaia mirror coordinate mismatch for {source_id}")
                record["gaia_mirror_sep_arcsec"] = float(sky_sep)
                radius, velocity = speed(source, item["paper_distance_kpc"], row["VRAD"])
                record["radius_at_paper_distance_kpc"] = radius
                record["speed_at_paper_distance_mws_rv_kms"] = velocity
                if item["paper_rv_kms"]:
                    _, velocity = speed(source, item["paper_distance_kpc"], item["paper_rv_kms"])
                    record["speed_at_paper_inputs_kms"] = velocity
                idx = np.array([int(row["mws_row"])])
                fiber = read_columns(
                    mws["FIBERMAP"],
                    ("TARGETID", "REF_EPOCH", "COADD_NUMEXP", "COADD_NUMNIGHT"),
                    idx,
                )
                if fiber["TARGETID"][0] != int(row["TARGETID"]):
                    raise ValueError(f"FIBERMAP row alignment mismatch for {source_id}")
                record["coadd_numexp"] = int(fiber["COADD_NUMEXP"][0])
                record["coadd_numnight"] = int(fiber["COADD_NUMNIGHT"][0])
                epoch = float(fiber["REF_EPOCH"][0])
                if row["REF_CAT"].strip() == "G2" and epoch == 2015.5:
                    matches = gaia.candidates(float(row["TARGET_RA"]), float(row["TARGET_DEC"]), epoch)
                    pairs.extend({
                        "label": label, "expected_source_id": source_id,
                        "targetid": row["TARGETID"], "epoch": epoch, **match,
                    } for match in matches)
                    record["epoch_trial_candidates"] = len(matches)
                    record["epoch_trial_has_vac_id"] = any(
                        match["source_id"] == int(source_id) for match in matches
                    )
            counts.update([f"{item['category']}:{record['status']}"])
            audit.append(record)
            print(f"{label}: {record['status']}", flush=True)
    dump_csv(args.scan / "literature_recovery.csv", audit)
    dump_csv(args.scan / "epoch_pairs.csv", pairs, MATCH_FIELDS)
    dump_csv(args.scan / "benchmark_astrometry.csv", sources, SOURCE_COLUMNS)
    (args.scan / "recovery.json").write_text(json.dumps(dict(counts), indent=2) + "\n")


if __name__ == "__main__":
    main()
