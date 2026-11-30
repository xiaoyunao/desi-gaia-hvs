"""Combine DR1 screening and independent spectral coverage for each benchmark."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from .recovery import dump_csv, read_csv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", type=Path, required=True)
    parser.add_argument("--hot", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    output = args.out or args.scan
    output.mkdir(parents=True, exist_ok=True)
    hot = read_csv(args.hot / "hot_queue.csv")
    blue_ids = {row["source_id"] for row in hot if row.get("blue_photometry", "True") == "True"}
    hot_spectrum_ids = {row["source_id"] for row in hot if row.get("hot_spectrum") == "True"}
    prefilter_ids = {row["source_id"] for row in hot if row["passes_hot_prefilter"] == "True"}
    rescue = read_csv(args.scan / "coverage_rescue.csv")
    rescue_by_id = {
        row["source_id"]: row for row in rescue
        if row["rvs_rows_in_pixel"] == "0" and row.get("position_epoch_status", "common_epoch") == "common_epoch"
    }
    counts = {}
    outcomes = []
    for row in read_csv(args.scan / "literature_recovery.csv"):
        sid = row["source_id"]
        spectrum = rescue_by_id.get(sid)
        record = {
            **row,
            "hot_blue_parent": sid in blue_ids,
            "hot_spectroscopic_parent": sid in hot_spectrum_ids,
            "hot_rv_sn_prefilter": sid in prefilter_ids,
            "in_either_queue": row["status"] == "selected" or sid in prefilter_ids,
            "redrock_rescue_targetid": spectrum["targetid"] if spectrum else "",
            "redrock_rescue_sep_arcsec": spectrum["epoch_sep_arcsec"] if spectrum else "",
        }
        stats = counts.setdefault(row["category"], Counter())
        stats["total"] += 1
        stats["in_mws"] += int(row["mws_coadd_rows"]) > 0
        stats["spatial_spectrum_rescue"] += spectrum is not None
        stats["kinematic_screen"] += row["status"] == "selected"
        stats["blue_parent"] += record["hot_blue_parent"]
        stats["hot_prefilter"] += record["hot_rv_sn_prefilter"]
        stats["either_queue"] += record["in_either_queue"]
        outcomes.append(record)
    dump_csv(output / "benchmark_outcomes.csv", outcomes)

    high_quality = Counter()
    with (args.scan / "candidates.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["RR_SPECTYPE"] != "STAR" or row["RVS_WARN"] != "0":
                continue
            high_quality["star_warn0"] += 1
            if float(row["ruwe"]) < 1.4 and int(row["source_id"]) > 0:
                high_quality["star_warn0_gaia_ruwe"] += 1
                for branch in ("speed_branch", "gc_branch", "gsr_branch"):
                    high_quality[branch] += row[branch] == "True"
    (output / "benchmark_summary.json").write_text(json.dumps({
        "literature_by_category": counts,
        "diagnostic_quality_counts": high_quality,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
