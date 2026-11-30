"""Choose illustrative speed-branch candidates for the literature comparison."""

import argparse
import csv
import math
from pathlib import Path

from .recovery import dump_csv, read_csv

FIELDS = ("source_id", "targetid", "speed_gc_kms", "distance_fractional_error")
BIN_EDGES = (400, 500, 600, 700, 800, 900, 1000)


def examples(candidates, benchmark):
    known_ids = {row["source_id"] for row in benchmark}
    bins = [[] for _ in range(len(BIN_EDGES) - 1)]
    for row in candidates:
        if (row["source_id"] in known_ids or int(row["source_id"]) <= 0
                or row["speed_branch"] != "True" or row["RR_SPECTYPE"] != "STAR"
                or row["RVS_WARN"] != "0" or not float(row["ruwe"]) < 1.4):
            continue
        speed = float(row["speed_gc_kms"])
        distance = float(row["distance_kpc"])
        error = float(row["distance_error_kpc"])
        if not (math.isfinite(distance) and distance > 0 and 0 < error <= 0.2 * distance):
            continue
        for group, low, high in zip(bins, BIN_EDGES, BIN_EDGES[1:]):
            if low <= speed < high:
                group.append({
                    "source_id": row["source_id"], "targetid": row["TARGETID"],
                    "speed_gc_kms": speed, "distance_fractional_error": error / distance,
                })
                break

    selected = []
    selected_ids = set()
    for group in bins:
        count = 0
        for row in sorted(group, key=lambda item: (
            item["distance_fractional_error"], int(item["source_id"]), int(item["targetid"])
        )):
            if row["source_id"] not in selected_ids:
                selected.append(row)
                selected_ids.add(row["source_id"])
                count += 1
            if count == 2:
                break
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--benchmark", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with args.candidates.open(newline="") as stream:
        selected = examples(csv.DictReader(stream), read_csv(args.benchmark))
    dump_csv(args.output, selected, FIELDS)


if __name__ == "__main__":
    main()
