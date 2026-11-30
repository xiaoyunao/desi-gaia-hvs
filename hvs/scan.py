"""Run the ID-blind public DR1 scan and optionally retain benchmark coverage."""

import argparse
import csv
import json
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from .catalog import GAIA_COLUMNS, RV_COLUMNS, SpecDis, mws_batches
from .kinematics import galactic_standard_of_rest, phase_space

DERIVED = (
    "distance_kpc", "distance_error_kpc", "distance_status", "speed_gc_kms",
    "radial_gc_kms", "rv_gsr_kms", "speed_branch", "gc_branch", "gsr_branch",
    "selected", "selection_status",
)
FIELDS = ("mws_row", *RV_COLUMNS, *GAIA_COLUMNS, *DERIVED)


def evaluate(rv, gaia, distances, speed_cut, radial_cut):
    target = rv["TARGETID"]
    source = gaia["source_id"]
    distance, error, distance_status = distances.lookup(target, source)
    have_rv = np.isfinite(rv["VRAD"]) & np.isfinite(rv["VRAD_ERR"]) & (rv["VRAD_ERR"] > 0)
    have_astrometry = source > 0
    for field in ("ra", "dec", "pmra", "pmdec"):
        have_astrometry &= np.isfinite(gaia[field])
    sixd = have_astrometry & have_rv & np.isfinite(distance)
    speed = np.full(len(target), np.nan)
    radial = np.full(len(target), np.nan)
    if np.any(sixd):
        position, velocity = phase_space(
            gaia["ra"][sixd], gaia["dec"][sixd], gaia["pmra"][sixd],
            gaia["pmdec"][sixd], distance[sixd], rv["VRAD"][sixd],
        )
        speed[sixd] = np.linalg.norm(velocity, axis=1)
        radius = np.linalg.norm(position, axis=1)
        radial[sixd] = np.divide(
            np.einsum("ij,ij->i", position, velocity), radius,
            out=np.full(len(radius), np.nan), where=radius > 0,
        )
    gsr = np.full(len(target), np.nan)
    have_direction = have_rv & np.isfinite(rv["TARGET_RA"]) & np.isfinite(rv["TARGET_DEC"])
    if np.any(have_direction):
        gsr[have_direction] = galactic_standard_of_rest(
            rv["TARGET_RA"][have_direction], rv["TARGET_DEC"][have_direction],
            rv["VRAD"][have_direction],
        )
    primary = rv["PRIMARY"]
    speed_branch = primary & (speed >= speed_cut)
    gc_branch = primary & (np.abs(radial) >= radial_cut)
    gsr_branch = primary & (np.abs(gsr) >= radial_cut)
    selected = speed_branch | gc_branch | gsr_branch
    status = np.select(
        [selected, ~primary, ~have_rv, ~have_astrometry, ~sixd],
        ["selected", "non_primary", "missing_rv", "missing_astrometry", "missing_distance"],
        default="below_threshold",
    )
    return dict(zip(DERIVED, (
        distance, error, distance_status, speed, radial, gsr,
        speed_branch, gc_branch, gsr_branch, selected, status,
    ), strict=True))


def write_rows(writer, columns, mask):
    writer.writerows(zip(*(columns[name][mask] for name in FIELDS), strict=True))


def load_associations(path):
    with path.open(newline="") as stream:
        entries = list(csv.DictReader(stream))
    associations = {int(r["mws_row"]): r for r in entries}
    if not entries or len(associations) != len(entries):
        raise ValueError("Expected unique MWS row keys in the association table")
    if any(r["gaia_release"] != "Gaia DR3" or r["production"] != "iron" for r in entries):
        raise ValueError("This DR1 SpecDis adapter requires iron and Gaia DR3 associations")
    return associations


def resolved_astrometry(rows, rv, gaia, associations):
    out = {name: np.empty_like(gaia[name]) for name in GAIA_COLUMNS}
    for i, index in enumerate(rows):
        match = associations[index]
        if int(match["TARGETID"]) != rv["TARGETID"][i]:
            raise ValueError(f"Association TARGETID disagrees with MWS row {index}")
        if match["association_status"] != "unique":
            out["source_id"][i] = 0
            for name in GAIA_COLUMNS[1:]:
                out[name][i] = np.nan
        else:
            out["source_id"][i] = int(match["source_id"])
            for name in GAIA_COLUMNS[1:]:
                out[name][i] = float(match[name])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mws", required=True, type=Path)
    parser.add_argument("--specdis", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--benchmark", type=Path, help="CSV containing source_id")
    parser.add_argument("--associations", type=Path,
                        help="re-evaluate only DR1 rows in this independent Gaia DR3 association table")
    parser.add_argument("--chunk-size", type=int, default=250_000)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--speed-cut", type=float, default=400)
    parser.add_argument("--radial-cut", type=float, default=300)
    args = parser.parse_args()
    if args.chunk_size <= 0 or (args.limit is not None and args.limit <= 0):
        parser.error("chunk size and row limit must be positive")
    if args.limit is not None and args.associations:
        parser.error("association input already defines the MWS row selection")
    args.out.mkdir(parents=True, exist_ok=False)
    benchmark_ids = np.array([], dtype=np.int64)
    if args.benchmark:
        with args.benchmark.open(newline="") as stream:
            benchmark_ids = np.array(
                [int(row["source_id"]) for row in csv.DictReader(stream)], dtype=np.int64
            )
    distances = SpecDis(args.specdis)
    associations = load_associations(args.associations) if args.associations else None
    selection = np.array(sorted(associations), dtype=np.int64) if associations else None
    counts = Counter()
    with ExitStack() as stack:
        candidates = csv.writer(stack.enter_context((args.out / "candidates.csv").open("w", newline="")))
        coverage = csv.writer(stack.enter_context((args.out / "benchmark_rows.csv").open("w", newline="")))
        candidates.writerow(FIELDS)
        coverage.writerow(FIELDS)
        for rows, rv, gaia in mws_batches(args.mws, args.chunk_size, args.limit, row_selection=selection):
            if associations is not None:
                gaia = resolved_astrometry(rows, rv, gaia, associations)
            derived = evaluate(rv, gaia, distances, args.speed_cut, args.radial_cut)
            columns = {"mws_row": rows, **rv, **gaia, **derived}
            write_rows(candidates, columns, derived["selected"])
            write_rows(coverage, columns, np.isin(gaia["source_id"], benchmark_ids))
            counts["mws_rows"] += len(rows)
            for status, count in zip(*np.unique(derived["selection_status"], return_counts=True)):
                counts[str(status)] += int(count)
            for branch in ("speed_branch", "gc_branch", "gsr_branch"):
                counts[branch] += int(np.count_nonzero(derived[branch]))
            print(f"Scanned {counts['mws_rows']:,} MWS rows", flush=True)
    summary = {
        "counts": dict(counts),
        "mws": args.mws.name,
        "specdis": args.specdis.name,
        "speed_cut_kms": args.speed_cut,
        "radial_cut_kms": args.radial_cut,
        "row_limit": args.limit,
        "association_input": args.associations.name if args.associations else None,
    }
    (args.out / "scan.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
