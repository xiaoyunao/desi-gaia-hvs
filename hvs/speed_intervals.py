"""Propagate the catalog and literature errors for the velocity figure."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from scipy.stats import truncnorm

from .kinematics import phase_space
from .recovery import dump_csv, read_csv

FIELDS = ("group", "label", "source_id", "targetid", "reference",
          "x_low", "x_med", "x_high", "y_low", "y_med", "y_high")


def literature_distances(rng, size, distance, minus, plus):
    if not 0 < minus < distance or not plus > 0:
        raise ValueError("Literature distance interval must be positive and ordered")
    # A piecewise Gaussian in log distance exactly anchors both reported bounds.
    z = rng.standard_normal(size) / ndtri(0.84)
    scale = np.where(z < 0, np.log(distance / (distance - minus)),
                     np.log((distance + plus) / distance))
    return distance * np.exp(z * scale)


def velocity_draws(rng, size, row, paper=None):
    ra, dec, pmra, pmdec = (float(row[k]) for k in ("ra", "dec", "pmra", "pmdec"))
    pm_errors = np.array([float(row["pmra_error"]), float(row["pmdec_error"])])
    rho = float(row["pmra_pmdec_corr"])
    rv, rv_error = (float(row[k]) for k in ("VRAD", "VRAD_ERR"))
    distance, distance_error = (float(row[k]) for k in ("distance_kpc", "distance_error_kpc"))
    if not (np.all(np.isfinite([ra, dec, pmra, pmdec, *pm_errors, rho, rv,
                               rv_error, distance, distance_error]))
            and np.all(pm_errors > 0) and abs(rho) <= 1
            and min(rv_error, distance, distance_error) > 0):
        raise ValueError(f"Invalid kinematic inputs for {row['source_id']}")
    cov = np.outer(pm_errors, pm_errors) * np.array([[1, rho], [rho, 1]])
    pm = rng.multivariate_normal([pmra, pmdec], cov, size=size, check_valid="raise")
    radial = rng.normal(rv, rv_error, size)
    specdis = truncnorm.rvs(
        -distance / distance_error, np.inf, loc=distance, scale=distance_error,
        size=size, random_state=rng,
    )

    def speed(d):
        _, v = phase_space(ra, dec, pm[:, 0], pm[:, 1], d, radial)
        return np.linalg.norm(v, axis=1)

    x = speed(specdis)
    if paper is None:
        return x, None
    literature = literature_distances(
        rng, size, *(float(paper[k]) for k in (
            "paper_distance_kpc", "paper_distance_minus_kpc", "paper_distance_plus_kpc"
        )),
    )
    return x, speed(literature)


def summarize(x, y):
    return [
        *np.percentile(x, [16, 50, 84]),
        *(np.percentile(y, [16, 50, 84]) if y is not None else ("", "", "")),
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--recovery", type=Path, required=True)
    parser.add_argument("--literature", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--candidate-samples", type=Path, required=True)
    parser.add_argument("--samples", type=int, default=8192)
    args = parser.parse_args()
    if args.samples < 100:
        parser.error("Use at least 100 Monte Carlo draws")
    rng = np.random.default_rng(81217)
    paper = {r["source_id"]: r for r in read_csv(args.literature)}
    benchmark = {r["mws_row"]: r for r in read_csv(args.run / "benchmark_rows.csv")}
    rows = []
    for row in read_csv(args.recovery):
        if not all(np.isfinite(float(row[k] or "nan")) for k in (
            "blind_speed_gc_kms", "speed_at_paper_distance_mws_rv_kms"
        )):
            continue
        source_id = row["source_id"]
        scan = benchmark[row["mws_row"]]
        reference = paper[source_id]
        if (scan["source_id"], scan["TARGETID"]) != (source_id, row["desi_targetid"]):
            raise ValueError(f"Benchmark row mismatch for {source_id}")
        if not np.isclose(float(reference["paper_distance_kpc"]), float(row["paper_distance_kpc"])):
            raise ValueError(f"Literature distance mismatch for {source_id}")
        rows.append(dict(zip(FIELDS, (
            "benchmark", row["label"], source_id, scan["TARGETID"], row["reference"],
            *summarize(*velocity_draws(rng, args.samples, scan, reference)),
        ), strict=True)))

    examples = read_csv(args.run / "velocity_plot_examples.csv")
    by_key = {(row["source_id"], row["targetid"]): row for row in examples}
    found = {}
    with (args.run / "candidates.csv").open(newline="") as stream:
        for scan in csv.DictReader(stream):
            key = (scan["source_id"], scan["TARGETID"])
            if key in by_key:
                if key in found:
                    raise ValueError(f"Duplicate candidate row for {key}")
                if not np.isclose(float(scan["speed_gc_kms"]), float(by_key[key]["speed_gc_kms"])):
                    raise ValueError(f"Candidate speed mismatch for {key}")
                found[key] = scan
    samples = []
    for key in by_key:
        x, y = velocity_draws(rng, args.samples, found[key])
        samples.append(x)
        rows.append(dict(zip(FIELDS, (
            "candidate", "", *key, "", *summarize(x, y),
        ), strict=True)))
    dump_csv(args.output, rows, FIELDS)
    np.savez_compressed(args.candidate_samples,
                        source_id=[key[0] for key in by_key], speed_kms=np.stack(samples))
    print(f"Wrote intervals for {len(rows) - len(examples)} benchmarks and {len(examples)} candidates")


if __name__ == "__main__":
    main()
