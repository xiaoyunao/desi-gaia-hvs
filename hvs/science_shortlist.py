"""Rank reviewed targets using independent distance estimates and direct RV evidence."""

import argparse
from pathlib import Path

import numpy as np

from .distance_review import number
from .kinematics import phase_space
from .recovery import dump_csv, read_csv


def choose(pool, distances, limit):
    columns = ("ra", "dec", "pmra", "pmdec", "VRAD")
    fields = {name: np.array([number(r, name) for r in pool]) for name in columns}
    speeds = {}
    estimates = {}
    for method in ("geo", "photogeo"):
        bounds = np.array([[number(distances.get(row["source_id_dr3"], {}), f"r_{tag}_{method}") / 1000
                           for tag in ("lo", "med", "hi")] for row in pool])
        estimates[method] = bounds
        have = np.all(np.isfinite(bounds) & (bounds > 0), axis=1)
        speeds[method] = np.full((len(pool), 3), np.nan)
        if np.any(have):
            _, v = phase_space(
                *(np.repeat(fields[k][have], 3) for k in columns[:4]),
                bounds[have].ravel(), np.repeat(fields["VRAD"][have], 3),
            )
            speeds[method][have] = np.linalg.norm(v, axis=1).reshape(-1, 3)
    robust = np.minimum(speeds["geo"].min(axis=1), speeds["photogeo"].min(axis=1))
    rows = []
    for i, row in enumerate(pool):
        gsr_score = abs(number(row, "rv_gsr_kms")) - number(row, "VRAD_ERR")
        specdis = number(row, "distance_kpc")
        with_both = np.isfinite(robust[i])
        direct = gsr_score >= 300
        converging = with_both and robust[i] >= 400
        if not (direct or converging):
            continue
        labels = ["direct_gsr_rv"] if direct else []
        if converging:
            labels.append("both_gaia_distance_brackets_fast")
        distance_ratios = [specdis / estimates[method][i, 1] for method in ("geo", "photogeo")]
        rows.append({**row, "follow_up_evidence": "|".join(labels),
                     "ranking_score_kms": max(gsr_score, robust[i]) if converging else gsr_score,
                     "gsr_minus_rv_error_kms": gsr_score, "min_bracket_speed_kms": robust[i],
                     "bj_geo_kpc": estimates["geo"][i, 1],
                     "bj_photogeo_kpc": estimates["photogeo"][i, 1],
                     "bj_geo_speed_kms": speeds["geo"][i, 1],
                     "bj_photogeo_speed_kms": speeds["photogeo"][i, 1],
                     "specdis_over_bj_geo": distance_ratios[0], "specdis_over_bj_photogeo": distance_ratios[1]})
    return sorted(rows, key=lambda r: r["ranking_score_kms"], reverse=True)[:limit]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pool", required=True, type=Path)
    parser.add_argument("--bailer-jones", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--limit", type=int, default=36)
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("limit must be positive")
    distances = {r["source_id"]: r for r in read_csv(args.bailer_jones)}
    selected = choose(read_csv(args.pool), distances, args.limit)
    dump_csv(args.output, selected)


if __name__ == "__main__":
    main()
