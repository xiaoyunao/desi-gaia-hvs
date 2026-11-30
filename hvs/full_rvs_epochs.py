"""Compare native RVS measurements by physical source and independent exposure."""

import argparse
from collections import defaultdict
import math
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from .recovery import dump_csv, read_csv

PRODUCTIONS = ("matterhorn", "loa", "iron")


def good(row):
    return (row["SUCCESS"] in {"True", "1"} and row["RVS_WARN"] == "0" and
            math.isfinite(float(row["VRAD"])) and 0 < float(row["VRAD_ERR"]) < 100)


def snr(row):
    sn = float(row["SN_R"])
    return sn if math.isfinite(sn) else -math.inf


def select(paths, out):
    spectra = defaultdict(lambda: defaultdict(set))
    fits = defaultdict(lambda: defaultdict(list))
    coadds = []
    measurements = []
    for name, path in zip(PRODUCTIONS, paths, strict=True):
        for row in read_csv(path / "spectrum_exposures.csv"):
            if row.get("EXPID") and int(row["EXPID"]) > 0:
                spectra[row["source_id_dr3"]][name].add(int(row["EXPID"]))
        for row in read_csv(path / "pixel_rvs.csv"):
            if row["kind"] == "coadd":
                coadds.append(row)
            elif row.get("EXPID") and int(row["EXPID"]) > 0:
                fits[(row["source_id_dr3"], int(row["EXPID"]))][name].append(row)
                measurements.append(row)
    independent = defaultdict(list)
    comparisons = defaultdict(list)
    for (sid, expid), set_by_p in sorted(fits.items()):
        # Exact EXPID is an observing epoch; within a version duplicate rows retain the best quality/SNR.
        values = {p: max(rows, key=lambda row: (good(row), snr(row))) for p, rows in set_by_p.items()}
        ordered = sorted(values.values(), key=lambda row: (not good(row), PRODUCTIONS.index(row["production"])))
        use = ordered[0]
        independent[sid].append(dict(use, n_versions=len(values), strict_rv=good(use)))
        for p in PRODUCTIONS[1:]:
            if "matterhorn" not in values or p not in values or not good(values[p]) or not good(values["matterhorn"]):
                continue
            a, b = values["matterhorn"], values[p]
            if a["TARGETID"] != b["TARGETID"] or a.get("TILEID") != b.get("TILEID"):
                continue
            diff = float(a["VRAD"]) - float(b["VRAD"])
            comparisons[(p, a["survey"], a["program"])].append((sid, diff, a["TEFF"]))
    all_ids = sorted(set(spectra) | set(independent))
    epochs, coverage = [], []
    for sid in all_ids:
        native = spectra[sid]
        epochs.extend(independent[sid])
        group = [r for r in independent[sid] if r["strict_rv"]]
        rv = np.array([float(r["VRAD"]) for r in group])
        err = np.hypot([float(r["VRAD_ERR"]) for r in group], 1)
        nights = {r["NIGHT"] for r in group if r["NIGHT"]}
        mean, p = np.nan, np.nan
        if len(rv):
            mean = np.average(rv, weights=1 / err**2)
        if len(rv) >= 2:
            p = chi2.sf(np.sum(((rv - mean) / err)**2), len(rv) - 1)
        status = ("no_strict_epoch" if not len(rv) else "one_epoch" if len(rv) == 1 else
                  "excess_scatter" if p < 0.01 else "consistent_sampled_epochs" if len(nights) > 1
                  else "consistent_same_night")
        if status == "excess_scatter":
            mean = np.nan
        names = {tag: len(native[tag]) for tag in PRODUCTIONS}
        native_union = set().union(*native.values())
        coverage.append(dict(
            source_id_dr3=sid, **names, unique_observed_expid=len(native_union),
            unique_RVS_expid=len(independent[sid]), independent_strict_expid=len(rv),
            independent_nights=len(nights), rv_epoch_status=status, rv_chi2_p_1kms_floor=p,
            sampled_weighted_mean_kms=mean,
            rvs_min_kms=min(rv) if len(rv) else np.nan, rvs_max_kms=max(rv) if len(rv) else np.nan,
            matterhorn_expids_not_in_iron=len(native["matterhorn"] - native["iron"]),
            loa_expids_not_in_iron=len(native["loa"] - native["iron"]),
            matterhorn_reprocessed_iron_expids=len(native["matterhorn"] & native["iron"]),
            spectra_count_scope="exact_TARGETID_in_searched_native_pixels",
        ))
    calibration = []
    for tags, differences in comparisons.items():
        for type_, subset in (("all", differences), ("cool_Teff_lt8500", [r for r in differences
                               if 0 < float(r[2]) < 8500])):
            if not subset:
                continue
            values = np.array([r[1] for r in subset])
            med = np.median(values)
            calibration.append(dict(
                comparison=f"Matterhorn_minus_{tags[0]}", survey=tags[1], program=tags[2],
                temperature_subset=type_, n_exact_target_expid=len(subset),
                n_sources=len({r[0] for r in subset}), median_difference_kms=med,
                robust_scatter_kms=1.4826 * np.median(np.abs(values - med)),
                inference="candidate_subset_diagnostic",
            ))
    dump_csv(out / "priority_rv_summary.csv", coverage)
    dump_csv(out / "priority_rv_independent_epochs.csv", epochs)
    dump_csv(out / "priority_rv_all_reductions.csv", coadds + measurements)
    dump_csv(out / "rv_cross_version_calibration.csv", calibration)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--pixels", type=Path, nargs=3)
    a = p.parse_args()
    select(a.pixels or [a.run / f"{p}-pixels" for p in PRODUCTIONS], a.run)


if __name__ == "__main__":
    main()
