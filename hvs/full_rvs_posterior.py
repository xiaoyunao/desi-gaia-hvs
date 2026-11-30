"""Compare DR3 and fixed-center DR4 uncertainty scenarios after RVS selection."""

import argparse
import hashlib
from pathlib import Path

import astropy.units as u
import fitsio
import numpy as np
from scipy.integrate import cumulative_trapezoid

from .association import PAIR_FIELDS, associate
from .catalog import read_columns
from .distance_review import log_quantile_distance, number, proper_motion_model, summarize
from .full_rvs import FLAGS, directions, galactocentric_basis
from .gaia import GaiaDR3, NSIDE
from .kinematics import phase_space
from .orbits import analyze, milky_way_models, percentiles
from .full_rvs_summary import FOCUS
from .recovery import dump_csv, read_csv

SCALE_PI = np.sqrt(34 / 66)
SCALE_PM = SCALE_PI**3
PI_FLOOR_MAS = 0.020
PM_FLOOR_MASYR = 0.025
RV_FLOOR_KMS = 1.0
RV_GRID_LIMIT_KMS = 1500
RV_GRID_REVIEW_MARGIN_KMS = 50
NN_GRID_UPPER_MODULUS = 30.0
MIRROR_COLUMNS = ("source_id", "nu_eff_used_in_astrometry", "pseudocolour",
                  "ecl_lat", "astrometric_params_solved", "non_single_star")
DGRID = np.geomspace(0.001, 180, 8192)
BASIS = galactocentric_basis()


def make_covariance(row):
    _, pm_cov = proper_motion_model(row)
    sigma = number(row, "parallax_error")
    corr = np.array([number(row, key) for key in ("parallax_pmra_corr", "parallax_pmdec_corr")])
    cross = sigma * np.sqrt(np.diag(pm_cov)) * corr
    covariance = np.empty((3, 3))
    covariance[0, 0], covariance[0, 1:], covariance[1:, 0], covariance[1:, 1:] = (
        sigma**2, cross, cross, pm_cov,
    )
    return covariance


def scaled_covariance(rnd, dr4, floors):
    scale = np.array([SCALE_PI, SCALE_PM, SCALE_PM]) if dr4 else np.ones(3)
    systematic = np.array([PI_FLOOR_MAS, PM_FLOOR_MASYR, PM_FLOOR_MASYR]) if floors else np.zeros(3)
    return rnd * np.outer(scale, scale) + np.diag(systematic**2)


def draw_joint(parallax, pm_center, cov, distance_prior, rng, n):
    residual = 1 / DGRID - parallax
    log_density = -0.5 * residual**2 / cov[0, 0] + distance_prior
    cdf = cumulative_trapezoid(np.exp(log_density - np.max(log_density)), DGRID, initial=0)
    d = np.interp(rng.uniform(size=n), cdf / cdf[-1], DGRID)
    cross = cov[1:, 0] / cov[0, 0]
    cond_cov = cov[1:, 1:] - np.outer(cross, cov[0, 1:])
    pm = (rng.multivariate_normal(pm_center, cond_cov, size=n, check_valid="raise")
          + np.outer(1 / d - parallax, cross))
    return d, pm


def photometry(mirror, rows):
    particles = {}
    shift = 35 + 2 * (12 - int(np.log2(NSIDE)))
    groups = {}
    for row in rows:
        sid = int(row["source_id_dr3"])
        if sid > 0:
            groups.setdefault(sid >> shift, set()).add(sid)
    for tile, wanted in groups.items():
        with fitsio.FITS(mirror.tile(tile)) as fits:
            hdu = fits["GAIAHPX"]
            id_name = next(name for name in hdu.get_colnames() if name.casefold() == "source_id")
            all_ids = hdu[id_name].read()
            select = np.flatnonzero(np.isin(all_ids, sorted(wanted), kind="sort"))
            present = {name.casefold() for name in hdu.get_colnames()}
            cols = read_columns(hdu, [c for c in MIRROR_COLUMNS if c in present], select)
            for i, sid in enumerate(cols["source_id"]):
                particles[int(sid)] = {key: val[i].item() for key, val in cols.items()}
    return particles


def at_nn_grid_edge(row):
    return int(row["distance_model"]) == 2 and number(row, "dist_mod") >= NN_GRID_UPPER_MODULUS



def typical_distance(row):
    d = number(row, "distance")
    if not np.isfinite(d) or d <= 0:
        return None
    lo, hi = (number(row, k) for k in ("distance_lo", "distance_hi"))
    source = int(row["distance_model"])
    if not np.isfinite(lo + hi):
        mod_error = number(row, "dist_mod_err")
        if source == 2 and 0 < mod_error < 10:
            lo, hi = d / 10**(mod_error / 5), d * 10**(mod_error / 5)
    if 0 < lo < d < hi:
        return lo, d, hi
    return None


def distance_draws(row, bj, rng, n):
    bounds = typical_distance(row)
    model = int(row["distance_model"])
    if bounds and model != 3 and not at_nn_grid_edge(row):
        yield "survey_fixed", log_quantile_distance(bounds, rng, n)
    elif bounds and model == 3:
        yield "raw_parallax_bracket_held_fixed_diagnostic", log_quantile_distance(bounds, rng, n)
    for name in ("geo", "photogeo"):
        bounds = tuple(number(bj, f"r_{q}_{name}") / 1000 for q in ("lo", "med", "hi"))
        if 0 < bounds[0] < bounds[1] < bounds[2]:
            yield f"Bailer_Jones_{name}_fixed", log_quantile_distance(bounds, rng, n)
    d = number(row, "distance")
    if d > 0 and not bounds and not at_nn_grid_edge(row):
        yield "fixed_distance_point_diagnostic", np.full(n, d)


def zero_point(row, photo, zpt):
    if zpt is None or not photo:
        return np.nan
    solution = photo.get("astrometric_params_solved", 0)
    if solution not in (31, 95):
        return np.nan
    return float(zpt.get_zpt(number(row, "phot_g_mean_mag"),
                             number(photo, "nu_eff_used_in_astrometry"),
                             number(photo, "pseudocolour"), number(photo, "ecl_lat"),
                             solution, _warnings=False))


def velocity_budget(row, pm, rv, cov, distance, rv_sigma):
    """Local sensitivity terms, retaining joint posterior correlation separately."""
    _, solar, rotation = BASIS
    distance = np.asarray(distance)
    q16, median, q84 = np.percentile(distance, (16, 50, 84))
    line, east, north = (x[0] @ rotation for x in directions(
        np.array([number(row, "ra")]), np.array([number(row, "dec")]),
    ))
    gradient = 4.740470463533349 * (pm[0] * east + pm[1] * north)
    velocity = solar + median * gradient + line * rv
    speed = np.linalg.norm(velocity)
    if not speed > 0:
        return {}
    unit = velocity / speed
    pm_jac = 4.740470463533349 * median * np.array([unit @ east, unit @ north])
    terms = {"distance": abs(unit @ gradient) * (q84 - q16) / 2,
             "pm": np.sqrt(pm_jac @ cov[1:, 1:] @ pm_jac),
             "rv": abs(unit @ line) * rv_sigma}
    return dict(**{f"{key}_local_speed_sigma_kms": sigma for key, sigma in terms.items()},
                dominant_local_speed_term=max(terms, key=terms.get))


def do_one(row, photo, bj, zpt, models, n, rv_audit, orbit_rows=None):
    sid = int(row["source_id_dr3"])
    status = dict(source_id_dr3=sid, TARGETID=row["TARGETID"], production=row["production"],
                  product_row=row["product_row"], cohort=row["shortlist_reason"])
    if int(row["association"]) != 4 or row.get("independent_assoc") in {
        "different_source", "ambiguous", "no_match", "missing_motion",
    }:
        return [], dict(status, inference_status="Gaia_identity_unresolved")
    if row["RR_SPECTYPE"] != "STAR":
        return [], dict(status, inference_status="Redrock_nonstellar_requires_spectrum_review")
    v, ve = number(row, "VRAD"), number(row, "VRAD_ERR")
    if not (int(row["flags"]) & FLAGS["strict_rv"]) or not np.isfinite(v + ve) or ve <= 0:
        return [], dict(status, inference_status="no_strict_DESI_RV")
    if abs(v) >= RV_GRID_LIMIT_KMS - RV_GRID_REVIEW_MARGIN_KMS:
        return [], dict(status, inference_status="RV_fit_grid_edge_requires_line_check")
    if rv_audit.get(sid, {}).get("rv_epoch_status") == "excess_scatter":
        return [], dict(status, inference_status="systemic_RV_unresolved")
    cov = make_covariance(row)
    if not np.all(np.isfinite(cov)) or np.min(np.linalg.eigvalsh(cov)) <= 0:
        return [], dict(status, inference_status="invalid_Gaia_covariance")
    seed = int.from_bytes(hashlib.blake2b(str(sid).encode(), digest_size=8).digest(), "little")
    rng = np.random.default_rng(seed)
    pm_center = np.array([number(row, k) for k in ("pmra", "pmdec")])
    rv = v + np.hypot(ve, RV_FLOOR_KMS) * rng.normal(size=n)
    p = number(row, "parallax")
    zp = zero_point(row, photo, zpt)
    hot = number(row, "TEFF") > 8500 or number(row, "bp_rp") < 0.10
    special = hot or bool(photo.get("non_single_star", 0)) or number(row, "ruwe") >= 1.4
    cohort = status.pop("cohort")
    record = dict(production=row["production"], product_row=row["product_row"], cohort=cohort,
                  gaia_ref_epoch=row["ref_epoch"], gaia_g=row["phot_g_mean_mag"], branch_mask=row["branch"],
                  stratum_code=row.get("stratum_code", ""), stratum_n_objects=row.get("stratum_n_objects", ""),
                  zero_point_mas=zp, conditional_on_special_star_distance=special,
                  survey_distance_at_grid_edge=at_nn_grid_edge(row),
                  rv_epoch_status=rv_audit.get(sid, {}).get("rv_epoch_status", "unmeasured"))
    fixed_distances = list(distance_draws(row, bj, np.random.default_rng(seed + 1), n))
    short_parent = cohort == "representative_parent"
    joint_models = [("Gaia_EDSD_1.35kpc", 2 * np.log(DGRID) - DGRID / 1.35)]
    if not short_parent:
        joint_models.append(("Gaia_EDSD_5kpc", 2 * np.log(DGRID) - DGRID / 5))
    if int(row["distance_model"]) == 2 and not special and not at_nn_grid_edge(row):
        d_mod, e_mod = (number(row, k) for k in ("dist_mod", "dist_mod_err"))
        if np.isfinite(d_mod) and 0 < e_mod < 10:
            sigma_mod = np.hypot(e_mod, 0.15)
            log_prior = -0.5 * ((5 * np.log10(DGRID) + 10 - d_mod) / sigma_mod)**2 - np.log(DGRID)
            joint_models.append(("Gaia_plus_nonparallax_NN_modulus", log_prior))
    result = []
    for dr4 in (False, True):
        cov_eff = scaled_covariance(cov, dr4, floors=True)
        scenario = "DR4_ideal_fixed_centre" if dr4 else "DR3_measured_errors"
        pm = np.random.default_rng(seed + 2).multivariate_normal(pm_center, cov_eff[1:, 1:], size=n)
        d_pm = list((model, d, pm) for model, d in fixed_distances)
        if np.isfinite(zp + p):
            for model, prior in joint_models:
                d, joint_pm = draw_joint(p - zp, pm_center, cov_eff, prior,
                                         np.random.default_rng(seed + 3), n)
                d_pm.append((model, d, joint_pm))
        for name, d, pm in d_pm:
            stats = summarize(row, name, d, pm, rv, models, n)
            budget = velocity_budget(row, pm_center, v, cov_eff, d, np.hypot(ve, RV_FLOOR_KMS))
            result.append(dict(**stats, **record, **budget, scenario=scenario,
                               parallax_sigma_mas=np.sqrt(cov_eff[0, 0]),
                               pmra_sigma_masyr=np.sqrt(cov_eff[1, 1]),
                               pmdec_sigma_masyr=np.sqrt(cov_eff[2, 2]),
                               rv_sigma_kms=np.hypot(ve, RV_FLOOR_KMS)))
            if (orbit_rows is not None and not special and
                    rv_audit.get(sid, {}).get("rv_epoch_status") in {"one_epoch", "consistent_sampled_epochs",
                                                                    "consistent_same_night"} and
                    name in {"survey_fixed", "Bailer_Jones_photogeo_fixed", "Gaia_plus_nonparallax_NN_modulus"}):
                k = min(n, 192)
                x, velocity_draws = phase_space(np.full(k, number(row, "ra")), np.full(k, number(row, "dec")),
                                                pm[:k, 0], pm[:k, 1], d[:k], rv[:k])
                cross, _, _, _, failed = analyze(models["v2"], x, velocity_draws, 300, 1200)
                result_orbit = dict(source_id_dr3=sid, TARGETID=row["TARGETID"], production=row["production"],
                                    product_row=row["product_row"], scenario=scenario, distance_model=name,
                                    potential="Gala_v2", n_draws=k, n_failed=np.count_nonzero(failed),
                                    n_plane_crossing=np.count_nonzero(np.isfinite(cross[:, 0])),
                                    fraction_first_cross_within_1kpc=np.count_nonzero(cross[:, 0] < 1) / k)
                for field, values in (("first_crossing_radius_kpc", cross[:, 0]),
                                      ("first_crossing_lookback_myr", cross[:, 1])):
                    result_orbit.update({f"{field}_p{q}": value
                                         for q, value in zip((16, 50, 84), percentiles(values))})
                orbit_rows.append(result_orbit)
    return result, dict(status, cohort=cohort, inference_status=(
        "conditional_kinematics_and_joint" if np.isfinite(zp + p) else "fixed_distance_only_no_calibrated_zero_point"
    ))


def compare(records):
    groups = {}
    for row in records:
        key = tuple(row[k] for k in ("source_id_dr3", "production", "product_row", "cohort", "distance_model"))
        groups.setdefault(key, {})[row["scenario"]] = row
    output = []
    for group in groups.values():
        dr3, dr4 = [group[k] for k in ("DR3_measured_errors", "DR4_ideal_fixed_centre")]
        columns = ("source_id_dr3", "TARGETID", "production", "product_row", "cohort", "distance_model",
                   "gaia_g", "gaia_ref_epoch", "branch_mask", "stratum_code", "stratum_n_objects",
                   "conditional_on_special_star_distance", "rv_epoch_status")
        row = {k: dr3[k] for k in columns}
        for prefix, rec in (("dr3", dr3), ("dr4", dr4)):
            for key in ("distance_local_speed_sigma_kms", "pm_local_speed_sigma_kms",
                        "rv_local_speed_sigma_kms", "dominant_local_speed_term"):
                row[f"{prefix}_{key}"] = rec.get(key, "")
        for key in ("distance_kpc", "r_gc_kpc", "speed_gc_kms", "vr_gc_kms"):
            width3 = (dr3[f"{key}_p84"] - dr3[f"{key}_p16"]) / 2
            width4 = (dr4[f"{key}_p84"] - dr4[f"{key}_p16"]) / 2
            row.update({f"{key}_dr3_median": dr3[f"{key}_p50"], f"{key}_dr3_halfwidth": width3,
                        f"{key}_dr4_halfwidth": width4,
                        f"{key}_halfwidth_reduction": 1 - width4 / width3 if width3 > 0 else np.nan})
        output.append(row)
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--gaia", type=Path, required=True)
    p.add_argument("--bailer-jones", type=Path, nargs="*", default=[])
    p.add_argument("--draws", type=int, default=2048)
    p.add_argument("--orbits", action="store_true")
    p.add_argument("--reuse-associations", action="store_true")
    a = p.parse_args()
    prioritized = read_csv(a.run / "priority_candidates.csv")
    parent = read_csv(a.run / "dr4_parent_strata.csv")
    mirror = GaiaDR3(a.gaia)
    photos = {}
    photo_path = a.run / "public_gaia_calibration_columns.csv"
    if photo_path.exists():
        for record in read_csv(photo_path):
            sid = int(record.pop("source_id"))
            values = {key: int(value) if key in ("astrometric_params_solved", "non_single_star") else value
                      for key, value in record.items() if value}
            photos[sid] = values
    measured = {int(r["source_id_dr3"]) for r in prioritized + parent if int(r["source_id_dr3"]) > 0}
    missing = measured - photos.keys()
    if missing:
        photos.update(photometry(mirror, [r for r in prioritized + parent
                                         if int(r["source_id_dr3"]) in missing]))
    try:
        from zero_point import zpt
        zpt.load_tables()
    except ImportError:
        zpt = None
    association_path = a.run / "priority_gaia_associations.csv"
    if a.reuse_associations and association_path.exists():
        association = read_csv(association_path)
        keys = ("production", "TARGETID", "mws_row")
        by_row = {tuple(str(r[k]) for k in keys): r for r in association}
        for row in prioritized:
            key = tuple(str(row[k]) for k in ("production", "TARGETID", "product_row"))
            previous = by_row.get(key)
            if previous is None or previous["prior_source_id_dr3"] != str(row["source_id_dr3"]):
                raise ValueError(f"Cached Gaia association does not match input {key}")
            row["independent_assoc"] = previous["agreement_with_embedded_id"]
    else:
        association, pairs = [], []
        for row in prioritized:
            target = dict(row, survey=row["SURVEY"], program=row["PROGRAM"], mws_row=row["product_row"],
                          target_ref_epoch=row["fiber_REF_EPOCH"], target_ra=row["TARGET_RA"],
                          target_dec=row["TARGET_DEC"])
            match, alternatives = associate(mirror, target, 1)
            match_id = match.get("source_id")
            # The association table retains every matched alternative, including conflicts.
            if match["association_status"] == "unique":
                match_id = match_id or alternatives[0]["source_id"]
                if int(match_id) != int(row["source_id_dr3"]):
                    row["independent_assoc"] = "different_source"
                else:
                    row["independent_assoc"] = "confirmed"
            else:
                row["independent_assoc"] = match["association_status"]
            match["agreement_with_embedded_id"] = row["independent_assoc"]
            association.append(match)
            pairs.extend(dict(production=row["production"], product_row=row["product_row"],
                              TARGETID=row["TARGETID"], rank=k, **candidate)
                         for k, candidate in enumerate(alternatives, 1))
        dump_csv(a.run / "priority_gaia_associations.csv", association)
        dump_csv(a.run / "priority_gaia_alternatives.csv", pairs,
                 ("production", "product_row", "TARGETID", "rank", *PAIR_FIELDS))
    bj_paths = [*a.bailer_jones]
    use = a.run / "priority_bailer_jones.csv"
    if use.exists() and use not in bj_paths:
        bj_paths.append(use)
    bj = {int(r["source_id"]): r for path in bj_paths for r in read_csv(path)}
    rv_path = a.run / "priority_rv_summary.csv"
    rv_by_source = {int(r["source_id_dr3"]): r for r in read_csv(rv_path)} if rv_path.exists() else {}
    print(f"Independent Gaia associations {len(association)}; astrometric calibration rows {len(photos)}", flush=True)
    potentials = milky_way_models()
    output, statuses = [], []
    for i, row in enumerate(prioritized + parent, 1):
        sid = int(row["source_id_dr3"])
        measurements, status = do_one(row, photos.get(sid, {}), bj.get(sid, {}), zpt,
                                      potentials, a.draws, rv_by_source)
        output.extend(measurements)
        statuses.append(status)
        if i % 200 == 0:
            print(f"Posterior inputs processed {i}", flush=True)
    dump_csv(a.run / "posterior_status.csv", statuses)
    dump_csv(a.run / "posterior_kinematics.csv", output)
    dump_csv(a.run / "dr4_sensitivity.csv", compare(output))
    print(f"Posterior rows {len(output)} for {len(statuses)} input records", flush=True)
    if a.orbits:
        orbit_rows = []
        unique = {}
        for row in sorted(prioritized, key=lambda r: ("matterhorn", "loa", "iron").index(r["production"])):
            sid = int(row["source_id_dr3"])
            if sid in FOCUS:
                unique.setdefault(sid, row)
        for sid, row in unique.items():
            do_one(row, photos.get(sid, {}), bj.get(sid, {}), zpt, potentials,
                   a.draws, rv_by_source, orbit_rows=orbit_rows)
        dump_csv(a.run / "priority_orbit_sensitivity.csv", orbit_rows)


if __name__ == "__main__":
    main()
