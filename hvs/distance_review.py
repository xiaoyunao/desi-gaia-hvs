"""Compare distance assumptions and Galactocentric kinematics for review targets."""

import argparse
from pathlib import Path

import astropy.units as u
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.stats import truncnorm

from .kinematics import phase_space
from .orbits import milky_way_models
from .recovery import dump_csv, read_csv

QUANTILES = (16, 50, 84)


def number(row, field):
    return float(row.get(field) or "nan")


def normal_distance(median, sigma, rng, n):
    return truncnorm.rvs(-median / sigma, np.inf, loc=median, scale=sigma,
                         size=n, random_state=rng)


def log_quantile_distance(bounds, rng, n):
    low, median, high = np.log(bounds)
    z = rng.normal(size=n)
    # The same percentile anchors as a one-sigma interval, with positive tails.
    sigma = np.where(z < 0, median - low, high - median) / 0.994457883
    return np.exp(median + sigma * z)


def proper_motion_model(row):
    mean = np.array([number(row, k) for k in ("pmra", "pmdec")])
    error = np.array([number(row, k) for k in ("pmra_error", "pmdec_error")])
    corr = number(row, "pmra_pmdec_corr")
    covariance = np.outer(error, error) * [[1, corr], [corr, 1]]
    return mean, covariance


def gaia_posterior(row, zero_point, scale, rng, n):
    mean, covariance = proper_motion_model(row)
    parallax = number(row, "parallax") - zero_point
    pi_error = number(row, "parallax_error")
    pm_error = np.sqrt(np.diag(covariance))
    pi_cov = np.array([number(row, key) for key in ("parallax_pmra_corr", "parallax_pmdec_corr")])
    pi_cov *= pm_error * pi_error
    conditional_cov = covariance - np.outer(pi_cov, pi_cov) / pi_error**2
    grid = np.geomspace(0.001, 180, 32768)
    residual = 1 / grid - parallax
    log_pdf = -0.5 * (residual / pi_error)**2 + 2 * np.log(grid) - grid / scale
    cdf = cumulative_trapezoid(np.exp(log_pdf - np.max(log_pdf)), grid, initial=0)
    d = np.interp(rng.uniform(size=n), cdf / cdf[-1], grid)
    shift = np.outer(1 / d - parallax, pi_cov / pi_error**2)
    pm = rng.multivariate_normal(mean, conditional_cov, size=n, check_valid="raise") + shift
    return d, pm


def models(row, bj, photo, extra, zp, rng, n):
    mean, cov = proper_motion_model(row)
    pm = rng.multivariate_normal(mean, cov, size=n, check_valid="raise")
    d, e = number(row, "distance_kpc"), number(row, "distance_error_kpc")
    if np.isfinite(d + e) and d > 0 and e > 0:
        yield "DR1_SpecDis", normal_distance(d, e, rng, n), pm
    for b in ("geo", "photogeo"):
        bounds = [number(bj, f"r_{p}_{b}") / 1000 for p in ("lo", "med", "hi")]
        if np.all(np.isfinite(bounds)) and 0 < bounds[0] < bounds[1] < bounds[2]:
            yield f"Bailer_Jones_{b}", log_quantile_distance(bounds, rng, n), pm
    for record in extra:
        bounds = [number(record, k) for k in ("distance_p16_kpc", "distance_p50_kpc", "distance_p84_kpc")]
        if np.all(np.isfinite(bounds)) and 0 < bounds[0] < bounds[1] < bounds[2]:
            yield record["distance_model"], log_quantile_distance(bounds, rng, n), pm
    if zp is not None and photo:
        offset = zp.get_zpt(
            number(row, "phot_g_mean_mag"), number(photo, "nu_eff_used_in_astrometry"),
            number(photo, "pseudocolour"), number(photo, "ecl_lat"),
            int(row["astrometric_params_solved"]), _warnings=False,
        )
        if np.isfinite(offset) and number(row, "parallax_error") > 0:
            for length in (1.35, 5.0):
                d, pm = gaia_posterior(row, offset, length, rng, n)
                yield f"Gaia_EDSD_{length:g}kpc", d, pm


def summarize(row, model, distance, pm, rv, potentials, n):
    ra = np.full(n, number(row, "ra"))
    dec = np.full(n, number(row, "dec"))
    x, v = phase_space(ra, dec, pm[:, 0], pm[:, 1], distance, rv)
    speed = np.linalg.norm(v, axis=1)
    radius = np.linalg.norm(x, axis=1)
    radial = np.einsum("ij,ij->i", x, v) / radius
    record = {"source_id_dr3": row["source_id_dr3"], "TARGETID": row["TARGETID"],
              "distance_model": model, "n_draws": n}
    for key, values in (("distance_kpc", distance), ("r_gc_kpc", radius),
                        ("speed_gc_kms", speed), ("vr_gc_kms", radial)):
        record.update({f"{key}_p{p}": value for p, value in
                       zip(QUANTILES, np.percentile(values, QUANTILES), strict=True)})
    for tag, potential in potentials.items():
        # Specify the reference potential at infinity used by the Gala models.
        escape = np.sqrt(-2 * potential.energy(x.T * u.kpc).to_value((u.km / u.s)**2))
        record[f"p_unbound_{tag}"] = float(np.mean(speed > escape))
        record[f"escape_{tag}_p50_kms"] = float(np.median(escape))
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=Path, required=True)
    parser.add_argument("--bailer-jones", type=Path, required=True)
    parser.add_argument("--gaia-photometry", type=Path)
    parser.add_argument("--extra-distances", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=8192)
    args = parser.parse_args()
    if args.draws < 256:
        parser.error("use at least 256 draws for the reported percentiles")
    rng = np.random.default_rng(9638)
    bj = {r["source_id"]: r for r in read_csv(args.bailer_jones)}
    photo, extra, zp = {}, {}, None
    if args.gaia_photometry:
        from zero_point import zpt
        zpt.load_tables()
        zp = zpt
        for r in read_csv(args.gaia_photometry):
            photo[r.get("source_id", r.get("datalinkID"))] = r
    if args.extra_distances:
        for r in read_csv(args.extra_distances):
            extra.setdefault(r["source_id_dr3"], []).append(r)
    potentials = milky_way_models()
    records = []
    for row in read_csv(args.targets):
        source = row["source_id_dr3"]
        rv = rng.normal(number(row, "VRAD"), number(row, "VRAD_ERR"), args.draws)
        for model, d, pm in models(row, bj.get(source, {}), photo.get(source),
                                   extra.get(source, ()), zp, rng, args.draws):
            records.append(summarize(row, model, d, pm, rv, potentials, args.draws))
    dump_csv(args.output, records)


if __name__ == "__main__":
    main()
