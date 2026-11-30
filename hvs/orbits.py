"""Run a small posterior orbit test for the two named DESI candidates."""

import argparse
import csv
import json
from pathlib import Path

import astropy.units as u
import gala
import gala.potential as gp
import numpy as np
from gala.dynamics import PhaseSpacePosition
from gala.integrate import DOPRI853Integrator
from scipy.optimize import brentq
from scipy.stats import truncnorm

from .kinematics import phase_space

PAPER_D_ERRORS = {"DESI-312": 0.83, "DESI-HVS1": 0.375}


def milky_way_models():
    if hasattr(gp, "MilkyWayPotential2022"):
        return {"v2": gp.MilkyWayPotential2022(), "v1": gp.MilkyWayPotential()}
    return {version: gp.MilkyWayPotential(version=version) for version in ("v2", "v1")}


def initial_samples(row, source, d, d_error, rng, size):
    errors = np.array([float(source[name]) for name in ("pmra_error", "pmdec_error")])
    corr = float(source["pmra_pmdec_corr"])
    cov = errors[:, None] * np.array([[1, corr], [corr, 1]]) * errors[None, :]
    pm = rng.multivariate_normal(
        [float(source["pmra"]), float(source["pmdec"])], cov, size=size,
        check_valid="raise",
    )
    if isinstance(d_error, tuple):
        normal = rng.normal(size=size)
        sigma = np.where(normal < 0, np.log(d / (d - d_error[0])), np.log((d + d_error[1]) / d))
        distance = d * np.exp(normal * sigma / 0.994457883)
    else:
        distance = truncnorm.rvs(-d / d_error, np.inf, loc=d, scale=d_error,
                                 size=size, random_state=rng)
    rv = rng.normal(float(row["rvs_rv_kms"]), float(row["rvs_rv_error_kms"]), size)
    return phase_space(
        np.full(size, float(source["ra"])), np.full(size, float(source["dec"])),
        pm[:, 0], pm[:, 1], distance, rv,
    )


def first_crossing(x, v, dt):
    """Find the first midplane sign change and interpolate position using velocity."""
    inds = np.flatnonzero((x[1:, 2] == 0) | (x[:-1, 2] * x[1:, 2] < 0))
    if not len(inds):
        return np.nan, np.nan
    i = inds[0]

    def interpolate(s):
        return (
            (2 * s**3 - 3 * s**2 + 1) * x[i]
            + (s**3 - 2 * s**2 + s) * (dt * v[i])
            + (-2 * s**3 + 3 * s**2) * x[i + 1]
            + (s**3 - s**2) * (dt * v[i + 1])
        )

    fraction = brentq(lambda s: interpolate(s)[2], 0, 1)
    return float(np.linalg.norm(interpolate(fraction)[:2])), float(abs(dt) * (i + fraction))


def analyze(potential, x, v, window, steps):
    dt = -window / steps
    w = PhaseSpacePosition(pos=x.T * u.kpc, vel=v.T * u.km / u.s)
    orbit = gp.Hamiltonian(potential).integrate_orbit(
        w, dt=dt, n_steps=steps, Integrator=DOPRI853Integrator,
        Integrator_kwargs={"atol": 1e-9, "rtol": 1e-9},
    )
    xyz = orbit.xyz.to_value(u.kpc)
    dxyz = orbit.v_xyz.to_value(u.kpc / u.Myr)
    phi0 = potential.energy(w.xyz).to_value((u.km / u.s)**2)
    e = orbit.energy().to_value((u.km / u.s)**2)
    energy_drift = np.max(np.abs(e - e[0]), axis=0) / np.abs(phi0)
    failed = ~np.isfinite(energy_drift) | (energy_drift > 1e-5)
    events = np.array([
        first_crossing(xyz[:, :, i].T, dxyz[:, :, i].T, dt)
        if not failed[i] else (np.nan, np.nan)
        for i in range(len(v))
    ])
    return events, np.linalg.norm(v, axis=1), np.sqrt(-2 * phi0), energy_drift, failed


def percentiles(values):
    valid = values[np.isfinite(values)]
    return np.percentile(valid, [16, 50, 84]).tolist() if len(valid) else []


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--samples", type=int, default=512)
    parser.add_argument("--window-myr", type=float, default=500)
    parser.add_argument("--step-myr", type=float, default=0.25)
    parser.add_argument("--seed", type=int, default=1600)
    args = parser.parse_args()
    if args.samples < 2 or args.window_myr <= 0 or args.step_myr <= 0:
        parser.error("positive time settings and at least two draws are required")
    with (args.run / "benchmark_astrometry.csv").open(newline="") as stream:
        sources = {row["source_id"]: row for row in csv.DictReader(stream)}
    with (args.run / "literature_recovery.csv").open(newline="") as stream:
        objects = [row for row in csv.DictReader(stream) if row["label"] in PAPER_D_ERRORS]
    rng = np.random.default_rng(args.seed)
    reports = []
    sample_rows = []
    steps = int(np.ceil(args.window_myr / args.step_myr))
    potentials = milky_way_models()
    for row in objects:
        label = row["label"]
        distances = [
            ("SpecDis-v2.1", float(row["specdis_kpc"] or "nan"),
             float(row["specdis_error_kpc"] or "nan")),
            ("Cavieres-v2-Table2-SpecDis" if label == "DESI-312" else "published-distance",
             float(row["paper_distance_kpc"]), PAPER_D_ERRORS[label]),
        ]
        if label == "DESI-312":
            distances.append(("Cavieres-v2-Table4-MIST-SED", 3.27, (0.40, 0.49)))
        for distance_model, d, error in distances:
            if not (np.isfinite(d) and d > 0 and np.all(np.isfinite(error)) and np.all(np.asarray(error) > 0)):
                continue
            x, v = initial_samples(row, sources[row["source_id"]], d, error, rng, args.samples)
            for version, potential in potentials.items():
                cross, speed, escape, drift, failed = analyze(
                    potential, x, v, args.window_myr, steps,
                )
                k = int(np.count_nonzero(cross[:, 0] < 1))
                f = int(np.count_nonzero(failed))
                reports.append({
                    "label": label, "distance_model": distance_model, "potential": version,
                    "distance_kpc": d,
                    "distance_sigma_kpc": error if not isinstance(error, tuple) else None,
                    "distance_minus_plus_kpc": error if isinstance(error, tuple) else None,
                    "speed_gc_kms_p16_50_84": percentiles(speed),
                    "escape_kms_p16_50_84": percentiles(escape),
                    "p_unbound": float(np.mean(speed > escape)),
                    "first_crossing_kpc_p16_50_84": percentiles(cross[:, 0]),
                    "first_crossing_myr_p16_50_84": percentiles(cross[:, 1]),
                    "p_first_crossing_within_1kpc_bounds": [k / args.samples, (k + f) / args.samples],
                    "no_crossing": int(np.count_nonzero(~np.isfinite(cross[:, 0]) & ~failed)),
                    "integration_failures": f,
                    "max_relative_energy_drift": float(np.nanmax(drift)),
                })
                sample_rows.extend(zip(
                    [label] * args.samples, [distance_model] * args.samples, [version] * args.samples,
                    np.arange(args.samples), np.linalg.norm(x, axis=1), speed, escape,
                    cross[:, 0], cross[:, 1], failed, strict=True,
                ))
    (args.run / "orbits.json").write_text(json.dumps({
        "gala_version": gala.__version__, "draws": args.samples, "seed": args.seed,
        "window_myr": args.window_myr, "step_myr": args.window_myr / steps,
        "results": reports,
    }, indent=2) + "\n")
    with (args.run / "orbit_samples.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow((
            "label", "distance_model", "potential", "draw", "radius_gc_kpc", "speed_gc_kms",
            "escape_kms", "first_crossing_kpc", "first_crossing_myr", "failed",
        ))
        writer.writerows(sample_rows)


if __name__ == "__main__":
    main()
