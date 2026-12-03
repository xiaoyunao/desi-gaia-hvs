"""Helium-core DA photometry and center-of-mass velocity for known binaries."""
from pathlib import Path

import numpy as np


def read_da_tracks(directory):
    """Read the authors' Z=0.02 DA tables with Gaia EDR3 passbands."""
    paths = [Path(directory) / f"{mass}Msun.trk" for mass in ("0.2", "0.3", "0.4")]
    columns = paths[0].read_text().splitlines()[1].lstrip(" #").split()
    tracks = [np.loadtxt(path) for path in paths]
    for track in tracks:
        if not np.all(np.diff(track[:, 0]) > 0):
            raise ValueError("Track temperature must increase monotonically")
    return columns, tracks


def sample_binary(source, columns, tracks, gravity_floor, rng):
    """Draw one distance and RV solution. Parallax enters the weights once."""
    size = 220_000
    mass = rng.uniform(0.2, 0.4, size)
    teff = rng.normal(source.teff, np.hypot(source.teff_error, 0.02 * source.teff), size)
    reddening = rng.uniform(0, 0.08, size)
    logt = np.log10(teff)
    lower = (mass >= 0.3).astype(int)
    fraction = (mass - (0.2 + 0.1 * lower)) / 0.1
    i = np.arange(size)

    def interpolate(label):
        column = columns.index(label)
        values = np.array([np.interp(logt, track[:, 0], track[:, column]) for track in tracks])
        return values[lower, i] * (1 - fraction) + values[lower + 1, i] * fraction

    gravity = interpolate("log(g)")
    radius = interpolate("R(Rsun)")
    mag = interpolate("G3")
    colour = interpolate("Bp3") - interpolate("Rp3")
    distance = 10 ** (0.2 * (source.phot_g_mean_mag - mag - 2.74 * reddening
                              + rng.normal(0, 0.08, size)) - 2)
    colour_error = np.hypot(0.08, 1.086 * np.hypot(1 / source.phot_bp_mean_flux_over_error,
                                                  1 / source.phot_rp_mean_flux_over_error))
    logweight = -0.5 * (
        ((source.logg - gravity) / np.hypot(source.logg_error, gravity_floor)) ** 2
        + ((source.bp_rp - colour - 1.34 * reddening) / colour_error) ** 2
        + ((source.pi_corr - 1 / distance) / np.hypot(0.02, source.parallax_error)) ** 2
    )
    # All four bands/labels used here are populated throughout the fitted temperature domain.
    valid = (logt >= max(t[0, 0] for t in tracks)) & (logt <= min(t[-1, 0] for t in tracks))
    logweight[~valid | (mag <= 0)] = -np.inf
    weights = np.exp(logweight - logweight.max())
    weights /= weights.sum()
    ix = rng.choice(size, 8192, p=weights)
    gr = 0.6363 * mass[ix] / radius[ix]
    velocity = rng.normal(source.gamma, source.gamma_error, len(ix))
    if not source.gamma_already_corrected:
        velocity -= gr
    return dict(d=distance[ix], rv=velocity, gr=gr, mass=mass[ix], logg=gravity[ix],
                Rsun=radius[ix], temp=teff[ix], age=interpolate("age(Gyrs)")[ix],
                ess=1 / np.sum(weights ** 2))
