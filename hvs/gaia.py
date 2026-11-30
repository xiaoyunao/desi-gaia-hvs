"""Read Gaia DR3 by NESTED HEALPix and propagate candidates to a target epoch."""

from functools import lru_cache
from pathlib import Path

import astropy.units as u
import fitsio
import healpy as hp
import numpy as np
from astropy.coordinates import SkyCoord

from .catalog import read_columns

NSIDE = 32
COORD_COLUMNS = ("ra", "dec", "ref_epoch", "pmra", "pmdec")
COVARIANCE_COLUMNS = (
    "ra_error", "dec_error", "parallax_error", "pmra_error", "pmdec_error",
    "ra_dec_corr", "ra_parallax_corr", "ra_pmra_corr", "ra_pmdec_corr",
    "dec_parallax_corr", "dec_pmra_corr", "dec_pmdec_corr",
    "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr",
)
SOURCE_COLUMNS = (
    "source_id", *COORD_COLUMNS, "parallax", "radial_velocity", "ruwe",
    "astrometric_params_solved", "phot_g_mean_mag", "non_single_star",
    *COVARIANCE_COLUMNS,
)


@lru_cache(maxsize=4)
def _index(path):
    with fitsio.FITS(path) as catalog:
        return read_columns(catalog["GAIAHPX"], ("source_id", "ra", "dec"), None)


def sky(ra, dec):
    return SkyCoord(ra=ra * u.deg, dec=dec * u.deg)


def propagate(table, epoch):
    """Use spherical angular motion and perspective when Gaia has distance and RV."""
    ra, dec, ref, pmra, pmdec = (np.asarray(table[name]) for name in COORD_COLUMNS)
    have_pm = np.isfinite(pmra) & np.isfinite(pmdec) & np.isfinite(ref)
    dt = np.where(have_pm, epoch - ref, 0)
    east = np.where(have_pm, pmra, 0)
    north = np.where(have_pm, pmdec, 0)
    initial = sky(ra, dec)
    offset = (np.hypot(east, north) * dt) * u.mas
    moved = initial.directional_offset_by(np.arctan2(east, north) * u.rad, offset)
    parallax = np.asarray(table["parallax"])
    sigma = np.asarray(table["parallax_error"])
    rv = np.asarray(table["radial_velocity"])
    perspective = have_pm & (parallax > 5 * sigma) & (sigma > 0) & np.isfinite(rv)
    if np.any(perspective):
        # Propagate the 3D position with constant Cartesian velocity. Writing
        # the tangential step as a ratio avoids forming a distance from low-S/N pi.
        p = np.flatnonzero(perspective)
        radial_factor = 1 + (rv[p] * u.km / u.s * dt[p] * u.yr).to_value(u.kpc) * parallax[p]
        angle = np.arctan2(offset[p].to_value(u.rad), radial_factor) * u.rad
        correction = initial[p].directional_offset_by(
            np.arctan2(east[p], north[p]) * u.rad, angle
        )
        ra_out, dec_out = moved.ra.deg.copy(), moved.dec.deg.copy()
        ra_out[p], dec_out[p] = correction.ra.deg, correction.dec.deg
        moved = sky(ra_out, dec_out)
    return moved, have_pm, perspective


def position_covariance(table, row, epoch):
    """Linearized Gaia-only position covariance in the local tangent plane (mas²)."""
    names = ("ra", "dec", "pmra", "pmdec")
    errors = np.array([table[f"{name}_error"][row] for name in names])
    correlation = np.eye(4)
    for i, first in enumerate(names):
        for j in range(i + 1, len(names)):
            correlation[i, j] = correlation[j, i] = table[f"{first}_{names[j]}_corr"][row]
    if not (np.all(np.isfinite(errors) & (errors > 0)) and np.all(np.isfinite(correlation))):
        return None
    dt = epoch - table["ref_epoch"][row]
    jacobian = np.column_stack((np.eye(2), np.eye(2) * dt))
    covariance = jacobian @ (correlation * np.outer(errors, errors)) @ jacobian.T
    return covariance if np.all(np.linalg.eigvalsh(covariance) > 0) else None


class GaiaDR3:
    release = "Gaia DR3"

    def __init__(self, root):
        self.root = Path(root)

    def tile(self, pixel):
        return self.root / f"healpix-{pixel:05d}.fits"

    def source(self, source_id):
        shift = 35 + 2 * (12 - int(np.log2(NSIDE)))
        path = self.tile(source_id >> shift)
        index = _index(path)
        rows = np.flatnonzero(index["source_id"] == source_id)
        if len(rows) != 1:
            raise ValueError(f"Expected one mirror row for {source_id}, found {len(rows)}")
        with fitsio.FITS(path) as catalog:
            source = read_columns(catalog["GAIAHPX"], SOURCE_COLUMNS, rows)
        return {name: values[0] for name, values in source.items()}

    def candidates(self, ra, dec, epoch, radius_arcsec=1.0, pm_limit=12_000, *, diagnostics=False):
        """Return all local candidates after propagation within the tested envelope."""
        target = sky(ra, dec)
        # Use the HEALPix overlap query to include tiles straddling the cone.
        search_radius = radius_arcsec + pm_limit * abs(epoch - 2016.0) / 1000
        tiles = hp.query_disc(
            NSIDE, target.cartesian.xyz.value,
            (search_radius * u.arcsec).to_value(u.rad),
            inclusive=True, nest=True,
        )
        candidates = []
        for pixel in tiles:
            path = self.tile(pixel)
            index = _index(path)
            raw_sep = target.separation(sky(index["ra"], index["dec"])).arcsec
            rows = np.flatnonzero(raw_sep <= search_radius)
            if not len(rows):
                continue
            with fitsio.FITS(path) as catalog:
                table = read_columns(catalog["GAIAHPX"], SOURCE_COLUMNS, rows)
            moved, have_pm, perspective = propagate(table, epoch)
            separation = target.separation(moved).arcsec
            for k in np.flatnonzero(separation <= radius_arcsec):
                candidate = {
                    "source_id": int(table["source_id"][k]),
                    "raw_sep_arcsec": float(raw_sep[rows[k]]),
                    "propagated_sep_arcsec": float(separation[k]),
                    "have_pm": bool(have_pm[k]),
                    "perspective": bool(perspective[k]),
                    "phot_g_mean_mag": float(table["phot_g_mean_mag"][k]),
                }
                if diagnostics:
                    east, north = target.spherical_offsets_to(moved[k])
                    covariance = position_covariance(table, k, epoch) if have_pm[k] else None
                    candidate.update({
                        "east_offset_mas": float(east.to_value(u.mas)),
                        "north_offset_mas": float(north.to_value(u.mas)),
                        "gaia_east_variance_mas2": covariance[0, 0] if covariance is not None else None,
                        "gaia_north_variance_mas2": covariance[1, 1] if covariance is not None else None,
                        "gaia_east_north_cov_mas2": covariance[0, 1] if covariance is not None else None,
                    })
                candidates.append(candidate)
        return sorted(candidates, key=lambda row: row["propagated_sep_arcsec"])
