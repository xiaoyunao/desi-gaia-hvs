"""Coordinate conventions for the public DR1 benchmark."""

import astropy.units as u
import numpy as np
from astropy.coordinates import (
    CartesianDifferential,
    Galactocentric,
    ICRS,
    SkyCoord,
)

FRAME = Galactocentric(
    galcen_distance=8.122 * u.kpc,
    z_sun=20.8 * u.pc,
    galcen_v_sun=CartesianDifferential([12.9, 245.6, 7.78] * u.km / u.s),
)


def phase_space(ra, dec, pmra, pmdec, distance, rv):
    """Return signed Galactocentric Cartesian positions (kpc) and velocities (km/s)."""
    stars = SkyCoord(
        ra=ra * u.deg, dec=dec * u.deg,
        pm_ra_cosdec=pmra * u.mas / u.yr, pm_dec=pmdec * u.mas / u.yr,
        distance=distance * u.kpc, radial_velocity=rv * u.km / u.s,
        frame=ICRS(),
    ).transform_to(FRAME)
    return stars.cartesian.xyz.to_value(u.kpc).T, stars.velocity.d_xyz.to_value(
        u.km / u.s
    ).T


def galactic_standard_of_rest(ra, dec, rv):
    """Heliocentric line-of-sight RV after projecting the solar motion."""
    direction = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).galactic.cartesian.xyz
    # Rotate the solar velocity into ICRS using the same affine transform.
    origin = SkyCoord(
        x=0 * u.kpc, y=0 * u.kpc, z=0 * u.kpc,
        v_x=0 * u.km / u.s, v_y=0 * u.km / u.s, v_z=0 * u.km / u.s,
        frame=FRAME, representation_type="cartesian", differential_type="cartesian",
    )
    solar_gal = -origin.galactic.velocity.d_xyz.to_value(u.km / u.s)
    return rv + np.einsum("i,i...->...", solar_gal, direction.value)
