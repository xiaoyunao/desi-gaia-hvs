"""Galactocentric speed constraints with an unknown line-of-sight velocity."""
import numpy as np
from scipy.optimize import brentq

from .full_rvs import directions
from .science_dynamics import BASIS, cartesian


def transverse_lower_bound(ra, dec, pmra, pmdec, distance):
    """Minimize speed over all heliocentric RVs at each distance and PM draw."""
    xyz, velocity = cartesian(ra, dec, pmra, pmdec, distance, np.zeros_like(distance))
    line = directions(ra, dec)[0] @ BASIS[2]
    line /= np.linalg.norm(line, axis=-1, keepdims=True)
    if distance.ndim == 2:
        line = line[:, None, :]
    optimum_rv = -np.sum(velocity * line, axis=-1)
    minimum = np.linalg.norm(velocity + optimum_rv[..., None] * line, axis=-1)
    return xyz, minimum, optimum_rv


def positive_intervals(grid, residual):
    """Bracket positive segments of a continuous function on the supplied grid."""
    values = np.asarray(residual(grid))
    if not np.isfinite(values).all():
        raise ValueError("Threshold curve is undefined within the requested domain")
    roots = list(grid[values == 0])
    for i in np.flatnonzero(np.signbit(values[:-1]) != np.signbit(values[1:])):
        roots.append(brentq(lambda d: float(residual(np.array([d]))[0]), grid[i], grid[i + 1]))
    boundaries = np.unique([grid[0], *roots, grid[-1]])
    return [(lo, hi) for lo, hi in zip(boundaries, boundaries[1:])
            if residual(np.array([(lo + hi) / 2]))[0] > 0]
