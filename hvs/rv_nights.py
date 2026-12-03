"""Estimate a constant systemic RV from independent nights of spectroscopy."""
import numpy as np
from scipy.stats import chi2


def combine_night(velocity, error, *, exposure_floor=1., night_floor=1.):
    """Combine exposure RVs in km/s, including an error component shared within the night."""
    velocity = np.asarray(velocity, dtype=float)
    error = np.asarray(error, dtype=float)
    if velocity.ndim != 1 or not velocity.size or velocity.shape != error.shape:
        raise ValueError("Provide matching nonempty arrays of independent exposures")
    if not np.all(np.isfinite(velocity) & np.isfinite(error) & (error > 0)):
        raise ValueError("RVs must be finite and measurement errors positive")
    if not np.isfinite(exposure_floor + night_floor) or min(exposure_floor, night_floor) < 0:
        raise ValueError("RV floors must be finite and nonnegative")
    weight = 1 / (error**2 + exposure_floor**2)
    return np.average(velocity, weights=weight), np.hypot(weight.sum()**-.5, night_floor)


def constant_systemic_rv(night_velocity, night_error):
    """Return mean, scatter-adjusted error and chi-square constancy p-value."""
    rv, formal_error = combine_night(night_velocity, night_error, exposure_floor=0., night_floor=0.)
    dof = len(night_velocity) - 1
    if not dof:
        return rv, formal_error, np.nan
    statistic = np.sum(((np.asarray(night_velocity) - rv) / np.asarray(night_error))**2)
    error = formal_error * np.sqrt(max(1., statistic / dof))
    return rv, error, chi2.sf(statistic, dof)
