"""Gaia G-band RR Lyrae distances for a specified linear metallicity calibration."""
import numpy as np


def metallicity_distance(g_intensity, feh, ebv, *, slope, intercept, extinction_ratio):
    """Return kpc for intensity-mean G, [Fe/H] in dex and the supplied E(B-V)."""
    absolute_g = slope * np.asarray(feh) + intercept
    modulus = np.asarray(g_intensity) - extinction_ratio * np.asarray(ebv) - absolute_g
    return 10.0 ** (modulus / 5.0 - 2.0)


def distance_error(distance, *, g_error, feh, feh_error, slope, slope_error,
                   intercept_error, intrinsic_scatter=0., extinction_error=0.,
                   slope_intercept_covariance=0.):
    """First-order conditional error. Extinction error and intrinsic scatter are in mag."""
    variance = (np.asarray(g_error)**2 + (slope * np.asarray(feh_error))**2
                + (np.asarray(feh) * slope_error)**2 + intercept_error**2
                + 2 * np.asarray(feh) * slope_intercept_covariance
                + extinction_error**2 + intrinsic_scatter**2)
    if np.any(variance < 0):
        raise ValueError("Negative propagated variance; check calibration covariance")
    return np.log(10) / 5 * np.asarray(distance) * np.sqrt(variance)
