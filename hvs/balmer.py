"""Check Balmer line velocities for a hot benchmark without an MWS fit."""

import argparse
import json
from pathlib import Path

from astropy.constants import c
import astropy.units as u
from astropy.io import fits
import numpy as np
from scipy.optimize import least_squares

# Vacuum rest wavelengths in Angstrom (SDSS spectroscopic line list).
LINES = (("H-delta", "B", 4102.89), ("H-gamma", "B", 4341.68),
         ("H-beta", "B", 4862.68), ("H-alpha", "R", 6564.61))


def fit_profile(wavelength, flux, ivar, mask, rest, width):
    good = (np.abs(wavelength - rest) < width) & (ivar > 0) & (mask == 0) & np.isfinite(flux)
    if np.count_nonzero(good) < 15:
        return None
    x = wavelength[good] - rest
    continuum = np.median(flux[good])
    if continuum <= 0:
        return None
    y = flux[good] / continuum
    weight = np.sqrt(ivar[good]) * continuum

    def residual(params):
        delta, line_width, depth, intercept, slope = params
        profile = depth / (1 + ((x - delta) / line_width)**2)
        return weight * (intercept + slope * x / width - profile - y)

    result = least_squares(
        residual, [0, 4, 0.35, 1, 0],
        bounds=([-10, 0.5, 0, 0.4, -1], [10, 30, 1.5, 2.5, 1]),
        loss="soft_l1",
    )
    delta, line_width, depth = result.x[:3]
    if not result.success or depth < 0.05 or abs(delta) > 9.9:
        return None
    wavelength_ratio = 1 + delta / rest
    velocity = c.to_value(u.km / u.s) * (wavelength_ratio**2 - 1) / (wavelength_ratio**2 + 1)
    return {"rv_kms": float(velocity), "depth": float(depth), "width_angstrom": float(line_width)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coadd", required=True, type=Path)
    parser.add_argument("--targetid", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    models = []
    with fits.open(args.coadd, memmap=True) as data:
        indices = np.flatnonzero(data["FIBERMAP"].data["TARGETID"] == args.targetid)
        if len(indices) != 1:
            raise ValueError(f"Expected one spectrum, got {len(indices)}")
        index = indices[0]
        for line, band, rest in LINES:
            w = data[f"{band}_WAVELENGTH"].data
            flux, ivar, mask = (data[f"{band}_{ext}"].data[index] for ext in ("FLUX", "IVAR", "MASK"))
            for width in (12, 20, 30):
                fit = fit_profile(w, flux, ivar, mask, rest, width)
                if fit is not None:
                    models.append({"line": line, "half_window_angstrom": width, **fit})
    args.output.write_text(json.dumps({
        "targetid": args.targetid, "coadd": args.coadd.name,
        "profile_fits": models,
        "median_rv_kms": float(np.median([m["rv_kms"] for m in models])) if models else None,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
