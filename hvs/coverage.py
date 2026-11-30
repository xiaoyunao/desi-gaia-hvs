"""Find public DR1 spectra outside the MWS Gaia crossmatch."""

import argparse
from pathlib import Path

import astropy.units as u
import fitsio
import healpy as hp
import numpy as np

from .catalog import read_columns
from .gaia import COORD_COLUMNS, propagate, sky
from .recovery import dump_csv, read_csv

FIBER_COLUMNS = ("TARGETID", "TARGET_RA", "TARGET_DEC", "REF_CAT", "REF_ID", "REF_EPOCH")
FIELDS = (
    "label", "source_id", "survey", "program", "healpix", "targetid", "ref_cat",
    "ref_id", "ref_epoch", "raw_sep_arcsec", "epoch_sep_arcsec", "position_epoch_status", "rvs_rows_in_pixel",
    "redrock_path",
)


def spectra(case, source, root, mws_root):
    coord = sky(float(source["ra"]), float(source["dec"]))
    pixels = hp.query_disc(
        64, coord.cartesian.xyz.value, (30 * u.arcsec).to_value(u.rad),
        inclusive=True, nest=True,
    )
    numeric = (*COORD_COLUMNS, "parallax", "parallax_error", "radial_velocity")
    astrometry = {name: np.array([float(source[name])]) for name in numeric}
    for pixel in pixels:
        directory = f"{pixel // 100}/{pixel}"
        for path in sorted(root.glob(f"*/*/{directory}/redrock-*.fits")):
            survey, program, *_ = path.relative_to(root).parts
            with fitsio.FITS(path) as data:
                fiber = read_columns(data["FIBERMAP"], FIBER_COLUMNS, None)
            direction = sky(fiber["TARGET_RA"], fiber["TARGET_DEC"])
            raw = coord.separation(direction).arcsec
            for index in np.flatnonzero(raw < 30):
                epoch = float(fiber["REF_EPOCH"][index])
                ref_cat = str(fiber["REF_CAT"][index]).strip()
                corrected = None
                status = "unknown_epoch"
                if ref_cat == "G2" and epoch == 2015.5:
                    moved, have_pm, _ = propagate(astrometry, epoch)
                    status = "common_epoch" if have_pm[0] else "missing_motion"
                    if have_pm[0]:
                        corrected = float(moved.separation(direction[index]).arcsec[0])
                separation = corrected if corrected is not None else raw[index]
                if separation > 2:
                    continue
                target = int(fiber["TARGETID"][index])
                rvs_path = (
                    mws_root / "rv_output/240520/healpix" / survey / program / directory
                    / f"rvtab_coadd-{survey}-{program}-{pixel}.fits"
                )
                rvs_rows = 0
                if rvs_path.exists():
                    with fitsio.FITS(rvs_path) as data:
                        ids = read_columns(data["RVTAB"], ("TARGETID",), None)["TARGETID"]
                    rvs_rows = int(np.count_nonzero(ids == target))
                yield dict(zip(FIELDS, (
                    case["label"], case["source_id"], survey, program, pixel, target,
                    ref_cat, int(fiber["REF_ID"][index]), epoch, float(raw[index]),
                    corrected, status, rvs_rows, str(path.relative_to(root)),
                ), strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", required=True, type=Path)
    parser.add_argument("--redrock-healpix", required=True, type=Path)
    parser.add_argument("--mws-root", required=True, type=Path)
    args = parser.parse_args()
    sources = {
        row["source_id"]: row for row in read_csv(args.scan / "benchmark_astrometry.csv")
    }
    cases = [
        row for row in read_csv(args.scan / "literature_recovery.csv")
        if row["status"] == "absent_from_mws_crossmatch"
    ]
    records = [
        record for case in cases for record in spectra(
            case, sources[case["source_id"]], args.redrock_healpix, args.mws_root
        )
    ]
    dump_csv(args.scan / "coverage_rescue.csv", records, FIELDS)


if __name__ == "__main__":
    main()
