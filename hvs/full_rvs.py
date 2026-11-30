"""Stream DESI stellar coadds through a frozen Gaia DR3 screening policy."""

import argparse
import json
from pathlib import Path

import fitsio
import numpy as np

from .catalog import SpecDis
from .gaia import propagate, sky
from .internal_rvs import block
from .kinematics import phase_space

BRANCHES = {"sixd": 1, "gsr": 2, "tangent": 4, "hot": 8}
FLAGS = {"gaia": 1, "strict_rv": 2, "primary": 4, "secure_astrometry": 8,
         "distance": 16, "gaia_rv": 32, "normal": 64, "rv_fitted": 128,
         "strict_6d": 256, "usable_pm": 512, "distance_bracket": 1024}
ASSOCIATION = {0: "no_gaia", 1: "missing_coordinates", 2: "unknown_target_epoch",
               3: "missing_motion", 4: "propagated_consistent",
               5: "position_discrepant", 6: "g3_anchor_conflict"}
RV_FIELDS = ("TARGETID", "TARGET_RA", "TARGET_DEC", "REF_CAT", "REF_ID", "PRIMARY",
             "SURVEY", "PROGRAM", "VRAD", "VRAD_ERR", "RVS_WARN", "SUCCESS",
             "RR_SPECTYPE", "TEFF", "LOGG", "FEH", "SN_B", "SN_R", "SN_Z")
GAIA_FIELDS = ("source_id", "ra", "dec", "ref_epoch", "pmra", "pmdec", "parallax",
               "parallax_error", "pmra_error", "pmdec_error", "parallax_pmra_corr",
               "parallax_pmdec_corr", "pmra_pmdec_corr", "ruwe", "bp_rp",
               "phot_g_mean_mag", "radial_velocity", "radial_velocity_error")
FIBER_FIELDS = ("TARGETID", "REF_EPOCH", "COADD_NUMEXP", "COADD_NUMNIGHT")
DIST_FIELDS = ("TARGETID", "dist_mod", "dist_mod_err", "dist_mod_src", "dist_mod_plxprior",
               "dist_mod_plxprior_err")

PARENT_DTYPE = np.dtype([
    ("targetid", "<i8"), ("source_id", "<i8"), ("survey", "S8"), ("program", "S8"),
    ("flags", "<u2"), ("branch", "u1"), ("association", "u1"), ("distance_model", "u1"),
    ("sn_r", "<f4"), ("n_exp", "<i2"), ("g", "<f4"), ("distance", "<f4"),
    ("parallax_error", "<f4"), ("pm_error", "<f4"), ("sky_pixel", "<i2"),
])


def galactocentric_basis():
    # Difference in unit-RV transforms gives the Galactocentric direction vectors.
    axis_ra, axis_dec = np.array([0, 90, 0]), np.array([0, 0, 90])
    zero, one = np.zeros(3), np.ones(3)
    position, solar = phase_space(axis_ra, axis_dec, zero, zero, one, zero)
    _, unit_speed = phase_space(axis_ra, axis_dec, zero, zero, one, one)
    rot = unit_speed - solar
    return position[0] - rot[0], solar[0], rot


def directions(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    return (np.column_stack((ca * cd, sa * cd, sd)),
            np.column_stack((-sa, ca, np.zeros(len(ra)))),
            np.column_stack((-ca * sd, -sa * sd, cd)))


def dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def motion(ra, dec, pmra, pmdec, d, rv, dlo, dhi, basis):
    origin, solar, rot = basis
    line, east, north = directions(ra, dec)
    line = line @ rot
    gradient = 4.740470463533349 * (east * pmra[:, None] + north * pmdec[:, None]) @ rot
    position = origin + line * d[:, None]
    v = solar + gradient * d[:, None] + line * rv[:, None]
    v_norm = np.linalg.norm(v, axis=1)
    r_norm = np.linalg.norm(position, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        radial = dot(v, position) / r_norm
    gsr = rv + line @ solar
    # Minimize speed over every possible heliocentric RV, then over the distance bracket.
    offset = solar - (line @ solar)[:, None] * line
    gradient -= dot(gradient, line)[:, None] * line
    norm2 = dot(gradient, gradient)
    best = np.divide(-dot(offset, gradient), norm2, out=np.zeros(len(ra)), where=norm2 > 0)
    best = np.clip(best, dlo, dhi)
    tangent_floor = np.linalg.norm(offset + gradient * best[:, None], axis=1)
    return v_norm, radial, r_norm, gsr, tangent_floor


def finite_position(ra, dec):
    return np.isfinite(ra) & np.isfinite(dec) & (ra >= 0) & (ra < 360) & (np.abs(dec) <= 90)


def positive(value):
    return np.isfinite(value) & (value > 0)


def associate_anchor(rv, gaia, fiber):
    """Verify embedded Gaia positions at the fiber's target coordinate epoch."""
    sid = gaia["source_id"]
    epoch = fiber["REF_EPOCH"]
    target_ok = finite_position(rv["TARGET_RA"], rv["TARGET_DEC"])
    gaia_ok = finite_position(gaia["ra"], gaia["dec"])
    coords = (sid > 0) & target_ok & gaia_ok
    dated = coords & (epoch >= 1990) & (epoch <= 2030)
    pm = np.isfinite(gaia["pmra"]) & np.isfinite(gaia["pmdec"])
    same_epoch = np.isclose(epoch, gaia["ref_epoch"], rtol=0, atol=1e-5)
    use = dated & np.isfinite(gaia["ref_epoch"]) & (pm | same_epoch)
    i = np.flatnonzero(use)
    separation = np.full(len(sid), np.nan)
    if len(i):
        moved, _, _ = propagate({name: value[i] for name, value in gaia.items()}, epoch[i])
        target = sky(rv["TARGET_RA"][i], rv["TARGET_DEC"][i])
        separation[i] = moved.separation(target).arcsec
    status = np.select([sid <= 0, ~coords, ~dated, ~use, separation <= 1.0],
                       [0, 1, 2, 3, 4], default=5).astype(np.uint8)
    g3 = np.isin(np.char.strip(rv["REF_CAT"]), ["G3", "GE"])
    status[(sid > 0) & g3 & (rv["REF_ID"] > 0) & (rv["REF_ID"] != sid)] = 6
    return status, separation, pm


def distances(rv, gaia, distance, specdis):
    if specdis is not None:
        d, err, match = specdis.lookup(rv["TARGETID"], gaia["source_id"])
        lo, hi = d - err, d + err
        model = np.where(match == "matched", 1, 0).astype(np.uint8)
    elif distance is not None:
        mod, err = distance["dist_mod"], distance["dist_mod_err"]
        # The internal product uses dist_mod == 0 as its missing sentinel.
        valid = np.isfinite(mod) & (mod != 0) & (mod > -10) & (mod < 35)
        d = np.where(valid, np.power(10.0, np.where(valid, mod / 5 - 2, 0)), np.nan)
        factor = np.power(10.0, np.where(positive(err) & (err < 10), err / 5, np.nan))
        lo, hi = d / factor, d * factor
        model = np.where(valid, 2, 0).astype(np.uint8)
    else:
        d = np.full(len(rv["TARGETID"]), np.nan)
        lo, hi = d.copy(), d.copy()
        model = np.zeros(len(d), dtype=np.uint8)
    plx, sigma = gaia["parallax"], gaia["parallax_error"]
    # Screening only. The joint inference uses the Gaia likelihood and a zero point.
    fallback = (model == 0) & positive(sigma) & (plx > 5 * sigma)
    d[fallback] = 1 / plx[fallback]
    lo[fallback] = 1 / (plx + sigma)[fallback]
    hi[fallback] = 1 / (plx - sigma)[fallback]
    model[fallback] = 3
    bracket = positive(lo) & np.isfinite(hi) & (hi >= lo) & (d >= lo) & (d <= hi)
    return d, np.where(bracket, lo, np.nan), np.where(bracket, hi, np.nan), model


def screen(rv, gaia, fiber, distance, specdis, basis):
    association, separation, have_pm = associate_anchor(rv, gaia, fiber)
    target_ok = finite_position(rv["TARGET_RA"], rv["TARGET_DEC"])
    gaia_ok = finite_position(gaia["ra"], gaia["dec"]) & (gaia["source_id"] > 0)
    ra = np.where(gaia_ok, gaia["ra"], np.where(target_ok, rv["TARGET_RA"], np.nan))
    dec = np.where(gaia_ok, gaia["dec"], np.where(target_ok, rv["TARGET_DEC"], np.nan))
    d, lo, hi, model = distances(rv, gaia, distance, specdis)
    fitted = rv["SUCCESS"].astype(bool) & np.isfinite(rv["VRAD"]) & positive(rv["VRAD_ERR"])
    strict = fitted & (rv["RVS_WARN"] == 0)
    # Preserve warned measurements in the review pool and record exact bits.
    # A failed fit does not supply an RV. Tangential selection never requires a fitted RV.
    star = np.char.strip(rv["RR_SPECTYPE"]) == "STAR"
    primary = rv["PRIMARY"].astype(bool)
    ruwe_ok = positive(gaia["ruwe"]) & (gaia["ruwe"] < 1.4)
    secure = (association == 4) & have_pm & ruwe_ok
    normal = primary & secure & strict & star & (rv["SN_R"] >= 8)
    speed, radial, radius, gsr, floor = motion(
        ra, dec, gaia["pmra"], gaia["pmdec"], d,
        np.where(fitted, rv["VRAD"], np.nan), lo, hi, basis,
    )
    # For LOS-only screening the DESI target direction also works without Gaia.
    # For suspect anchors use that direction in preference to an inconsistent Gaia row.
    target_line = directions(np.where(target_ok, rv["TARGET_RA"], ra),
                             np.where(target_ok, rv["TARGET_DEC"], dec))[0]
    gsr = np.where(association == 4, gsr,
                   np.where(fitted, rv["VRAD"] + target_line @ (basis[2] @ basis[1]), np.nan))
    pm_quality = have_pm & positive(gaia["pmra_error"]) & positive(gaia["pmdec_error"])
    sixd = fitted & gaia_ok & pm_quality & ((speed >= 400) | (np.abs(radial) >= 300))
    direct = fitted & (np.abs(gsr) >= 300)
    tangent = gaia_ok & pm_quality & (floor >= 450)
    arm_snr = np.median(np.column_stack((rv["SN_B"], rv["SN_R"], rv["SN_Z"])), axis=1)
    blue = gaia_ok & np.isfinite(gaia["bp_rp"]) & (gaia["bp_rp"] < 0.1)
    hot = fitted & (arm_snr > 10) & (np.abs(rv["VRAD"]) > 150) & (blue | (rv["TEFF"] >= 9500))
    branch = sum(mask.astype(np.uint8) * BRANCHES[name] for name, mask in
                 zip(BRANCHES, (sixd, direct, tangent, hot), strict=True))
    flags = sum(mask.astype(np.uint16) * FLAGS[name] for name, mask in zip(
        FLAGS, (gaia_ok, strict, primary, secure, positive(d),
                np.isfinite(gaia["radial_velocity"]) & positive(gaia["radial_velocity_error"]),
                normal, fitted, normal & positive(d), pm_quality & gaia_ok,
                positive(lo) & positive(hi)), strict=True))
    return dict(
        flags=flags, branch=branch, association=association, separation_arcsec=separation,
        distance_model=model, distance=d, distance_lo=lo, distance_hi=hi,
        v_gc=speed, vr_gc=radial, r_gc=radius, v_gsr=gsr, v_tan_floor=floor, arm_snr=arm_snr,
    )


def parent_rows(parent, rv, gaia, fiber, metrics):
    import healpy as hp

    for key, values in (("targetid", rv["TARGETID"]), ("source_id", gaia["source_id"]),
                        ("survey", rv["SURVEY"]), ("program", rv["PROGRAM"]), ("sn_r", rv["SN_R"]),
                        ("n_exp", fiber["COADD_NUMEXP"]), ("g", gaia["phot_g_mean_mag"]),
                        ("parallax_error", gaia["parallax_error"]),
                        ("pm_error", np.hypot(gaia["pmra_error"], gaia["pmdec_error"]))):
        parent[key] = values
    for key in ("flags", "branch", "association", "distance_model", "distance"):
        parent[key] = metrics[key]
    valid = finite_position(rv["TARGET_RA"], rv["TARGET_DEC"])
    parent["sky_pixel"] = -1
    parent["sky_pixel"][valid] = hp.ang2pix(
        16, rv["TARGET_RA"][valid], rv["TARGET_DEC"][valid], nest=True, lonlat=True,
    )


def fiber_block(hdu, first, last):
    names = {name.upper() for name in hdu.get_colnames()}
    timing = {key: next((name for name in (key, f"COADD_{key}") if name in names), None)
              for key in ("MIN_MJD", "MAX_MJD")}
    fiber = block(hdu, (*FIBER_FIELDS, *(name for name in timing.values() if name)), first, last)
    for key, name in timing.items():
        fiber[key] = fiber[name] if name else np.full(last - first, np.nan)
        if name and name != key:
            del fiber[name]
    return fiber


def records(columns, keep):
    dtype = []
    for key, values in columns.items():
        kind = values.dtype
        if kind.kind == "U":
            kind = f"S{kind.itemsize // 4}"
        dtype.append((key, kind))
    result = np.empty(np.count_nonzero(keep), dtype=dtype)
    for key, values in columns.items():
        result[key] = values[keep]
    return result


def run(args):
    args.out.mkdir(parents=True, exist_ok=True)
    specdis = SpecDis(args.specdis) if args.specdis else None
    basis = galactocentric_basis()
    candidate_path = args.out / "candidates.fits"
    temporary = args.out / "candidates.partial.fits"
    metadata = dict(production=args.production, product=str(args.product),
                    distance=str(args.distance or args.specdis or ""), branches=BRANCHES, flags=FLAGS,
                    association=ASSOCIATION)
    benchmarks = np.unique(np.load(args.audit_ids)) if args.audit_ids else np.array([], dtype=np.int64)
    with (fitsio.FITS(args.product) as product,
          fitsio.FITS(args.distance) if args.distance else fitsio.FITS(args.product) as auxiliary,
          fitsio.FITS(temporary, "rw", clobber=True) as output):
        rv_hdu, fiber_hdu, gaia_hdu = (product[name] for name in ("RVTAB", "FIBERMAP", "GAIA"))
        d_hdu = auxiliary[1] if args.distance else None
        rows = rv_hdu.get_nrows()
        if any(h.get_nrows() != rows for h in (fiber_hdu, gaia_hdu) + ((d_hdu,) if d_hdu else ())):
            raise ValueError("RVTAB, FIBERMAP, GAIA or distance sizes differ")
        rows = min(rows, args.limit) if args.limit else rows
        partial_parent = args.out / "parent.partial.npy"
        parent = np.lib.format.open_memmap(partial_parent, mode="w+", dtype=PARENT_DTYPE, shape=(rows,))
        start = 0
        candidate_count = audit_count = 0
        min_mjd, max_mjd = np.inf, -np.inf
        while start < rows:
            stop = min(rows, start + args.chunk)
            rv = block(rv_hdu, RV_FIELDS, start, stop)
            gaia = block(gaia_hdu, GAIA_FIELDS, start, stop)
            fiber = fiber_block(fiber_hdu, start, stop)
            if np.any(rv["TARGETID"] != fiber["TARGETID"]):
                raise ValueError(f"Invalid FIBERMAP row alignment at {start}")
            distance = block(d_hdu, DIST_FIELDS, start, stop) if d_hdu else None
            if distance and np.any(rv["TARGETID"] != distance["TARGETID"]):
                raise ValueError(f"Invalid distance row alignment at {start}")
            metrics = screen(rv, gaia, fiber, distance, specdis, basis)
            parent_rows(parent[start:stop], rv, gaia, fiber, metrics)
            first = fiber["MIN_MJD"][positive(fiber["MIN_MJD"])]
            last = fiber["MAX_MJD"][positive(fiber["MAX_MJD"])]
            if first.size:
                min_mjd = min(min_mjd, np.min(first))
            if last.size:
                max_mjd = max(max_mjd, np.max(last))
            candidate = metrics["branch"] > 0
            audit = np.isin(gaia["source_id"], benchmarks, kind="sort")
            columns = {"product_row": np.arange(start, stop), **rv, **gaia, **metrics,
                       **{f"fiber_{key}": value for key, value in fiber.items() if key != "TARGETID"}}
            if distance is not None:
                columns.update({key: value for key, value in distance.items() if key != "TARGETID"})
            for name, keep in (("CANDIDATES", candidate), ("LITERATURE_AUDIT", audit)):
                if name not in output:
                    output.write(records(columns, keep), extname=name)
                elif np.any(keep):
                    output[name].append(records(columns, keep))
            candidate_count += int(np.count_nonzero(candidate))
            audit_count += int(np.count_nonzero(audit))
            print(f"{args.production} {stop:,}/{rows:,} | pool {candidate_count:,}", flush=True)
            start = stop
        parent.flush()
        del parent
    partial_parent.replace(args.out / "parent.npy")
    temporary.replace(candidate_path)
    metadata.update(rows=rows, candidate_rows=candidate_count, audit_rows=audit_count,
                    min_mjd=float(min_mjd) if np.isfinite(min_mjd) else None,
                    max_mjd=float(max_mjd) if np.isfinite(max_mjd) else None,
                    smoke=bool(args.limit))
    (args.out / "scan.json").write_text(json.dumps(metadata, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--production", required=True)
    parser.add_argument("--product", type=Path, required=True)
    distances_group = parser.add_mutually_exclusive_group()
    distances_group.add_argument("--distance", type=Path)
    distances_group.add_argument("--specdis", type=Path)
    parser.add_argument("--audit-ids", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--chunk", type=int, default=300_000)
    parser.add_argument("--limit", type=int)
    run(parser.parse_args())


if __name__ == "__main__":
    main()
