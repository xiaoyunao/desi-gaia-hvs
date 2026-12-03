"""Gather the preferred coadd measurements by original row, in resumable shards."""
import argparse
import json
from pathlib import Path

import fitsio
import numpy as np

from .catalog import column_values
from .full_rvs import GAIA_FIELDS, RV_FIELDS, DIST_FIELDS
from .full_rvs_summary import anchor_ids, physical_ids


GAIA_EXTRA = """ra_error dec_error ra_dec_corr ra_parallax_corr ra_pmra_corr ra_pmdec_corr
dec_parallax_corr dec_pmra_corr dec_pmdec_corr phot_bp_mean_mag phot_rp_mean_mag
phot_g_mean_flux_over_error phot_bp_mean_flux_over_error phot_rp_mean_flux_over_error
phot_bp_rp_excess_factor duplicated_source non_single_star phot_variable_flag
astrometric_params_solved nu_eff_used_in_astrometry pseudocolour ecl_lat
ag_gspphot ebpminrp_gspphot ag_gspphot_lower ag_gspphot_upper
ebpminrp_gspphot_lower ebpminrp_gspphot_upper distance_gspphot""".split()
RV_EXTRA = "TEFF_ERR LOGG_ERR FEH_ERR ALPHAFE ALPHAFE_ERR VSINI CHISQ_TOT".split()
FIBER = """TARGETID REF_EPOCH COADD_NUMEXP COADD_NUMNIGHT EBV FIBER EBV_IVAR
DESI_TARGET MWS_TARGET SCND_TARGET HEALPIX COADD_FIBERSTATUS FLUX_G FLUX_R FLUX_Z
FLUX_W1 FLUX_W2 FLUX_IVAR_G FLUX_IVAR_R FLUX_IVAR_Z FLUX_IVAR_W1 FLUX_IVAR_W2""".split()


def read(hdu, names, start, stop, take):
    columns = {n.lower(): n for n in hdu.get_colnames()}
    selected = [columns[n.lower()] for n in names if n.lower() in columns]
    data = hdu[selected][start:stop][take]
    return {n.lower(): column_values(hdu, data, n) for n in selected}


def build(base, out, version, size):
    with np.load(base / "recommended_product_rows.npz") as f:
        selected = np.sort(f[version])
    parent = np.load(base / version / "parent.npy", mmap_mode="r")
    info = json.loads((base / version / "scan.json").read_text())
    dest = out / "cache" / version
    dest.mkdir(parents=True, exist_ok=True)
    if np.any(np.diff(selected) <= 0):
        raise ValueError("Preferred row duplicated")
    with fitsio.FITS(info["product"]) as product, fitsio.FITS(info["distance"]) as distance:
        schema = {h.get_extname(): h.get_colnames() for h in product if h.get_exttype() == "BINARY_TBL"}
        schema["distance_table"] = distance[1].get_colnames()
        (dest / "schema.json").write_text(json.dumps(schema, indent=2))
        for start in range(0, len(parent), size):
            stop = min(len(parent), start + size)
            rows = selected[np.searchsorted(selected, start):np.searchsorted(selected, stop)]
            path = dest / f"{start:09}.npz"
            if path.exists() or not len(rows):
                continue
            take = rows - start
            data = read(product["GAIA"], [*GAIA_FIELDS, *GAIA_EXTRA], start, stop, take)
            rv = read(product["RVTAB"], [*RV_FIELDS, *RV_EXTRA], start, stop, take)
            fiber = read(product["FIBERMAP"], FIBER, start, stop, take)
            p = parent[rows]
            if not (np.array_equal(anchor_ids(p), data["source_id"]) and
                    np.array_equal(p["targetid"], rv["targetid"]) and
                    np.array_equal(p["targetid"], fiber.pop("targetid"))):
                raise ValueError(f"Source/target alignment differs at {start}")
            data.update(rv, **{"fiber_" + n: v for n, v in fiber.items()})
            if version != "iron":
                dm = read(distance[1], DIST_FIELDS, start, stop, take)
                if not np.array_equal(p["targetid"], dm.pop("targetid")):
                    raise ValueError("Distance row mismatch")
                data.update(dm)
            for n in ("flags", "branch", "association", "distance_model", "distance"):
                data[n] = p[n]
            data.update(product_row=rows, object_key=physical_ids(p))
            partial = path.with_suffix(".partial.npz")
            np.savez(partial, **data)
            partial.replace(path)
            print(version, stop, len(rows), flush=True)
    (dest / "complete.json").write_text(json.dumps(dict(rows=len(selected), release="DR3",
        product=info["product"], distance=info["distance"], chunk=size)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("version", choices=["iron", "loa", "matterhorn"])
    parser.add_argument("--size", type=int, default=250000)
    a = parser.parse_args()
    build(a.base, a.out, a.version, a.size)
