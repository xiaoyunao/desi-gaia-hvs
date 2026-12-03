"""Adapters for public DESI DR1 MWS and SpecDis FITS products."""

import fitsio
import numpy as np

RV_COLUMNS = (
    "TARGETID", "TARGET_RA", "TARGET_DEC", "REF_CAT", "REF_ID", "PRIMARY",
    "SURVEY", "PROGRAM", "VRAD", "VRAD_ERR", "RVS_WARN", "RR_SPECTYPE",
    "FEH", "TEFF", "LOGG", "SN_R",
)
GAIA_COLUMNS = (
    "source_id", "ref_epoch", "ra", "dec", "pmra", "pmdec", "parallax",
    "ruwe", "pmra_error", "pmdec_error", "pmra_pmdec_corr",
)
DIST_COLUMNS = ("TARGETID", "SOURCE_ID", "DIST", "DISTERR")


def keys(target, source):
    return np.rec.fromarrays(
        [np.asarray(target, dtype=np.int64), np.asarray(source, dtype=np.int64)],
        names=["target", "source"],
    )


class SpecDis:
    """Exact pair lookup. Refuse ambiguous rows instead of mixing Gaia identities."""

    def __init__(self, path):
        data = fitsio.read(path, ext=1, columns=DIST_COLUMNS)
        pairs = keys(data["TARGETID"], data["SOURCE_ID"])
        order = np.argsort(pairs, kind="stable")
        self.pairs = pairs[order]
        self.distance = data["DIST"][order]
        self.error = data["DISTERR"][order]

    def lookup(self, target, source):
        query = keys(target, source)
        left = np.searchsorted(self.pairs, query, side="left")
        right = np.searchsorted(self.pairs, query, side="right")
        valid = (source > 0) & (right == left + 1)
        distance = np.full(len(query), np.nan)
        error = np.full(len(query), np.nan)
        distance[valid] = self.distance[left[valid]]
        error[valid] = self.error[left[valid]]
        status = np.full(len(query), "missing", dtype="U12")
        status[(source > 0) & (right > left + 1)] = "ambiguous"
        status[valid] = "matched"
        invalid = valid & (~np.isfinite(distance) | (distance <= 0))
        status[invalid] = "invalid"
        distance[invalid] = np.nan
        return distance, error, status


def column_values(hdu, data, name):
    """Decode the declared integer null before using a Gaia identifier as a key."""
    values = data[name]
    if name.casefold() == "source_id":
        column = hdu.get_colnames().index(name) + 1
        null = hdu.read_header().get(f"TNULL{column}")
        if null is not None:
            return np.where(values == null, 0, values)
    return values


def read_columns(hdu, columns, rows):
    actual = {name.casefold(): name for name in hdu.get_colnames()}
    data = hdu.read(columns=[actual[name.casefold()] for name in columns], rows=rows)
    return {name: column_values(hdu, data, actual[name.casefold()]) for name in columns}


def mws_batches(path, chunk_size, limit=None, *, row_selection=None):
    with fitsio.FITS(path) as catalog:
        rv, gaia = catalog["RVTAB"], catalog["GAIA"]
        count = rv.get_nrows()
        if count != gaia.get_nrows():
            raise ValueError("The row-aligned RVTAB and GAIA extensions have different lengths")
        if limit is not None:
            count = min(count, limit)
        if row_selection is not None:
            if np.any((row_selection < 0) | (row_selection >= count)):
                raise ValueError("Association row outside the MWS catalog")
            count = len(row_selection)
        for start in range(0, count, chunk_size):
            stop = min(start + chunk_size, count)
            rows = np.arange(start, stop) if row_selection is None else row_selection[start:stop]
            yield rows, read_columns(rv, RV_COLUMNS, rows), read_columns(
                gaia, GAIA_COLUMNS, rows
            )
