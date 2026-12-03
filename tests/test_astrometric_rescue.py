import fitsio
import numpy as np

from hvs.astrometric_rescue import prescreen
from hvs.catalog import read_columns
from hvs.full_rvs import PARENT_DTYPE
from hvs.full_rvs_summary import physical_ids, staged
from hvs.internal_rvs import block
from hvs.science_cache import read


def test_native_null_and_legacy_keys(tmp_path):
    ids = np.array([999999, 999999, 9007199254740997], dtype='i8')
    path = tmp_path / 'match.fits'
    fitsio.write(path, np.rec.fromarrays([ids], names='SOURCE_ID'))
    with fitsio.FITS(path, 'rw') as f:
        h = f[1]
        h.write_key('TNULL1', 999999)
        ix = np.arange(3)
        expected = [0, 0, ids[2]]
        assert list(read_columns(h, ['source_id'], ix)['source_id']) == expected
        assert list(block(h, ['source_id'], 0, 3)['source_id']) == expected
        assert list(read(h, ['source_id'], 0, 3, ix)['source_id']) == expected
    rows = np.zeros(3, dtype=PARENT_DTYPE)
    rows['targetid'] = np.arange(3, dtype='i8') + 2**59
    rows['source_id'] = ids
    rows['association'] = [1, 1, 4]
    assert list(physical_ids(rows)) == [-2**59, -2**59-1, ids[2]]
    # A repeated coadd can trigger even when another has no LOS flag.
    rows = np.r_[rows, rows[-1:]]
    rows['branch'][-1] = 2
    rows['flags'][-1] = 2
    cuts, overlaps = staged(rows, {})
    assert next(x for x in cuts if x['stage'] == 'gsr')['unique_object_keys'] == 1
    assert next(x for x in cuts if x['stage'] == 'all_coadds')['unique_gaia_dr3'] == 1
    assert next(x for x in overlaps if x['branch_bits'] == 2)['unique_object_keys'] == 1


def test_floor_selection_with_unknown_rv_and_hot_template():
    data = {k: np.zeros(2) for k in ('ra', 'dec', 'pmdec', 'parallax_pmra_corr',
            'parallax_pmdec_corr', 'pmra_pmdec_corr')}
    data.update(source_id=np.array([10, 20]), pmra=np.array([500., 0.]),
                parallax_error=np.full(2, .03), pmra_error=np.full(2, .05),
                pmdec_error=np.full(2, .05), vrad=np.full(2, np.nan),
                teff=np.full(2, 8400.))
    valid, selected = prescreen(data, np.ones(2))
    assert valid.all() and selected.tolist() == [0]
