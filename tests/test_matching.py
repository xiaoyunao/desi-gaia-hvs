"""Verify the spatial rescue when motion carries a source across an RA boundary."""

import tempfile
import unittest
from pathlib import Path

import astropy.units as u
import fitsio
import healpy as hp
import numpy as np

from hvs.gaia import NSIDE, SOURCE_COLUMNS, GaiaDR3, sky


class MatchingTest(unittest.TestCase):
    def test_cross_pixel_source_beats_raw_nearest_neighbor(self):
        target = sky(0.001, 0.0)
        original = sky(359.999, 0.0)
        raw_pixel = hp.vec2pix(NSIDE, *original.cartesian.xyz.value, nest=True)
        target_pixel = hp.vec2pix(NSIDE, *target.cartesian.xyz.value, nest=True)
        self.assertNotEqual(raw_pixel, target_pixel)
        self.assertGreater(target.separation(original).arcsec, 2)
        with tempfile.TemporaryDirectory() as folder:
            catalog = GaiaDR3(Path(folder))
            tiles = hp.query_disc(
                NSIDE, target.cartesian.xyz.value, (200 * u.arcsec).to_value(u.rad),
                inclusive=True, nest=True,
            )
            for pixel in tiles:
                size = int(pixel in (raw_pixel, target_pixel))
                records = np.zeros(size, dtype=[
                    (name, "i8" if name == "source_id" else "f8") for name in SOURCE_COLUMNS
                ])
                if size:
                    records["source_id"] = (int(pixel) << 49) + 4096
                    records["ref_epoch"] = 2016.0
                    records["parallax"] = -0.2
                    records["parallax_error"] = 0.1
                    records["radial_velocity"] = np.nan
                    if pixel == raw_pixel:
                        records["ra"] = original.ra.deg
                        records["pmra"] = 900
                    else:
                        records["ra"] = target.ra.deg + 0.4 / 3600
                fitsio.write(catalog.tile(pixel), records, extname="GAIAHPX")

            matches = catalog.candidates(target.ra.deg, target.dec.deg, epoch=2024.0)
            self.assertEqual(len(matches), 2)
            source_id = (int(raw_pixel) << 49) + 4096
            self.assertEqual(matches[0]["source_id"], source_id)
            self.assertEqual(catalog.source(source_id)["source_id"], source_id)
            self.assertAlmostEqual(matches[0]["propagated_sep_arcsec"], 0.0, places=6)
            self.assertAlmostEqual(matches[1]["raw_sep_arcsec"], 0.4, places=6)


if __name__ == "__main__":
    unittest.main()
