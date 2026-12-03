"""Recompute the public ELM kinematic controls from the published Gaia-band tracks."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from hvs.elm import read_da_tracks, sample_binary
from hvs.science_dynamics import cartesian
from hvs.science_posterior import conditional
from hvs.velocity_limits import transverse_lower_bound


def run(inputs, directory):
    columns, tracks = read_da_tracks(directory)
    for row in pd.read_csv(inputs).itertuples(index=False):
        rng = np.random.default_rng(row.source_id % 2**32)
        for floor in (0.1, 0.2):
            s = sample_binary(row, columns, tracks, floor, rng)
            d = s["d"]
            a, b, c, e, f = conditional(row._asdict())
            z1, z2 = rng.normal(size=(2, len(d)))
            dp = 1 / d - row.pi_corr
            u = row.pmra + a*dp + c*z1
            v = row.pmdec + b*dp + e*z1 + f*z2
            ra, dec = np.full(len(d), row.ra), np.full(len(d), row.dec)
            _, vel = cartesian(ra, dec, u, v, d, s["rv"])
            _, vt, _ = transverse_lower_bound(ra, dec, u, v, d)
            yield dict(source_id=row.source_id, alias=row.alias, logg_floor=floor,
                       d50=np.median(d), rv50=np.median(s["rv"]),
                       floor50=np.median(vt), v50=np.median(np.linalg.norm(vel, axis=1)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tracks", type=Path)
    parser.add_argument("--inputs", default="results/dr3-public-science/ELM_inputs.csv")
    args = parser.parse_args()
    print(pd.DataFrame(run(args.inputs, args.tracks)).to_csv(index=False), end="")
