"""Build a DESI to Gaia association table from explicit target reference epochs."""

import argparse
import math
from pathlib import Path

from .catalog import GAIA_COLUMNS
from .gaia import GaiaDR3
from .recovery import dump_csv, read_csv

PAIR_FIELDS = (
    "source_id", "raw_sep_arcsec", "propagated_sep_arcsec", "have_pm", "perspective",
    "phot_g_mean_mag", "east_offset_mas", "north_offset_mas", "gaia_east_variance_mas2",
    "gaia_north_variance_mas2", "gaia_east_north_cov_mas2",
)


def associate(gaia, target, radius):
    metadata = {key: target.get(key, "") for key in (
        "production", "survey", "program", "TARGETID", "mws_row", "target_ra", "target_dec",
        "target_ref_epoch", "REF_CAT", "REF_ID", "source_id_dr3",
    )}
    metadata.update(gaia_release=gaia.release, prior_source_id_dr3=metadata.pop("source_id_dr3"),
                    source_id_dr4="", radius_arcsec=radius)
    epoch = float(target.get("target_ref_epoch") or "nan")
    ra = float(target.get("target_ra") or "nan")
    dec = float(target.get("target_dec") or "nan")
    candidates, matched = [], {}
    if not math.isfinite(epoch) or not 1800 < epoch < 2200:
        status = "unknown_epoch"
    elif not (math.isfinite(ra) and math.isfinite(dec) and -90 <= dec <= 90):
        status = "invalid_coordinates"
    else:
        candidates = gaia.candidates(ra, dec, epoch, radius_arcsec=radius, diagnostics=True)
        if not candidates:
            status = "no_match"
        elif len(candidates) > 1:
            status = "ambiguous"
        elif not candidates[0]["have_pm"]:
            status = "missing_motion"
        else:
            status = "unique"
            matched = gaia.source(candidates[0]["source_id"])
    record = {**metadata, "association_status": status, "n_alternatives": len(candidates)}
    record.update({key: matched.get(key) for key in GAIA_COLUMNS})
    return record, candidates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=Path, required=True)
    parser.add_argument("--gaia", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--radius-arcsec", type=float, default=1.0)
    args = parser.parse_args()
    if not 0 < args.radius_arcsec <= 10:
        parser.error("radius must be positive and at most 10 arcsec")
    gaia = GaiaDR3(args.gaia)
    matches, pairs = [], []
    for target in read_csv(args.targets):
        record, alternatives = associate(gaia, target, args.radius_arcsec)
        matches.append(record)
        for rank, candidate in enumerate(alternatives, 1):
            pairs.append({"target_row": len(matches) - 1, "TARGETID": record["TARGETID"],
                          "rank": rank, **candidate})
    args.output.mkdir(parents=True, exist_ok=True)
    dump_csv(args.output / "gaia_associations.csv", matches)
    dump_csv(args.output / "gaia_alternatives.csv", pairs, ("target_row", "TARGETID", "rank", *PAIR_FIELDS))


if __name__ == "__main__":
    main()
