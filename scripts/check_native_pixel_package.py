"""Check per-source DESI pixel arrays in an extracted review package."""

import argparse
import csv
from pathlib import Path

import numpy as np


def exact_id(value, name, allow_zero=False):
    number = int(value)
    if str(number) != value or number < int(not allow_zero) or number >= 2**63:
        raise ValueError(f"Invalid integer {name}: {value!r}")
    return number


def check(root):
    """Validate coordinates, inverse variance, mask, and LSF alignment for every arm."""
    entries = set()
    with (root / "pixel_manifest.csv").open(newline="") as manifest:
        for row in csv.DictReader(manifest):
            source = exact_id(row["source_id"], "source_id")
            target = exact_id(row["targetid"], "targetid")
            expid = exact_id(row["expid"], "expid", allow_zero=True)
            name = row["pixels"]
            if Path(name).name != name or not name.startswith(f"{source}_"):
                raise ValueError(f"Pixel filename disagrees with source {source}")
            key = source, target, expid, name
            if key in entries:
                raise ValueError(f"Duplicate manifest entry {key}")
            entries.add(key)
            with np.load(root / "pixels" / name, allow_pickle=False) as pixels:
                for arm in "BRZ":
                    x = pixels[f"{arm}_wave"]
                    flux = pixels[f"{arm}_flux"]
                    ivar = pixels[f"{arm}_ivar"]
                    mask = pixels[f"{arm}_mask"]
                    resolution = pixels[f"{arm}_resolution"]
                    if x.ndim != 1 or not np.all(np.isfinite(x)) or not np.all(np.diff(x) > 0):
                        raise ValueError(f"Invalid {arm} wavelength in {name}")
                    if x.shape != flux.shape or x.shape != ivar.shape or x.shape != mask.shape:
                        raise ValueError(f"Unaligned {arm} pixels in {name}")
                    if mask.dtype.kind not in "ui" or (ivar < 0).any():
                        raise ValueError(f"Invalid {arm} mask or inverse variance in {name}")
                    if resolution.ndim != 2 or resolution.shape[1] != x.size or resolution.shape[0] % 2 != 1:
                        raise ValueError(f"Unaligned {arm} resolution diagonals in {name}")
    if not entries:
        raise ValueError("Pixel manifest is empty")
    return len(entries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    print(f"Checked {check(args.root)} native spectral records")
