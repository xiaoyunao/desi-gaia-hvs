"""Verify the manifest and scientific table relationships in a report bundle."""
import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


def fail(message):
    raise ValueError(message)


def verify_hashes(root):
    for line in (root / "SHA256SUMS.txt").read_text().splitlines():
        check, name = line.split("  ", 1)
        path = root / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != check:
            fail(f"Invalid digest for {name}")
    manifest = json.loads((root / "manifest.json").read_text())
    for item in manifest["files"]:
        if (root / item["path"]).stat().st_size != item["size_bytes"]:
            fail(f"Invalid size for {item['path']}")


def verify_science(root):
    def table(name):
        return pd.read_csv(root / "tables" / f"{name}.csv", dtype={"source_id":str,"targetids":str})

    audits = list((root / "tables").glob("candidate_audit_all*.csv"))
    if len(audits) != 1:
        fail("Expected one complete candidate audit table")
    audit = table(audits[0].stem)
    adopted = table("candidate_catalogue_preliminary")
    held = table("candidate_conditional_or_rejected")
    known = table("known_recovery")
    compared = table("known_velocity_comparison")
    counts = json.loads((root / "tables/sample_counts.json").read_text())
    if not audit.source_id.is_unique or not audit.source_id.str.fullmatch(r"[1-9][0-9]{15,19}").all():
        fail("Audit must contain unique exact Gaia IDs")
    if any(not re.fullmatch(r"-?[1-9][0-9]*", token)
           for group in audit.targetids.dropna() for token in group.split("|")):
        fail("A TARGETID has been rounded or invalidated")
    if (set(adopted.source_id) & set(held.source_id)
            or set(adopted.source_id) | set(held.source_id) != set(audit.source_id)):
        fail("Candidate classes do not partition the audited sources")
    rv_free = adopted.physical_status.eq("supported_5D_RV_conditional")
    if adopted.loc[rv_free, ["adopted_RV","adopted_v50"]].notna().any().any():
        fail("The RV-free table includes an adopted 6D velocity")
    if len(adopted) != counts["current"]["main"] or len(held) != counts["current"]["conditioned"]:
        fail("Candidate count mismatch")
    if len(audit) != counts["frozen"]["union"] or len(known) != counts["literature"]["registered"]:
        fail("Frozen or literature count mismatch")
    if int(known.entered_blind_screen.sum()) != counts["literature"]["entered_original_blind"]:
        fail("Literature blind-recovery count mismatch")
    if not (known.has_DESI_spectrum | ~known.has_RVS_product_row).all():
        fail("An RVS row lacks a spectrum association")
    speed = compared.published_v50.notna() & compared.current_v50.notna()
    if int(speed.sum()) != counts["literature"]["published_project_speed_pairs"]:
        fail("Published comparison count mismatch")
    tab = table("showcase_sources")
    for row in tab.itertuples():
        box = root / "plot_data" / f"source_{row.source_id}"
        with np.load(box / "joint_posterior.npz", allow_pickle=False) as z:
            sizes = {len(z[k]) for k in z.files}
            if len(sizes) != 1 or not np.isclose(z["weight"].sum(),1):
                fail(f"Joint draws are misaligned for {row.source_id}")
            if ("v" in z.files) != (row.physical_status == "supported_6D_preliminary"):
                fail(f"Joint velocity mismatches classification for {row.source_id}")
        with np.load(box / "spectrum_and_models.npz", allow_pickle=False) as z:
            for arm in ("B","R","Z"):
                n = len(z[f"{arm}_wave"])
                if any(len(z[f"{arm}_{k}"]) != n for k in ("ivar","flux","mask")):
                    fail(f"Native arrays are misaligned for {row.source_id}")
            good = z["used"]
            # Ensure uncertainty and residual are retained on the same accepted pixels.
            if not (np.all(z["ivar"][good] > 0) and np.all(np.isfinite(z["standardized_residual"][good]))):
                fail(f"Invalid fitted-pixel uncertainty for {row.source_id}")
    return len(tab)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    verify_hashes(args.root)
    n = verify_science(args.root)
    print(f"Verified manifest, candidate and recovery reconciliation, and {n} native spectrum/posterior bundles.")


if __name__ == "__main__":
    main()
