"""Sample and transform the frozen preferred DESI × Gaia cache for population figures."""
import argparse
from pathlib import Path
import json
from collections import Counter

import numpy as np
import pandas as pd

from .science_density import Dust, native
from .science_dynamics import Potentials, cartesian, observables

SEED = 20261204
ACCEPTED_RV = ("survey_single_coadd", "consistent_Gaia_DESI", "RRL_phase_model")
CACHE_FIELDS = """source_id targetid product_row ra dec pmra pmdec teff logg teff_err logg_err
phot_g_mean_mag bp_rp phot_bp_mean_flux_over_error phot_rp_mean_flux_over_error
phot_g_mean_flux_over_error phot_bp_rp_excess_factor""".split()


def permutation(ids, seed):
    """SplitMix64 finalizer. The odd multipliers and XOR shifts are bijective."""
    key = ids.astype(np.uint64) ^ np.uint64(seed)
    key = (key ^ (key >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
    key = (key ^ (key >> 27)) * np.uint64(0x94D049BB133111EB)
    return key ^ (key >> 31)


def cache_pairs(root):
    paths = sorted((root / "cache").glob("*/*.npz"))
    if not paths:
        raise FileNotFoundError(f"No preferred rows in {root / 'cache'}")
    expected = json.loads((root / "selection/complete.json").read_text())["shards"]
    if expected != len(paths):
        raise ValueError(f"Expected {expected} complete selection shards, got {len(paths)}")
    return [(p, root / "selection" / p.parent.name / p.name) for p in paths]


def eligible_rows(cache, sel):
    ids = cache["source_id"]
    rv, error, d = (sel[k] for k in ("adopt_rv", "adopt_erv", "base_d"))
    good = (ids > 0) & (cache["object_key"] == ids) & sel["strict"]
    good &= np.isin(sel["rv_status"], ACCEPTED_RV)
    good &= np.isfinite(rv) & np.isfinite(error) & (error > 0) & np.isfinite(d) & (d > 0)
    for key in ("ra", "dec", "pmra", "pmdec"):
        good &= np.isfinite(cache[key])
    return np.flatnonzero(good)


def sample(pairs, size, seed):
    """Keep exact lowest hashes over the eligible identities independent of shard order."""
    catalog = []
    rows = []
    eligible_by_production = Counter()
    cache_total = 0
    for index, (measurements, decisions) in enumerate(pairs):
        with np.load(measurements) as cache, np.load(decisions) as sel:
            ids = native(cache["source_id"])
            use = eligible_rows(cache, sel)
            cache_total += len(ids)
            eligible_by_production[measurements.parent.name] += len(use)
            catalog.append(ids[use])
            rows.append(np.column_stack((np.full(len(use), index, np.int32), use.astype(np.int32))))
    ids = np.concatenate(catalog)
    if len(np.unique(ids)) != len(ids):
        raise ValueError("Eligible Gaia IDs must be unique across preferred cache shards")
    if not len(ids):
        raise ValueError("No eligible references")
    n = min(size, len(ids))
    indices = np.argpartition(permutation(ids, seed), n - 1)[:n]
    chosen = np.concatenate(rows)[indices]
    chosen = chosen[np.lexsort((chosen[:, 1], chosen[:, 0]))]
    return chosen, dict(cache_rows=cache_total, eligible_unique=len(ids), sampled_unique=n,
                        eligible_by_production=dict(eligible_by_production), seed=seed)


def find_chemistry(index, ids):
    keys = index["source_id"]
    loc = np.searchsorted(keys, ids).clip(0, len(keys) - 1)
    return loc, keys[loc] == ids


def reference_frame(cache, sel, keep, production, dust, potential, iron):
    a = {k: native(cache[k][keep]) for k in CACHE_FIELDS}
    d = sel["base_d"][keep]
    rv = sel["adopt_rv"][keep]
    xyz, velocity = cartesian(a["ra"], a["dec"], a["pmra"], a["pmdec"], d, rv)
    q = observables(xyz, velocity)
    energy = potential.phi("v2", q["R"], q["z"]) + q["v"]**2 / 2
    pix = dust.pixels(a["ra"], a["dec"])
    ebv = dust.reddening(pix, d)
    col, g = a["bp_rp"], a["phot_g_mean_mag"]
    flux_excess = a["phot_bp_rp_excess_factor"]
    color_ok = (a["phot_bp_mean_flux_over_error"] > 5) & (a["phot_rp_mean_flux_over_error"] > 5)
    color_ok &= (a["phot_g_mean_flux_over_error"] > 10)
    color_ok &= (flux_excess > 1+.015*col**2) & (flux_excess < 1.3+.06*col**2)
    stellar_class = sel["stellar_class"][keep]
    # In the original frozen shards this domain is encoded in the class and RVS fields.
    template = np.char.startswith(stellar_class, "ordinary")
    template &= (a["teff"] > 4000) & (a["teff"] < 7000) & (a["logg"] > 0) & (a["logg"] < 5.4)
    template &= np.isfinite(a["teff_err"]) & (a["teff_err"] > 0)
    template &= np.isfinite(a["logg_err"]) & (a["logg_err"] > 0)
    fe = sel["calibrated_iron_feh"][keep]
    loc, match = find_chemistry(iron, a["source_id"])
    iron_err = iron["err"]
    chem_target = iron["targetid"]
    match &= (chem_target[loc] == a["targetid"])
    if np.any(np.isfinite(fe) & ~match):
        raise ValueError("A calibrated Iron entry has a different Gaia/TARGETID pair")
    return pd.DataFrame(dict(
        **a, production=production, parallax_corrected=sel["parallax_corrected"][keep],
        stellar_class=stellar_class, d_kpc=d, rv_kms=rv, rv_quality=sel["rv_status"][keep],
        rv_error_kms=sel["adopt_erv"][keep], ebv=ebv,
        intrinsic_bp_rp=np.where(color_ok, col-1.32*ebv, np.nan),
        absolute_g=g-10-5*np.log10(d)-2.55*ebv, kiel_valid=template,
        calibrated_feh=fe, feh_formal_err=np.where(np.isfinite(fe)&match, iron_err[loc], np.nan),
        vphi_kms=q["vphi"], vR_kms=q["vR"], vz_kms=velocity[:,2], vr_gc_kms=q["vr"],
        vt_gc_kms=q["vt"], Lz_kpc_kms=q["Lz"], energy_v2_kms2=energy))


def candidates(saved, native_replay, iron):
    """Carry the adopted report membership unchanged and join the existing Iron scale."""
    c = pd.read_csv(saved, dtype={"source_id": "int64", "targetids": str})
    direct = pd.read_csv(native_replay, dtype={"source_id": "int64", "targetid": "int64"})
    direct = direct[direct.production.eq("iron") & direct.association.eq(4)
                    & direct.success & direct.rvs_warn.eq(0) & direct.vrad_err.gt(0)]
    keys = pd.MultiIndex.from_frame(direct[["source_id", "targetid"]].drop_duplicates())
    original = c.calibrated_feh.notna().to_numpy()
    loc, found = find_chemistry(iron, c.source_id.to_numpy())
    eligible = found & pd.MultiIndex.from_arrays([c.source_id, iron["targetid"][loc]]).isin(keys)
    eligible &= c.current_class.str.startswith("ordinary", na=False).to_numpy() | original
    avail = iron["feh"][loc]
    if np.any(original & (~found | ~np.isclose(c.calibrated_feh, avail, equal_nan=False))):
        raise ValueError("Existing calibrated [Fe/H] differs from the frozen Iron cache")
    supported = eligible | original
    c["calibrated_feh"] = np.where(supported, avail, np.nan)
    c["feh_formal_err"] = np.where(supported, iron["err"][loc], np.nan)
    c["chemistry_source"] = np.where(supported, "Iron RVS calibrated cache", "unavailable")
    c["chemistry_targetid"] = np.where(supported, iron["targetid"][loc].astype(str), "")
    c["chemistry_production"] = np.where(supported, "iron", "")
    c["chemistry_quality"] = np.where(supported, "trusted calibration domain; error is formal", "no eligible calibrated measurement")
    c["feh_added"] = eligible & ~original
    c["kiel_valid"] = c.RVS_success & c.rvs_warn.eq(0) & ~c.template_edge
    renamed = dict(adopted_color050="intrinsic_bp_rp", adopted_MG50="absolute_g",
                   adopted_vphi50="vphi_kms", adopted_vR50="vR_kms", adopted_vz50="vz_kms",
                   adopted_vr50="vr_gc_kms", adopted_vt50="vt_gc_kms", adopted_Lz50="Lz_kpc_kms",
                   adopted_E50="energy_v2_kms2")
    out = c.rename(columns=renamed)
    cols = """source_id targetids production prior_HV_claim physical_status intrinsic_bp_rp absolute_g
    teff logg kiel_valid calibrated_feh chemistry_source chemistry_production chemistry_targetid
    chemistry_quality feh_formal_err feh_added vphi_kms vR_kms vz_kms vr_gc_kms vt_gc_kms
    Lz_kpc_kms energy_v2_kms2""".split()
    return out[cols]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--dust", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--size", type=int, default=1_000_000)
    args = parser.parse_args()
    if args.size < 1:
        parser.error("--size must be positive")
    args.output.mkdir(parents=True, exist_ok=True)
    with np.load(args.cache / "indices/iron_chem.npz") as f:
        iron = {key: f[key] for key in ("source_id", "targetid", "err", "feh")}
    c = candidates(args.report / "tables/candidate_catalogue_preliminary.csv",
                   args.report / "native_precision_replay.csv", iron)
    c.to_csv(args.output / "candidates.csv", index=False)
    pairs = cache_pairs(args.cache)
    chosen, metadata = sample(pairs, args.size, SEED)
    print(json.dumps(metadata), flush=True)
    dust = Dust(args.dust)
    potential = Potentials(args.cache / "potential_grid.npz")
    frames = []
    for index, (measurements, decisions) in enumerate(pairs):
        begin, end = np.searchsorted(chosen[:,0], [index, index + 1])
        if begin == end:
            continue
        with np.load(measurements) as cache, np.load(decisions) as sel:
            frames.append(reference_frame(cache, sel, chosen[begin:end,1],
                                          measurements.parent.name, dust, potential, iron))
    data = pd.concat(frames, ignore_index=True)
    if not data.source_id.is_unique or len(data) != metadata["sampled_unique"]:
        raise ValueError("Reference sample size or unique identity differs")
    data.to_parquet(args.output / "reference_sources.parquet", index=False)
    metadata.update(cache=str(args.cache), rv_status=list(ACCEPTED_RV),
                    sampled_by_production=data.production.value_counts().to_dict(),
                    candidate_chemistry_total=int(c.calibrated_feh.notna().sum()),
                    candidate_chemistry_added=int(c.feh_added.sum()))
    (args.output / "reference_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    main()
