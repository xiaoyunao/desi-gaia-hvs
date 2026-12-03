"""Combine full-RVS scans and preserve product coverage and selection provenance."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import fitsio
import numpy as np

from .full_rvs import ASSOCIATION, BRANCHES, FLAGS, DIST_FIELDS, FIBER_FIELDS, GAIA_FIELDS, RV_FIELDS
from .catalog import read_columns
from .kinematics import phase_space
from .recovery import dump_csv, read_csv

PRODUCTIONS = ("matterhorn", "loa", "iron")
DISTANCE = {0: "missing", 1: "DR1_SpecDis", 2: "rvsdistnn_dist_mod", 3: "raw_parallax_snr_gt5"}
FOCUS = {4542764854325373824, 4449294580573894528, 2865098569206953984}


def yes(data, flag):
    return (data["flags"] & FLAGS[flag]) != 0


def anchor_ids(rows):
    """Normalize the positive TNULL retained in legacy missing-coordinate rows."""
    ids = rows["source_id"]
    return np.where((ids == 999999) & (rows["association"] == 1), 0, ids)


def physical_ids(rows):
    """Use a Gaia DR3 anchor when present, or exact TARGETID for unlinked rows."""
    ids = anchor_ids(rows)
    good = (ids > 0) & (rows["association"] != 6)
    return np.where(good, ids, -np.maximum(rows["targetid"], 0))


def counts(data, yes_rows):
    subset = data[yes_rows]
    sid = anchor_ids(subset)
    target = subset["targetid"]
    key = physical_ids(subset)
    return dict(rows=len(subset), unique_targetids=len(np.unique(target[target > 0])),
                unique_gaia_dr3=len(np.unique(sid[sid > 0])),
                unique_object_keys=len(np.unique(key[key != 0])),
                rows_without_object_key=np.count_nonzero(key == 0))


def staged(data, group):
    ids = anchor_ids(data)
    selections = {"all_coadds": np.ones(len(data), dtype=bool),
                  "positive_gaia_id": ids > 0,
                  "primary_with_gaia": yes(data, "primary") & (ids > 0)}
    selections.update({flag: yes(data, flag) for flag in FLAGS})
    selections.update({f"association_{name}": data["association"] == status
                       for status, name in ASSOCIATION.items()})
    selections["strict_6d_without_gaia_rv"] = yes(data, "strict_6d") & ~yes(data, "gaia_rv")
    selections["selected_any"] = data["branch"] > 0
    selections.update({name: (data["branch"] & bit) != 0 for name, bit in BRANCHES.items()})
    stage_bits = np.zeros(len(data), dtype=np.uint64)
    rows_without_key = physical_ids(data) == 0
    cutflow = []
    for i, (tag, mask) in enumerate(selections.items()):
        stage_bits[mask] |= np.uint64(1) << np.uint64(i)
        cutflow.append(dict(**group, stage=tag, rows=np.count_nonzero(mask),
                            rows_without_object_key=np.count_nonzero(mask & rows_without_key)))
    for field, values in (("unique_targetids", np.maximum(data["targetid"], 0)),
                          ("unique_gaia_dr3", np.maximum(ids, 0)),
                          ("unique_object_keys", physical_ids(data))):
        known = values != 0
        ids, inverse = np.unique(values[known], return_inverse=True)
        stages = np.zeros(len(ids), dtype=np.uint64)
        np.bitwise_or.at(stages, inverse, stage_bits[known])
        for i, count in enumerate(cutflow):
            count[field] = np.count_nonzero(stages & (np.uint64(1) << np.uint64(i)))
        if field == "unique_object_keys":
            distinct = np.zeros(len(ids), dtype=np.uint8)
            np.bitwise_or.at(distinct, inverse, data["branch"][known])
    row_counts = np.bincount(data["branch"], minlength=16)
    id_counts = np.bincount(distinct, minlength=16)
    intersections = [dict(**group, branch_bits=i, branches="|".join(
        name for name, bit in BRANCHES.items() if i & bit),
        rows=row_counts[i], unique_object_keys=id_counts[i]) for i in range(16)]
    return cutflow, intersections


def preferred(data, product):
    """Choose one coadd per object, with earlier-version fallback for missing good RV."""
    ids = physical_ids(data)
    good = (ids != 0)
    i = np.flatnonzero(good)
    priority = ~yes(data, "strict_rv")
    astrometry = data["association"] != 4
    order = np.lexsort((
        -np.nan_to_num(data["sn_r"][i], nan=-1), -data["n_exp"][i],
        ~yes(data, "primary")[i], product[i], astrometry[i], priority[i], ids[i],
    ))
    chosen = i[order]
    first = np.r_[True, ids[chosen[1:]] != ids[chosen[:-1]]] if len(chosen) else np.array([], bool)
    return chosen[first]


def coverage(data, cohort):
    good = yes(data, "strict_6d")
    no_gaia_rv = ~yes(data, "gaia_rv")
    groups = {"g": (data["g"], [0, 12, 14, 16, 17, 18, 19, 20, 21, 30]),
              "distance_kpc": (data["distance"], [0, 0.5, 1, 2, 4, 8, 16, 32, 64, np.inf]),
              "sky_nside16_nested": (data["sky_pixel"], np.arange(12 * 16**2 + 1))}
    rows = []
    for field, (values, edges) in groups.items():
        ns = [np.histogram(values[mask], bins=edges)[0] for mask in
              (np.ones(len(data), bool), good, good & no_gaia_rv)]
        for lo, hi, n, strict_6d, desi_only in zip(edges[:-1], edges[1:], *ns, strict=True):
            rows.append(dict(cohort=cohort, field=field, bin_left=lo, bin_right=hi,
                             unique_objects=n, strict_6d=strict_6d, desi_only_rv_6d=desi_only))
        orphans = (values < edges[0]) | (values > edges[-1]) | ~np.isfinite(values)
        rows.append(dict(cohort=cohort, field=field, bin_left="unknown", bin_right="unknown",
                         unique_objects=np.count_nonzero(orphans),
                         strict_6d=np.count_nonzero(orphans & good),
                         desi_only_rv_6d=np.count_nonzero(orphans & good & no_gaia_rv)))
    return rows


def as_record(row, production):
    output = dict(production=production)
    for name in row.dtype.names:
        value = row[name]
        output[name] = value.decode().strip() if isinstance(value, bytes) else value.item()
    output["source_id_dr3"] = output.pop("source_id")
    output["gaia_release"] = "Gaia DR3"
    output["association_status"] = ASSOCIATION[output["association"]]
    output["distance_source"] = DISTANCE[output["distance_model"]]
    return output


def candidate_subset(candidates, recommended_rows, production):
    recall = np.isin(candidates["source_id"], sorted(FOCUS))
    recommended = np.isin(candidates["product_row"], recommended_rows, kind="sort")
    clean_astrometry = (candidates["association"] == 4)
    normal = yes(candidates, "normal")
    no_gaia_rv = ~yes(candidates, "gaia_rv")
    size = len(candidates)
    labels = defaultdict(list)
    for i in np.flatnonzero(recall):
        labels[i].append("prior_priority")
    for branch, bit in BRANCHES.items():
        eligible = recommended & ((candidates["branch"] & bit) != 0)
        if branch == "sixd":
            scale = np.fmax(candidates["v_gc"], np.abs(candidates["vr_gc"]) + 100)
            d = candidates["distance"]
            with np.errstate(divide="ignore", invalid="ignore"):
                sigma = (candidates["distance_hi"] - candidates["distance_lo"]) / (2 * d)
            tangent_sigma = 4.74047 * np.hypot(
                d * np.hypot(candidates["pmra_error"], candidates["pmdec_error"]),
                d * np.hypot(candidates["pmra"], candidates["pmdec"]) * np.nan_to_num(sigma, nan=1),
            )
            score = scale - tangent_sigma - candidates["VRAD_ERR"]
        elif branch == "gsr":
            score = np.abs(candidates["v_gsr"]) - 2 * candidates["VRAD_ERR"]
        elif branch == "tangent":
            score = candidates["v_tan_floor"]
        else:
            score = np.abs(candidates["VRAD"]) - 2 * candidates["VRAD_ERR"]
        # Keep independent lanes for DESI-only RVs, the corroboration control, and review.
        reliable = (normal if branch == "sixd" else yes(candidates, "strict_rv") &
                    (candidates["RR_SPECTYPE"] == "STAR") & (candidates["SN_R"] >= 8))
        if branch == "tangent":
            reliable = clean_astrometry & (candidates["ruwe"] < 1.4)
        lanes = (("desi_only_rv", reliable & no_gaia_rv, 12),
                 ("gaia_rv_control", reliable & ~no_gaia_rv, 5),
                 ("review", ~reliable, 4))
        for lane, mask, quota in lanes:
            i = np.flatnonzero(eligible & mask & np.isfinite(score))
            i = i[np.argsort(-score[i], kind="stable")[:quota]]
            for j in i:
                labels[j].append(f"{branch}:{lane}")
    return [dict(as_record(candidates[i], production), recommended=bool(recommended[i]),
                 shortlist_reason="|".join(labels[i])) for i in range(size) if i in labels]


def merge_source_flags(views, out, recommended):
    cuts, intersections, inventory, footprints, increments, prioritized = [], [], [], [], [], []
    density, depth = [], []
    rbins, vbins = np.geomspace(.18, 150, 65), np.linspace(0, 1800, 91)
    iron = views["iron"]
    iron_keys = np.unique(physical_ids(iron))
    iron_i = preferred(iron, np.zeros(len(iron), np.uint8))
    iron_keys_selected = physical_ids(iron[iron_i])
    iron_nexp = iron["n_exp"][iron_i]
    ref_iron = np.unique(physical_ids(iron[yes(iron, "strict_6d")]))
    for version, data in views.items():
        path = out / version
        manifest = json.loads((path / "scan.json").read_text())
        label = dict(production=version, survey="all", program="all")
        c, x = staged(data, label)
        cuts.extend(c)
        intersections.extend(x)
        surveys, survey_idx = np.unique(data["survey"], return_inverse=True)
        programs, program_idx = np.unique(data["program"], return_inverse=True)
        group = survey_idx * len(programs) + program_idx
        group_sort = np.argsort(group, kind="stable")
        groups, first = np.unique(group[group_sort], return_index=True)
        for code, left, right in zip(groups, first, np.r_[first[1:], len(data)], strict=True):
            subset = data[group_sort[left:right]]
            i, j = divmod(code, len(programs))
            tags = dict(production=version, survey=surveys[i].decode().strip(),
                        program=programs[j].decode().strip())
            rowcount = counts(subset, np.ones(len(subset), dtype=bool))
            strict = counts(subset, yes(subset, "strict_rv"))
            inventory.append(dict(**tags, kind="coadd", filename=manifest["product"],
                                  distance_path=manifest["distance"], **rowcount,
                                  strict_rv_rows=strict["rows"],
                                  strict_rv_unique_gaia=strict["unique_gaia_dr3"],
                                  distance_rows=np.count_nonzero(yes(subset, "distance")),
                                  nn_distance_rows=np.count_nonzero(subset["distance_model"] == 2),
                                  strict_6d_rows=np.count_nonzero(yes(subset, "strict_6d")),
                                  spectra_outside_rvs_parent="unknown"))
        within = preferred(data, np.zeros(len(data), np.uint8))
        footprints.extend(coverage(data[within], version))
        if version != "iron":
            current = data[within]
            current_keys = physical_ids(current)
            pos = np.searchsorted(iron_keys_selected, current_keys)
            bounded = np.minimum(pos, len(iron_keys_selected)-1)
            same = (pos < len(iron_keys_selected)) & (iron_keys_selected[bounded] == current_keys)
            prior = iron_nexp[bounded]
            matched = same & (current_keys > 0) & (prior > 0) & (current["n_exp"] > 0)
            diff = current["n_exp"] - prior
            depth.append(dict(production=version, comparison="iron",
                              mapped_Gaia_sources=np.count_nonzero(same & (current_keys > 0)),
                              compared_coadd_NumExp=np.count_nonzero(matched),
                              higher_NumExp=np.count_nonzero(matched & (diff > 0)),
                              same_NumExp=np.count_nonzero(matched & (diff == 0)),
                              lower_NumExp=np.count_nonzero(matched & (diff < 0)),
                              scope="preferred_coadd_per_version_same_Gaia_DR3_ID"))
        chosen = data[recommended[version]]
        keys = physical_ids(chosen)
        baseline = np.isin(keys, iron_keys, kind="sort")
        baseline_6d = np.isin(keys, ref_iron, kind="sort")
        for stage, mask in (("chosen", np.ones(len(keys), bool)),
                            ("absent_from_iron_rvs_parent", ~baseline),
                            ("new_strict_6d_vs_iron", ~baseline_6d & yes(chosen, "strict_6d")),
                            ("new_strict_6d_DESI_only_RV_vs_iron", ~baseline_6d & yes(chosen, "strict_6d")
                             & ~yes(chosen, "gaia_rv"))):
            increments.append(dict(production=version, stage=stage, **counts(chosen, mask)))
            if stage in ("chosen", "new_strict_6d_vs_iron"):
                footprints.extend(coverage(chosen[mask], f"{version}:{stage}"))
        with fitsio.FITS(path / "candidates.fits") as fits:
            pool = fits["CANDIDATES"].read()
            controls = fits["LITERATURE_AUDIT"].read()
            missed_focus = controls[np.isin(controls["source_id"], sorted(FOCUS))
                                    & ~np.isin(controls["product_row"], pool["product_row"], kind="sort")]
            prioritized.extend(candidate_subset(np.concatenate((pool, missed_focus)), recommended[version], version))
            selected_rows = np.isin(pool["product_row"], recommended[version], kind="sort")
            for label_, keep in (("normal_recommended", selected_rows & yes(pool, "normal")),
                                 ("all_recommended", selected_rows)):
                grid, _, _ = np.histogram2d(pool["r_gc"][keep], pool["v_gc"][keep], bins=(rbins, vbins))
                for i, j in np.argwhere(grid > 0):
                    density.append(dict(production=version, population=label_, r_lo_kpc=rbins[i],
                                        r_hi_kpc=rbins[i+1], v_lo_kms=vbins[j], v_hi_kms=vbins[j+1],
                                        coadds=int(grid[i,j])))
    dump_csv(out / "velocity_density.csv", density)
    dump_csv(out / "source_coadd_depth_vs_iron.csv", depth)
    dump_csv(out / "cutflow.csv", cuts)
    dump_csv(out / "branch_intersections.csv", intersections)
    dump_csv(out / "internal_rvs_inventory.csv", inventory)
    dump_csv(out / "coverage_bins.csv", footprints)
    dump_csv(out / "source_increment_vs_iron.csv", increments)
    dump_csv(out / "priority_candidates.csv", prioritized)
    return prioritized


def representative_rows(views, selections, out):
    rng = np.random.default_rng(712)
    records = []
    mag_edges = (0, 15, 17, 18, 19, 20, 30)
    dist_edges = (0, 1, 2, 4, 8, 16, np.inf)
    for version, rows in views.items():
        i = selections[version]
        subset = rows[i]
        good = yes(subset, "strict_6d")
        # Fixed-size stratification before looking at velocities, with Gaia-RV coverage retained.
        h = np.searchsorted(mag_edges, subset["g"], side="right")
        k = np.searchsorted(dist_edges, subset["distance"], side="right")
        missing_rv = ~yes(subset, "gaia_rv")
        group = (h * 7 + k) * 2 + missing_rv
        valid = np.flatnonzero(good & (h > 0) & (h < 7) & (k > 0) & (k < 7))
        order = valid[np.argsort(group[valid], kind="stable")]
        code, start = np.unique(group[order], return_index=True)
        chosen = {}
        for c, a, b in zip(code, start, np.r_[start[1:], len(order)], strict=True):
            picks = rng.choice(order[a:b], min(b - a, 8), replace=False)
            chosen.update((int(i[j]), (int(c), b - a)) for j in picks)
        if not chosen:
            continue
        ids = np.array(sorted(chosen))
        manifest = json.loads((out / version / "scan.json").read_text())
        with fitsio.FITS(manifest["product"]) as fits:
            rv = read_columns(fits["RVTAB"], RV_FIELDS, ids)
            gaia = read_columns(fits["GAIA"], GAIA_FIELDS, ids)
            fiber = read_columns(fits["FIBERMAP"], FIBER_FIELDS, ids)
        distance = {}
        if version != "iron":
            with fitsio.FITS(manifest["distance"]) as fits:
                distance = read_columns(fits[1], DIST_FIELDS[1:], ids)
        for j, row_id in enumerate(ids):
            parent = rows[row_id]
            strata, population = chosen[row_id]
            rec = dict(production=version, product_row=row_id, stratum_code=strata,
                       stratum_n_objects=population, shortlist_reason="representative_parent",
                       source_id_dr3=gaia["source_id"][j], distance=parent["distance"],
                       distance_model=parent["distance_model"], flags=parent["flags"],
                       branch=parent["branch"], association=parent["association"])
            for data in (rv, {k: v for k, v in gaia.items() if k != "source_id"},
                         {f"fiber_{k}": v for k, v in fiber.items() if k != "TARGETID"}, distance):
                rec.update({k: val[j].item() for k, val in data.items()})
            records.append(rec)
    dump_csv(out / "dr4_parent_strata.csv", records)


def audit_recovery(views, out, known_path, prioritized):
    index = defaultdict(list)
    references = read_csv(out / "reference_index.csv")
    link = out / "literature_dr2_dr3_neighbours.csv"
    by_dr2, by_dr3 = defaultdict(set), defaultdict(set)
    if link.exists():
        for row in read_csv(link):
            a, b = int(row["dr2_source_id"]), int(row["dr3_source_id"])
            by_dr2[a].add(b)
            by_dr3[b].add(a)
    for row in references:
        catalog_id = int(row["catalog_source_id"])
        if row["gaia_release"] == "DR3":
            index[catalog_id].append(dict(row, identity="exact_DR3_ID"))
        else:
            links = by_dr2[catalog_id]
            for sid in links:
                identity = ("unique_DR2_DR3_neighbourhood" if len(links) == len(by_dr3[sid]) == 1
                            else "ambiguous_DR2_DR3_neighbourhood")
                index[sid].append(dict(row, identity=identity))
            if not links:
                index[0].append(dict(row, identity="DR2_DR3_link_not_resolved"))
    baseline = {int(row["source_id"]): row for row in read_csv(known_path)}
    for sid, record in baseline.items():
        if sid not in index:
            index[sid].append(dict(reference=record["label"], reference_url=record["reference"],
                                   table="project named benchmark", row=record["label"], gaia_release="DR3",
                                   catalog_source_id=sid, prior_status=record["category"], details="",
                                   identity="exact_DR3_ID"))
    matched = defaultdict(list)
    parent_audit = defaultdict(list)
    ids = np.array([sid for sid in index if sid > 0], dtype=np.int64)
    for version, array in views.items():
        i = np.flatnonzero(np.isin(array["source_id"], ids, kind="sort"))
        for j in i:
            parent = array[j]
            parent_audit[(int(parent["source_id"]), version)].append(parent)
        with fitsio.FITS(out / version / "candidates.fits") as fits:
            details = fits["LITERATURE_AUDIT"].read()
            candidates = fits["CANDIDATES"].read()
            extras = candidates[np.isin(candidates["source_id"], ids, kind="sort") &
                                ~np.isin(candidates["product_row"], details["product_row"], kind="sort")]
            for row in np.concatenate((details, extras)):
                if int(row["source_id"]) in index:
                    matched[int(row["source_id"])].append(as_record(row, version))
    results = []
    for sid, items in sorted(index.items()):
        b = baseline.get(sid, {})
        rows = matched.get(sid, [])
        for item in items:
            lit = dict(item, source_id_dr3=sid, baseline_class=b.get("category", ""),
                       baseline_label=b.get("label", ""),
                       split="development" if b else "external",
                       geometry_in_footprint="unknown")
            for version in views:
                by_version = [row for row in rows if row["production"] == version]
                best = max(by_version, default=None, key=lambda r: (
                    bool(r["flags"] & FLAGS["strict_rv"]), r["association"] == 4, r["PRIMARY"], r["SN_R"]))
                parent = parent_audit.get((sid, version), [])
                bits = int(np.bitwise_or.reduce([r["branch"] for r in parent])) if parent else 0
                spectrum = ("yes_coadd_in_RVS_product" if parent else
                            "yes_public_DR1_native_spectrum" if version == "iron" and b.get("label") == "Bhat-26"
                            else "unknown")
                record = dict(lit, production=version, spectrum_status=spectrum,
                              rvs_rows=len(parent) if sid else "unknown",
                              any_strict_rvs=any(r["flags"] & FLAGS["strict_rv"] for r in parent) if sid else "unknown",
                              any_propagated_gaia_anchor=any(r["association"] == 4 for r in parent) if sid else "unknown",
                              any_branch_mask=bits if sid else "unknown", physical_claim_status="not_evaluated")
                if spectrum.startswith("yes_"):
                    record["geometry_in_footprint"] = "yes_observed_spectrum"
                if best:
                    record.update({key: best[key] for key in (
                        "TARGETID", "product_row", "distance_source", "distance", "v_gc", "vr_gc",
                        "v_gsr", "r_gc", "VRAD", "VRAD_ERR", "RVS_WARN", "TEFF", "LOGG")})
                if b:
                    record.update(paper_distance_kpc=b["paper_distance_kpc"],
                                  paper_rv_kms=b["paper_rv_kms"], paper_vgc_kms=b["paper_speed_kms"],
                                  public_iron_vgc_paper_dist=b["speed_at_paper_distance_mws_rv_kms"])
                    if best and b["paper_distance_kpc"]:
                        values = [best[k] for k in ("ra", "dec", "pmra", "pmdec")]
                        dist = float(b["paper_distance_kpc"])
                        if dist > 0 and np.all(np.isfinite([*values, best["VRAD"]])):
                            x, v = phase_space(*values, dist, best["VRAD"])
                            record["v_gc_at_paper_dist_kms"] = np.linalg.norm(v)
                            record["r_gc_at_paper_dist_kpc"] = np.linalg.norm(x)
                            if b.get("label") == "DESI-312":
                                x, v = phase_space(*values, 3.27, best["VRAD"])
                                record["v_gc_at_desi312_table4_MIST_SED_3p27kpc_kms"] = np.linalg.norm(v)
                results.append(record)
    dump_csv(out / "known_source_recovery.csv", results)
    matches = []
    for row in prioritized:
        for prior in index.get(row["source_id_dr3"], []):
            matches.append(dict(source_id_dr3=row["source_id_dr3"], **prior))
    dump_csv(out / "priority_literature_matches.csv", matches,
             ("source_id_dr3", "identity", *references[0].keys()))


def recommended_union(out):
    rows = []
    hist = np.zeros(16,dtype=np.int64)
    totals = defaultdict(int)
    with np.load(out / "recommended_product_rows.npz") as selected:
        for version in PRODUCTIONS:
            parent = np.load(out / version / "parent.npy", mmap_mode="r")
            chosen = parent[selected[version]]
            hist += np.bincount(chosen["branch"], minlength=16)
            for flag in FLAGS:
                totals[flag] += np.count_nonzero(yes(chosen,flag))
            totals["all_object_keys"] += len(chosen)
            totals["positive_Gaia_DR3_ID"] += np.count_nonzero(physical_ids(chosen) > 0)
            totals["selected_any"] += np.count_nonzero(chosen["branch"])
            totals["strict_6d_without_gaia_rv"] += np.count_nonzero(
                yes(chosen,"strict_6d") & ~yes(chosen,"gaia_rv"))
            for label, bit in BRANCHES.items():
                totals[label] += np.count_nonzero(chosen["branch"] & bit)
            for status, label in ASSOCIATION.items():
                totals[f"association_{label}"] += np.count_nonzero(chosen["association"]==status)
    for stage, count in totals.items():
        rows.append(dict(scope="preferred_coadd_per_object_key",stage=stage,unique_object_keys=count))
    dump_csv(out / "recommended_cutflow.csv",rows)
    dump_csv(out / "recommended_branch_intersections.csv",[
        dict(branch_bits=i,branches="|".join(name for name, bit in BRANCHES.items() if i & bit),
             unique_object_keys=n) for i,n in enumerate(hist)
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path)
    parser.add_argument("--baseline", required=True, type=Path)
    parser.add_argument("--test", action="store_true")
    args = parser.parse_args()
    out = args.run
    views = {}
    for version in PRODUCTIONS:
        metadata = json.loads((out / version / "scan.json").read_text())
        if metadata["smoke"] and not args.test:
            parser.error(f"{version} contains a smoke test")
        views[version] = np.load(out / version / "parent.npy", mmap_mode="r")
        if len(views[version]) != metadata["rows"]:
            raise ValueError(f"Incomplete parent for {version}")
    data = np.concatenate(list(views.values()))
    product = np.concatenate([np.full(len(rows), k, np.uint8)
                              for k, rows in enumerate(views.values())])
    chosen = preferred(data, product)
    boundaries = np.cumsum([0, *(len(rows) for rows in views.values())])
    selections = {p: chosen[product[chosen] == i] - boundaries[i] for i, p in enumerate(views)}
    np.savez(out / "recommended_product_rows.npz", **selections)
    del data, product, chosen
    recommended_union(out)
    priorities = merge_source_flags(views, out, selections)
    audit_recovery(views, out, args.baseline, priorities)
    representative_rows(views, selections, out)
    print("Priority rows", len(priorities), flush=True)


if __name__ == "__main__":
    main()
