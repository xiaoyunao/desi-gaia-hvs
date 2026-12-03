"""Keep catalog orbit columns tied to their integration and stellar models."""


def reconcile_refined_orbits(catalog, integrations, step_myr=0.1):
    """Replace every summary for recomputed stars, including undefined crossings.

    The input catalog is indexed by source_id. Integration rows represent a
    stellar model and a potential. Ranges span model medians, not pooled draws.
    """
    selected = integrations.loc[integrations.step_Myr == step_myr].copy()
    if selected.empty:
        raise ValueError("No integrations at the requested step")
    if selected.duplicated(["source_id", "phase", "equal_binary", "potential"]).any():
        raise ValueError("Duplicate model and potential at selected step")
    selected["failed"] = selected.draws - selected.valid
    grouped = selected.groupby("source_id")
    updated = grouped.agg(
        first_disk_R50_min=("cross_R50", "min"), first_disk_R50_max=("cross_R50", "max"),
        cross_time50_min=("cross_Myr50", "min"), cross_time50_max=("cross_Myr50", "max"),
        disk_rel50_min=("disk_relative_kms50", "min"), disk_rel50_max=("disk_relative_kms50", "max"),
        closest50_min=("closest_kpc50", "min"), first_central_fraction_max=("p_first_cross_1kpc", "max"),
        endpoint_fraction_max=("endpoint_fraction", "max"), orbit_models=("potential", "size"),
        orbit_failed_draws=("failed", "sum"),
    )
    if not updated.index.isin(catalog.index).all() or not catalog.index.is_unique:
        raise ValueError("Source keys differ between orbit products")
    result = catalog.copy()
    for col in updated:
        if "legacy_" + col not in result:
            result["legacy_" + col] = result[col]
        result.loc[updated.index, col] = updated[col]
    result.loc[updated.index, "orbit_basis"] = (
        f"physical phases; single/equal-light; rho=0; chi2<=25, delta<=9; "
        f"Gala v1/v2/McMillan17; {step_myr:g} Myr step"
    )
    return result
