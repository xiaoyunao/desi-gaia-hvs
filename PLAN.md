# Project plan

## Objective

Recover published DESI high-velocity stars with DESI DR1 and Gaia DR3. Use the
validated pipeline as a reference for Gaia DR4 and later DESI spectroscopy.

## Current execution

Run the full available mature stellar RVS parent against Gaia DR3. Use the
independent public Iron baseline, validate the preferred internal reduction,
and use earlier measurements to fill gaps. Freeze the kinematic and hot-star
branches before joining known-source IDs. Quantify new coverage, review
candidate distances and independent RV epochs, and run fixed-center DR4
uncertainty scenarios. Retain internal results in the private run directory
and the public DR1 benchmark in the public repository.

## Milestones

- [x] Validate the public DR1 MWS, SpecDis and Gaia mirror contracts on NERSC.
- [x] Scan the full public MWS VAC and retain literature coverage independently
  of the candidate selection.
- [x] Recover DESI-312 and DESI-HVS1 in the blind candidate scan. Locate the Bhat
  appendix sources in DR1, including a spectrum outside the MWS VAC.
- [x] Verify that all 18 Bhat HVS and BHB-HVS candidates enter the combined
  kinematic and hot-star follow-up queue.
- [x] Validate DR3 position propagation on a real sample and audit selected
  literature RVs and orbits.
- [x] Recover the original 12 plot examples with measurement provenance and
  uncertainties. Exercise the independent Gaia association adapter through
  the DR1 scan and on real Gaia DR2–DR3 high-motion controls.
- [x] Test alternate distance and velocity models on the follow-up targets,
  including a separate MIST/SED benchmark for DESI-312.
- [x] Count the located internal coadd and exposure products and compare
  actual exposure IDs across productions. Check the RVS gaps against the
  corresponding redshift and fibermap rows.
- [ ] Resolve products for tile-only reductions and calibrate the RV error
  floor by observing program and spectral type using repeated measurements.
- [x] Rerank the DR1 review pool with alternate distances and DESI–Gaia RV
  agreement. Check the frozen sample and the follow-up shortlist against
  available formal literature lists and SIMBAD bibliography.
- [x] Pilot a velocity-floor selection without an assumed line-of-sight RV.
  Verify the astrometric identity and compare alternative distances for its
  short list. Apply the orbit and local escape-speed checks to priority cases.
- [ ] Complete the still-missing publication table checks and validate
  the strongest candidates with star-type-appropriate spectroscopic models,
  interpretable distances, and independent RV epochs where available.
- [ ] Recover the complete Bhat high-velocity selection with independent
  hot-star spectrum and SED fits. Compare main-sequence and horizontal-branch
  distances and evaluate the missing-distance cases.
- [ ] Calibrate association scores and integrate joint distance and velocity
  uncertainties into the wide search. Test catalogue density effects and
  non-Gaia target coordinate provenance before large-scale rematching.
- [ ] Expand the literature benchmark to other samples with available object
  IDs and check newer DESI stellar products.
- [ ] Adapt to released DR4 and validate its cross-release association and
  solution-specific astrometry.

Acceptance requires a reason for every in-scope source. Catalog identity,
prefilter admission, and reproduction of published physical results are
independent checks. The DR4 adapter should reproduce this benchmark with DR3
inputs before DR4 comparisons are interpreted.
