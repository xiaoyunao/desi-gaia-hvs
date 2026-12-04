# Project plan

## Objective

Recover published DESI high-velocity stars with DESI DR1 and Gaia DR3. Use the
validated pipeline as a reference for Gaia DR4 and later DESI spectroscopy.

## Current execution

For the DR3 discussion, use the dedicated stellar-population and dynamical
figures with a random preferred-source DESI reference sample. The portable
densities and marker tables recreate the six square panels without the
Perlmutter reference catalogue. Use the same Iron calibration in both samples.

Use the frozen Gaia DR3 release and the dated internal report bundle for the
current Milky Way Working Group discussion. Keep the 6D evidence, RV-free
speed floors, and unresolved luminosity or systemic-RV scenarios in separate
tables. Preserve both the published total-speed comparison and the
controlled same-observation distance substitution. The presentation figures
can be recreated from the compact bundle using the standalone renderer.

Use the frozen high-quality DR3 core for sample analysis. Track individual
astrometric recovery sources in the dated physics ledger. Compare repeat RV,
phase-dependent spectra and luminosity scenarios before promoting a source.
The new source packages provide exact observation keys, uncertainties, native
resolution operators and an offline spectral replay. Priorities include
distance-calibration checks for RR Lyrae, informative Balmer and metal-line
coverage, and abundance calibrations for the stable core.

Use the two published ELM binaries as single-epoch RV contamination controls and the nearby DA as a distance control. Use the December 3 assessment for follow-up decisions. Carry competing luminosity and velocity models into subsequent comparisons.

The unified DR3 analysis has run on the preferred-source parent. The
private science handoff includes a source-level catalog, an exact-ID
index, diagnostics and a conditional origin analysis. The public
comparison data and method entry points are linked in the README.

- Deliver a compact, private GPT review ZIP with each analysis round, alongside direct GitHub links to that round’s publicly shareable files.
- Gaia DR4 was released on December 2. The December 3 Perlmutter check found
  DR3 in the existing COSMO and DESI shared catalog paths. Recheck those
  paths for DR4 before staging a separate project copy.
- Verify source identities and new astrometric calibrations against the
  formal DR4 data model before rebuilding the release-specific caches.
- Prioritize independent distance and luminosity-class measurements for
  the motion-dominated shortlist and additional independent-night RVs.
- Magnetic, composite and remnant spectra still require appropriate
  systemic-RV or atmosphere solutions. Preserve their separate status.
- Keep the 45 deferred literature items parked and retain the current
  result as a versioned benchmark for the subsequent release.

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
- [x] Run the new full stellar coadd parent, audit native RV epochs and
  compare DR3 and idealized DR4 precision on representative strata.
- [ ] Adapt to released DR4 and validate its cross-release association and
  solution-specific astrometry.

Acceptance requires a reason for every in-scope source. Catalog identity,
prefilter admission, and reproduction of published physical results are
independent checks. The DR4 adapter should reproduce this benchmark with DR3
inputs before DR4 comparisons are interpreted.
