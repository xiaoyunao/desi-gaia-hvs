# Project plan

## Objective

Recover published DESI high-velocity stars with DESI DR1 and Gaia DR3. Use the
validated pipeline as a reference for Gaia DR4 and later DESI spectroscopy.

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
- [ ] Recover the complete Bhat high-velocity selection with independent
  hot-star spectrum and SED fits. Compare main-sequence and horizontal-branch
  distances and evaluate the missing-distance cases.
- [ ] Add distance-parallax-PM joint sampling, velocity uncertainties in
  the search stage, and calibrated association scores.
- [ ] Expand the literature benchmark to other samples with available object
  IDs and check newer DESI stellar products.
- [ ] Adapt to released DR4 and validate its cross-release association and
  solution-specific astrometry.

Acceptance requires a reason for every in-scope source. Catalog identity,
prefilter admission, and reproduction of published physical results are
independent checks. The DR4 adapter should reproduce this benchmark with DR3
inputs before DR4 comparisons are interpreted.
