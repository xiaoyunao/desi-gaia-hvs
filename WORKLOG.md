# Work log

## 2026-12-04

- Removed reference sample counts from the population figure legends and
  kept the counts in the table. Regenerated and checked all eight figures
  and rebuilt the private archive.

- Built the DR3 population figure reference from the frozen preferred-source
  caches on Perlmutter. Used a stable seeded hash across eligible Gaia IDs,
  applied the cached distance and RV decisions, and evaluated the shared Gala
  v2 energy and CMD quantities for the sample. Reused the matched Iron
  calibration with exact Gaia and DESI keys. The first run found that the
  historical shards encode the template domain in the stellar class and RVS
  fields. Updated the reader and reran on CPU compute resources.
- Added `hvs/population_reference.py`, `scripts/plot_dr3_population.py` and
  the shared style. Checked order-independent sampling, source membership,
  per-panel bin counts, PDF renders, and offline redraw. The sample and
  presentation artifacts are in the internal handoff.

## 2026-12-03

- Reconciled a frozen Gaia DR3 reporting cohort with its native RVS rows,
  including separate states for spectrum coverage, successful fits and original
  blind selection. Replayed targeted epoch-aware literature associations and
  checked full machine-readable velocity tables. Ran luminosity, RR Lyrae,
  APOGEE native-LSF and revised orbit calculations on the targeted evidence.
  Added standalone report plotting and archive verification under `scripts/`.
  The internal analysis tables, figures, model assumptions and literature
  limitations are in the dated private handoff. Validation used an offline
  redraw, PDF rendering, exact identifier checks and `pytest -q tests`.
  Further work depends on independent RVs, luminosity diagnostics and a few
  outstanding literature tables.

- Indexed the existing epoch observations for the astrometric recovery queue
  and extracted native flux, uncertainty, masks and resolution for priority
  sources on Perlmutter. Ran conditional spectral, pulsation, photometric and
  orbit fits and reconciled additional public catalogue claims. Added
  `scripts/check_native_pixel_package.py` to validate portable source
  exports. Verified the package arrays and ran `pytest -q tests`.
  The private report preserves external-RV and luminosity ambiguities, plus
  the exact remaining literature coverage gaps.

- Added RV-independent geometric screening and posterior replay in
  `hvs/astrometric_rescue.py`. Decoded FITS integer nulls before object-key
  selection in catalog, internal, summary and science-cache readers. Replayed
  preferred and any-coadd decisions on Perlmutter, compared exact keys,
  tested the boundary objects, and produced private catalogues, scope evidence
  and six source packets. Validated with compilation and `pytest -q tests`.
  Remaining science uncertainties concern systemic velocities and distance
  calibrations. Use the private review sheets to record adjudication.

- Added linear-metallicity RR Lyrae distances with calibration covariance in
  `hvs/rrl_distance.py` and independent-night constant-RV inference with a
  shared nightly error floor in `hvs/rv_nights.py`. Validated the analytic
  errors, one-night case, and replayed the nightly and systemic measurements.
  The private DR3 handoff packages the source review, alternative distances,
  spectra and held-out halo comparison. Next review competing luminosity
  classes and test the halo tail on independent controls.

- Corrected two known ELM binary velocities using published systemic measurements and the LPCODE Gaia-band tracks. Added explicit gamma conventions, source inputs, distance-only comparison and current DA statuses in `results/dr3-public-science/`. Verified the public medians with `scripts/recompute_elm.py` on the authors’ tracks. Retain the low-mass boundary on the J1436 distance.
- Fixed the catalog orbit aggregation in `hvs/orbit_summary.py`. Regenerated summaries from the integration used for each source, preserved historical values, and checked the recomputed minima/maxima against the supplied reconciliation. The dated private handoff includes source decisions, repeat-visit RVs, class-dependent kinematics and the inputs behind the diagnostics. Next use the named controls for recovery and the private shortlist for follow-up.

- Checked Gaia DR4 availability on Perlmutter after ESA's December 2 release.
  Used read-only `ls` and `find` listings over the COSMO Gaia and HATS
  directories, DESI external and target catalogs, DESI
  MWS shared directories, and the HVS scratch workspace. The main Gaia and
  HATS directories still top out at DR3. DESI's external Gaia path points to
  COSMO. No DR4 copy was found in the checked locations. Other users' scratch
  and restricted project directories remain unverified. Next check these
  shared locations again before staging a project copy.

## 2026-12-02

- Added the solar-reflex-corrected speed floor and threshold-interval solver in `hvs/velocity_limits.py`. Refit Balmer line groups in public coadds and exposures and compared hydrogen cooling-sequence distances for the three sources with informative shifts in both arms. The public evidence tables are in `results/dr3-public-science/`.
- Verified that the minimizing RV reproduces the direct Cartesian speed in all DA draws. Keep surface gravity, possible binary RVs and cooling-grid boundaries explicit in follow-up.

## 2026-12-01

- Recorded the owner's standing handoff preference. Supply a compact GPT
  review ZIP each round and publish the individually shareable files on
  GitHub. Matterhorn/Loa results remain internal. Verified that the current
  local essential ZIP contains the report, evidence and benchmark tables.

- Added a durable GitHub result index and a tracked destination for future
  review files. Each release should provide the individual reports, figures,
  code and small tables with direct links. Survey inputs and bulk tables
  remain on NERSC. Checked the index targets against the tracked files.

- Ran the science selection, independent Gaia neighbor search, exposure
  deduplication, joint distance/motion sampling, class-specific spectrum
  and SED checks and two-potential orbit integrations on Perlmutter.
  The published-source release includes the full remnant control lists
  and the public DA velocity comparison. The internal catalog, density
  grids, spectral review, orbit summaries and run entry scripts reside
  in the dated private handoff. Reconciled all panel bins against their
  parent totals. Verified integer source keys, exposure independence,
  conditional crossing accounting and fitted-model coverage.
- Resolved two recovery issues. A permissive hot-star spectrum route
  was needed to retain the public benchmark when ordinary template
  optimization flags fail. A separate transverse-velocity pass retains
  stars without a usable ordinary RV. Both routes record the reason for
  follow-up. Recovered nullable neighbor identifiers from the original
  integer association product when assembling the portable index.
- Validation used Python compilation, pytest, actual native DESI coadds,
  both Gala potentials and a rerender of the scientific figures. The
  next observations are independent distance constraints and repeat
  velocities for the internal shortlist.


- Started the unified science run from the frozen preferred rows.
  Recovered the two input documents and rebuilt the published 20-object
  remnant and 92-object search control tables from El-Badry et al. Table 2
  and Table 4. Verified the Swan main, exposure, classification, atmosphere
  and supplementary RV downloads against the author's archive checksums.
- Added resumable preferred-row and Gaia per-source extinction readers.
  Verified the sign of angular momentum on a prograde circular orbit and
  the potential grid against direct Gala evaluations at 10,000 positions
  (maximum fractional potential difference below 0.00008). Next join the
  survey products and run the full selection, posterior and orbit stages.

## 2026-11-30

- Completed the full RVS coadd scan, per-object merge, release-aware
  literature census, exposure checks, and DR4 uncertainty scenarios.
  Documented the narrower current Bhat recovery gate using individual
  optimizer flags, and preserved the public Iron results and plots on
  GitHub. Retained the full internal evidence and figures in the private
  run workspace. Nonstellar classifications, RV-grid-edge cases and
  distance-modulus plateaus now retain their screening evidence without
  being interpreted as physical stellar posteriors. Independent special
  star fits and the actual DR4 release remain the next scientific steps.

- Implemented full-parent streaming, coadd preference, exposure-level
  deduplication, external literature recovery, and paired DR3/DR4 posterior
  scenarios. Validated 400 phase-space sightlines against the Astropy
  transform, checked covariance scaling on a real public DR1 object, and
  completed the 2,000-row-per-product Perlmutter smoke test. Full run outputs
  are in a separate private workspace.

- Corrected the 48-target public Iron coadd audit from its native pixel RVS
  records and verified the counts against the per-program coverage table.
  The 48 target pairs have 49 coadds that meet the audit's strict RV criteria.
  Documented the DR1 parent and clean six-dimensional stages. Started
  the separate full-RVS run with the public Iron baseline and mature
  internal products on NERSC.

- Published the original 12 examples, the enriched 12-row CSV, the DR1
  benchmark outputs, and second-round tables and figures from public
  input data. Added a results index with direct file links and validated
  the candidate IDs and the scopes of the exported CSV files.

- Verified native-pixel spectra for the shortlist and recovered a diagnostic
  B/Z-arm fit for the benchmark spectrum with a red-amplifier flag. Checked
  the row-aligned Matterhorn preliminary distance product for the tangential
  shortlist and revised the follow-up priority after comparing it with the
  public distance models. Backed up the updated figures and measurements.

- Completed the Matterhorn exposure-product inventory and compared exact
  exposure IDs between reductions. Checked the Nevis tiles, documented
  the spectra and RVS status of the two benchmark gaps, and backed up the
  per-source evidence and orbit draws outside the public repository.

- Added a tangential selection to `hvs.science_shortlist`. The velocity
  minimum can be evaluated analytically over the line-of-sight speed and
  each Gaia distance interval. Recovered the Gaia counterparts of all 15
  tangential targets, inspected existing RVs and ran posterior orbit checks
  for three of them. Measured independent spectral-line locations and
  retained the distinction between a fit to an existing exposure and a new
  epoch. Scientific results and measurement tables are stored in the private
  results directory.

- Formed a large review pool with a separate GSR RV entry and retrieved
  Bailer-Jones distance brackets. Updated `hvs/science_shortlist.py` to
  rank stars with consistent independent Gaia RVs ahead of extreme but
  uncorroborated DESI measurements. Rechecked the shortlisted identities
  with the independent Gaia adapter and audited candidate tables and SIMBAD
  aliases. Full checks of some literature samples remain open.
- Counted both internal coadd products and the Loa exposure collection on
  compute nodes. Validated the association of post-DR1 coadd rows from the
  pilot sample and compared alternative distances. The candidate-level
  RV and catalogue outputs are in the ignored results directory.

- Recovered the original 12 plot examples from the scan and its frozen
  interval table in Slurm job 62275570. Joined the exact FITS measurement
  rows in `hvs/review.py` and verified their source IDs, target IDs and order.
- Added the independent association and scan input in `hvs/association.py`,
  `hvs/gaia.py`, `hvs/catalog.py` and `hvs/scan.py`. Jobs 62275674 and 62275849
  recovered the same Gaia identity and selection for 48 DR1 review targets.
  Job 62275890 recovered all seven real Gaia DR2–DR3 controls with raw
  offsets of 1.11–3.45 arcsec. Ran `python3 -m unittest discover -s tests`.
- Compared DR1 SpecDis, Bailer-Jones distances and Gaia parallax/PM models
  in `hvs/distance_review.py`. Recomputed the DESI-312 orbit control with
  the published Table 4 MIST/SED distance as a separate branch. Candidate
  identities, measurement extracts and figures are backed up outside Git.
- Added `hvs/internal_rvs.py` and used the Slurm metadata and coadd jobs to
  verify the internal input format and RV inventory procedure. Continue the
  exposure and distance-product checks and record private paths in the local
  run results. The shortlist and published candidate table checks remain
  follow-up inputs, with independent spectrum and SED fits still needed.

- Propagated the distance, Gaia proper-motion and DESI radial-velocity
  uncertainties for 52 comparison objects and 12 DR1 candidates in Slurm
  jobs 62269970 and 62270091. Added asymmetric 16th–84th percentile bars,
  equal axes from 0 to 1400 km/s, and overflow arrows to the comparison.
  Replaced the candidate strip with individual and pooled velocity densities.
  Checked the PNG, vector PDF, interval table and derived candidate draws.

- Enlarged the markers, Arial labels and plot strokes in the 136 mm velocity
  figure. Renamed the lower group to `DR1 candidate`. Regenerated and
  inspected the PNG and vector PDF with the existing benchmark inputs.

- Audited the 13 Bhat objects outside both screening branches. Slurm job
  62269238 confirmed that five had median arm S/N below 10. Seven other
  MWS matches missed the color and temperature entry conditions. Bhat-26
  has a DR1 spectrum outside the MWS VAC.
- Restyled the velocity figure using the Nature figure guidelines, rendered
  the PNG and vector PDF, and retained the same plotted data.

- Clarified the Bhat benchmark: 53 spectra located, 10 objects admitted by
  the generic kinematic cuts, and 40 admitted by the combined queue. All 18
  HVS/BHB-HVS objects enter the combined queue. Their independent hot-star
  distance and classification fits are still pending.
- Ran Slurm job 62268552 to select 12 speed-branch examples outside the
  benchmark. Rendered and inspected the standalone comparison plot with
  `python3 -m hvs.velocity_plot` and backed up the image and example table.

- Read the GPT Pro discussion and backed up the three restored handoff
  files in the project's ignored local reference folder.
- Initialized the local repository and created the public GitHub remote.
  Verified NERSC SSH and created the scratch project directory.
- Audited real FITS schemas with Slurm. Used DESI DR1 MWS Iron v1.0,
  SpecDis v2.1 and the NERSC Gaia DR3 mirror. Confirmed a public DR4
  mirror was not available at the tested path.
- Implemented the catalog scan, literature recovery, Gaia mirror
  association and epoch checks, coadd coverage rescue, exposure RV audit,
  hot-star prefilter, and orbit pilot in `hvs/` and `scripts/`.
- Scan 62266960 processed 6,372,607 coadds. Recovery 62267005 located
  DESI-312 and DESI-HVS1 in the blind selection. Spatial job 62267530
  recovered the public spectrum of Bhat-26 outside the MWS VAC.
- Control job 62267213 reduced median target residuals from 20.9 to
  0.083 mas. The local motion fixture selected the correct source across
  RA zero and a HEALPix boundary. Tests and Slurm scripts passed syntax checks.
- RV job 62267476 and orbit job 62267212 completed. The 512-draw pilot
  showed sensitivity to the distance product and adopted potential.
- The photometry-only hot-star prefilter and kinematic scan recovered 17 of
  18 Bhat HVS/BHB-HVS objects. Job 62267646 added the RVS temperature entry
  and recovered 18 of 18 in the combined follow-up queue. Backed up the
  literature table, diagnostics and orbit draw results locally.
- Next work is independent hot-star atmosphere and SED fitting and the
  DR4 release audit. See `docs/dr1-benchmark.md` for the first run's scope
  and `PLAN.md` for remaining milestones.
