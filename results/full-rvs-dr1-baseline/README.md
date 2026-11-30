# Public DR1 baseline for the full-parent RVS search

This snapshot reruns the four full-parent selection branches on all
6,372,607 public Iron MWS coadd records with Gaia DR3 and DR1 SpecDis.
The population contains 4,920,596 distinct Gaia DR3 source IDs. The
broad union flags 229,470 coadd records. These records include repeat
measurements and entries for review.

- [Population cuts](cutflow.csv)
- [Exact branch intersections](branch_intersections.csv)
- [Unique-source coverage bins](coverage_bins.csv)
- [Known-source checks](known_source_recovery.csv) and [summary](known_source_summary.csv)
- [Published-distance comparison figure](03_known_recovery.pdf) and [points](03_recovery_points.csv)

The object list was joined after screening. DESI-312 and DESI-HVS1
enter the public baseline through the Galactocentric radial-speed
condition. The Bhat appendix has 53 located spectra, 41 sources
with strict RVs in the fitted parent, and 29 sources in at least
one branch of this run. The earlier [DR1 benchmark](../dr1-62266960/benchmark_outcomes.csv)
retains its separate permissive spectrum-review definition. Seven
of the 18 HVS/BHB-HVS targets from that earlier queue have no branch
entry here. Their Iron rows all report optimizer failure and
`RVS_WARN=8`. Six still meet the nominal hot RV and S/N conditions.
The [named input evidence](named_benchmark_input_evidence.csv) records
the relevant fit and selection values.

This snapshot is derived from released DESI DR1 and Gaia DR3
products. Geometric coverage refers to the nominal 1.6°-radius
pointing footprint of the public exposure catalog. Spectrum
verification and stellar RV availability have separate columns.
The figure compares nominal kinematic calculations using the
published distance and the survey distance for each object.

Gaia source IDs and DESI TARGETIDs must retain all digits when
imported. Distances are in kpc and velocities in km/s. The
[workflow and data definitions](../../docs/full-rvs.md) give
the screening and warning semantics.
