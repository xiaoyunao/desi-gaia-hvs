# DESI DR1 × Gaia DR3 candidate review

These snapshots contain project results derived from public DESI DR1, Gaia
DR3 and published comparison catalogs. The candidate lists are for follow-up.
The distances and velocities depend on the model, and the tables retain the
measurement and model labels.

## Original twelve

- [Original figure input](../dr1-62266960/velocity_plot_examples.csv)
- [Enriched table for the same 12 objects in the same order](first12_candidates.csv)
- [Column descriptions and units](first12_columns.md)
- [Twelve-object review table with distances and literature status](first12_review_dr1.csv)
- [Distance-sensitivity figure](first12_distance_sensitivity.pdf)

Read Gaia source IDs and DESI TARGETIDs as decimal strings or signed 64-bit
integers when importing the files. Spreadsheet floating-point conversion can
change the final digits.

## Follow-up candidates and literature

- [36 candidates prioritized by DESI and Gaia RV agreement](science_shortlist.csv)
- [15 candidates selected by the transverse velocity floor](tangential_shortlist.csv)
- [Measurements for the 12 examples and 36 RV candidates](candidate_measurements_dr1.csv)
- [Measurements and literature status for the 15 transverse candidates](tangential_candidate_evidence_dr1.csv)
- [Candidate review pool and sample counts](review-pool-live/)
- [Reviewed set of 12 examples and 36 RV candidates](science_review_targets.csv)
- [Literature search for the RV sample](science-literature/)
- [Literature search for the transverse sample](tangential-literature/)
- [DR1 population counts](dr1_parent_population.csv)

Seven of the 36 RV candidates matched published high-velocity catalogs in
this check. Each literature table records the available candidate rows and
the extent of the search. A missed cross-match leaves prior publication
status unresolved.

## Match, RV, distances and orbits

- [DR1 and Gaia match audit](match_audit_dr1.csv)
- [Independent Gaia associations and alternatives for the RV sample](science-associations/)
- [Independent Gaia associations and alternatives for the transverse sample](tangential-associations/)
- [DR1 per-exposure RV table](candidate_exposure_rvs_dr1.csv)
- [DR1 spectral and RV coverage by target](production_coverage_by_target_dr1.csv)
- [DR1 line-centroid checks on selected original candidates](ca-triplet-live/)
- [DR1 line-centroid checks on selected transverse candidates](tangential-ca-triplet/)
- [Distance and kinematics comparison for the 12 examples and RV sample](science_distance_kinematics_dr1.csv)
- [Distance and kinematics comparison for the transverse sample](tangential_distance_kinematics_dr1.csv)
- [Selected orbit summaries](tangential_orbits_dr1.csv) and [orbit draws](tangential_orbit_draws_dr1.csv)
- [Distance for nominal escape-speed crossing](tangential_escape_distances.csv)
- [Gaia DR3 4542764854325373824 distance comparison](tangential_priority_distance_dr1.pdf)
- [Gaia DR3 4449294580573894528 distance comparison](tangential_distance_models_example_dr1.pdf)
- [DESI-312 orbit control](desi312-control/)

Tables ending in `_dr1.csv` and the DR1 versions of the candidate distance
figures use DESI measurements from public Iron products. Distance-model
variants from public Gaia and the literature retain their original labels.
Probabilities are conditional on the adopted distances, measurements and
Galactic potentials.

## Sources and acknowledgments

The DESI data were obtained with the Dark Energy Spectroscopic Instrument.
The project selected and joined measurements, calculated derived
kinematics, and prepared the tables and figures. [DESI DR1 release paper](https://doi.org/10.3847/1538-3881/ae4c43) · [DESI data license and acknowledgments](https://data.desi.lbl.gov/doc/acknowledgments/#acknowledgments)

The public astrometric and distance inputs use Gaia DR3, including the
Gaia EDR3 distance estimates of Bailer-Jones et al. [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3) · [Bailer-Jones et al. distance catalog](https://bailer-jones.www3.mpia.de/gedr3_distances.html)
