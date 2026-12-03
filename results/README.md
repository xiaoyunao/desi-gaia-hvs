# Review files

| Subject | Report or figure | Tables |
| --- | --- | --- |
| DESI DR1 recovery of published fast stars | [Benchmark report](../docs/dr1-benchmark.md) · [Velocity comparison with uncertainties](dr1-62266960/galactocentric-speed-errors.pdf) | [Kinematic and hot-star outcomes by source](hot-hybrid/benchmark_outcomes.csv) · [Recovery counts](hot-hybrid/benchmark_summary.json) |
| Original 12 DR1 candidates | [Distance sensitivity figure](next-round/first12_distance_sensitivity.pdf) · [Column definitions](next-round/first12_columns.md) | [12 candidates with Gaia IDs](next-round/first12_candidates.csv) · [Follow-up evidence](next-round/first12_review_dr1.csv) |
| DR1 distance and velocity checks | [Follow-up results](next-round/README.md) · [Full-parent benchmark](full-rvs-dr1-baseline/README.md) | [Distance and velocity models](next-round/science_distance_kinematics_dr1.csv) · [Tangential candidates](next-round/tangential_candidate_evidence_dr1.csv) |
| Public DA line and gravity reanalysis | [Methods and model tensions](dr3-public-science/README.md) | [Current 22 source assessments](dr3-public-science/DA_current.csv) · [Binary systemic solutions](dr3-public-science/ELM_systemic_kinematics.csv) · [Balmer line fits](dr3-public-science/DA_line_profiles.csv) · [Cooling-sequence comparison](dr3-public-science/DA_cooling_joint.csv) |
| Gaia DR3 white dwarfs and remnants | [Methods and scope](dr3-public-science/README.md) · [Science pipeline](../docs/dr3-science.md) | [22 DA candidates under the atmosphere model](dr3-public-science/swan_DA_conditional_fast.csv) · [Remnant control velocities](dr3-public-science/remnant_control_kinematics.csv) |

## Maintaining this index

At each milestone, push the project code, documentation, figures and small result tables as individual files. Link the actual files here so a reviewer can open the report or CSV directly from GitHub. Use a dated directory under `results/review/` for new review files. Keep original survey data and large catalogs on NERSC. Keep collaboration-internal reports, candidate identifiers, tables and figures in the private workspace until cleared for public release.

At the end of each analysis round, also deliver a small, separate ZIP directly to the project owner for GPT review in an environment permitted for the material. Include the discussion note with its figures, the candidate or benchmark CSVs that support its conclusions, and a short reading guide. Include key model comparisons when they explain a change in the results. Keep raw inputs, bulk tables and redundant historical archives out of this review package. Provide its local file link in the handoff. Store any ZIP containing internal results outside the public repository history.

Read Gaia and DESI identifiers as text or exact 64-bit integers.
