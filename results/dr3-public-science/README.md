# Public DR3 white-dwarf and remnant controls

## Current DA assessment · 2026 December 3

Two previously flagged fast DA stars have measured short-period binary orbits. Each has one DESI exposure. The orbit fits supply the center-of-mass RV. The revised 16th–84th percentile speed intervals are 231.5–235.5 km/s for J1313+5828 and approximately 244–249 km/s for J1436+5010. Both serve as negative controls for single-epoch contamination. The third arm-supported DA remains a distance control at 0.140 kpc and 263 km/s. The other 19 have inconclusive spectral RVs. [Current table for all 22](DA_current.csv) · [Comparison figure](ELM_correction.pdf)

| Source | Published γ (km/s) | Adopted median systemic RV (km/s) | He-core distance (kpc) | Previous → revised median GC speed (km/s) |
| --- | ---: | ---: | ---: | ---: |
| J1313+5828 | −21.3 ± 4.8, gravity corrected | −21.2 | 0.73 | 509 → 234 |
| J1436+5010 | −30.2 ± 5.1, includes gravitational redshift | −33.7 | 0.85 | 526 → 246 |

Brown et al. give the corrected systemic velocity of J1313. For J1436, the authors’ original 4.2 km/s gravity estimate gives −34.4 km/s. The revised solution subtracts the sampled redshift once. Its uncertainty includes the binary orbit measurement and the model-dependent gravity correction. [Brown et al., Tables 1–2](https://arxiv.org/abs/2207.02998) · [Kilic et al., Table 2](https://arxiv.org/abs/0911.1781) · [Gianninas et al., spectroscopic atmosphere](https://doi.org/10.1088/0004-637X/794/1/35)

The helium-core calculation interpolates the 0.2, 0.3 and 0.4 solar-mass LPCODE tracks in log temperature and mass, using their Gaia EDR3 magnitudes. The adopted temperature–gravity likelihood, G, BP−RP, reddening range of 0–0.08 mag and corrected parallax determine the distance. The two scenarios add 0.10 or 0.20 dex to the spectroscopic gravity uncertainty. J1436 approaches the lower mass boundary. The speed changes by less than 1 km/s when widening the gravity uncertainty. The [fixed-distance diagnostic](ELM_RV_only_points.csv) isolates the RV correction. The [joint solutions](ELM_systemic_kinematics.csv) and [nearby DA distance control](DA_distance_control.csv) use common draws for the 5D floor and 6D speed. [LPCODE tables](https://evolgroup.fcaglp.unlp.edu.ar/public/oldpage/TRACKS/DA_whitedwarfsZ0.02.zip)

To reproduce the binary medians, extract the three original tracks into one directory and run the following command from the repository root. The input table includes the corrected parallax in mas, ICRS proper motions in mas/yr, and primary RV references. The [known-source cross-identifications](published_control_aliases.csv) also identify HVS5 and HVS7 in Han et al. Table 1. [Public inputs](ELM_inputs.csv) · [Han et al.](https://arxiv.org/html/2502.00102v2)

```sh
PYTHONPATH=. python scripts/recompute_elm.py /path/to/extracted/tracks
```

## Earlier DR1 measurements

The inspected DESI DR1 catalog includes white dwarfs, cataclysmic variables, ordinary stars and other classifications. The following tables use public inputs throughout.

| File | Contents |
| --- | --- |
| `swan_class_RV_counts.csv` | Counts by working spectral class and availability of a class-specific radial velocity (RV). |
| `swan_DA_conditional_fast.csv` | Hydrogen-atmosphere DA stars with a valid mass mapping and a 16th-percentile Galactocentric speed above 400 km/s under the catalog atmosphere and gravity correction. The distance columns are in kpc, the speed, line-shift and RV columns in km/s. Individual systemic velocities may require repeat spectroscopy. |
| `remnant_controls.csv` | The 20 published thermonuclear-remnant reference objects in El-Badry et al. Table 2. |
| `remnant_search.csv` | The 92 classified survey objects in their Table 4. |
| `remnant_control_kinematics.csv` | A check using Gaia DR3 proper motions and the available published marginal distance and RV intervals. This table counts only objects with parseable input uncertainties and astrometry. |

Gaia source identifiers are exact decimal integers. When importing CSV in spreadsheet or database software, set identifier columns to text or signed 64-bit integer. Galactic energy is evaluated in the Gala v1 and v2 Milky Way potentials. The quantiles are conditional on the stated stellar class and model.

The public inputs are the [Swan catalog and supplementary fits](https://zenodo.org/records/23453342), [El-Badry et al. Tables 2 and 4](https://arxiv.org/html/2606.11293v2), and [Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3).

The December 2 profile reanalysis is available as individual tables.

| File | Measurement |
| --- | --- |
| [DA_line_profiles.csv](DA_line_profiles.csv) | Fits to public DESI DR1 spectra. Each row gives the line group, coadd or exposure, best shift, full 3σ profile envelope and improvement over a featureless continuum. Velocities are in km/s. |
| [DA_source_assessment.csv](DA_source_assessment.csv) | The 22 original DA candidates with checks of the blue and red arms and the Galactocentric speed floor obtained by minimizing over heliocentric RV at each distance and proper-motion draw. No object's 16th-percentile floor exceeds 400 km/s. |
| [DA_cooling_joint.csv](DA_cooling_joint.csv) | Three arm-supported DAs. Swan spectroscopy-only atmospheric labels, Gaia DR3 G, BP–RP and corrected parallax constrain a joint hydrogen cooling-sequence solution. Distance in kpc, mass and radius in solar units, velocity in km/s. Each row specifies the assumed temperature–gravity correlation. |

The model interpolates the [Montréal DA cooling sequence](https://www.astro.umontreal.ca/~bergeron/CoolingModels/), estimates the radius from mass and surface gravity, and subtracts the gravitational redshift from the observed line shift. The prior in reddening is uniform over 0–0.10 mag. The analysis approximates the spectroscopic label likelihood from published marginal errors. Two objects approach the lower gravity edge. Unresolved orbital RV, alternative atmospheric solutions and nonstandard inflated remnants require separate constraints. The catalog's published joint distance is provided for comparison. The public spectrum source is the [Warwick DESI DR1 WD archive](https://cygnus.astro.warwick.ac.uk/phsdaj/WhiteDwarfs/).

The historical December 2 single-epoch calculation for Gaia DR3 1566990986557895040 and 1603554764703627520 gave median speeds of 509 and 526 km/s. The predicted parallaxes exceed the measurements by 2.6 and 4.5 adopted standard errors. Their conditional gravity fits concentrate near the grid boundary at log g = 7. For 2762853436751400960 the spectrum-only atmospheric solution combined with Gaia favors 0.14 kpc and 263 km/s, compared with 0.78 kpc in the catalog joint atmosphere solution. These tensions limit the use of a single velocity for each object.
