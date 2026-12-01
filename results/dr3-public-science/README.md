# Public DR3 white-dwarf and remnant controls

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

For Gaia DR3 1566990986557895040 and 1603554764703627520 the zero-correlation scenario gives median speeds of 509 and 526 km/s. The predicted parallaxes exceed the measurements by 2.6 and 4.5 adopted standard errors. Their conditional gravity fits concentrate near the grid boundary at log g = 7. For 2762853436751400960 the spectrum-only atmospheric solution combined with Gaia favors 0.14 kpc and 263 km/s, compared with 0.78 kpc in the catalog joint atmosphere solution. These tensions limit the use of a single velocity for each object.
