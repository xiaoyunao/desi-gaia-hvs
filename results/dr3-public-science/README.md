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
