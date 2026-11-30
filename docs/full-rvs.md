# Full stellar RVS search with Gaia DR3

The search accepts row-aligned DESI `RVTAB`, `FIBERMAP` and `GAIA`
tables. The internal distance adapter requires an exact row-by-row
`TARGETID` check. The public DR1 SpecDis adapter matches the exact
`TARGETID`–Gaia DR3 source pair. Treat Gaia source IDs and DESI TARGETIDs
as integers or strings with all digits preserved.

```sh
python -m hvs.full_rvs --production iron --product /path/to/mwsall-pix-iron.fits \
    --specdis /path/to/iron-yr1-v2.1.fits --out /path/to/run/iron
```

For an aligned stellar distance catalog, use `--distance` in place of
`--specdis`. Use `--limit` for a smoke test. After the independent
scans, `hvs.full_rvs_summary` assembles a combined run and abstains
from treating a smoke scan as a completed product. The full run's
internal measurements and per-source results reside in the private
run workspace.

## Selection and provenance

The four entry branches are applied to the full RVS parent. The
`branch` bit mask is an OR of these values.

| Bit value | Entry branch | Condition |
| ---: | --- | --- |
| 1 | 6D | Nominal Galactocentric speed ≥400 km/s or absolute Galactocentric spherical radial speed ≥300 km/s |
| 2 | GSR line of sight | Absolute heliocentric RV corrected for solar motion ≥300 km/s |
| 4 | Transverse floor | Minimum Galactocentric speed ≥450 km/s over every heliocentric RV and over the distance bracket |
| 8 | Hot spectrum | Median arm S/N >10, absolute measured RV >150 km/s, and either Gaia BP−RP <0.1 or fitted temperature ≥9500 K |

The bracket uses the documented Survey distance interval where
available. In the aligned distance-modulus product it corresponds to
one reported modulus error on either side. The narrow low-cost
fallback uses inverse positive parallax with S/N >5 and transforms
the parallax interval to distance. Its raw parallax is used for
screening only. The transverse branch works even when the RV fit
is missing. The GSR branch works when the distance is missing.

The embedded Gaia position is propagated to the actual DESI target
coordinate reference epoch. The initial match states keep unknown
epochs, missing motion, position discrepancies and G3 identifier
conflicts. The independent spatial pass for priority objects retains
all alternatives within the propagated window. Any ambiguous or
discordant identity requires resolution before posterior kinematics.

A strict coadd RV requires a successful fit, finite RV, finite
positive error and `RVS_WARN=0`. The normal layer also requires an
RV primary, Redrock STAR, red-arm S/N ≥8, a propagated Gaia anchor,
two proper-motion components and `0<RUWE<1.4`. Other rows retain
their warning bits and can enter the review pool. Gaia RV availability
and agreement are reported separately. No upper velocity limit
enters the selection.

The specific DESI RVSpecFit configurations used here have a fitted
heliocentric RV grid ending at ±1,500 km/s. The 50 km/s neighborhood
of that boundary is an explicit spectrum-review category. These
rows remain in the candidate pool. The posterior triage withholds
a systemic-velocity interpretation until an independent line check.
The built-in edge warning is narrower. [DESI RVS methods](https://doi.org/10.1093/mnras/stae1842)

The full candidate pool is keyed by reduction, survey, program,
TARGETID and zero-based FITS row. Cross-product coadd preference sorts
strict RV and propagated identity before product and then primary,
number of exposures and S/N. Exact Gaia DR3 IDs identify anchored
objects. TARGETID groups remain provisional where Gaia identities
are absent or conflicting. A coadd is never averaged with its
component epochs. Among versions of the same exposure, prefer a
strict RV then the most mature selected production and retain the
other measurements for calibration. A large independent-epoch
scatter with a 1 km/s floor leaves the systemic RV unresolved.

## Table fields

| Output | Grain and units |
| --- | --- |
| `scan.json` | One product manifest with row counts, input path, first/last exposure MJD when provided, bit dictionaries and smoke status |
| `parent.npy` | One row per input coadd, in input order, with IDs, flags, G magnitude, distance in kpc, parallax/PM errors in mas and mas/yr, and a NESTED NSIDE 16 sky pixel |
| `candidates.fits` | All flagged coadd rows plus a separate literature-audit extension. Coordinates are degrees, velocities km/s, distances kpc, times MJD, Gaia reference and target epochs Julian years |
| `cutflow.csv`, `branch_intersections.csv` | Product-level stage counts and counts for each exact branch mask. Object-level masks OR together a source's coadd measurements |
| `coverage_bins.csv`, `source_increment_vs_iron.csv` | Unique-object counts by sky, G or distance and the increment over the matching public Iron cohort |
| `known_source_recovery.csv` | Reference table row, Gaia identity basis and production. Presence in the RVS product establishes a spectrum exists. Without a native spectrum query, product absence leaves spectral coverage unknown |
| `priority_candidates.csv`, `priority_gaia_*.csv` | Priority coadd provenance and epoch-aware spatial verification, including all alternatives |
| `priority_rv_*.csv` | Native measurements and one representative RV per source and EXPID. RV and uncertainty in km/s, observation times in MJD |
| `posterior_kinematics.csv`, `dr4_sensitivity.csv` | Per model and scenario 16/50/84 percentiles in kpc and km/s, and local escape fractions in two Gala potentials |
| `dr4_parent_strata.csv` | Random sample of strict 6D sources by Gaia magnitude, survey distance and Gaia RV availability, with the number of objects in each stratum |

A blank or NaN means an unavailable numerical value. A literal
`unknown` means the corresponding coverage or count was not
measured. A valid zero count refers to the specified scope.
The shortlist and literature matches are research follow-up outputs.
A missing literature match leaves prior status unresolved.

## DR4 sensitivity

DR3 centers, targeting epoch and the DESI RV are fixed. Starting
with the Gaia DR3 parallax and proper-motion random covariance, the
idealized 34-to-66 month scenario scales the parallax axis by
`(34/66)^0.5` and both proper-motion axes by `(34/66)^1.5`.
The resulting random covariance retains correlations before adding
exploratory independent floors of 0.020 mas and 0.025 mas/yr and a
fixed 1 km/s RV floor in both scenarios.

The fixed-distance calculation holds each model's distance draws
constant. The joint calculation updates the zero-point-corrected
Gaia parallax likelihood and conditional proper motion from the
same three-parameter covariance. It compares an exponentially
decreasing space-density prior with a non-parallax survey-modulus
prior when appropriate for the star. The Gaia-parallax-conditioned
survey distance is recorded in the spectrum table and excluded
from the latter prior. Bailer-Jones geometric and photogeometric
distances are labeled fixed-model comparisons.

Objects classified outside the stellar class by Redrock retain their
screening record and require spectrum review before a stellar posterior
is assigned. The observed survey distance-modulus plateau at 30 is
excluded from fixed-distance and joint-modulus inferences. Independent
Gaia-only distance comparisons remain available for otherwise suitable
stellar spectra.

The distances for hot stars, white dwarfs and unresolved stellar
types remain provisional. The DR4 scenario is a precision
sensitivity check. The EDR3/DR3 and DR4 measurements share
observations. The scenario does not yield an independent DR4
measurement or a count forecast. [Gaia DR3 survey paper](https://doi.org/10.1051/0004-6361/202243940) · [ESA DR4 documentation](https://www.cosmos.esa.int/web/gaia/dr4)
