# DESI Gaia high-velocity stars

Search for high-velocity stars with DESI spectroscopy and Gaia astrometry. The
first benchmark uses public DESI DR1 and Gaia DR3 and audits literature
objects after the catalog scan.

The Python modules cover the public catalog scan, hot-star prefilter, Gaia
HEALPix lookup and epoch propagation, public spectra coverage, exposure RV
checks, and selected orbit calculations. The [benchmark notes](docs/dr1-benchmark.md)
document the results and scientific limits. The [DR4 migration notes](docs/dr4.md)
record the data model checks needed for the next release.
The [full-RVS workflow](docs/full-rvs.md) describes the wider parent, four entry
branches, selection provenance and DR4 sensitivity calculation.

## Results

[Review results on GitHub](results/README.md) for direct links to the reports, figures and candidate tables.

The [original entries plotted in the DR1 candidate figure](results/dr1-62266960/velocity_plot_examples.csv)
and [fixed 12-candidate table](results/next-round/first12_candidates.csv) share
the same source IDs, target IDs and row order. The
[column guide](results/next-round/first12_columns.md) documents the velocity
intervals and measurement provenance.

The [DR1 benchmark outcomes](results/dr1-62266960/benchmark_outcomes.csv),
[velocity intervals](results/dr1-62266960/velocity_intervals.csv) and
[comparison figure](results/dr1-62266960/galactocentric-speed-errors.pdf)
are also available in the repository.
The [public full-parent DR1 snapshot](results/full-rvs-dr1-baseline/README.md)
provides the four-branch cut flow, coverage and literature audit.

The [second-round results index](results/next-round/README.md) links the
candidate and literature tables, exposure RVs, matching audit, distance
comparisons, orbit draws and figures based on public inputs.

## Reproduce the benchmark

The public input files on NERSC are the DR1 MWS Iron v1.0 combined VAC, the
SpecDis v2.1 VAC, and the Cosmology Data Repository Gaia DR3 NESTED HEALPix
mirror. The two Slurm scripts resolve the public paths by default. Set
`DESI_DR1_VAC`, `GAIA_DR3_HEALPIX` or `HVS_PYTHON` to use a different
installation with the same schemas. Python 3.10 or newer is required.
`requirements.txt` lists dependencies. NERSC scan and matching jobs used
DESI's 20260910-3.1.0 environment, while the orbit job used Gala 1.9.1.

From a local checkout with Beautiful Soup installed, stream the reference list
to the compute system. Substitute your Perlmutter SSH destination and project
path.

```bash
python3 scripts/literature.py | ssh USER@perlmutter.nersc.gov \
  'cd PROJECT && mkdir -p data && cat > data/literature.csv'
```

From the project directory on Perlmutter, submit the catalog scan and the
coverage audit. All science programs run on compute nodes.

```bash
mkdir -p results logs
scan_job=$(sbatch --parsable scripts/dr1.slurm --benchmark data/literature.csv)
recovery_job=$(sbatch --parsable --dependency=afterok:"$scan_job" \
  scripts/recovery.slurm --scan "results/dr1-$scan_job" --benchmark data/literature.csv)
HVS_ORBIT_PYTHON=/path/to/python-with-gala sbatch --dependency=afterok:"$recovery_job" \
  scripts/orbits.slurm "results/dr1-$scan_job"
```

Additional compute entry points are available with
`python -m hvs.hot --help`, `python -m hvs.match_controls --help`,
`python -m hvs.epochs --help`, `python -m hvs.coverage --help` and
`python -m hvs.compare --help`. Logs are in `logs/` and run products in
`results/`. The survey catalogs, spectra, and temporary data stay on the
compute system. The repository contains code, documentation, and selected
derived tables and figures from the public benchmark and candidate review.

## Review candidates

`python -m hvs.review` reconstructs the frozen DR1 examples from a completed
scan and can export a larger review pool. `python -m hvs.association` takes
explicit target coordinates and their reference epochs and saves one row per
target plus a separate table of all Gaia alternatives. Use
`python -m hvs.scan --associations ...` to rescan just those DR1 measurements
with independently associated astrometry. The association table must carry
the original zero-based `mws_row` and DESI `TARGETID` keys. Gaia-only tangent
plane covariance is recorded when available. A full match likelihood would
also require DESI coordinate uncertainties and treatment of shared Gaia inputs.

`python -m hvs.internal_rvs` inventories a specified collection of coadd or
exposure products and exports matching target measurements. Its strict RV
count requires a finite velocity, positive error, successful fit and zero
warnings. Report spectra, measurement rows, distinct DESI targets and
distinct Gaia sources as separate quantities. Deduplicate by exposure ID
when comparing processing versions of the same spectrum.

`python -m hvs.distance_review` compares distance assumptions and computes
velocity intervals and unbound fractions for two Gala potentials. Supply
Bailer-Jones distances in parsecs and optional distance brackets in kiloparsecs.
With `--gaia-photometry`, install `gaiadr3-zeropoint` for the optional Lindegren
correction and two prior-sensitivity calculations. The Bailer-Jones models
share Gaia data and their published quantiles are represented by positive
approximate draws. `python -m hvs.science_shortlist` uses alternative distance
estimates and a direct GSR RV branch, with priority for DESI and Gaia RV
agreement. Its distance triage score uses three points from each distance
interval. Use the posterior calculation for scientific interpretation.
The optional tangential output minimizes Galactocentric speed over an
arbitrary line-of-sight velocity and the full reported distance interval
of each Gaia distance model at nominal proper motion.

See [PLAN.md](PLAN.md) and [WORKLOG.md](WORKLOG.md) for project continuity.

## Data citations

The public inputs are from [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/),
the [DR1 stellar VAC](https://data.desi.lbl.gov/doc/releases/dr1/vac/mws/),
[SpecDis](https://data.desi.lbl.gov/doc/releases/dr1/vac/mws-specdis/), and
[Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3).
See the [DESI data license and standard acknowledgments](https://data.desi.lbl.gov/doc/acknowledgments/).

The [DR3 science analysis](docs/dr3-science.md) documents the full-population selection, Gaia association, radial velocities, distance models, figures and orbit outputs.

### DR3 astrometric recovery

The alternate-distance selection records a separate 5D prescreen bit (1024)
using the zero-point-corrected parallax and proper motion. To evaluate that
route on existing paired cache and selection shards, run
`python -m hvs.astrometric_rescue SCIENCE_ROOT OUTPUT --workers 8` on a compute node.
Each row in the shard output has a posterior for the minimum Galactocentric
speed over all heliocentric radial velocities. The prescreen uses a two-sigma
parallax/proper-motion envelope and a 10 km/s margin. The posterior uses a
locally flat positive-parallax prior and the parallax–proper-motion covariance.
Quality, association, and systemic-RV adjudication follow separately.

Native FITS readers honor integer nulls declared for the Gaia source identifier.
Unanchored observations use a negative DESI TARGETID in object-key counts.
For older caches built with a positive null sentinel, replay key selection from
the underlying observation rows. A preferred-only cache cannot recover rows
already discarded during deduplication.

For native pixel exports, run `python scripts/check_native_pixel_package.py
PACKAGE_ROOT` to verify identifier precision and the wavelength, flux, error,
mask and resolution-array alignment recorded by the package manifest.
