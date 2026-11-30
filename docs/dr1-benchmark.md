# DESI DR1 and Gaia DR3 benchmark

Run on Perlmutter CPU nodes on 2026-11-30 China Standard Time. The catalog
scan evaluates every MWS coadd before checking any literature object ID.
The position and hot-star checks run separately against the same public inputs.

## Inputs

| Product | Version | Scan input SHA-256 from DESI |
| --- | --- | --- |
| DESI MWS combined VAC | DR1 Iron v1.0 | `eae3b31807c58ac340c257e06f66935d01bb81698a08108e6ca57a372cab76b5` |
| SpecDis | v2.1 | `25075043f066c27af6ac25edd381cdff20930ed87f9d337b2d9c2df1403ddf1b` |
| Gaia source catalog | DR3, NERSC COSMO NESTED HEALPix NSIDE 32 | Per-tile hashes in the mirror manifest |
| Exposure RVs | DESI MWS `rv_output/240521` | Per-pixel hashes in the VAC manifest |

The 6,372,607 coadd rows include repeated source measurements. Distances used
in the scan require the `TARGETID` and Gaia DR3 `SOURCE_ID` pair to agree.
The trial selection takes the union of Galactocentric speed at least 400 km/s,
absolute Galactocentric radial component at least 300 km/s, and absolute
solar-corrected line-of-sight RV at least 300 km/s. The default frame uses
the Cavieres et al. solar parameters.

The scan took 5 minutes 41 seconds and peaked at 484 MiB RSS. It flagged
1,327,879 primary measurements, including RVS warnings and nonstellar
Redrock classifications. Among the flagged rows, 99,903 had an RVS warning
value of zero, a Redrock stellar classification, a positive Gaia ID and
Gaia RUWE below 1.4. Those values are diagnostic counts. The broad candidate
queue retains failed measurement flags for inspection.

## Literature recovery

| Reference case | Blind scan | Galactocentric speed with SpecDis | Speed at published distance with public DESI RV |
| --- | --- | ---: | ---: |
| DESI-312 | Galactocentric radial channel | 311.7 km/s | 312.7 km/s |
| DESI-HVS1 | Galactocentric radial channel | 396.9 km/s | 523.2 km/s |
| Bhat-01 | Total-speed channel | 1047.3 km/s | 933.4 km/s |
| GALEX J114644.2−132116 / Bhat-28 | Galactocentric radial and line-of-sight channels | 395.0 km/s | 423.1 km/s |

SpecDis gives DESI-HVS1 a distance of 2.71 kpc. Deng et al.'s spectroscopic
and photometric refinement gives 3.77 kpc. Their two distances change the
nominal speed by about 126 km/s. The radial component retained the object
through the blind scan. DESI-312's Galactocentric radial velocity is
−303.9 km/s at the SpecDis distance, whereas its solar-corrected line-of-sight
velocity is only −8.1 km/s.

The 53 sources in the Bhat appendix were all located in public DESI DR1.
Fifty-two have an MWS counterpart. Bhat-26 is a runaway with a Gaia source
and a DR1 coadd at the propagated position, held outside the MWS VAC.
The rescue separation is 0.12 mas. A simple Balmer line profile check on that
spectrum produced strongly line-dependent velocities. It establishes a
usable diagnostic spectrum for the more detailed hot-star fitting stage.
The S5-HVS1 control was found in Gaia and had no DR1 counterpart within
the tested sky region.

All 18 of Bhat's HVS and BHB-HVS candidates are in the MWS VAC. Five pass
the generic kinematic cuts. The union with the photometry-only hot-star
prefilter retains 17. Adding a spectroscopic hot-star branch to the prefilter
retains all 18 in the combined queue. That branch uses stellar RVS fits
with zero warning and temperature at least 9500 K. Both hot-star paths use
median arm S/N above 10 and absolute heliocentric RV above 150 km/s.
Bhat-08 enters through its RVS temperature of 12,347 K. Its nominal speed
changes from 223 km/s at the SpecDis distance to 865 km/s when the literature
distance is used. When both published distance and RV are supplied for the
18 cases, their Galactocentric speeds recompute within 8.6 km/s of the
reported central values. The Bhat masses, spectral fits, and evolutionary
classification remain to be reproduced independently.

Across all 53 objects in the Bhat appendix, 10 entered the generic kinematic
queue, 38 entered the hot-star prefilter, and 40 entered their union. The
appendix also contains 27 runaway candidates and eight objects below the
zero-age main sequence. The 53-object spectroscopic coverage count records
the ability to locate the input spectrum.

Of the 43 objects outside the kinematic queue, 40 fell below its speed cuts,
two lacked a SpecDis match (Bhat-15 and Bhat-17), and one had no MWS row
(Bhat-26). The hot-star prefilter admitted both objects missing SpecDis.
Among the 13 objects outside the combined queue, seven of the MWS matches
missed both hot-star entry conditions and five entered the hot-star parent
sample but had a median arm S/N below 10. Bhat-26 is the remaining case.

The standalone velocity figure groups the comparison points by study and adds
a SpecDis speed distribution for this scan's follow-up examples outside the
benchmark. It uses up to two objects in each 100 km/s bin
between 400 and 1000 km/s, using the smallest formal fractional distance errors
after the stellar, RVS warning, and Gaia RUWE checks. These are examples for
follow-up and may overlap other published samples.

The velocity figure with error bars uses 8,192 Monte Carlo draws per object.
Marks show the median and bars span the 16th to 84th percentiles. The two
velocity calculations use the same Gaia proper-motion and DESI radial-velocity
draws. Gaia proper-motion correlations and the formal DESI radial-velocity
errors enter the sampling. SpecDis distances use a positive truncated normal
with the catalog error. Literature distance distributions are approximated
in log distance using the reported central value and asymmetric bounds. The
bars are marginal intervals under fixed solar parameters and independent
distance and proper-motion errors. Stellar models are held fixed, and
systematic uncertainties and differences between distance models require
separate treatment.

The comparison panel uses identical scales. Bhat-11 is shown with an upward
arrow and its full velocity interval. Right-edge arrows annotate the upper
endpoints for horizontal bars that extend outside the common range. The
lower panel shows Gaussian-smoothed speed distributions for the 12 DR1
follow-up examples with a common bandwidth of 12 km/s. Each pale curve
contributes one-twelfth of the total density. The dark curve is their
equal-weight mixture, scaled to its peak. Shading shows the 16th–84th
percentiles of the pooled draws.

The M13 distance-conflict control entered with a SpecDis distance of
40.36 kpc and a nominal speed of 614 km/s. Its published association with
M13 is a control for false positives produced by applying a distance
model to the wrong type of star.

## Astrometry and RV validation

- The 57 literature Gaia IDs resolve independently in the Gaia DR3 FITS
  mirror. All 55 literature objects with an MWS association agree with the
  mirror positions. All 53 applicable Gaia DR2 target-coordinate trials
  return the MWS association after epoch propagation.
- On 124 real DESI controls with explicit Gaia DR2 target epoch J2015.5,
  the median separation falls from 20.9 mas to 0.083 mas after propagation.
  All 124 also fell within a raw 1 arcsec cone. A controlled fixture with a
  7.2 arcsec displacement across both RA zero and a HEALPix boundary
  selects the appropriate object ahead of a closer raw-epoch neighbor.
  These checks cover geometry and association recovery for the tested cases.
- DESI-312 and DESI-HVS1 each have one warning-free exposure in the
  public stellar product. Bhat-28 has two warning-free public exposure
  RVs, 508.2 and 517.3 km/s. Bhat-01 has one exposure with an RVS warning.

## Orbit pilot

For each distance model, 512 draws use the Gaia marginal proper-motion
covariance, an independent positive Gaussian distance approximation,
and the DESI RV and formal error. Gala MilkyWayPotential models v1 and v2
use the same draws within each case and distance input. The integrations
look back 500 Myr with a 0.25 Myr sampling grid and bracket the first
midplane crossing with Hermite interpolation. No crossing is retained in
the event denominator. The integration produced zero energy-check failures
and the largest relative energy drift was about \(1.3\times10^{-7}\).

DESI-312 has a 59% chance of first crossing within 1 kpc in Gala v2 at the
SpecDis distance. It drops to 43% in Gala v1. Both tests found zero unbound
draws. For DESI-HVS1 the nominal speed under the literature distance agrees
with Deng et al. The v2 unbound fractions are 0% at the SpecDis distance
and 21% at the literature distance. The published analysis used another
Milky Way potential, a distinct inference, and a different orbital
summary. The orbit pilot quantifies sensitivity under its stated assumptions.

## References

- [Cavieres et al. DESI-312](https://arxiv.org/abs/2601.19866)
- [Deng et al. DESI-HVS1](https://arxiv.org/abs/2604.21646)
- [Bhat et al. intermediate-mass runaway stars and HVS candidates](https://arxiv.org/html/2608.30063v1)
- [Koposov et al. S5-HVS1](https://arxiv.org/abs/1907.11725)
- [Gala Milky Way model definitions](https://gala.adrian.pw/en/v1.11.0/supporting/define-milky-way-model.html)
