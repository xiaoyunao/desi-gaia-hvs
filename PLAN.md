# Project plan

## Objective

Recover published DESI high-velocity stars from DESI DR1 and Gaia DR3 before
using Gaia DR4 and newer DESI spectroscopy.

## Milestones

- [ ] Validate input catalog schemas and pin product versions.
- [ ] Scan public DR1 before checking literature IDs.
- [ ] Audit known objects through the catalog, astrometry, and selection stages.
- [ ] Add class-specific distances and RV checks, then verify full recovery.
- [ ] Validate epoch-aware matching on high-proper-motion controls.
- [ ] Adapt to the released DR4 data model and test against DR3.

Acceptance requires an explicit status and reason for every in-scope literature
source. Identity, independent selection, and physical reproduction are recorded
separately. A source outside the DESI footprint has a coverage status.
