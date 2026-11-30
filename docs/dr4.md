# Gaia DR4 integration

The reference release is Gaia DR3. Its reader supplies Gaia source IDs, the
catalog reference epoch, astrometric solution type, and the five-parameter
covariance ingredients from the NERSC mirror. The default public DR1 scan
uses the MWS-provided DR3 association. Its optional association input was
validated by rerunning the science selection against DR3 mirror astrometry on
the review sample. The next catalog adapter should expose the same quantities
where supported and retain the release-specific astrometric solution metadata.

## Release checks

- Verify the released Gaia DR4 archive schema, data model and astrometric
  reference epoch. Inventory the NERSC mirror and its spatial partitioning.
- Check the published `dr3_neighbourhood` schema and retain its one-to-many
  associations. Record split,
  merged, ambiguous and unmatched sources. Keep DR3 and DR4 IDs as integers.
- Read Gaia DR4 fields describing the winning solution, astrometry origin,
  parameter mask, reliability diagnostics, neighbor blending and NSS model.
  Confirm applicability of each covariance and parallax correction.
- Update the coordinate audit for each DESI production and target class. The
  DR1 test used explicit `G2` target coordinates with `REF_EPOCH=2015.5`.
  Fiber observation time is a separate quantity.
- Validate the spatial search on bad or missing associations, crowding and
  high proper motion. Its search region must span the epoch displacement.
  Record candidate pairs before a final assignment.
- Re-run the DR3 reference objects, compare velocities using controlled
  distances and RVs, then add new DR4 candidates and investigate changes.

The DR4 result model, cross-release association, measurement error calibration
and production crossmatch remain pending.

## Fields to confirm against the released archive

| Interface | DR3 implementation | DR4 items to verify |
| --- | --- | --- |
| Identity and epoch | `source_id` and row `ref_epoch` | Winning astrometric source, solution origin and the draft J2017.5 epoch |
| Measurement covariance | Five errors and ten correlations in α*, δ, parallax, μα*, μδ order | Solution-specific availability, parameter mask and covariance layout |
| Cross-release match | The MWS published Gaia DR3-association and public DR3 mirror | Confirm the DR3/DR4 ID directions, separation units, propagation and probable-match flags in the released association table |
| Quality | DR3 RUWE and astrometric solution diagnostics | Confirm revised RUWE normalization, reliability and blended-source flags, and NSS provenance |
| Distance inputs | SpecDis and published distances for the DR3 baseline | Confirm the parallax correction and its sign and check distance-model use of Gaia astrometry before combining likelihoods |

When the mirror is incomplete, use a public Gaia download or a small archive
query for the relevant sky regions. Keep the DESI target list and cached
data on the compute system. Compare release adapters on the same public
literature sample before scanning newer DESI products.

## References

- [ESA Gaia DR4](https://www.cosmos.esa.int/web/gaia/dr4)
- [Gaia public data at NERSC](https://portal.nersc.gov/project/cosmo/data/gaia/)
- [DESI DR1 MWS data model](https://desi-mws-dr1-datamodel.readthedocs.io/en/latest/mwsall.html)
