# pyitu 0.12.21 release report

## Scope

This release completes another part of the terrain/diffraction foundation in
`pyitu` only. No `satellitic` source or adapter was changed.

## Implemented

1. `p526_finite_width_screen_diffraction_loss` implements the P.526-16 §5.1
   three-knife-edge finite-width screen approximation. Inputs are signed
   top/left/right edge heights relative to the direct ray and the two terminal
   distances for each edge. The API returns both equation (71) minimum and
   equation (72) average diffraction estimates; the primary result is the
   average estimate. The model remains partial because it is not UTD/full-wave
   analysis and does not model material transmission/reflection.
2. `p619_slant_path_diffraction_loss` supports negative apparent elevation
   only when explicitly enabled. The caller must provide P.619 Attachment-E
   refracted ray heights and independently verify valid Earth-space geometry.
   The P.526-16 caveat that the blended model can underestimate diffraction
   over smooth terrain beyond line of sight is surfaced in warnings.
3. `resolve_terrain_profile_nodata` rejects missing samples by default. Its
   explicit linear mode fills only bounded internal gaps, requires
   `max_gap_samples`, prohibits endpoint extrapolation, records provenance,
   and leaves the input profile unchanged.

## Validation

- Full test suite: **190 passed, 3 skipped**.
- Skips: optional `itur` dependency unavailable in two tests; Stockholm
  atmosphere profile extract not mounted in one test.
- Python source compilation and public API import checks passed.
- Recommendation registry JSON parsed successfully.
- ZIP archive integrity verified.
- Wheel build was not attempted because `hatchling` is not installed in the
  execution environment; the source archive is complete.
- Tests independently evaluate the finite-screen edge parameters and the
  equation (71)/(72) amplitude/power aggregations.
- Negative-elevation opt-in and default rejection are tested; the positive
  elevation contract is regression-tested.
- Nodata reject/linear policy, gap bounds, endpoint handling and input
  immutability are tested.
- Registry JSON parsing and package compilation are included in release audit.

## Applicability and limitations

- P.619 diffraction frequency applicability remains 0.1–100 GHz.
- P.526-16 §5.1 is a simplified three-independent-edge model; complex screens,
  finite conductivity, ground interaction, reflection and UTD are not modeled.
- Negative-elevation slant diffraction is a caller-controlled extension and
  remains partial; it is not a validated substitute for a dedicated smooth
  beyond-horizon terrain method.
- Linear DEM nodata filling is not normative and should be used only after
  profile QC and a documented gap-size policy.
- P.452 profile geometry support remains distinct from P.452 propagation loss;
  P.452 propagation is not used as an E-band model.
