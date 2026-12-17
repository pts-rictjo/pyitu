# P.452 and P.619 implementation status

The P.452-18 Attachment 2 implementation now includes horizon geometry (equations 137-141) and smooth-Earth/effective-height profile analysis (equations 146-157). It does **not** implement P.452 terrestrial propagation loss.

| Recommendation | Current edition | Published overall scope | pyitu status |
|---|---:|---:|---|
| ITU-R P.452 | -18 (2023) | 0.1–50 GHz propagation procedure | Attachment 2 profile geometry and terrain preparation only |
| ITU-R P.619 | -6 (2025) | 0.1–100 GHz | Partial; selected mechanisms implemented |

`p452_horizon_geometry` implements the horizon elevation and horizon-distance
selection from P.452-18 Attachment 2 equations (137)–(141), including the
line-of-sight horizon-distance selection in equation (141a). It is a geometry
helper used to supply the horizon inputs needed by P.619-6 §2.6 equation (13).
It must not be interpreted as a P.452 propagation prediction. The P.452
propagation procedure is limited to 50 GHz and must not be used as an E-band
propagation-loss model.

Both numerical kernels accept arrays with the profile sample axis last. Leading
axes are independent links. Padded batches use a boolean validity mask with
valid samples contiguous from the first point and padding only at the end.
The implementation uses broadcasting, elementwise expressions, `max`,
`argmax`, and gather operations; it contains no Python loop over terrain
samples. Both private array kernels are tested with `jax.numpy` under `jax.jit`;
leading batch dimensions are ready for `jax.vmap`.

`great_circle_profile_coordinates` provides equally spaced spherical
interpolation of latitude/longitude coordinates. `prepare_terrain_profile`
accepts a user-supplied sampler. The optional `RasterioTerrainSource` adapter
now handles raster CRS transformation and nearest-pixel DEM sampling, with an
explicitly declared vertical datum and units. It does not convert vertical
datums, mosaic tiles, or fill nodata. See `TERRAIN_DATA_PREPARATION.md` for
sampling, QC and station-surroundings interfaces.

`prepare_raster_terrain_profile` chooses endpoint-inclusive sample counts
from local DEM pixel spacing, subject to an optional maximum. The centreline
remains the P.452 input. `sample_station_surroundings` creates separate radial
terrain diagnostics around a station; those samples are never silently
inserted into the path profile. `assess_terrain_profile_quality` reports
nodata gaps, spacing and abrupt steps without modifying source heights.

P.619 remains partial. Negative-elevation terrain diffraction, finite-width
screens, clutter, building entry, precipitation scatter, differential rain
attenuation, full multiple-entry procedures and independent official terrain
reference-vector validation remain outstanding.

## Terrain and diffraction additions in pyitu 0.12.21

- `resolve_terrain_profile_nodata` makes nodata handling explicit: reject by
default, or bounded internal linear interpolation only when explicitly
selected with `max_gap_samples`; endpoint extrapolation is prohibited.
- `p526_finite_width_screen_diffraction_loss` implements P.526-16 §5.1's
three-edge finite-width screen estimate, returning both minimum (amplitude
addition, eq. 71) and average (power addition, eq. 72) estimates.
- `p619_slant_path_diffraction_loss` can accept negative apparent elevation
only with `allow_negative_elevation=True`. The caller must provide a valid
refracted ray-height profile and validate Earth-space path geometry. P.526-16
warns that its blended slant-path model may underestimate diffraction over
smooth terrain beyond line of sight; this mode remains explicitly partial.
- None of these additions changes the P.452 propagation frequency scope or
turns P.452 into an E-band model.
