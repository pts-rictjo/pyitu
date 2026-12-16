# P.835 Annex 3 vertical-coverage study

This example quantifies how finite vertical coverage in a spatially resolved
P.835 Annex 3 atmospheric tile affects P.676 gaseous attenuation on slant
paths. It compares three atmospheric inputs on identical straight-ray
geometry and with the same P.676 specific-attenuation integration:

1. P.835 Annex 1 reference atmosphere over the complete ray;
2. Annex 3, truncated at the highest altitude jointly valid for pressure,
   temperature, water-vapour density and geometric altitude along the ray;
3. Annex 3 below that common altitude, continued with Annex 1 above it.

The Annex 1 result is a comparison reference, not ground truth for the
spatially resolved Annex 3 climatology. The hybrid is an experimental
engineering construction, not an ITU-R prescribed method. No smoothing is
applied at the transition: the atmospheric-state mismatch is reported so that
its consequences remain visible.

## Data preparation

The example consumes a prepared regional tile generated from the official
P.835-7 Annex 3 ERA5 binary maps. See `tools/extract_p835_annex3_region.py` and
the atmosphere documentation for downloading/extracting the official maps.
The tile must cover the complete horizontal footprint of every ray sample. The reduced configuration explicitly opts into a maximum 50 m lower-boundary bridge to accommodate the lowest ERA5 model level; this is the documented engineering approximation in `extend_field_lower_boundary`, not an ITU-R P.835 extrapolation. Set `lower_boundary_extension_max_m` to `null` for a strict no-extension run.
For the reduced Stockholm case, use a regional tile with adequate margin around
59.33 N, 18.07 E; low-elevation paths travel farther horizontally than zenith
paths, so a point-sized tile is insufficient.

## Run

From the repository root, after installing the package and dependencies:

```bash
python examples/validation/p835_vertical_coverage/study.py \
  --tile path/to/prepared/annex3-tile \
  --config examples/validation/p835_vertical_coverage/stockholm_reduced.json \
  --output results/p835_vertical_coverage_stockholm.json
```

The command writes JSON (full provenance and diagnostics) and CSV (scalar
case results). The reduced configuration has 108 cases: four azimuths, three
elevations, three frequencies and three segment resolutions (1,024, 2,048
and 4,096). Compare adjacent resolutions to assess numerical convergence.

## Interpretation and limitations

- `annex1_upper_path_contribution_db` is the actual Annex 1 contribution
  integrated above the transition altitude. `annex1_reference_minus_annex3_truncated_db`
  compares the complete Annex 1 path with the truncated Annex 3 lower path; it
  combines lower-atmosphere climatology differences and the omitted upper path,
  so it must not be interpreted as the upper-atmosphere contribution alone.
- `hybrid_minus_annex1_db` measures the difference between the hybrid and the
  Annex 1 reference on matched ray geometry.
- `transition_state_mismatch_at_first_ray_sample` and
  `transition_state_mismatch_max_abs_along_ray` report pressure, temperature
  and water-vapour density differences at the transition altitude.
- The ray is straight and uses a spherical Earth. It is not the refracted
  P.676-13 §2.2.1 layered slant-path method. This separation is intentional:
  all atmospheric alternatives share the same geometry, so the experiment
  isolates profile effects.
- The study excludes rain, cloud liquid water, scintillation, terrain,
  instantaneous weather and uncertainty in the ERA5 climatology.
- Segment-convergence testing should be performed before interpreting small
  differences. Increase `n_segments` and compare results.

This is an experimental research example, not a normative ITU-R method and
not evidence that Annex 1 is a physically correct continuation of Annex 3.
