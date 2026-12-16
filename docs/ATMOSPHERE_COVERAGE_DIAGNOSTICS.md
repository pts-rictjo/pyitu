# Atmospheric coverage diagnostics

`pyitu.atmosphere.sample_field()` remains strict: it does not extrapolate below
or above the finite altitude/value range of any contributing horizontal grid
column. Missing internal levels are filtered using a common validity mask across
altitude, pressure, temperature and water-vapour density. The three state
variables are interpolated on the same jointly valid source levels.

Use `diagnose_field_coverage()` to explain a rejected sample without changing
that policy:

```python
from pyitu.atmosphere import diagnose_field_coverage

report = diagnose_field_coverage(field, latitude_deg, longitude_deg,
                                 altitude_km_amsl)
for sample in report["samples"]:
    print(sample["flat_index"], sample["reasons"])
    for corner in sample["corners"]:
        print(corner["latitude_deg"], corner["longitude_deg"],
              corner["bilinear_weight"], corner["variables"])
```

The input coordinates are broadcast using NumPy rules. The result is a
JSON-serialisable dictionary. Each sample reports whether it is inside the
tile, its contributing (non-zero-weight) corners, the jointly valid altitude range
for each variable at each corner, and a reason when coverage is insufficient.
The diagnostic does not interpolate, extrapolate, modify the field, or change
the validity result from `sample_field()`.


## Lower-boundary sample provenance

Fields returned by `extend_field_lower_boundary()` carry an internal mask for
synthetic levels. `sample_field()` preserves its strict validity rules, while
`AtmosphericState.lower_boundary_extension_used` reports, for each sample,
whether a positive-weight horizontal corner used one of those synthetic
levels in vertical interpolation. Native samples remain `False`; invalid
samples are not counted as extension-dependent by the `satellitic` provider.

This provenance identifies actual sampled states, unlike the extension
inventory, which lists all columns modified in a tile (including columns that
may never intersect a ray interpolation stencil). The mask is carried by the
in-memory field and is not an ITU-R P.835 classification.

## P.835 vertical-coverage study

The research example in `examples/validation/p835_vertical_coverage/`
quantifies the finite vertical coverage of Annex 3 for slant-path gaseous
attenuation. It compares a complete Annex 1 reference, a truncated Annex 3
lower path, and an experimental Annex 3 + Annex 1 hybrid. The example uses
matched straight-ray geometry and reports the Annex 1 upper-path contribution
separately from differences between the lower-atmosphere profiles. See its
README for assumptions and limitations.
