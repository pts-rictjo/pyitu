# Atmospheric coverage diagnostics

`pyitu.atmosphere.sample_field()` remains strict: it does not extrapolate below
or above the finite altitude/value range of any contributing horizontal grid
column. Missing internal levels are filtered independently for each variable.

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
tile, its contributing (non-zero-weight) corners, the finite altitude range
for each variable at each corner, and a reason when coverage is insufficient.
The diagnostic does not interpolate, extrapolate, modify the field, or change
the validity result from `sample_field()`.
