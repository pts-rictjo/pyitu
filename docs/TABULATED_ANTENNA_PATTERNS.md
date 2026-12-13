# Tabulated antenna patterns

## Data convention

`AntennaPattern` stores boresight-relative angular offsets in degrees. The
azimuth and elevation axes must be finite, one-dimensional, strictly
increasing arrays with at least two samples. Gain arrays are dBi and have
shape `(n_elevation, n_azimuth)`. Co-polar gain is mandatory; cross-polar gain
is optional and must have the same shape.

For periodic azimuth, supply one complete revolution without repeating the
endpoint. For example, `-180, -179, ..., 179` is valid; including both -180 and
+180 duplicates the same direction and is rejected. Queries are wrapped into
the interval beginning at the first azimuth sample. For non-periodic azimuth,
queries clamp to the tabulated range. Elevation always clamps to the tabulated
range. No extrapolation is performed.

## Interpolation

Both NumPy and JAX use bilinear interpolation on the rectangular grid. This
preserves exact values for planar surfaces in azimuth/elevation coordinates
and avoids introducing a dependency on SciPy in the simulation kernel. It is
not a spherical interpolation method; for very wide angular extents or highly
curved patterns, validate the grid density and interpolation error.

## NumPy and JAX

`pattern.evaluate(...)` is the reference NumPy implementation.
`pattern.evaluate_jax(...)` uses the optional JAX backend and can be embedded
in `jax.jit`, `jax.vmap` and larger propagation kernels. The pattern object is
prepared once; its arrays become constants/arguments to the JAX computation.

For large scenario runs, construct patterns before entering the simulation
loop and avoid converting query or gain arrays between NumPy and JAX in each
frame. Chunk large station/satellite arrays to control memory consumption.

## File format

`to_npz` and `from_npz` provide a compact portable NumPy archive. Loading uses
`allow_pickle=False`; metadata is JSON encoded. The NPZ format is intended for
numeric pattern data and simple descriptive metadata, not arbitrary Python
objects.

## Scope and next work

Current limitations:

- Rectangular azimuth/elevation grids only.
- One frequency slice per pattern object.
- No separate frequency interpolation or frequency-dependent phase.
- No spherical/triangular mesh interpolation.
- No polarisation-basis rotation or conversion between Ludwig definitions.
- No automatic conversion from vendor-specific CSV formats.

A later extension should add a frequency axis and explicit polarisation
conventions, plus importers for common measurement/export formats. The
coordinate transform from Earth-fixed station/satellite geometry into the
antenna boresight frame belongs in `satellitic` or a dedicated geometry layer,
not in this pattern interpolation class.
