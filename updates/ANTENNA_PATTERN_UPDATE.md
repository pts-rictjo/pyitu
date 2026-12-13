# pyitu 0.5.0 — tabulated antenna pattern update

## Delivered

- A reusable `AntennaPattern` data model for rectangular boresight-relative
  azimuth/elevation grids.
- Co-polar and optional cross-polar gain surfaces in dBi.
- Bilinear interpolation shared in convention by NumPy and JAX.
- Periodic azimuth wrapping for full-revolution grids without duplicate
  endpoints; deterministic clamping at elevation and non-periodic azimuth
  boundaries.
- Optional JAX evaluation designed for `jax.jit` and `jax.vmap`.
- Safe NPZ persistence (`allow_pickle=False` on load).
- Documentation and tests for interpolation, seam wrapping, validation,
  persistence, JIT and vmap.

## Validation

`PYTHONPATH=src pytest -q`: **41 passed, 1 skipped**. The skipped test is the
optional ITU-Rpy comparison because `itur` is not installed. `compileall` and
an import/version smoke test passed.

JAX parity tests use a 5e-6 dB tolerance to account for the default float32
execution in this environment. No global JAX precision setting is changed.

## Explicit limitations

This update is a tabulated-pattern foundation, not a complete antenna
measurement interchange system. It currently has one frequency slice per
pattern, rectangular angular grids, scalar co/cross gain surfaces, and no
polarisation-basis rotation, phase, irregular mesh, or vendor-specific CSV
importers. The conversion from ECEF/ENU line-of-sight geometry to boresight-
relative angular offsets remains the responsibility of `satellitic`.
