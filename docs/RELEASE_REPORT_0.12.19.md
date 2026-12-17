# pyitu 0.12.19 release report

## Added

- `p452_smooth_earth_profile_analysis`: P.452-18 Attachment 2 equations
  (146)-(157), including the least-squares smooth-Earth surface, modified
  smooth-Earth heights for diffraction, distinct effective antenna heights
  for diffraction and ducting, smooth-surface slope and terrain roughness
  parameter `h_m`.
- The numerical core `_p452_smooth_earth_kernel` accepts a NumPy-like array
  namespace and uses fixed-shape broadcasting, reductions, elementwise
  operations and gathers. Profile samples are on the final axis; leading
  dimensions are independent links. Padded batches use a contiguous-prefix
  validity mask.

## Important interpretation

P.452 defines separate effective-height conventions for its diffraction
model and ducting/layer-reflection model. The API reports both sets and does
not collapse them into one generic `effective_height`. The smooth-Earth fit
uses equations (147)-(150); the diffraction correction uses (151)-(153); the
independently clipped ducting surface and slope use (154)-(155); effective
heights and terrain roughness use (156)-(157).

This is profile geometry only. It does not implement P.452 propagation loss,
meteorological interpolation of time-dependent effective Earth radius, or
any extension of P.452's propagation frequency scope to E-band. P.452 horizon
geometry remains a distinct helper for the P.619 ducting adjustment inputs.

## Validation

- Full suite: 181 passed, 3 skipped.
- Equations (147)-(150) compared against an independent scalar summation.
- Effective-height calculations checked against equations (154) and (156).
- Padded batched profiles and invalid horizon intervals tested.
- Pure array kernel compiled with `jax.jit` and compared against NumPy.
- Optional external ITU comparisons and one unavailable Stockholm profile
  fixture account for the three skips.

## JAX design

The numerical kernel is backend-neutral and JAX-JIT tested. Public input
validation, dataclass/result packaging and DEM sampling remain NumPy/Python
orchestration. This is JAX-compatible numerical core, not yet a full package
backend selector.
