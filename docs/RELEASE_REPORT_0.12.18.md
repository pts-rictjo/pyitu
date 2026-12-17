# pyitu 0.12.18 release report

## Added

- `p452_horizon_geometry`: P.452-18 Attachment 2 equations 137-141, geometry
  only. Supports batched leading dimensions and padded profiles with a
  contiguous-prefix validity mask.
- `great_circle_profile_coordinates`: vectorized spherical great-circle
  interpolation for evenly spaced terrain sampling coordinates.
- `prepare_terrain_profile`: caller-supplied DEM sampler interface, endpoint
  coverage checks and explicit nodata fraction handling.

## Vectorization and JAX readiness

The horizon numerical kernel is expressed with broadcasting, elementwise
operations, reductions and indexed gathers. Profile samples are on the final
axis; leading axes represent independent links. This is compatible in shape
and operation style with a future `jax.numpy` implementation and `jax.vmap`.
The public API validates inputs with NumPy and returns the project's
`PropagationResult`. Its internal pure-array kernel is also exercised under
`jax.jit` in an optional test; Python validation, result packaging and DEM
sampling remain orchestration-layer operations.

## Scope and limitations

P.452 propagation loss is not implemented. Only Attachment 2 horizon geometry
is included to provide P.619 §2.6 equation (13) inputs. This geometry does not
make P.452's 0.1-50 GHz propagation model applicable at E-band. The spherical
profile coordinate helper is not an ellipsoidal geodesic solver. DEM sampling,
CRS conversion, vertical datum consistency and nodata interpolation remain
caller responsibilities. P.619 remains partial.
