# Optional JAX backend

## Design contract

`pyitu` keeps NumPy as its reference implementation and makes JAX an optional
backend for repeated numerical kernels. The base package remains importable
without JAX installed. Import `pyitu.jax_backend` (and the relevant
`pyitu.atmosphere.jax` modules) explicitly when using JAX.

The JAX functions are pure array operations and can be composed into a larger
`jax.jit` function or vectorised with `jax.vmap`. The library does not globally
select a device, move application arrays to a device, or convert results back
to the host. `configure_jax_precision` is the explicit exception that configures
the process-wide x64 policy when requested.

## Existing numerical kernels

| Function | Model | Notes |
|---|---|---|
| `p676_nd`, `p676_gasattenuation` | P.676-13 | Line-by-line gaseous attenuation |
| `p835_geometric_to_geopotential`, `p835_atmosphere_environment` | P.835-7 Annex 1 | Standard atmosphere |
| `p835_seasonal_atmosphere_environment` | P.835-7 Annex 2 | `season` is static under JIT |
| `interpolate_atmosphere_profile` | Prepared profile | Endpoint clamping |
| `f699_9` | F.699-9 | JIT callable supplied |
| `s1528_1` | S.1528-1 | `LN` is a static model choice |
| `p838_rain_coefficients`, `p838_rain_gamma` | P.838-3 | `pol` is static under JIT |
| `tabulated_pattern_gain` | Tabulated antenna pattern | Prepare and retain grids once |
| `f1245_3`, `f1245_3_generalized` | F.1245-3 | Main-text and Annex 1 models remain distinct |

The optional `pyitu.atmosphere.jax` package additionally provides prepared
grid-field transfer/sampling and P.676 slant, sampled-path and batched-path
integration. See `ATMOSPHERE.md` for the preparation and precision contract.

## Deliberate non-JAX work

Atmospheric/terrain file loading, ERA5 and DEM extraction, raster reprojection,
cache management, recommendation registry lookups, input validation, plotting
and report generation are host-side preparation or presentation tasks. They
should not be called in a repeated frame kernel.

P.619 currently has no JAX-native implementation in this source release.
P.452's terrain-profile equations have array-only internal kernels, but their
public functions currently perform NumPy conversion and host validation; they
are not public JAX entry points. P.526 diffraction also has no general public
JAX backend. See `JAX_BACKEND_AUDIT_0.12.24.md` for the detailed audit and
AI 1.10 implications.

## Validation and execution

JAX kernels intentionally do not perform full Python validation on traced
values. Validate frequency ranges, atmospheric physical constraints, antenna
domains, profile ordering and recommendation applicability during scenario
preparation. Keep the NumPy reference functions as the validation and parity
oracle.

JAX's default floating-point mode is generally float32. `pyitu` does not enable
64-bit mode globally. Applications that require float64 must configure JAX
before creating arrays or compiling kernels. The optional dependency extra
installs JAX but does not promise a particular JAXLIB build or accelerator.

## Intended satellitic integration

Prepare atmospheric profiles, antenna tables and frequency grids once on the
host. Transfer those prepared arrays to the chosen JAX device once, then keep
trajectory-derived geometry, antenna evaluation, supported propagation and
interference calculations on-device for as much of the inner loop as practical.
Batch and chunk satellite/station/frequency axes to control memory. Avoid
converting JAX arrays to NumPy and back during each frame.

## Float32 and float64 execution

Select an execution policy once with `resolve_precision`, call
`configure_jax_precision`, and prepare source fields with
`prepare_jax_field(field, policy)`. JAX x64 is process-wide. The library does
not toggle it back and forth for concurrent executions. Float32 inputs remain
valid; `auto` selects float64 if any floating atmospheric input is float64,
otherwise float32.
