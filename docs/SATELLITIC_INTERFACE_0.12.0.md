# `satellitic` propagation interface — pyitu 0.12.0

## Scope and ownership

`pyitu` provides propagation physics. `satellitic` remains responsible for
orbital and ground-station geometry, visibility, transmission eligibility,
antenna pointing/gain evaluation, scenario orchestration and interference
aggregation. The interface intentionally accepts already-constructed ray
segments; it does not depend on a trajectory format or on `satellitic` types.

This keeps `pyitu` reusable and allows the simulator to stream trajectory
chunks without transferring complete trajectories or coupling the propagation
package to a particular orbital engine.

## Batched spatial-ray API

For a prepared NumPy atmospheric tile, the convenience entry point samples the
3-D field at every ray segment before integration:

```python
from pyitu.atmosphere import sample_and_integrate_path_batch
result, atmospheric_valid = sample_and_integrate_path_batch(
    prepared_field, frequency_ghz, latitude_deg, longitude_deg,
    altitude_km_amsl, segment_length_km, valid_segment_mask=padding_mask
)
```

The JAX counterpart `sample_and_integrate_path_batch_jit` accepts a device-ready
field from `prepare_jax_field` and performs sampling plus propagation without a
host round-trip. Both convenience functions return/retain the atmospheric
validity mask so the caller can distinguish unavailable atmospheric samples
from valid zero-length/padded segments.

The lower-level NumPy reference API accepts already sampled segment states:

```python
from pyitu.atmosphere import integrate_path_batch

result = integrate_path_batch(
    frequency_ghz,             # scalar or broadcastable to ray dimensions
    pressure_dry_hpa,          # (..., n_segment)
    vapour_pressure_hpa,       # (..., n_segment)
    temperature_k,             # (..., n_segment)
    segment_length_km,         # (..., n_segment)
    valid_segment_mask=mask,   # optional, same/broadcastable shape
)

attenuation_db = result.attenuation_db
path_length_km = result.path_length_km
valid_segments = result.valid_segment_count
```

All atmospheric arrays share a final segment axis. Any preceding dimensions
identify independent rays. For a common constellation calculation these can
be `(n_station, n_satellite, n_segment)`; for a streamed simulation chunk they
can be `(n_station, n_satellite_in_chunk, n_segment)`. Frequency can be scalar,
per-satellite `(n_satellite,)`, per-station `(n_station, 1)`, or a full array
broadcastable to the leading ray dimensions.

The returned attenuation is one value per ray. `pyitu` does not sum or average
rays and does not add powers in dB. The simulator should apply antenna gains,
polarisation/coupling and receiver/system terms as appropriate, convert each
interfering contribution to linear power, sum linear powers by victim receiver,
and only then convert the aggregate to dB.

### Padded and streamed batches

Use a fixed `n_segment` dimension for accelerator-friendly batches and set
`valid_segment_mask=False` for padded entries. Masked atmospheric entries may
contain NaN; they are replaced with harmless values before evaluating P.676,
then contribute zero path length and zero attenuation. Valid entries must
have finite dry pressure and vapour pressure (both non-negative), positive
temperature, and finite non-negative segment lengths. The NumPy entry point
checks these constraints. JAX kernels are pure numerical functions and expect
scenario validation to have been done before compilation/execution.

### JAX execution

```python
import jax.numpy as jnp
from pyitu import configure_jax_precision, resolve_precision
from pyitu.atmosphere.jax import integrate_path_batch_jit

policy = resolve_precision("float64")
configure_jax_precision(policy)  # once, before device arrays / JIT traces

attenuation_db, path_length_km, valid_count = integrate_path_batch_jit(
    jnp.asarray(frequency_ghz, dtype=policy.numpy_dtype),
    jnp.asarray(pressure_dry_hpa, dtype=policy.numpy_dtype),
    jnp.asarray(vapour_pressure_hpa, dtype=policy.numpy_dtype),
    jnp.asarray(temperature_k, dtype=policy.numpy_dtype),
    jnp.asarray(segment_length_km, dtype=policy.numpy_dtype),
    jnp.asarray(valid_segment_mask),
)
```

Choose one precision per execution and cast all floating inputs consistently.
JAX x64 is process-wide; configure it once before arrays and traces are created.
Do not toggle it between concurrent studies. Float64 execution is supported by
the API, but actual GPU/ROCm performance and parity must be measured on the
target system. This release's tests exercise the available CPU JAX backend.

## Recommended simulator data flow

1. `satellitic` computes satellite and station positions, local ENU geometry,
   elevation/azimuth, visibility and the separate transmit-eligibility mask.
2. `satellitic` constructs atmospheric ray segments for each station/satellite
   pair. Segment states are `p_dry`, `e`, `T` and geometric `ds` in km. The
   source can be ERA5 Annex 3 climatology or another prepared weather/profile
   source; the chosen source/time semantics must be recorded in the scenario.
3. Pack rays into bounded chunks. Reuse prepared atmospheric tiles and keep
   arrays on the JAX device between sampling and propagation where possible.
4. Call `integrate_path_batch_jit` to obtain per-ray gaseous attenuation.
5. Evaluate transmit/receive antenna gains and other link terms in the
   simulator's geometry/orchestration layer.
6. Form per-link received interference in linear units and aggregate by victim
   station/receiver. Apply short-term and long-term I/N criteria after the
   appropriate time/statistical aggregation.

The current batch kernel models P.676 gaseous attenuation only. Rain (P.838),
cloud/fog, scintillation, clutter, polarisation coupling and antenna patterns
remain separate model calls; they are not silently combined into this result.

## Explicit non-goals

- No SGP4/TLE/TRJ parsing or orbital propagation in `pyitu`.
- No station coordinate conversion, boresight selection, elevation mask or
  visibility decision in `pyitu`.
- No antenna gain multiplication or EIRP/received-power link budget wrapper.
- No cross-ray interference aggregation, threshold decision or time statistic.
- No claim of full ERA5 time-dependent weather; the Annex 3 dataset currently
  supported by `pyitu` is the documented 1991–2020 climatological product.
