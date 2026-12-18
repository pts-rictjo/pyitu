# JAX execution audit — pyitu 0.12.24 source archive

## Executive finding

The package already has a meaningful optional JAX execution path. The audited source contains device-native numerical kernels for antenna patterns, gaseous/rain attenuation, standard and seasonal atmospheric profiles, prepared atmospheric-field sampling, and P.676 path integration. These should be reused; no duplicate implementations were added in this audit.

This is not yet a complete JAX implementation of every propagation model. In particular, P.619 has no public JAX kernel set, and the P.452 terrain-profile functions currently expose NumPy-facing validation/result wrappers even though their internal array kernels are written in a NumPy/JAX-translatable style. The audit therefore does not certify a full P.619/P.452 JAX hot path.

## Existing JAX functionality

| Area | Existing implementation | Assessment |
|---|---|---|
| F.1245-3 | `jax_backend.f1245_3`, `f1245_3_generalized`, JIT callables | Implemented; reuse unchanged |
| F.699-9 | `jax_backend.f699_9`, JIT callable | Implemented; reuse unchanged |
| S.1528-1 | `jax_backend.s1528_1` | Implemented; use static `LN` when JIT compiling |
| Tabulated antenna patterns | `jax_backend.tabulated_pattern_gain`; `AntennaPattern.evaluate_jax` | Implemented; prepare grid once and reuse device arrays |
| P.676 gaseous attenuation | `p676_nd`, `p676_gasattenuation`, JIT callable | Implemented; coefficient tables are module constants |
| P.835 Annex 1 | `p835_geometric_to_geopotential`, `p835_atmosphere_environment` | Implemented |
| P.835 Annex 2 seasonal | `p835_seasonal_atmosphere_environment` | Implemented; `season` is a static compilation choice |
| P.838-3 rain | `p838_rain_coefficients`, `p838_rain_gamma` | Implemented; `pol` is static when JIT compiled |
| Prepared gridded atmosphere | `atmosphere.jax.prepare_jax_field`, `sample_jax` | Implemented; transfer prepared field once |
| P.676 slant/layer integration | `p676_slant_path_jax` | Implemented; layer states/grid preparation remain host-side |
| P.676 spatial path integration | `integrate_path_samples_jax`, `integrate_path_batch_jax`, `sample_and_integrate_path_batch_jax` | Implemented; supports padded batches and device-side integration |
| P.452 profile geometry | private array kernels `_p452_horizon_geometry_kernel`, `_p452_smooth_earth_kernel` | Kernel structure is JAX-translatable, but public wrappers convert to NumPy and perform host validation; no public JAX wrapper |
| P.619 | `p619.py` public functions | NumPy implementation only in this archive; no JAX-native P.619 execution path |
| P.526 diffraction | `diffraction.py` public functions | NumPy/SciPy-oriented reference path; no general public JAX backend |
| Terrain/ERA5/DEM acquisition | `terrain_sources.py`, atmosphere source/cache readers | Correctly host-side; file I/O, raster reprojection, source preparation and cache management should not be moved into JIT |
| Plotting, registry, reports | plotting/registry/tooling modules | Host-side by design; not hot-loop numerical work |

## Hot-path design contract

1. Resolve the numerical precision once per analysis execution. If float64 is required, call `configure_jax_precision("float64")` before creating JAX arrays or tracing any kernels. JAX x64 is process-wide; do not toggle it per frame or between concurrent studies.
2. Perform input validation, recommendation applicability checks, source loading, DEM/ERA5 sampling preparation, layer-grid construction, table parsing and antenna-grid construction before the frame loop.
3. Transfer immutable atmospheric fields, antenna grids, frequency grids and other static scenario arrays to the chosen JAX device once. Retain the returned device-side objects.
4. Keep trajectory-derived arrays and all repeated geometry, antenna, propagation and aggregation operations on-device. Avoid `np.asarray`, `float`, `.item()`, Python branching on traced values, device-to-host copies, or host callbacks inside a frame loop.
5. Compile a small number of stable shape/dtype variants. Chunk station/satellite/frequency axes to bound memory. Excessively changing shapes can trigger repeated compilation; padding plus masks is preferable where practical.
6. Use `jax.lax.scan` for sequential state/path recurrences and vectorized batch operations for independent links. Do not `vmap` an enormous all-to-all tensor without estimating its memory footprint.
7. Synchronize only at deliberate result/checkpoint boundaries when measuring runtime; JAX dispatch is asynchronous.
8. Keep NumPy reference functions as the host-side validation and parity oracle. JAX kernels intentionally omit many runtime domain checks so traced values remain compilable.

## AI 1.10 implications

- F.1245-3 can already be evaluated in the JAX link loop; no additional F.1245 work is needed for JAX functionality in this archive.
- P.676 gaseous attenuation and path integration, P.835 atmosphere, P.838 rain, and tabulated antenna interpolation can be composed without round-tripping per frame once their inputs are prepared.
- P.619 is a material gap for the intended earth-space propagation pipeline. It should be ported in stages, beginning with the deterministic numerical submodels actually selected by the study, and validated against the NumPy reference over boundary and broadcast cases. Do not attempt a mechanical full-file translation of P.619 in one step.
- P.452 is relevant to terrestrial path geometry and lower-frequency terrestrial propagation, but the recommendation's propagation procedure is limited to 50 GHz. It must not be used as an E-band propagation-loss model. Its existing profile kernels can be exposed through an explicitly JAX-native API if the terrestrial study needs them; that is separate from P.619.
- P.526 diffraction also lacks a general JAX path. Port only if the selected propagation method requires repeated profile diffraction in the device hot path.

## Validation performed for this audit

The focused JAX and F.1245 tests were run from the supplied source tree:

```text
pytest -q tests/test_jax_backend.py tests/test_p835_seasonal_jax.py tests/test_f1245.py
34 passed
```

This confirms the existing tested kernels and their tested NumPy/JAX parity, JIT or vectorization cases. It does not validate unported P.619/P.452 functions, GPU performance, or end-to-end `satellitic` throughput.

## Changes made

No numerical JAX implementation was changed or duplicated. This audit adds/updates documentation only. That is deliberate: the already implemented JAX kernels should remain stable, while the P.619 gap needs a scoped model-by-model implementation and independent parity tests rather than speculative wrappers.

## Recommended next implementation

Create a dedicated P.619 JAX implementation plan from the actual AI 1.10 propagation branches and the existing P.619 public API. Port the selected deterministic submodels as pure array kernels, preserve the current NumPy functions as validation references, and expose explicit JAX APIs with fixed-shape batch semantics. Separately expose the existing P.452 profile kernels through public JAX wrappers only if required by the terrestrial branch.
