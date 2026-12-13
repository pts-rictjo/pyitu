# pyitu 0.12.0 release report

## Scope

0.12.0 adds the batched spatial propagation interface intended for integration
with `satellitic`. It preserves the package boundary: `pyitu` handles ITU-R
propagation and atmospheric state sampling; `satellitic` handles orbit/station
geometry, visibility and transmission rules, antenna pointing, link budgets,
scenario scheduling and interference statistics.

## New API

- `pyitu.atmosphere.integrate_path_batch`
- `pyitu.atmosphere.sample_and_integrate_path_batch`
- `pyitu.atmosphere.jax.integrate_path_batch_jax`
- `pyitu.atmosphere.jax.integrate_path_batch_jit`
- `pyitu.atmosphere.jax.sample_and_integrate_path_batch_jax`
- `pyitu.atmosphere.jax.sample_and_integrate_path_batch_jit`

Batched ray arrays use arbitrary leading dimensions and a final segment axis.
Frequency is scalar or broadcastable over ray dimensions. Optional masks allow
fixed-shape padded chunks and safely exclude padded NaN state values. The
prepared-tile convenience APIs combine atmospheric interpolation with the
per-ray P.676-13 gaseous path integral. Results retain independent per-ray
attenuation, path length and valid segment counts; they do not aggregate rays.

## Validation performed

- Full test suite: **108 passed, 2 skipped**.
- Both skips are optional external ITU-Rpy comparisons because `itur` is not
  installed in this environment.
- New tests cover station × satellite × segment batch shape, scalar and
  per-ray frequencies, padded NaN segments, invalid frequency/length inputs,
  prepared-tile NumPy sampling, prepared-tile JAX sampling, and float32/float64
  JAX batch parity against the NumPy reference.
- `python -m compileall -q src tests` passed.
- `pyproject.toml` TOML and `recommendations.json` JSON parse checks passed.
- Public import smoke test passed; `pyitu.__version__` reports `0.12.0`.
- JAX execution was tested on CPU only. AMD ROCm / GPU execution and performance
  are not validated here.

## Known limitations

- Atmospheric paths are supplied by the caller or sampled from a prepared
  atmospheric tile. This release does not create orbital or ground-station
  geometry, determine elevation/visibility, or decide transmission eligibility.
- The new batch model integrates P.676 gaseous attenuation only. Rain, cloud,
  scintillation, antenna gains and link-budget terms remain separate model calls.
- Interference must be accumulated in linear power by the simulator, not by
  summing the returned dB values.
- The supported P.835 Annex 3 ERA5 product remains a 1991–2020 climatology, not
  instantaneous weather.
- Optional independent ITU-Rpy path validation was not run because the optional
  package is unavailable in this environment.
- No wheel build is claimed; this release artifact is the tested source tree.
