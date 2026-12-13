# Maintenance audit — pyitu 0.8.0

## Scope of this update

This release adds the optional JAX backend for ITU-R P.838-3 rain specific
attenuation. The NumPy implementation remains the validation/reference API.

## P.838-3 JAX coverage

- Added `p838_rain_coefficients` for the analytic regression fits and the
  effective elevation/polarization equations (4) and (5).
- Added `p838_rain_gamma` for equation (1), including H/V/circular and
  arbitrary linear polarization tilt.
- Supports frequency-by-geometry broadcasting and JIT/vmap composition.
- Keeps JAX optional and does not change global precision settings.
- Physical input validation remains in the NumPy API / scenario preparation
  layer, not inside compiled numerical kernels.

## Validation status

- Full suite: 65 passed, 1 skipped.
- Skip: optional independent ITU-Rpy test (`itur` is not installed).
- Python compileall, TOML/JSON parsing, import/version smoke tests passed.
- JAX CPU exercised; accelerator/GPU execution is not verified.
- Float32 is JAX's default precision in the test environment; float64 parity
  requires the consuming application to enable JAX x64 before creating arrays.
- Wheel build was not attempted as part of this update.

## Remaining P.838/P.835 work

- P.835-7 Annex 2 seasonal profiles still have no JAX kernel.
- P.835-7 Annex 3 ERA5 gridded profiles are not implemented.
- P.618 rain-path integration and long-term statistical prediction remain
  outside P.838.
