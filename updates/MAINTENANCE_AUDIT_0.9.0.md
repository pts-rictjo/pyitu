# Maintenance audit — pyitu 0.9.0

## Scope

Adds the JAX-native implementation of P.835-7 Annex 2 seasonal reference
atmospheres. Together with the existing Annex 1, P.676-13 and P.838-3 kernels,
this allows a trajectory analysis pipeline to retain device arrays through
atmospheric profile evaluation and the principal gaseous/rain attenuation
calculations.

## P.835-7 Annex 2 JAX coverage

- All six published seasonal/latitude anchor profiles are evaluated using
  JAX expressions; no NumPy conversion or host callback occurs in the kernel.
- Latitude interpolation is performed on-device for the 15/45/60 degree
  anchor scheme.
- Southern hemisphere season reversal is performed using a device-side
  latitude mask.
- Height and latitude are broadcast elementwise. For a per-satellite batch,
  pass matching arrays; for a station-by-satellite matrix, broadcast the
  station and satellite axes explicitly in the caller.
- `season` is a static Python string and therefore a compilation-time choice.
  Compile/cache one variant per season used by a scenario.
- Physical domain validation belongs in scenario preparation. The hot kernel
  deliberately avoids host-side inspection of traced values.

## Streaming integration guidance

A fully JAX pipeline still requires the caller to avoid materializing each
trajectory frame as NumPy arrays. Decode trajectory chunks into JAX arrays (or
transfer each chunk once), compute geodetic/ENU geometry and atmospheric state
in JAX, then feed pressure/temperature/vapour pressure into P.676 and rain
attenuation into P.838 without converting intermediate results back to NumPy.
Keep static station configuration, season selection, antenna tables and
recommendation/model selection outside the per-frame compiled function.

The P.835 Annex 2 kernel is one necessary component, not a guarantee that the
whole satellitic analysis path is device-resident: trajectory decoding, time
handling, geodesy, ray/path integration, antenna-coordinate transforms,
aggregation and result serialization must also be audited for host/device
transfers. JAX CPU has been tested; GPU/ROCm execution is not verified here.

## Validation

- `tests/test_p835_seasonal_jax.py`: NumPy/JAX parity at all seasonal anchors,
  intermediate latitudes, hemisphere reversal, JIT, vmap and elementwise
  broadcasting.
- Full suite result recorded at release time below.
- JAX x64 is not enabled globally. Tolerances account for the configured JAX
  precision; consuming applications control precision before array creation.
