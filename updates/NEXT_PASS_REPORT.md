# pyitu 0.4.0 development report

## Scope

Introduced the first optional JAX backend while retaining NumPy as the
reference implementation and preserving the existing public NumPy API.

## Implemented

- P.676-13 dry continuum and line-by-line gaseous attenuation kernels.
- P.835-7 Annex 1 global profile and geometric-to-geopotential conversion.
- JAX interpolation over a prepared one-dimensional atmospheric profile.
- F.699-9 and S.1528-1 recommends 1.2 antenna pattern kernels.
- Optional `jax` dependency extra; normal package import remains JAX-free.
- Tests compare JAX eager/JIT outputs against NumPy and exercise `vmap`.

## Validation

Run `PYTHONPATH=src pytest -q`. The current development environment has JAX
0.9.0.1 on CPU. The JAX tests pass against the installed CPU backend. The
optional ITU-Rpy external P.676 test is skipped because `itur` is not installed.
A package wheel has not been built in this environment because Hatchling is
not installed; the release ZIP is an archive of the source tree, not a wheel.

## Known limitations

- JAX coverage is intentionally partial; see `docs/JAX_BACKEND.md`.
- P.835 JAX profile implements Annex 1 global reference atmosphere only.
- P.676 JAX kernel accepts broadcast-compatible inputs; physical/domain checks
  must be performed before entering a compiled simulation kernel.
- The current profile interpolation helper is for a single 1-D profile.
- The NumPy reference and JAX float32 results can differ slightly; tests use
  tolerances appropriate to float32. Applications requiring float64 should
  set JAX x64 policy at application startup and validate accordingly.
- GPU acceleration was not tested; this environment exposed a JAX CPU device.

## Recommended next increment

Add P.838-3 rain specific attenuation, P.618 statistical helpers where useful,
S.1528-1 recommends 1.3, and a reusable tabulated antenna-pattern object with
JAX interpolation. Then integrate a complete batched path-loss/antenna/gas
attenuation kernel into `satellitic` and benchmark chunk sizes on target GPU
hardware.
