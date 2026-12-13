# pyitu 0.10.0 release report

## Delivered

- Source-independent atmospheric provider contract and shared field/state models.
- ITU-R P.835-7 Annex 3 ERA5 1991–2020 annual/monthly binary-map reader.
- Read-only memory-mapped global maps and regional tile extraction.
- Per-column geometric-altitude interpolation followed by bilinear horizontal interpolation.
- Explicit `e = rho*T/216.7` and `p_dry = P_total - e` derivation.
- Persistent regional tile cache and explicit reusable JAX device-field preparation.
- JAX-native batched/JIT-compatible sampler.
- Expert methodology document: `ATMOSPHERE.md`.

## Validation performed

- Atmospheric subsystem tests: 5 passed.
- Non-JAX suite: 59 passed, 1 skipped (optional `itur` dependency unavailable), 27 JAX tests deselected for separate execution.
- JAX-focused suite (new atmospheric tests, P.676/P.838 JAX and P.835 Annex 2 JAX): 29 passed.
- Combined executed tests: 88 passed, 1 skipped.
- `compileall`, package import/version, registry lookup, JSON and TOML smoke checks passed.
- Synthetic binary maps validated the Annex 3 `(longitude, latitude, level)` storage interpretation and regional extraction.
- JAX CPU parity and JIT validated. GPU/ROCm execution was not tested.

## Not completed / limitations

- No actual 2.3 GB Annex 3 period was downloaded or tested end-to-end in this environment.
- No automatic ITU data download or ZIP extraction.
- No P.676 path integration, P.676-13 section 5 grid-point attenuation method, refraction/bending or excess path length.
- No time-dependent weather or temporal interpolation.
- No wheel/sdist build: Hatchling is not installed in the environment.

The release is a validated first atmospheric data/sampling layer, not a complete
Earth-space atmospheric propagation implementation.
