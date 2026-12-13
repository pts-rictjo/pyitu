# pyitu 0.11.0 release report

## Scope

This release builds on 0.10.0 and adds P.676-13 path integration on top of the
atmospheric source interface:

- 922-layer P.676-13 ascending slant-path integration.
- Spherical Earth path geometry and P.453-14 layer refractivity/Snell updates.
- Four-corner grid-point attenuation interpolation for atmospheric tiles.
- Spatial path-sample integration for externally constructed rays.
- JAX/JIT kernels for layered, grid-point and spatial-sample integration.
- Optional independent P.676-13 exact slant-path comparison against ITU-Rpy.
- Expert documentation in `ATMOSPHERE.md` and `docs/P676_PATH_VALIDATION.md`.

## Validation performed

- Base suite: 69 passed, 2 skipped.
- JAX backend suite: 8 passed.
- P.835 seasonal JAX suite: 16 passed.
- Plotting suite: 2 passed.
- Focused P.676 path suite: 9 passed, 1 skipped.
- Python `compileall`, TOML/JSON parsing, package import and public API smoke
  checks passed.

The grouped test runs cover 95 passing tests and 2 optional skips. A single
combined pytest process exceeded the execution time limit in this environment;
the test groups completed independently.

## Independent implementation validation status

The optional ITU-Rpy path-comparison test is implemented. It selects ITU-Rpy
0.4.0 / P.676-13 exact slant-path mode and compares six frequencies against a
P.835 Annex 1 profile sampled exactly at the P.676 layer midpoints. It uses a
2e-5 dB absolute plus 2e-6 relative acceptance threshold.

ITU-Rpy was not installed in the build environment, and network access was
unavailable, so this test was skipped. It is therefore **not claimed as an
executed external comparison** in this release. Run it with:

```bash
pip install -e '.[external-validation,test]'
pytest tests/test_p676_path.py -k itur -v
```

## Known limitations

- Ascending Earth-space paths only; no descending path implementation.
- No atmospheric excess path length or brightness-temperature calculation.
- ERA5 grid-point integration stops at the highest common valid model level;
  no upper-atmosphere extrapolation is invented.
- The general spatial integrator consumes ray samples and segment lengths;
  geodetic/ECEF ray construction remains the caller's responsibility.
- JAX was tested on CPU only. ROCm/AMD GPU execution was not tested.
- JAX float32 differed from NumPy by up to approximately 2.7e-4 relative in
  the tested multi-frequency example; the parity tolerance is 4e-4. Applications
  needing tighter parity should evaluate JAX x64 at application level.
- Hatchling was unavailable, so no wheel was built. The source archive was
  created and ZIP integrity checked.
- Full-size official ERA5 maps were not present; atmospheric source and path
  integration tests use synthetic profiles/tiles.
