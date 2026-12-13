# P.676-13 path integration: validation plan and evidence

## Implemented numerical routes

1. `slant_path_attenuation`: P.676-13 §2.2.1 ascending 922-layer method.
2. `slant_path_grid_interpolated`: integrate four surrounding vertical columns
   independently, then bilinearly interpolate attenuation.
3. `integrate_path_samples`: integrate a caller-supplied spatially resolved ray.
4. JAX kernels mirror the layer and segment integration operations.

The layered path uses the P.676-13 exponentially increasing layer spacing,
spherical Earth radius 6371 km, P.453-14 radio refractivity and the P.676-13
Snell update. Atmospheric input uses total pressure and water-vapour density;
water-vapour partial pressure and dry-air pressure are derived as
`e = rho*T/216.7` and `p_dry = P_total-e`.

## Independent reference implementation

The optional test `tests/test_p676_path.py::test_optional_independent_iturpy_slant_path_comparison`
uses ITU-Rpy 0.4.0, selects P.676-13, and invokes its `mode="exact"` slant-path
method. It compares 10, 22.23508, 60, 118.750334, 183.310087 and 325.152888 GHz
at 30 degrees elevation. The acceptance threshold is 2e-5 dB absolute plus
2e-6 relative. This is intentionally a P.835 Annex 1 sea-level reference
atmosphere comparison, since ITU-Rpy's exact slant routine constructs that
standard atmosphere internally. It does not claim independent validation of
a moving ray through spatially varying ERA5 columns.

Run it with:

```bash
pip install -e '.[external-validation,test]'
pytest tests/test_p676_path.py -k itur -v
```

The release-preparation environment did not have network access and did not
contain ITU-Rpy, so this independent test was added but skipped locally. It
must be run in an environment with the optional dependency before treating
the independent path comparison as executed evidence. Existing independent
P.676-13 specific-attenuation validation remains in
`tests/test_external_itur.py`.

## Local numerical tests

The release preparation ran:

- P.676 path tests: 9 passed, 1 skipped (optional ITU-Rpy unavailable).
- Existing/base suite (excluding the separate legacy JAX and plotting modules): 69 passed, 2 skipped.
- JAX backend suite: 8 passed.
- P.835 seasonal JAX suite: 16 passed.
- Plotting suite: 2 passed.

The grouped runs cover all test modules separately (95 passed, 2 skipped in total; the P.676 path module is also listed separately above as a focused run). A single combined pytest
process exceeded the execution time limit in this environment, so no claim is
made that one monolithic full-suite invocation completed. JAX was tested on
CPU only; ROCm/GPU remains unverified.

## Numerical caveats

- JAX's default float32 path differed from NumPy by up to roughly 2.7e-4
  relative in the tested multi-frequency example. The parity test uses a
  4e-4 relative tolerance. Applications requiring tighter agreement should
  evaluate with JAX x64 enabled and benchmark their own hardware/configuration.
- ERA5 Annex 3 profiles do not necessarily reach the full 100 km upper layer
  boundary. The ERA5 grid-point method integrates only through the highest
  common valid profile altitude; it does not invent an upper-atmosphere tail.
- The general spatial ray integrator does not build ray geometry. The caller
  must supply geometrically consistent path segment lengths and atmospheric
  samples.
- Downward paths, atmospheric excess path length, full ray bending through a
  horizontally varying field, and atmospheric brightness temperature remain
  outside this implementation.

## Normative references

- [ITU-R P.676-13](https://www.itu.int/rec/R-REC-P.676-13-202208-I/en)
- [ITU-R P.453-14](https://www.itu.int/rec/R-REC-P.453-14-201908-I/en)
- [ITU-R P.835-7](https://www.itu.int/rec/R-REC-P.835-7-202408-I/en)
