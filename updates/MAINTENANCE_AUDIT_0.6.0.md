# pyitu 0.6.0 — implementation audit and maintenance notes

## Scope

Audited the 0.5.0 source archive in this workspace, reran its complete test
suite, reviewed the P.676/P.835 NumPy implementations, JAX counterparts,
antenna functions and tabulated-pattern interpolation, then added traceability
and SVG diagnostics. This is a source-level engineering review, not a formal
certification of every ITU-R equation or a substitute for checking the official
Recommendation texts.

## Findings and changes made

1. **Baseline reproduced:** before edits, `PYTHONPATH=src pytest -q` returned
   41 passed, 1 skipped. The skip was the optional ITU-Rpy test because `itur`
   was not installed.
2. **Tabulated pattern mutability:** the dataclass was frozen but its NumPy
   arrays and metadata dictionary remained mutable. A caller could mutate a
   pattern after preparation, changing future NumPy evaluations and potentially
   invalidating assumptions around JAX/device constants. Construction now
   defensively copies arrays and marks them read-only; top-level metadata is a
   read-only mapping. NPZ round-tripping remains supported.
3. **Misleading helper parameter:** `tabulated_pattern_gain_numpy` accepted an
   `azimuth_origin` argument but never used it. Removed the unused argument;
   periodic origin is unambiguously the first coordinate in the supplied grid.
4. **3-D visualization domain:** non-periodic patterns are now rendered only
   over their actual tabulated azimuth/elevation domain rather than extending
   edge-clamped values over an artificial full sphere. Periodic patterns wrap
   azimuth through 360 degrees.
5. **No propagation-equation rewrite:** the P.676 and P.835 NumPy/JAX kernels
   passed the existing scalar/vector, boundary, JIT, vmap and parity tests. The
   review found no basis in this pass to change their equations without a
   line-by-line comparison to the normative PDFs. The new plotting layer calls
   the reference NumPy API and does not create a second implementation.

## Remaining technical caveats (important)

- **P.676:** the exposed `gasattenuation` is specific attenuation (dB/km), not
  path attenuation. No layered slant-path integration, ray bending, excess
  path, atmospheric noise temperature, cloud/rain integration or correlated
  weather model is implied. Those belong in a separately specified path API
  and/or `satellitic` orchestration.
- **P.835:** the registry deliberately marks the model `partial`: only Annex 1
  global reference atmosphere is implemented. Annex 2 seasonal latitude
  profiles and Annex 3 location-specific profiles are absent. Do not silently
  use Annex 1 as a Swedish seasonal climatology.
- **JAX:** kernels intentionally omit host-side validation to remain JIT
  compatible. Validate physical inputs, frequency/height domains and prepared
  profile monotonicity before entering compiled loops. CPU parity is tested;
  accelerator execution and float64 parity under explicit x64 configuration
  remain environment-dependent and are not claimed here.
- **Antennas:** F.699-9 and S.1528-1 are coverage-limited implementations as
  recorded in the registry and antenna validation document. F.699-9 recommends
  2.3 is not implemented. Legacy F.699-8 and S.1528-0 are retained only for
  reproducibility. F.1245-3 does not have a dedicated implementation. The
  Appendix/ITU Antenna Pattern Library functions still need independent
  equation/file-level cross-checks.
- **Tabulated patterns:** one frequency slice, rectangular azimuth/elevation
  grid, gain-only surfaces. No phase, polarisation-basis transformation,
  Ludwig convention conversion, frequency interpolation or irregular mesh is
  implemented. Coordinate transformation from station ECEF/ENU and boresight
  to boresight-relative angles remains the caller's responsibility.
- **Rain:** P.838 implementation remains outside the scope of this audit and
  is marked `needs-audit` in the registry rather than implying full validation.
- **External validation:** ITU-Rpy is an independent software cross-check, not
  the normative authority. It remains optional and was skipped in this
  environment because the package is not installed.

## Recommendation registry semantics

`recommendations.json` is the release-pinned implementation manifest. Its
`status` values describe local implementation coverage, not the current legal
or administrative status of the Recommendation at ITU. Stable IDs identify
model/revision/annex combinations; functions are listed explicitly so a
function name is never mistaken for a claim of full Recommendation coverage.
The registry is deliberately conservative (`partial`, `legacy`,
`needs-audit`) where appropriate.

## SVG diagnostics

- `pyitu-plot p676 --height-km 5 --output-dir artifacts` writes selected-height
  full-spectrum and oxygen-band SVGs, plus the reference comparisons unless
  disabled.
- `pyitu-plot antenna-3d --input pattern.npz --output pattern.svg` renders a
  tabulated `AntennaPattern`. Radius represents linear field amplitude relative
  to peak, clipped at a configurable dB floor; colour represents gain dBi.
  This is a diagnostic view, not a calibrated physical size or an alternate
  interpolation method.

## Final validation for 0.6.0

- `PYTHONPATH=src pytest -q`: **46 passed, 1 skipped**.
- The one skip is the optional `tests/test_external_itur.py`; `itur` is not
  installed in this environment.
- `python -m compileall -q src tests examples`: passed.
- JSON/TOML parsing and package version/registry smoke tests: passed.
- P.676 selected-height SVG generation: passed at 5 km; all four reference
  and selected-height SVGs generated at 0 km and parsed as valid XML/SVG.
- 3-D antenna SVG generation: passed using a synthetic NPZ pattern; generated
  SVG parsed as valid XML/SVG. A user-provided pattern can be passed directly.
- Wheel/sdist build was not run because Hatchling is not installed in this
  environment. The build configuration includes the JSON manifest explicitly;
  packaging should be verified in CI with the declared build backend installed.
- JAX CPU tests passed as part of the suite. No GPU execution is claimed.
