# F.1245-3 implementation audit — pyitu 0.12.24 source snapshot

## Scope

Audit of the user-supplied `pyitu-main-2.zip`. The source already contained a
substantial F.1245-3 implementation in `src/pyitu/antennas.py`, matching JAX
kernels in `src/pyitu/jax_backend.py`, registry metadata, documentation and
focused tests. This iteration therefore validates and hardens the existing
implementation rather than duplicating it or moving it into satellitic.

## Existing implementation

- `antennas.f1245_3`: main-text average co-polar pattern (recommends 2.1/2.2).
- `antennas.f1245_3_generalized`: separate Annex 1 spatial-statistical pattern.
- JAX equivalents in `jax_backend.py`.
- Frequency domain 1–86 GHz; rotational symmetry and co-polar limitations
  documented.
- Optional Note 7 polarization advantage adjustment is explicit and bounded
  to the 3 dB main-beam region.
- Registry entry `itu-r-f.1245-3` already records `implemented-with-caveats`.

## Changes in this iteration

- Replaced a tautological 70 GHz boundary test with a numerical assertion
  that distinguishes the 70 GHz high-frequency branch from the below-70 GHz
  branch.
- Added explicit broadcast-shape and finite-output coverage.
- Added rejection tests for non-finite and physically invalid explicit peak
  gain values.
- Added a boundary test for D/lambda = 100, verifying the <=100 branch.
- Updated antenna validation documentation to describe these checks.

## Verification

- Focused F.1245 tests: 10 passed.
- Full package suite: 231 passed, 3 skipped (external `itur` dependency and
  an unavailable uploaded atmosphere profile account for skips).
- Source snapshot version metadata: `pyproject.toml` says 0.12.24 while
  `src/pyitu/__init__.py` reports 0.12.23. This pre-existing mismatch is
  outside the F.1245 change and should be reconciled before release.

## Recommendation cross-check

The implementation's piecewise regimes and Note 7 treatment were checked
against the official ITU-R F.1245-3 (01/2019) PDF:
https://www.itu.int/dms_pubrec/itu-r/rec/f/R-REC-F.1245-3-201901-I%21%21PDF-E.pdf

This is an equation-level software audit. It is not a comparison against
digitized official plots or measured antenna patterns. In particular, the
model is a rotationally symmetric reference model, not an actual 0.2 m or
0.6 m antenna pattern.

## Remaining work

- Add independent dense curve fixtures transcribed from official plots or
  trusted manufacturer/reference measurements.
- Consider a typed pattern interface only if it can be done without breaking
  the existing public scalar/array API.
- Keep the main-text average pattern and Annex 1 generalized pattern explicit
  as separate choices in downstream scenario configuration.
- No satellitic implementation of F.1245 equations should be added.
