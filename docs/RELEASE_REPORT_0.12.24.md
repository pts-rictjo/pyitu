# pyitu 0.12.24 — F.1245-3 antenna foundation

## Scope

Adds the missing fixed-service average antenna pattern needed by aggregate
AI 1.10 interference analysis. This release does not implement the
satellitic-side antenna selection/override configuration; that remains a
separate follow-up.

## Implementation

- Added `pyitu.antennas.f1245_3` for the main-text F.1245-3 average co-polar
  pattern, including D/lambda >100 and <=100 branches and the 70--86 GHz
  angular/far-sidelobe region.
- Added `pyitu.antennas.f1245_3_generalized` for the distinct Annex 1
  spatial-statistical pattern.
- Added JAX kernels for both models.
- Added explicit optional Note 7 -1.7 dB polarization-advantage adjustment
  to the main-text pattern; it is disabled by default and limited to the
  3-dB main-beam region.
- Registered F.1245-3 with provenance, implemented functions, and explicit
  scope/limitations.
- Added `allow_out_of_scope=False` to S.1528-1 NumPy APIs. The 30 GHz scope
  guard remains the default; forced evaluation requires an explicit flag.
  The caller must report this as an extrapolation, not standards-compliant
  application.

## AI 1.10 relevance

At 75.75 GHz, the 0.2 m and 0.6 m FS dishes exercise different F.1245-3
D/lambda branches. The 0.2 m antenna is in the <=100 branch and the 0.6 m
antenna is in the >100 branch. F.1245-3 main-text average pattern is the
intended default for the multiple/time-varying satellite interference case;
Annex 1 generalized pattern is retained as a distinct optional method.

## Validation

- Added independent equation-transcription tests at 75.75 GHz for both dish
  diameters, multiple angular regions and branch transitions.
- Added frequency/angle/diameter validation tests.
- Added separate Annex 1 model smoke and distinction tests.
- Added Note 7 adjustment boundary tests.
- Added NumPy/JAX JIT parity tests for both patterns.
- Added registry metadata tests and explicit S.1528-1 out-of-scope override
  tests.

## Limitations

- F.1245-3 applies from 1 to 86 GHz and is not extrapolated by these functions.
- Rotationally symmetric, co-polar model only; actual measured patterns
  should be used when available.
- F.1245-3 Annex 1 remains explicitly separate from the main-text average
  pattern and is not a universal substitute.
- Full digitized ITU reference-curve cross-check for all legacy antenna
  patterns remains outside this focused update.
