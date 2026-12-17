# pyitu 0.12.23 — P.526 terrestrial Delta-Bullington and Earth-space contract integration

## Scope

This release implements the agreed next phase: P.526-16 §4.5 terrestrial Delta-Bullington, the §3.2 smooth spherical-Earth helper used by it, low-elevation/negative-apparent-elevation Earth-space reference scenarios, and the stable `TerrainDiffractionResult` v1.0 boundary consumed by `satellitic`.

The P.526 §4.4 real-DEM profile-to-cylinder independent comparison is explicitly deferred to a future validation task and is not represented as complete.

## pyitu implementation

- Added `p526_spherical_earth_diffraction_loss` for P.526-16 Annex 1 §3.2 equations (21)-(25), using the §3.1.1 first-residue numerical approximation.
- Added `p526_delta_bullington_diffraction_loss` for P.526-16 §4.5 equations (49)-(66): actual-profile Bullington calculation, smooth-surface profile fit, smooth-profile Bullington calculation, spherical-Earth correction and final loss.
- Profile distances are strictly increasing and may be nonuniform. The first/last profile heights represent ground below the terminals; antenna heights remain separate AGL values.
- P.526 §4.5 input frequency lower bound is 30 MHz. The §3.2 smooth spherical-Earth function has a 10 MHz lower bound.
- Surface admittance K>1 is rejected by the smooth-Earth method because P.526 directs that case to P.368 LFMF-SmoothEarth. No unsupported extrapolation is performed. The §3.1.1 X/Xmin approximately-2-dB accuracy condition is included in diagnostics and surfaced as a warning when not met.
- The smooth-profile identity is tested: a constant-height terrain profile returns the same diffraction loss as the corresponding spherical-Earth method.
- `TerrainDiffractionResult` v1.0 fields are unchanged and treated as frozen. `diagnostics` remains implementation-specific.

## satellitic implementation

- Version `0.3.12` adds `PyITUTerrainDiffractionAdapter` and `make_pyitu_terrain_diffraction_adapter`.
- Supports terrestrial model ID `itu-r-p.526-16-delta-bullington` and Earth-space model ID `itu-r-p.619-6-p.526-16-slant-path-diffraction`.
- Provider callbacks supply one terrain/ray profile per adapter invocation. The adapter converts Hz to GHz and carries the contract metadata in `PropagationOutput.terrain_diffraction`.
- Frequency-vector evaluation returns the matching contract object for each frequency.
- Negative apparent elevation requires explicit `profile.parameters.allow_negative_elevation=true` and caller-supplied validated ray heights.
- `pyitu` remains an optional dependency and is imported lazily.

## Earth-space reference cases

Tests cover Attachment-E ray profiles at 0.1°, 1° and 5° apparent elevation, plus a negative apparent elevation (-0.5°) case with an explicit caller-supplied refracted ray profile. They check finite diffraction results, positive low-angle obstruction cases, clear-profile zero loss, and the negative-elevation opt-in guard.

These are geometry and regression cases, not a claim that arbitrary negative-elevation profiles are physically valid. P.526 §4.6 can underestimate diffraction over smooth terrain beyond line of sight; the warning remains surfaced.

## Validation

### pyitu

- `219 passed, 3 skipped`.
- Skips: optional external `itur` dependency unavailable (2 tests); Stockholm atmosphere extract not mounted (1 test).
- `python -m compileall -q src tests` passed.
- `recommendations.json` and the JSON Schema parse successfully.
- Independent scalar equation checks cover both P.526 §4.5 Bullington branches and the P.526 §3.2 below-horizon first-residue/interpolation path.
- Smooth-Earth identity, AMSL translation invariance, nonuniform sampling, clear/trans-horizon behaviour and K>1 rejection are covered.

### satellitic

- `PYTHONPATH=<pyitu-src>:src pytest -q tests`: `135 passed`.
- `python -m compileall -q src tests` passed.
- The full default repository-wide collection also discovers an older test module at `src/satellitic/validation/test_gravity_validation.py` that imports the removed `satellitic.gravity_validation` path. This is outside the `tests/` suite and unrelated to the terrain adapter; it remains a pre-existing collection issue and was not modified in this release.

A wheel build was not run because the build frontend (`build`/`hatchling`) is not installed in the execution environment. The delivered source archive is integrity-checked.

## Deferred future testing issue — P.526 §4.4 profile-to-cylinder extraction

Compare the current stretched-string and cylinder extraction with a separately maintained implementation and representative DEM-derived profiles. The matrix should include:

1. one isolated ridge;
2. several well-separated peaks;
3. closely spaced peaks near the current 250 m grouping threshold;
4. a broad flat/water section with realistic DEM sampling;
5. asymmetric ridges close to either terminal;
6. different DEM resolutions and vertical datums.

Record string indices, obstacle groups, fitted cylinder heights/radii, contact distances and sub-path losses. Include sample-spacing and grouping-threshold sensitivity runs. Synthetic equation parity alone is not evidence of real-terrain equivalence.

## Remaining P.526 scope gaps

- §5.2 rectangular apertures and composite apertures/screens.
- §6 diffraction over a finitely conducting wedge.
- Independent external implementation validation for §4.5 and §3.2 remains a recommended follow-up, despite the independent scalar equation tests in this release.
- Real-DEM independent validation for §4.4 remains deferred as described above.
