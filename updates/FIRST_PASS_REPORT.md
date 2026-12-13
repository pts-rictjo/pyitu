# pyitu 0.2.0 — first correction pass report

Source baseline: uploaded `pyitu-main.zip`, snapshot commit `12bdb751ee763d6850b399b4ab375ecfccb0153c` (2025-10-27).

## Completed

### P.835-7 Annex 1

- Fixed the 86–100 km pressure calculation to use `exp(polynomial)`.
- Corrected the `a3` coefficient to `-4.789660e-4`.
- Corrected the 86 km regime boundary and scalar/array handling.
- Implemented the water-vapour mixing-ratio transition at `e/P = 2e-6`.
- Added explicit geometric/geopotential conversions and a total-to-dry-pressure helper.

### P.676-13 Annex 1

- Corrected the dry-continuum equation: the Debye and nitrogen terms are additive inside the brackets.
- Corrected `NbisO(..., bNitrogen=False)` to return oxygen lines without the continuum rather than zero.
- Added scalar and NumPy-array frequency handling and input validation over 1–1000 GHz.
- Kept the existing table-based API and added `specific_attenuation` as a descriptive alias.
- Defaults now pass dry-air pressure (`P_total - e`) to the P.676 equations.

### Antenna first pass

- Removed syntax blockers in `antennas.py`.
- Fixed S.465's 48-degree branch, which compared frequency to 48 instead of the off-axis angle.
- Implemented S.465-6 Note 5's 2.5-degree minimum for receiving antennas with D/λ < 33.3, and constrained its legacy Note 4 branch.
- Defined boresight behaviour for F.699 and S.1528.
- Fixed piecewise equality gaps and added geometry/input validation to the reviewed dish patterns.
- Added `s672_4` using the S.672-4 half-power-beamwidth convention; retained `s672` as a compatibility wrapper using the old full-width convention.
- Explicitly labelled F.699-8 and S.1528-0 as legacy; aliases `f699_8` and `s1528_0` make version selection clearer.

### External validation and plots

- Added an optional ITU-Rpy P.676-13 comparison test at line centres and atmospheric windows.
- Added reproduction scripts for P.676-13 Figures 1 and 2, using the recommendation's 1 GHz and 10 MHz sampling intervals.
- Added P.835 and P.676 equation-level regression tests and antenna boundary/boresight tests.

## Test status in this environment

`PYTHONPATH=src pytest -q`: **23 passed, 1 skipped**.

The skipped test is `tests/test_external_itur.py`; the optional `itur` package is not installed here. It is enabled by:

```bash
pip install -e '.[external-validation]'
pytest tests/test_external_itur.py -v
```

`python -m compileall -q src tests examples`: passed.

`python examples/plot_p676_reference.py`: passed and generated:

- `artifacts/p676-13-figure-1.png`
- `artifacts/p676-13-figure-2.png`

A wheel build was not run because Hatchling/build tooling is not installed in this offline environment. The TOML metadata parses successfully.

## Not yet completed — important limitations

- P.835 Annex 2 seasonal profiles and Annex 3 location-specific profiles are not implemented yet.
- P.676 layered slant-path integration, refraction/bending, excess path length and atmospheric noise temperatures are not implemented yet.
- The antenna pass is not a full regulatory validation of every pattern. In particular, F.699-9 (2026) and S.1528-1 (2026) still need separate implementations and tests; the existing functions are explicitly legacy. F.1245-3 needs a separate implementation rather than relying on the `bF1245` switch inside `f699`.
- AP8 / AP30B / AP30B-A=29 still need equation-by-equation comparison against the current ITU Antenna Pattern Library source pattern files.
- P.838 rain attenuation and other propagation modules have not been audited in this pass.

See `docs/VALIDATION.md` for source/version details and the next validation gates.
