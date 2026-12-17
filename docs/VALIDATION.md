# Validation notes and provenance

## P.676-13

Primary normative source: [Recommendation ITU-R P.676-13 (08/2022)](https://www.itu.int/rec/R-REC-P.676-13-202208-I).

The implementation follows Annex 1 equations (1)--(9), including the oxygen
and water-vapour line tables, oxygen line mixing correction, Debye / nitrogen
dry continuum, and the 1 780 GHz water-vapour pseudo-line. The official
Recommendation describes Figure 1 as a 1 GHz grid from 0 to 1 000 GHz at
1013.25 hPa and 15 °C, with standard (7.5 g/m³) and dry (0 g/m³) cases; Figure
2 shows the 50--70 GHz oxygen band at 10 MHz intervals for altitudes 0, 5, 10,
15 and 20 km.

The local tests cover scalar/vector equivalence, line-centre behaviour,
non-negative output, and equation-level regression for the dry continuum.
`tests/test_external_itur.py` optionally compares the implementation against
ITU-Rpy's independently maintained P.676-13 line-by-line calculation. ITU-Rpy
is a cross-check, not the normative source; any disagreement should be
resolved against the Recommendation itself.

P.676-13 path calculations are implemented in `pyitu.p676_path`:

- `slant_path_attenuation` implements the ascending 922-layer method in
  §2.2.1, including equations (14), (15), (17), (18b) and (19a). It uses
  P.453-14 refractivity and returns per-layer diagnostics.
- `slant_path_grid_interpolated` evaluates the four surrounding vertical
  profiles independently and interpolates the resulting attenuation values,
  keeping this method distinct from atmospheric-state interpolation.
- `integrate_path_samples` integrates externally constructed spatial ray
  segments; JAX equivalents are provided for all three computational paths.

`tests/test_p676_path.py` covers layer construction, profile integration,
refractivity, grid-point blending, spatial integration and NumPy/JAX parity.
Its optional ITU-Rpy test compares the P.835 Annex 1 sea-level standard
atmosphere with ITU-Rpy 0.4.0, P.676-13 exact slant-path mode, at six
frequencies. This external comparison was not executed in the release build
environment because ITU-Rpy was not installed and network access was blocked;
it is a runnable test, not a claimed completed comparison. See
[P676_PATH_VALIDATION.md](P676_PATH_VALIDATION.md) for details and tolerances.

The path method currently supports ascending paths only. It does not implement
descending paths, atmospheric excess path length or brightness temperature.
ERA5 integration stops at the highest common valid profile altitude and does
not extrapolate an upper-atmosphere tail.

## P.835-7

Primary normative source: [Recommendation ITU-R P.835-7 (08/2024)](https://www.itu.int/rec/R-REC-P.835-7-202408-I/en).

- Annex 1: global reference atmosphere, 0–100 km; regression tests cover
  geopotential/geometric conversion, high-altitude pressure and water-vapour
  mixing-ratio transition (`tests/test_p835.py`).
- Annex 2: seasonal low-, mid- and high-latitude profiles and prescribed
  latitude interpolation (`tests/test_p835_seasonal.py`). The implementation
  interpolates total pressure, temperature and water-vapour density; water
  vapour partial pressure and `theta=300/T` are derived from those values.
  A fully JAX-native equivalent is available as
  `jax_backend.p835_seasonal_atmosphere_environment`; height and latitude are
  device arrays, broadcast elementwise. Season is a static JIT argument and
  should be selected once per scenario. Tests cover NumPy/JAX parity, `jit`,
  `vmap`, latitude interpolation and southern-hemisphere season reversal
  (`tests/test_p835_seasonal_jax.py`). Validate height/latitude/season domain
  once during scenario preparation, not in the frame loop.
- Annex 3: ERA5-derived monthly/annual gridded profiles are supported by the `ERA5Annex3Source` reader in `pyitu.atmosphere`; tests cover binary layout, regional extraction, per-column vertical interpolation, bilinear interpolation, cache round-trip and JAX sampling (`tests/test_atmosphere.py`). See `ATMOSPHERE.md`.

## P.838-3

Primary normative source: [Recommendation ITU-R P.838-3 (03/2005)](https://www.itu.int/rec/R-REC-P.838-3-200503-I/en), in force.

The implementation evaluates equations (1)–(5) from coefficient Tables 1–4.
Table 5 is used for regression checks at tabulated frequencies. Tests cover
H/V coefficient limits, circular polarization, geometry and tilt dependence,
frequency/rain-rate validation and vector broadcasting (`tests/test_p838.py`).
See [P838_VALIDATION.md](P838_VALIDATION.md) for API and compatibility notes.
The P.838-3 coefficient and specific-attenuation kernels are available in
`pyitu.jax_backend`; they are pure JAX operations and support `jit`/`vmap`.

## Antenna patterns

The initial source contains a syntax error in `antennas.py`, a missing colon
in `f699`, and a malformed `s1528` assignment. Those blockers are corrected.
A first-pass functional correction also fixes the S.465 condition that tested
frequency against the 48-degree angular breakpoint, and defines boresight
values for F.699 and S.1528. F.699 is currently version-labelled as F.699-8
(2018); the current in-force recommendation is F.699-9 (02/2026), which
extends the frequency range to 174.8 GHz. A full port of F.699-9 is required
before claiming current-recommendation coverage.

Other patterns remain subject to a full equation-by-equation audit against
their current recommendation texts and ITU antenna-pattern reference files.

### First-pass antenna status inventory (checked 2026-12)

| Function | Source / status | First-pass action and remaining work |
|---|---|---|
| `p465` / `s465` | S.465-6 (01/2010), still in force | Fixed the 48-degree breakpoint test (it had compared frequency instead of angle), handled exact breakpoint values, and applied Note 5's 2.5-degree minimum for receiving antennas with D/λ < 33.3. The legacy Note 4 branch is explicitly limited to D/λ ≤ 100. |
| `f699` / `f699_8` | F.699-8 (01/2018), superseded | Syntax and boresight defects fixed; range explicitly limited to 0.1–86 GHz. The current F.699-9 (02/2026) must be implemented separately; do not use this as a current F.699 model. |
| `s672_4` | S.672-4 (09/1997), still in force | Added a function using the Recommendation's half-3-dB-beamwidth convention and its single-feed envelope regions. `s672` remains a compatibility wrapper taking the historic full beamwidth. |
| `s1528` / `s1528_0` | S.1528-0 (06/2001), superseded | Kept as a version-labelled legacy function. Current S.1528-1 (08/2026) introduces revised NGSO satellite antenna patterns and must replace it for current studies. |
| `ap8`, `ap30B`, `ap30Baeq29` | ITU Antenna Pattern Library / Appendix reference implementations | Fixed malformed source syntax and exact piecewise-boundary gaps. A full numerical cross-check against the current APL pattern files and the applicable Appendix revisions remains outstanding. |
| F.1245 | F.1245-3 (01/2019), in force | There is no dedicated, clearly versioned F.1245-3 implementation in this source. The `bF1245` switch inside `f699` is not a substitute for a separately validated F.1245 model. |

Normative status links: [S.465-6](https://www.itu.int/rec/R-REC-S.465/en),
[F.699-9](https://www.itu.int/rec/R-REC-F.699-9-202602-I),
[S.672-4](https://www.itu.int/rec/R-REC-S.672-4-199709-I/en),
[S.1528-1](https://www.itu.int/rec/R-REC-S.1528-1-202608-I/en),
and [F.1245-3](https://www.itu.int/rec/R-REC-F.1245-3-201901-I/en).

## Antenna validation update (0.3.0)

See [ANTENNA_VALIDATION.md](ANTENNA_VALIDATION.md) for versioned F.699-9 and
S.1528-1 implementations, official ITU source links, numerical examples and
known gaps. The new plots are generated by
`examples/plot_antenna_reference_patterns.py`.

## P.619-6 Attachment C gaseous attenuation (partial)

`pyitu.p619.p619_gaseous_attenuation` implements the layer-based clear-air
gaseous attenuation equations in Attachment C (equations 29-43) for positive
Earth-terminal elevation angles. It reuses the P.676-13 line-by-line specific
attenuation kernel and the P.453 refractivity expression. Earth-space and
space-Earth directions are calculated separately and tested for reciprocity.
P.619-6 §2.3 directs that gaseous attenuation may be ignored below 1 GHz;
those frequencies are returned as zero gaseous loss. The function enforces the
P.619-6 overall 0.1-100 GHz scope.

This is deliberately registered as **partial**, not as a complete P.619
implementation. Negative Earth-elevation paths (Attachment C equations 44-47)
and the remaining P.619 mechanisms (free-space loss, depolarization, beam
spreading, scintillation, diffraction/ducting, clutter, building entry and
precipitation scatter) are not calculated. The returned `PropagationResult`
identifies gaseous attenuation as its only component. The P.619 Figure 3/4
curves and further official reference cases remain a required validation gate.

Tests: `tests/test_p619.py` covers nadir and oblique reciprocal geometry,
frequency vectors, profile coverage, unsupported elevation conventions and
result provenance. These are implementation consistency tests, not a claim
that the full P.619 recommendation has been independently validated.
