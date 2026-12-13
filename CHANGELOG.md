# Changelog

## 0.12.0 — batched spatial propagation interface

- Added `integrate_path_batch` for vectorised P.676-13 gaseous attenuation
  over arbitrary ray batch dimensions, including station × satellite arrays.
- Added fixed-shape padded batch support through a valid-segment mask; padded
  NaN atmospheric values are safely excluded before evaluating the gas model.
- Added per-ray attenuation, geometric path-length and valid-segment-count
  outputs. Rays remain independent: no dB-domain aggregation is performed.
- Added matching JAX and JIT kernels with no host conversion in the compiled
  propagation path; frequency may be scalar or broadcast over ray dimensions.
- Added prepared-tile convenience functions that sample 3-D atmospheric fields
  at ray-segment coordinates and integrate in one batched NumPy/JAX operation.
- Documented the simulator integration contract: geometry, elevation masks,
  antenna gains and interference aggregation remain the responsibility of
  `satellitic`; `pyitu` owns propagation physics.
- Added NumPy/JAX parity, batch-shape, masking and invalid-input tests.

## 0.11.1
- Added explicit execution precision policy (`auto`, `float32`, `float64`).
- Added explicit JAX x64 configuration and dtype-preserving atmospheric tile preparation.
- Float64 requests now have a preflight guard against silent JAX float32 truncation.
- Clarified that JAX x64 is process-wide and must be configured before device arrays/JIT compilation.


## 0.11.0 — P.676-13 path integration and external validation

- Added P.676-13 §2.2.1 exponentially increasing 922-layer slant-path
  integration with spherical-Earth geometry and layer-to-layer refraction
  using P.453-14 refractivity.
- Added profile-driven and AtmosphereSource-driven NumPy entry points, with
  inspectable layer attenuation, path length and refractive-index diagnostics.
- Added P.676-13 grid-point attenuation interpolation across four surrounding
  atmospheric columns, keeping attenuation interpolation distinct from
  spatially reconstructed atmospheric-field integration.
- Added general integration over caller-supplied spatial ray samples and
  JAX/JIT kernels for both layered and spatial path integration.
- Added optional independent P.676-13 exact slant-path comparison against
  ITU-Rpy. The comparison test is skipped when `itur` is not installed.
- Added expert methodology, assumptions, API examples and limitations to
  `ATMOSPHERE.md`.
- No automatic ERA5 download, upper-atmosphere extrapolation, descending-ray
  integration or GPU/ROCm validation is claimed.

## 0.8.0 — P.838-3 JAX kernels

- Added native JAX implementations of P.838-3 effective rain coefficients and
  rain specific attenuation, using the Recommendation's analytic regression
  equations rather than interpolating Table 5.
- Added broadcasting across frequency and elevation/polarization geometry,
  with JIT and vmap support.
- Kept P.838 validation in the NumPy reference/scenario-preparation layer;
  the JAX kernels avoid host-side checks and do not alter global JAX precision.
- Documented float32 default precision and the optional `pol` static argument
  for compiled rain-attenuation calls.


## 0.2.0 — initial correction and validation pass

- Corrected P.835-7 Annex 1 pressure above 86 km to use the exponential of the
  polynomial, corrected the polynomial coefficient, and fixed the 86–100 km
  temperature/pressure handling.
- Implemented the P.835 water-vapour mixing-ratio transition at `e/P = 2e-6`.
- Added vectorized geometric/geopotential height conversion and explicit
  pressure conversion from total pressure to dry-air pressure.
- Corrected the P.676 dry-continuum equation grouping and the `bNitrogen=False`
  oxygen-line behaviour.
- Reworked P.676 line summation to support scalar and array frequencies and
  added strict 1–1000 GHz / atmospheric input validation.
- Added P.676 Figure 1 and Figure 2 reproduction scripts.
- Added an optional independent P.676-13 comparison against ITU-Rpy.
- Fixed syntax blockers in `antennas.py`, boresight behaviour in F.699/S.1528,
  the S.465 angular breakpoint bug, S.465-6 Note 5 handling, and piecewise
  boundary gaps in the APL-based patterns.
- Added `s672_4` using the S.672-4 half-power beamwidth convention while
  preserving the historical `s672` calling convention.
- Marked F.699-8 and S.1528-0 as legacy because F.699-9 and S.1528-1 are now
  the current recommendations.
- Moved runtime dependencies out of the build-system requirements and removed
  unused `statsmodels` / `scikit-learn` build dependencies.

This is a first correctness pass, not a declaration that all antenna patterns
are fully validated or that all P.835/P.676 methods are implemented. See
`docs/VALIDATION.md` for current scope and outstanding work.

## 0.3.0 - antenna-pattern validation update

- Added versioned `f699_9` implementing the F.699-9 (02/2026) reference
  equations for 1 to 174.8 GHz, with explicit input and validity checks.
- Retained `f699` / `f699_8` as the historical F.699-8 implementation.
- Added `s1528_1` for recommends 1.2 and `s1528_1_orbit_class` for the
  simplified LEO/MEO mask in recommends 1.3 of S.1528-1 (08/2026).
- Retained `s1528` / `s1528_0` as the historical S.1528-0 implementation.
- Added published Annex 1 example regression tests and pattern plotting.

## 0.4.0 - Optional JAX numerical backend

- Added optional `jax` dependency extra; importing the base package does not
  import or require JAX.
- Added JIT-compatible P.676-13 line-by-line gaseous attenuation and dry
  continuum kernels using the existing ITU line tables.
- Added JAX P.835-7 Annex 1 global atmosphere and geometric/geopotential
  conversion, plus interpolation for precomputed one-dimensional profiles.
- Added JAX-compatible F.699-9 and S.1528-1 recommends 1.2 antenna patterns.
- Added NumPy/JAX parity tests, including compiled execution and `vmap`.
- NumPy remains the reference implementation; JAX x64 configuration remains
  under application control. Full JAX coverage of all legacy models is not
  claimed in this release.

## 0.5.0

- Added `AntennaPattern`, a reusable tabulated azimuth/elevation gain surface.
- Added co- and optional cross-polar gain grids, periodic azimuth wrapping,
  deterministic edge clamping and bilinear interpolation.
- Added optional JAX evaluation compatible with `jit` and `vmap`.
- Added safe NPZ save/load helpers and tabulated-pattern documentation/tests.

## 0.6.0 — recommendation traceability and SVG diagnostics

- Added a packaged, machine-readable recommendation registry with stable model
  IDs, pinned revision/approval, normative source URLs, implemented functions,
  validation references, coverage status and known limitations.
- Added `pyitu.registry` query helpers (`list_models`, `get_model`,
  `models_for_function`, `model_info`).
- Added optional SVG diagnostics for P.676-13 spectra at a user-selected
  P.835-7 Annex 1 height and the classic reference plots.
- Added 3-D spherical SVG rendering for user-selected `AntennaPattern` NPZ
  files, including co-/cross-polar selection and a documented dB radial floor.
- Made prepared antenna-pattern arrays and top-level metadata read-only after
  defensive copying to prevent accidental mutation of shared study inputs.
- No propagation equations were intentionally changed in this release.

## 0.9.0 — P.835-7 Annex 2 JAX seasonal atmosphere

- Added a fully JAX-native Annex 2 seasonal atmosphere kernel, including all
  low-, mid- and high-latitude seasonal anchors and prescribed latitude
  interpolation.
- Height and latitude are broadcast as JAX arrays; southern-hemisphere season
  reversal is performed on-device. Season is a static JIT compilation choice.
- Added NumPy/JAX parity coverage for anchor and intermediate latitudes,
  southern-hemisphere mapping, JIT, vmap and batched elementwise inputs.
- Documented the intended trajectory-streaming use: keep per-frame geometry,
  atmospheric state and propagation calculations in JAX arrays, with domain
  validation and scenario configuration outside the compiled hot path.

## 0.10.0 — atmospheric source interface and ERA5 Annex 3

- Added a backend-neutral `AtmosphereSource` protocol and common metadata,
  atmospheric-field and atmospheric-state types.
- Added `ERA5Annex3Source` for the official P.835-7 Annex 3 annual/monthly
  binary maps, using read-only memory maps and regional extraction.
- Implemented per-grid-column vertical interpolation using each column's own
  geometric-altitude coordinate, followed by bilinear horizontal interpolation.
- Added explicit derivation of water-vapour partial pressure and dry-air
  pressure from the source total pressure, temperature and vapour density.
- Added persistent regional-tile caching and a JAX-native sampler for prepared
  tiles; JAX preparation/device transfer is explicit and reusable.
- Added `ATMOSPHERE.md` describing source format, numerical method, cache,
  JAX execution, standards distinction and limitations.
- This release does not yet implement path construction, P.676 path integration,
  the P.676-13 section 5 grid-point attenuation method, weather-time interpolation
  or automatic ERA5 download.
