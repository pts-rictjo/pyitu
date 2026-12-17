# pyitu 0.12.22 — terrain/diffraction foundation

## Summary

This release expands the selected P.526 diffraction implementation and establishes the versioned `TerrainDiffractionResult` application contract intended for downstream consumers such as `satellitic`.

### Added

- P.526-16 §4.2 single rounded obstacle, equations 31-38.
- P.526-16 §4.3 similar-strength double isolated edges, equations 39-40.
- P.526-16 §4.3 predominant-edge double isolated edges, equations 41-43.
- P.526-16 §4.4 profile-to-cascaded-cylinder processing: stretched-string extraction (equation 44), adjacent-sample grouping at the 250 m criterion, Attachment-1 cylinder fitting (equations 107-123), Attachment-2 sub-path losses (equations 124-129), and cascaded cylinder combination (equations 45-48).
- Lower-level P.526 §4.4 calculator accepting fitted cylinders and sub-path losses.
- `TerrainDiffractionResult`, contract version 1.0, compatible with `PropagationResult`.
- `as_terrain_diffraction_result` adapter for existing result objects.
- JSON Schema: `docs/terrain-diffraction-result.schema.json`.
- Comprehensive method and applicability guide: `docs/TERRAIN_DIFFRACTION_GUIDE.md`.

### Updated

- P.619 dominant-edge, P.526 slant-path and finite-width-screen functions return the `TerrainDiffractionResult` subtype without breaking `PropagationResult` compatibility.
- Clear-screen diffraction is bounded to zero rather than reporting a negative path loss when the three edge contributions are all unobstructed.
- Cylinder spreading correction remains in diagnostics, not the non-negative additive loss components.
- P.526 Attachment-2 sub-path enhancement is suppressed to zero in the non-negative loss contract; this is explicitly documented.

## Validation

Full test suite: **206 passed, 3 skipped**.

Validation includes:

- Independent scalar equation implementations for rounded-obstacle, double-edge, predominant-edge, cascaded-cylinder and Attachment-2 sub-path equations.
- Independent scalar Attachment-1 single-ridge geometry/radius fit and profile-to-cascade parity.
- Published reference anchors: P.526-16 Figure 9 knife-edge value at `v=1` and P.619-6 Figure 10 ray/obstruction geometry and equation (12a).
- Multi-obstacle stretched-string extraction and fitted-cylinder ordering.
- Contract serialization and schema version checks.
- Full pre-existing regression suite, including NumPy/JAX parity tests.
- Python compilation, recommendation registry parsing and JSON Schema parsing.

Skipped tests:

- Optional external `itur` comparison unavailable because `itur` is not installed (`test_external_itur.py`, `test_p676_path.py`).
- Stockholm atmosphere profile test skipped because its data extract is not mounted (`test_atmosphere.py`).

The equation-level scalar checks are independent calculations, but this release does **not** claim a full comparison against a separately maintained P.526 implementation. That remains an explicit validation item.

## Explicit limitations

- P.526-16 §4.5 complete general terrestrial Delta-Bullington and §3 spherical-Earth methods are not implemented.
- P.526-16 §5.2 aperture/composite screen and §6 conducting wedge are not implemented.
- P.526-16 §4.4 profile fitting is equation-level tested on synthetic profiles but remains sensitive to DEM resolution, obstacle grouping and curvature fitting. Inspect returned string points, groups and fitted radii for real profiles.
- The negative sub-path enhancement term from Attachment 2 is suppressed to zero in this non-negative path-loss contract.
- The `TerrainDiffractionResult` v1.0 contract is stable for mechanism/frequency/geometry/data-quality/applicability fields. `diagnostics` remains implementation-specific and may evolve.
- P.452 support remains profile geometry only; no P.452 propagation loss model is implied. P.452-18 propagation is limited to 50 GHz and is not an E-band model.

## Release identity

- Package version: `0.12.22`
- Scope: `pyitu` only; no `satellitic` source changed.
- Primary guide: `docs/TERRAIN_DIFFRACTION_GUIDE.md`
- Contract schema: `docs/terrain-diffraction-result.schema.json`
