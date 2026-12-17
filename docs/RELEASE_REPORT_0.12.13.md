# pyitu 0.12.13 — P.619 selected-mechanism increment

## Scope

This is a `pyitu`-only release. No `satellitic` files or adapter contracts are
changed.

### Added

- `p619_beam_spreading_loss(free_space_elevation_deg,
  lower_station_altitude_km)`: P.619-6 §2.4.2 using P.834-9 §5 equations
  (15)-(16). The result is a separate deterministic component with source
  provenance, validity metadata and broadcast array support.
- P.619-6 Figure 3/4 scenario regression tests using the recommendation's
  30 GHz, 1 km / 100 km geometry and exponential water-vapour density profile.

### Validation

- Full test suite: 156 passed, 3 skipped.
- `python -m compileall -q src tests`: passed.
- `recommendations.json`: parses successfully.
- Skips: optional `itur` dependency unavailable (two tests), Stockholm profile
  extract not mounted (one test).

Figure 3/4 tests are regression checks constructed from the published input
scenario and the P.619 exponential water-vapour profile. Their checkpoints are
not digitized plot coordinates or independent reference vectors. An exact
pixel-digitized comparison and independent implementation remain desirable.

## Important limitations

P.619 remains `partial`, not complete. Implemented: Attachment C gases,
Attachment D short-term tropospheric scintillation, and P.834 beam spreading.
The free-space-plus-gas helper remains intentionally partial and does not
silently include beam spreading. Still absent are ionospheric effects,
depolarization, diffraction/terrain, clutter, building entry, precipitation
scatter, differential rain attenuation, and complete multiple-entry methods.
