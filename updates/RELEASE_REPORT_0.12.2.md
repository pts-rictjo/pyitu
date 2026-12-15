# pyitu 0.12.2 — consolidated Annex 3 extraction and atmospheric sampling

## Consolidated from 0.12.1 work

- Retains the P.835-7 Annex 3 regional extraction utility and its portable
  `pyitu.atmosphere.field-tile.v1` output format.
- Retains the documentation for extracting a regional tile from the official
  global P.835-7 Annex 3 binary maps.
- Adds the missing-vertical-level interpolation correction from the separate
  0.12.1 atmospheric interpolation update.

## Atmospheric interpolation correction

- NumPy filters non-finite altitude/value pairs independently for each
  atmospheric variable before vertical interpolation.
- JAX applies the same finite-pair filtering, valid-level ordering and
  no-extrapolation rule in a JIT-compatible implementation.
- At least two valid pairs and strictly increasing finite altitude coordinates
  are required. Requests outside the valid vertical domain remain invalid.
- Regression tests cover missing levels, insufficient valid levels,
  no-extrapolation, and NumPy/JAX agreement.

## Extractor robustness

- Exposes the Annex 3 source fingerprint as `source_fingerprint` for public
  provenance/cache use. It is based on map names, sizes and modification times,
  not a full content hash.
- Exports use a private temporary cache root so a pre-existing cache-key
  directory cannot accidentally be renamed as the newly requested tile.
- The extractor continues to emit `.npy` field arrays plus `metadata.json` and
  `extraction.json`; it does not emit cropped ITU-format `.bin` maps.

## Compatibility and limitations

- Package version: 0.12.2.
- The public `ERA5Annex3Source`, `sample_field`, and `load_tile` interfaces are
  retained.
- Annex 3 source files remain the official global binary maps; regional tiles
  are prepared field caches, not direct `ERA5Annex3Source` inputs.
- The fingerprint is intended for fast cache identity/provenance, not forensic
  content verification. Keep the original official source archive.
