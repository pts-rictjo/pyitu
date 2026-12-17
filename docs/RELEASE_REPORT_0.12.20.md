# pyitu 0.12.20 release report — terrain preparation

## Scope

This increment adds terrain data acquisition/preparation utilities around the
existing P.452 profile geometry. It does not add P.452 propagation loss or
change P.619 propagation mechanisms.

## Added

- Optional `RasterioTerrainSource` using Rasterio and pyproj.
- Explicit vertical datum and units declaration; scale/offset-aware conversion
to metres in the declared datum. No vertical datum conversion is attempted.
- Local DEM pixel-spacing estimate and endpoint-inclusive sampling count.
- `prepare_raster_terrain_profile` for centreline sampling.
- `assess_terrain_profile_quality` for non-destructive QC.
- `sample_station_surroundings` for separate radial station-context samples.
- `pyitu[terrain]` optional dependency extra.

## Validation

- Synthetic projected GeoTIFF test verifies WGS84-to-UTM transformation,
  point sampling, path preparation, and radial surroundings sampling.
- Profile QC tests exercise abrupt-step detection and sample-count bounds.
- Existing P.452 NumPy/JAX and P.619 tests retained.

## Boundaries and limitations

- Raster I/O and CRS transforms are host-side preparation, not JAX kernels.
- One raster band per source instance; no mosaic/tile acquisition or remote DEM.
- Nearest-pixel sampling only; no bilinear/cubic interpolation.
- Vertical datum is declared, not transformed. Input DEM must already be in
  the intended AMSL datum. Ellipsoidal heights are rejected.
- Nodata is not filled. P.452 kernels still require finite valid profile
  samples in a contiguous prefix.
- Centreline uses the existing spherical great-circle approximation.
- Station surroundings are independent diagnostics and are not inserted into
  the P.452 centreline.
- P.452 propagation remains unimplemented; P.452 propagation validity remains
  limited to 0.1–50 GHz and must not be extended to E-band by implication.
