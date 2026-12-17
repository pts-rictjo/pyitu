# Terrain data preparation

`pyitu` separates the standards-oriented P.452 centreline profile from the
raster I/O and local station-surroundings diagnostics used to prepare and
quality-check that profile.

## Raster-backed sampling (optional)

Install the optional extra with `pip install 'pyitu[terrain]'`. The base
package does not import Rasterio or pyproj. `RasterioTerrainSource` samples a
single-band raster at WGS84 latitude/longitude coordinates, reprojecting to
the raster CRS. Band scale/offset and declared vertical units (metres or feet)
are applied. A vertical datum label is mandatory. The adapter does **not**
convert between ellipsoidal and orthometric heights or between geoid models;
users must provide a DEM already expressed in the declared AMSL datum.

```python
from pyitu import RasterioTerrainSource, prepare_raster_terrain_profile

with RasterioTerrainSource(
    "dem.tif", vertical_datum="EVRF2019", vertical_units="m"
) as dem:
    profile = prepare_raster_terrain_profile(
        dem, 59.33, 18.06, 59.40, 18.20, max_samples=4096
    )
```

Sampling is endpoint-inclusive along a spherical great-circle centreline.
The target interval is the smaller local ground pixel-axis spacing; a
`max_samples` cap can coarsen it. This is a practical DEM-driven sampling
policy, not a normative P.452 requirement. Raster sampling currently uses
Rasterio's point sampling semantics (nearest pixel); no bilinear interpolation
is implied.

## Profile QC

`assess_terrain_profile_quality` reports nodata fraction and longest gap,
spacing statistics, largest adjacent height step, endpoint coverage, and
large-step indices. It does not filter, smooth, interpolate, or fill values.
Nodata may be retained when explicitly allowed by the caller, but downstream
P.452 profile kernels currently require finite, contiguous-prefix valid
samples. Internal nodata gaps therefore need an explicit user-selected
resolution policy before passing the profile to those kernels.

## Station surroundings

`sample_station_surroundings` produces independent radial samples around a
station. They are deliberately not inserted into the path centreline profile.
They can support site screening, obstruction context, and QC, but should not
silently change the profile consumed by the P.452 path algorithms.

## Execution boundary

Coordinate transformation and raster reads are host-side orchestration.
The existing P.452 numerical kernels remain array-only and JAX-translatable;
no raster I/O, pyproj calls, or Python iteration over profile samples occurs
inside those kernels. For large simulations, prepare and cache terrain
profiles outside the frame loop, then batch fixed-length arrays with masks.

## Known limitations

- One raster band and one declared vertical datum per source instance.
- No vertical datum conversion, mosaicking, remote tile acquisition, or
  bilinear/cubic interpolation.
- Geographic-CRS pixel resolution is approximated locally at raster centre.
- The current centreline uses a spherical mean-radius Earth; it is not an
  ellipsoidal geodesic.
- Surroundings sampling is diagnostic and not a standards-defined P.452
  replacement for the centreline profile.

## Explicit nodata resolution

`resolve_terrain_profile_nodata` provides a deliberate bridge from raster QC
into numerical path kernels. Its default `policy="reject"` refuses profiles
with missing samples. `policy="linear"` is available only with an explicit
`max_gap_samples` bound; it fills bounded *internal* gaps in path distance,
never extrapolates endpoints, and records the original validity mask and
filled indices in the returned profile diagnostics. The input profile is not
mutated. Linear interpolation is a user-selected data approximation, not an
ITU-R-prescribed terrain reconstruction method. Inspect the QC report before
choosing it.
