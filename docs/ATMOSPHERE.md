# Atmospheric data and sampling methodology

## 1. Purpose and scope

This document describes the atmospheric-data and propagation architecture introduced in
`pyitu` 0.11.0; the batched `satellitic` integration interface was added in
0.12.0. It is intended for propagation, remote-sensing and numerical
methods specialists who need to understand the physical meaning, numerical
operations, data provenance and limitations of the implementation.

The initial source is the **ERA5-derived climatology distributed as Annex 3
of Recommendation ITU-R P.835-7 (08/2024)**. It is not an instantaneous ERA5
weather analysis. The Annex 3 maps are monthly and annual means over 1991–2020.
The architecture deliberately separates data acquisition/storage, field
sampling and propagation physics so that time-dependent ERA5, other numerical
weather prediction products, radiosonde profiles or synthetic fields can be
added without changing the P.676 absorption kernels.

Normative source: [Recommendation ITU-R P.835-7](https://www.itu.int/rec/R-REC-P.835-7-202408-I/en), Annex 3.

## 2. Source data and coordinate conventions

Each Annex 3 Part contains four binary maps:

| File | Quantity | Unit |
|---|---|---|
| `P.bin` | Total (barometric) pressure | hPa |
| `T.bin` | Temperature | K |
| `WV.bin` | Water-vapour density | g/m³ |
| `Z.bin` | Geometric altitude above mean sea level | km |

Each map contains 138 vertical levels, 721 latitude points and 1,441 longitude
points. The horizontal grid is 0.25 degrees, from -90 to +90 degrees latitude
and -180 to +180 degrees longitude. Values are IEEE-754 little-endian float32;
each file is 573,506,472 bytes.

The ITU binary indexing equation stores each map as

`parameter(ilevel, ilat, ilon)`

with the level index varying fastest, then latitude, then longitude. In
zero-based NumPy C-order terms the on-disk array is therefore viewed as
`(longitude, latitude, level)`, shape `(1441, 721, 138)`. This is not the
usual `(level, latitude, longitude)` layout found in many NetCDF products.
The reader uses a read-only `numpy.memmap` with the ITU layout and materialises
only requested regional subsets. The returned in-memory tile is transposed to
`(latitude, longitude, level)` for convenient field operations.

The altitude coordinate is **not a globally fixed list of 138 heights**.
`Z(level, latitude, longitude)` gives the geometric altitude of each level
above mean sea level at that particular grid point. The ERA5 surface is
represented by level 138 and can differ from a high-resolution terrain model.
The implementation uses the Annex 3 `Z.bin` coordinate as supplied; it does
not silently replace it with a DEM or the P.1511 topographic-height product.

## 3. Software architecture

The public abstractions are:

- `AtmosphereSource`: protocol for source metadata, regional field preparation
  and point sampling.
- `AtmosphereMetadata`: source identity, temporal interpretation, grid
  characteristics, units and recommendation provenance.
- `AtmosphericField`: prepared rectangular tile with pressure, temperature,
  water-vapour density and the full 3-D altitude coordinate.
- `AtmosphericState`: sampled thermodynamic state, including derived vapour
  partial pressure and dry-air pressure.
- `ERA5Annex3Source`: P.835-7 Annex 3 binary-map adapter.

The propagation model consumes atmospheric state or path samples; it should
not depend on the ERA5 filenames, binary ordering or cache implementation.
A future source must implement the same physical field contract and state
whether its data are climatological, analysis, forecast, ensemble, measured,
or synthetic.

## 4. Spatial and vertical interpolation

For a requested geodetic latitude, longitude and geometric altitude above mean
sea level, the reference sampler performs the following operations:

1. Find the four surrounding horizontal grid points on the regular 0.25-degree
   latitude/longitude grid.
2. At **each** of those four grid points independently, construct one joint
   validity mask requiring finite `Z`, `P`, `T` and `WV`, positive pressure
   and temperature, and non-negative water-vapour density. Sort the jointly
   valid levels by geometric altitude and linearly interpolate `P`, `T` and
   `WV` using that same set of levels. The four columns generally have
   different altitude coordinates, so a common level index is not a common
   physical altitude.
3. Bilinearly combine the four vertically interpolated values using the
   fractional latitude and longitude offsets.
4. Derive water-vapour partial pressure and dry-air pressure using the
   thermodynamic conversion below.

The order in steps 2 and 3 is intentional: it defines interpolation on the
physical altitude coordinate of each source column, rather than pretending
that all columns share identical vertical surfaces. It is a documented
numerical reconstruction of a 3-D climatological field. It should be retained
as an explicit method choice if other interpolation schemes are introduced.

No vertical extrapolation is performed. A request below the lowest represented
altitude or above the highest represented altitude in any contributing
column's jointly valid profile is invalid and returns NaNs with a false
validity flag. Missing levels are filtered jointly; the sampler does not
combine independently interpolated variables from different source levels. A request
outside a prepared tile is likewise invalid. The NumPy source convenience
method prepares a minimal enclosing tile plus a grid-cell margin; callers
sampling many points should prepare a regional tile once and reuse it.

### 4.1 Explicit near-surface lower-boundary bridge (non-normative)

`extend_field_lower_boundary(field, minimum_altitude_km_amsl,
max_extension_m=...)` provides an opt-in way to bridge a short gap below the
lowest jointly valid ERA5 level. It operates independently on every
latitude/longitude column before the normal vertical-then-horizontal sampler
runs. Only columns whose gap is within the caller's maximum are extended;
other columns remain uncovered and therefore fail the usual validity check.

The added lower-boundary state holds temperature and water-vapour density
constant at that column's lowest jointly valid level. Total pressure is
continued hydrostatically using the moist virtual temperature. This is an
explicit engineering approximation for a short bridge, **not** an ITU-R
P.835-prescribed extrapolation, not a reconstruction of ERA5 surface fields,
and not a replacement for measured station pressure/temperature/humidity or
ERA5 surface data. The caller must supply the actual target altitude and a
maximum permitted extension distance. The default sampler remains strict and
performs no extrapolation.

The function returns both the augmented field and a JSON-serialisable report
listing extended, already-covered and rejected columns, their gap distances,
and the method used. Preserve this report with study results. Do not enable
the bridge merely to make a run complete: compare strict and bridged
attenuation and retain the maximum extension distance as part of the study
configuration.

Longitude bounds that cross the antimeridian must currently be split into two
regional requests. The native global map itself includes both -180 and +180
degree columns.

## 5. Thermodynamic conversion and P.676 interface

The Annex 3 maps provide total pressure `P`, temperature `T` and water-vapour
density `rho`. The implementation derives vapour partial pressure using the
P.835 relation

`e [hPa] = rho [g/m^3] * T [K] / 216.7`

and dry-air pressure as

`p_dry [hPa] = P_total [hPa] - e [hPa]`.

P.676 gaseous absorption requires dry-air pressure and water-vapour partial
pressure as separate inputs. Passing total pressure as dry-air pressure would
count the vapour contribution incorrectly. The common `AtmosphericState`
therefore names all three pressure quantities explicitly.

For a path-resolved propagation calculation, the geometry owner (normally
`satellitic.analysis`) constructs ray positions and path-segment lengths.
`pyitu` samples the atmospheric field at those positions, evaluates the P.676
specific attenuation at the requested frequencies and integrates along the
path. This package does not construct Earth-space rays, transform inertial
coordinates, apply station elevation masks, or decide whether a transmitter
is permitted to radiate.

## 6. ITU reference method versus spatially reconstructed ray integration

These two approaches must not be conflated:

### 6.1 P.676-13 layered slant-path method

`pyitu.p676_path.slant_path_attenuation` implements the P.676-13 §2.2.1
ascending Earth-space layered integration for a supplied vertical atmospheric
profile. It uses the 922 exponentially increasing layers specified by
Equations (14) and (15):

`delta_i = 0.0001 exp((i-1)/100) km`

`h_i = 0.0001 (exp((i-1)/100)-1)/(exp(1/100)-1) km`

The implementation evaluates each atmospheric state at its layer midpoint.
The last midpoint is approximately 99.957 km; the complete 922nd layer ends
at approximately 100.457 km. This is why the input profile must cover at least
the final midpoint, even though its highest tabulated altitude is 100 km.
For elevated stations, the sea-level layer grid is clipped at the station's
altitude and the first intersected layer is shortened.

At each layer midpoint, the source supplies total pressure `P`, temperature
`T`, and water-vapour density `rho`. The implementation derives
`e = rho*T/216.7` and `p_dry = P-e`, then evaluates the P.676-13 line-by-line
specific attenuation in dB/km. Radio refractivity is calculated using
P.453-14 equation (2):

`N = 77.6 p_dry/T + 72 e/T + 3.75e5 e/T^2`, `n = 1 + N 1e-6`.

The spherical-Earth ray geometry follows P.676-13 Equations (17), (18b) and
(19a), including Snell refraction between successive layers. The attenuation
is the sum of each layer's specific attenuation multiplied by its curved-ray
path length. The implementation uses a mean Earth radius of 6 371 km.

The public NumPy entry point accepts a vertical profile and can also sample an
`AtmosphereSource` through `slant_path_from_source`. It returns layer-level
specific attenuation, refractive index, geometric path length and total loss
so results can be inspected rather than receiving only a scalar.

### 6.2 P.676-13 grid-point attenuation interpolation

`slant_path_grid_interpolated` implements the grid-point approach: it
calculates slant attenuation independently at the four surrounding
atmospheric grid columns, starting each column at its own lowest model-level
altitude, and then bilinearly interpolates the four attenuation results.
It deliberately interpolates attenuation, not `P`, `T` or water-vapour
properties. This is distinct from reconstructing a continuous field first.
The result retains the four corner attenuations, coordinates, terrain
altitudes and interpolation weights for diagnostics.

The function does not extrapolate an ERA5 column above its highest model
level. The integrated upper altitude is therefore limited by the profile's
actual vertical coverage. This is reported as a limitation rather than
silently filling missing upper-atmosphere data with an unrelated profile.

### 6.3 Spatially reconstructed field method

`integrate_path_samples` (and its JAX counterpart) accepts atmospheric state
at each externally constructed ray segment and sums `gamma_i * ds_i`. The
caller owns the ray geometry and supplies segment lengths in kilometres.
For ERA5 this supports changing latitude, longitude and altitude along the
path. It is an explicitly identified spatially resolved extension, not a
replacement for the P.676 grid-point procedure.

The two routes need not produce identical values: attenuation is nonlinear
in pressure, temperature and vapour content, and the order of spatial
interpolation and path integration matters. Both are retained so studies can
compare the standard grid-point approach with a path-resolved reconstruction.

## 7. Cache and performance model

The implementation has three intended data lifetimes:

1. **Persistent source maps:** four read-only memory-mapped binary files.
   Memory mapping avoids loading the global maps into RAM. The caller chooses
   the Part directory (annual or a particular month); no automatic download
   or hidden network access occurs.
2. **Regional field tiles:** a selected rectangular region is gathered from
   the memory maps and can be saved as individual `.npy` arrays plus JSON
   metadata. This avoids repeating global-map indexing and allows read-only
   memory-mapped tile reuse. Cache identity includes the source-file size and
   modification-time fingerprint, region bounds and margin.
3. **JAX device field:** `prepare_jax_field(field)` transfers one prepared tile
   to JAX arrays. Retain the returned `JAXAtmosphericField` and reuse it across
   batches; do not call the preparation function inside a per-ray or per-frame
   loop. The JAX sampler performs no file I/O, NumPy conversion or host callback.

The cache is an optimisation, not an authority for source provenance. For
reproducible studies, archive the original ITU Part files, record their
checksums externally, and record the selected Part, recommendation revision,
cache key, interpolation method and software version in the scenario/result
metadata. The cache fingerprint is deliberately inexpensive and is not a
cryptographic content checksum.

For large satellite populations, prepare tiles covering the union of expected
ray footprints (with a suitable margin), batch ray sample coordinates, and
process them in chunks. Avoid materialising a global spherical shell or
precomputing all possible satellite-to-station rays. Regional tiles can be
reused across stations and time batches when the climatology is unchanged.

## 8. JAX semantics and numerical precision

The JAX sampler accepts a prepared field and broadcast-compatible arrays of
latitude, longitude and altitude. It returns `(P_total, T, rho, e, p_dry,
valid)`. It can be wrapped in `jax.jit` and `jax.vmap`; the source loading,
file parsing, tile construction and scenario validation remain outside the
compiled kernel. Invalid/out-of-tile samples produce NaNs and a false mask so
the caller can fail closed or apply an explicit policy.

The source data are float32. The sampler does not enable JAX x64 globally and
does not silently cast the entire calculation to float64. Applications should
choose precision deliberately and quantify its effect on the integrated
attenuation, especially for long paths, low elevation angles and high
frequencies. Geometry precision and atmospheric-source precision are separate
error contributions.

## 9. Limitations and future extensions

Current limitations:

- Annex 3 annual/monthly 1991–2020 climatology only; no instantaneous weather.
- The loader expects the four extracted files in a caller-supplied directory.
- No automatic ITU download, archive extraction or source checksum generation.
- Regional tiles are rectangular and a single tile cannot cross the
  antimeridian.
- Bilinear horizontal and per-column linear vertical interpolation only.
- No terrain correction for arbitrary spatial rays, cloud liquid water, rain
  fields, atmospheric variability model or time interpolation. The standard
  layered P.676 path does apply layer-to-layer refraction using P.453; the
  general spatial-sample integrator uses the ray geometry supplied by caller.
- The implemented P.676-13 layered slant method is for ascending paths;
  descending paths, atmospheric excess path length and brightness temperature
  are not implemented.
- ERA5 grid-point integration stops at the highest valid ERA5 model level; no
  unvalidated upper-atmosphere extrapolation is applied.
- The spatially reconstructed path integrator accepts ray samples and segment
  lengths but does not construct geodetic/ECEF rays or apply horizontal ray
  bending. Those responsibilities remain with the calling application.
- ITU-Rpy is an optional independent validation dependency; the environment
  used to prepare this release did not have network access to install it, so
  the external comparison test is present but was skipped locally.

Future sources can extend `AtmosphereSource` for time-dependent ERA5 model
levels, operational NWP, measured profiles or user-supplied fields. A temporal
source must define its time coordinate, calendar/time scale, interpolation
policy and behaviour outside its coverage. A weather-resolved source must not
be substituted for climatology without recording that methodological change.

## 10. Minimal usage

```python
from pyitu.atmosphere import ERA5Annex3Source
from pyitu.atmosphere.jax import prepare_jax_field, sample_jax

source = ERA5Annex3Source(
    "/data/itu-p835-annex3/Part13",
    period="annual",
    cache_dir="/data/pyitu-cache",
)

# Prepare once for a region; reuse for all relevant simulation batches.
field = source.load_cached_region(
    latitude_bounds=(55.0, 70.0),
    longitude_bounds=(5.0, 30.0),
    margin_deg=1.0,
)

# NumPy reference sampling.
state = source.sample(59.3, 18.1, 1.0)

# Prepare the same regional tile on the JAX device once.
jax_field = prepare_jax_field(field)
# p_total, temperature, rho, e, p_dry, valid = sample_jax(
#     jax_field, latitude_batch, longitude_batch, altitude_batch
# )
```

The example assumes the official Part 13 files have already been obtained and
extracted. The annual and monthly maps are selected by choosing the matching
Part directory; `period` is descriptive metadata, not an automatic downloader.


## 11. P.676 path integration and independent validation

For a standard P.835-7 Annex 1 vertical profile:

```python
import numpy as np
from pyitu.p835 import atmosphere_environment, water_vapour_density
from pyitu.p676_path import slant_path_attenuation

z = np.linspace(0.0, 100.0, 1001)
P, e, T, _ = atmosphere_environment(Z=z)
rho = water_vapour_density(z, P, T)
result = slant_path_attenuation(60.0, 25.0, z, P, T, rho)
print(result.attenuation_db)
# Inspect result.layer_bottom_km_amsl, result.path_length_km,
# result.specific_attenuation_db_km and result.refractive_index.
```

For a prepared ERA5 tile, the grid-point attenuation route is:

```python
from pyitu.p676_path import slant_path_grid_interpolated
result = slant_path_grid_interpolated(
    field, latitude_deg=59.3, longitude_deg=18.1,
    frequency_ghz=71.0, elevation_deg=15.0,
)
```

For the spatially reconstructed route, construct ray samples in the caller,
sample the atmospheric field at those points, and pass dry pressure, vapour
pressure, temperature and geometric segment lengths to
`integrate_path_samples`. Its JAX equivalent is
`pyitu.atmosphere.jax.integrate_path_samples_jax`.

Independent comparison against ITU-Rpy is available through
`compare_slant_path_with_itur`. Install `pyitu[external-validation]`; the
helper selects ITU-Rpy P.676-13 and its exact line-by-line slant-path mode.
This comparison is specifically a standard-atmosphere benchmark (P.835
Annex 1 at sea level). It does not claim that ITU-Rpy validates a moving ray
through spatially varying ERA5 columns.

Normative references: [ITU-R P.676-13](https://www.itu.int/rec/R-REC-P.676-13-202208-I/en),
[ITU-R P.453-14](https://www.itu.int/rec/R-REC-P.453-14-201908-I/en), and
[ITU-R P.835-7](https://www.itu.int/rec/R-REC-P.835-7-202408-I/en).


### JAX layered integration

The JAX path kernel receives atmospheric states already sampled at the layer
midpoints. This keeps file I/O, profile preparation and source validation out
of the compiled region while allowing line-by-line attenuation, refractivity,
Snell updates and layer summation to run on the device. For a profile whose
coverage includes the full standard layer grid:

```python
from pyitu.p676_path import p676_layer_grid
from pyitu.atmosphere.jax import p676_slant_path_jit

bottom, thickness, midpoint = p676_layer_grid()
# Sample P_total, T and rho at `midpoint`, then transfer those arrays once.
loss_db = p676_slant_path_jit(
    71.0, P_total_layers, T_layers, rho_layers,
    bottom, thickness, elevation_deg=15.0,
)
```

For the four-grid-point route, prepare arrays with shape `(4, n_layer)` and
pass the four bilinear weights to `p676_grid_point_slant_path_jit`. For a
spatially reconstructed path, use `integrate_path_samples_jit` with the
per-segment atmospheric state and segment lengths. JAX defaults to float32
unless the application enables x64; no precision policy is changed by pyitu.

## Execution precision (introduced in 0.11.1; retained in 0.12.0)

Atmospheric source storage precision and propagation execution precision are
separate concepts. ERA5 Annex 3 source maps remain little-endian float32 as
published; converting them to float64 does not recreate precision absent from
the source. NumPy reference routines currently use NumPy's `dtype=float`
(float64 on supported platforms), so float32 source arrays are accepted and
promoted for reference calculations.

For JAX, select precision once at the execution boundary. The public helpers
`resolve_precision`, `configure_jax_precision`, and
`atmosphere.jax.sampling.prepare_jax_field` provide this boundary:

```python
from pyitu.precision import resolve_precision, configure_jax_precision
from pyitu.atmosphere.jax.sampling import prepare_jax_field

policy = resolve_precision("auto", field.pressure_total_hpa,
                           field.temperature_k, field.water_vapour_density_g_m3)
configure_jax_precision(policy)  # before device arrays and JIT compilation
jax_field = prepare_jax_field(field, policy)
```

`auto` chooses float64 if any floating atmospheric input is wider than
float32; otherwise it chooses float32. An explicit choice overrides auto.
JAX's `jax_enable_x64` is process-wide, not a per-function setting. Configure
it once before constructing JAX arrays or compiling pyitu kernels; do not
switch it repeatedly between concurrently executing studies. The prepared
field uses the selected dtype. Pass consistently prepared arrays of that dtype
to the propagation kernels. A float64 request is rejected by the preparation
helper if JAX x64 is unavailable/disabled rather than silently accepting a
float32 array.

The coefficient tables in the JAX backend are held as float64 host constants.
They are transferred when kernels are traced; they retain float64 only when
JAX x64 has been enabled first. This is why configuration must precede the
first call/JIT trace of the numerical backend. Float32 remains supported and
is useful for throughput; float64 is recommended when small differences in
path geometry, refractivity, or long accumulations matter.

## 12. Exporting a portable regional tile

The utility `tools/extract_p835_annex3_region.py` extracts a rectangular region
from the four official global maps into the same portable tile format used by
`pyitu.atmosphere.cache.save_tile`. It memory-maps the original maps and only
materialises the requested regional subset. It does **not** create cropped
`P.bin`/`T.bin`/`WV.bin`/`Z.bin` files: those would not be valid inputs to
`ERA5Annex3Source`, whose binary reader correctly requires the official global
map dimensions.

Example Stockholm working area (including a one-degree margin):

```bash
python tools/extract_p835_annex3_region.py \\
  --source-dir /data/itu/P835Part13 \\
  --output-dir /data/stockholm-annex3-tile \\
  --latitude 50 70 --longitude 0 35 --margin 1.0 --period annual
```

The resulting directory contains `latitudes_deg.npy`, `longitudes_deg.npy`,
`altitude_km_amsl.npy`, `pressure_total_hpa.npy`,
`temperature_k.npy`, `water_vapour_density_g_m3.npy`, `metadata.json`, and
`extraction.json`. Load it using `pyitu.atmosphere.cache.load_tile`. The
original float32 data and all 138 vertical levels are retained. The extraction
manifest records the source fingerprint and actual grid bounds. Keep the
original official Part archive for long-term provenance.
