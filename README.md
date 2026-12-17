# pyitu

A Python collection of ITU-R propagation and antenna reference models.

## Corrected NumPy reference implementation (introduced in 0.2.0)

This release begins a correctness and validation pass. It currently includes
an implementation of the **ITU-R P.835-7 Annex 1 global reference atmosphere**
and the **ITU-R P.676-13 Annex 1 line-by-line specific gaseous attenuation**.
The P.676 calculation accepts scalar or NumPy-array frequencies from 1 to
1000 GHz and returns specific attenuation in dB/km.

```python
from pyitu.p835 import atmosphere_environment, dry_air_pressure
from pyitu.p676 import gasattenuation

P_total, e, T, theta = atmosphere_environment(Z=0.0)  # Z in km
p_dry = dry_air_pressure(P_total, e)                   # P.676 requires dry pressure
attenuation = gasattenuation([10, 22.23508, 60, 118.750334], p_dry, e, T)
```

`atmosphere_environment` preserves the historic return order
`[P_total, e, T, theta]`. Its pressure is total barometric pressure; P.676
requires `p_dry = P_total - e`. The P.676 default uses this conversion.

## Validation

Run the local tests:

```bash
pip install -e '.[test,plots]'
pytest
python examples/plot_p676_reference.py
```

The plot script produces reproductions of P.676-13 Figures 1 and 2 under
`artifacts/`. These are comparison plots, not digitized copies of the ITU
figures.

For an independent implementation comparison, install ITU-Rpy and run:

```bash
pip install -e '.[external-validation,test]'
pytest tests/test_external_itur.py tests/test_p676_path.py -k itur -v
```

The external tests explicitly select ITU-Rpy's P.676-13 implementation and
compare both local line-by-line specific attenuation and exact slant-path
integration. The slant comparison is a P.835 Annex 1 sea-level benchmark; it
does not validate a spatially varying ERA5 ray. It is optional so the core
package does not depend on ITU-Rpy.

## Atmospheric fields, ERA5 climatology and P.676 path integration (0.12.0–0.12.2)

The package provides a source-independent atmospheric field interface and a reader for the ERA5-derived climatology distributed with ITU-R P.835-7 Annex 3. The maps are 1991–2020 annual/monthly means, not instantaneous
weather fields. The reader memory-maps the official binary maps, extracts
regional tiles, and interpolates each neighbouring vertical profile using its
own geometric-altitude coordinates before bilinear horizontal interpolation.
Pressure, temperature, water-vapour density and altitude are now filtered
using one joint-valid level mask, so the interpolated thermodynamic state is
constructed from a common set of source model levels.

```python
from pyitu.atmosphere import ERA5Annex3Source

source = ERA5Annex3Source(
    "/data/itu-p835-annex3/Part13",  # extracted P.bin/T.bin/WV.bin/Z.bin
    period="annual",
    cache_dir="/data/pyitu-cache",
)
field = source.load_cached_region((55.0, 70.0), (5.0, 30.0), margin_deg=1.0)
state = source.sample(59.3, 18.1, 1.0)  # altitude km AMSL
```

A portable regional tile can be extracted from the official global maps with
`tools/extract_p835_annex3_region.py`; see `docs/ATMOSPHERE.md` for the
command-line example and tile format. The extractor preserves all 138 levels
and the original float32 source values.

A reproducible research example for finite vertical coverage and slant-path
attenuation is provided in
[`examples/validation/p835_vertical_coverage/`](examples/validation/p835_vertical_coverage/).
It compares P.835 Annex 1, truncated Annex 3 and an explicitly experimental
Annex 3 + Annex 1 hybrid on matched straight-ray geometry. It reports the
upper-path reference contribution and transition-state mismatch separately;
it is not a normative ITU-R method.

Prepared fields can be transferred once to the optional JAX backend with
`pyitu.atmosphere.jax.prepare_jax_field` and sampled with `sample_jax` inside
compiled/batched calculations.

P.676-13 path calculations are now available in two forms:

- `slant_path_attenuation`: 922-layer ascending Earth-space integration using
  the P.676-13 layer thicknesses, spherical geometry and P.453 refractivity.
- `slant_path_grid_interpolated`: integrate each of four surrounding ERA5
  columns independently, then bilinearly interpolate the attenuation results.
- `integrate_path_samples`: integrate one caller-constructed spatial ray.
- `integrate_path_batch`: integrate arbitrary batches of independent rays (for
  example ground-station × satellite × time/chunk), with padded-segment masks,
  per-ray path-length diagnostics and a matching JAX/JIT kernel.
- `sample_and_integrate_path_batch`: sample a prepared atmospheric tile at all
  ray-segment coordinates and integrate in one operation; a JAX/JIT counterpart
  keeps the prepared tile and propagation arrays on device.

The JAX backend also provides `p676_slant_path_jax` and
`p676_grid_point_slant_path_jax`. See [`ATMOSPHERE.md`](ATMOSPHERE.md) for the
physical equations, method distinctions, data coverage, numerical assumptions,
validation and limitations.

- P.835 Annex 1 and Annex 2 profiles remain available. Annex 3 is now supported
  through the regional ERA5 source interface; it is not automatically downloaded.
- P.676 includes ascending layered slant-path integration and four-grid-point
  attenuation interpolation. The layer method uses spherical geometry and
  P.453 refractivity. Descending paths, excess atmospheric path length and
  atmospheric brightness temperature remain future work. ERA5 grid integration
  does not extrapolate above the highest available model level.
- The `f699` antenna function is a historical F.699-8 (2018) implementation.
  It is **not** represented as the current F.699-9 (2026) model. It must be
  ported and independently validated against the current recommendation.
- Other antenna patterns have received only a first-pass correctness review;
  the original source references and version labels should be checked against
  each applicable current recommendation before regulatory use.

## Numerical conventions

- Frequency: GHz
- Geometric height: km
- Pressure / water-vapour partial pressure: hPa
- Temperature: K
- Water-vapour density: g/m³
- Specific attenuation: dB/km
- Antenna off-axis angles: degrees
- Antenna gain: dBi

This package is intended for engineering studies. Confirm the applicable
Recommendation revision and study assumptions before regulatory submissions.

## Versioned antenna reference patterns (0.3.0)

The antenna API now distinguishes current and historical recommendation
versions explicitly:

```python
from pyitu.antennas import f699_9, s1528_1, s1528_1_orbit_class

# FWS reference pattern, frequency GHz, off-axis degrees, dish diameter m
gain_fws = f699_9(freq=80.0, phi=12.0, D=1.2)

# NGSO FSS multi-beam mask, psi_b is half the 3-dB beamwidth
# LN is the near-in sidelobe level relative to peak gain
gain_ngso = s1528_1(18.8, 8.0, Gmax=35.0, psi_b=1.6, LN=-20)

# Simplified LEO or MEO mask from S.1528-1 recommends 1.3
gain_leo = s1528_1_orbit_class(18.8, 10.0, 35.0, 1.6, "LEO", far_sidelobe=5.0)
```

`f699`/`f699_8` continue to mean F.699-8, and `s1528`/`s1528_0`
continue to mean S.1528-0. See `docs/ANTENNA_VALIDATION.md` for validity
ranges, assumptions, official ITU references and remaining validation work.

## Optional JAX backend (0.4.0)

The NumPy implementation remains the reference backend. Selected numerical
kernels are also available through the optional `pyitu[jax]` extra; JAX is not
imported by the normal `import pyitu` path.

```bash
pip install -e '.[jax,test]'
```

For accelerator-specific installations (including ROCm), follow the JAX
installation instructions for the target platform rather than assuming that
the generic PyPI wheel provides GPU support.

```python
import jax
import jax.numpy as jnp
from pyitu.jax_backend import (
    p676_gasattenuation,
    p838_rain_coefficients,
    p838_rain_gamma,
    p835_atmosphere_environment,
    p835_seasonal_atmosphere_environment,
    f699_9,
    s1528_1,
)

# P.835-7 Annex 1 global profile: geometric altitude in km.
P_total, e, T, theta = jax.jit(p835_atmosphere_environment)(jnp.array([0., 10., 20.]))
p_dry = P_total - e

# P.835-7 Annex 2 seasonal profile. The season is static at compile time;
# height and latitude can be streamed JAX arrays (elementwise broadcasting).
P_seasonal, e_seasonal, T_seasonal, theta_seasonal = jax.jit(
    p835_seasonal_atmosphere_environment, static_argnames=("season",)
)(jnp.array([0., 5., 10.]), jnp.array([59.3, 59.3, 59.3]), season="winter")

# P.676-13: frequency in GHz; pressures in hPa; temperature in K.
gamma = jax.jit(p676_gasattenuation)(jnp.array([10., 60., 118.75]), p_dry, e, T)

# P.838-3 rain specific attenuation, dB/km.
# For a different linear polarization angle, supply polarization_tilt_deg.
gamma_rain = jax.jit(p838_rain_gamma, static_argnames=("pol",))(
    jnp.array([10., 20., 30.]), 25., elevation_deg=35., pol="C"
)

# Current F.699-9 pattern, with broadcastable frequency/angle arrays.
gain_fws = jax.jit(f699_9)(80.0, jnp.array([0., 1., 10., 60.]), 1.2)

# S.1528-1 recommends 1.2; LN is a static model choice under jit.
gain_ngso = jax.jit(
    lambda phi: s1528_1(18.8, phi, 35., 1.6, LN=-20., far_sidelobe_db=0.)
)(jnp.array([0., 1., 3., 10., 30.]))
```

Implemented JAX kernels in this release:

- `p676_nd` and `p676_gasattenuation` (P.676-13 line-by-line specific attenuation).
- `p676_slant_path_jax`, `p676_grid_point_slant_path_jax` and
  `integrate_path_samples_jax`, `integrate_path_batch_jax` and
  `sample_and_integrate_path_batch_jax` for layered, four-grid-point,
  single-ray and batched spatial-ray path integration.
- `p838_rain_coefficients` and `p838_rain_gamma` (P.838-3 analytic regression and polarization/elevation geometry).
- `p835_geometric_to_geopotential` and `p835_atmosphere_environment` (P.835-7 Annex 1 global profile).
- `p835_seasonal_atmosphere_environment` (P.835-7 Annex 2 seasonal profiles and latitude interpolation; season is static under JIT).
- `interpolate_atmosphere_profile` for interpolation over a precomputed 1-D profile.
- `f699_9` and `s1528_1` antenna masks.

The JAX functions are pure array kernels. They intentionally do not perform
Python-side range checks inside compiled code; validate scenario inputs before
entering the simulation kernel. No global JAX precision setting is changed.
JAX defaults to float32 unless the application configures x64; choose and test
the precision policy at the application level. The NumPy functions remain the
reference for parity tests and standalone CPU use. This is an evolving backend slice, not yet a complete JAX port of every `pyitu` model. For trajectory-streaming workloads, pass JAX arrays directly through the geometry, atmosphere and propagation kernels; avoid converting frame data to NumPy in the analysis hot path.

## Tabulated antenna patterns (0.5.0)

Measured or externally supplied antenna patterns can be represented on a
rectangular azimuth/elevation offset grid. Gains are in dBi and have shape
`(n_elevation, n_azimuth)`. Co- and cross-polar patterns are stored separately.
Azimuth may wrap periodically; elevation and non-periodic azimuth clamp at the
grid edges. Interpolation is bilinear in the supplied angular coordinates.

```python
import numpy as np
from pyitu.antenna_patterns import AntennaPattern

az = np.arange(-180.0, 180.0, 1.0)  # no duplicated +180 endpoint
el = np.arange(-10.0, 10.5, 0.5)
co_gain = np.zeros((el.size, az.size))  # replace with measured dBi data
cross_gain = np.full_like(co_gain, -30.0)
pattern = AntennaPattern(az, el, co_gain, cross_gain,
                         periodic_azimuth=True,
                         metadata={"model": "example measured pattern"})

# NumPy reference evaluator
gain = pattern.evaluate(azimuth_offset_deg=[0, 20],
                        elevation_offset_deg=[0, 2])

# Optional JAX evaluator; suitable for jit/vmap
import jax
import jax.numpy as jnp
batched_gain = jax.jit(lambda a, e: pattern.evaluate_jax(a, e))(
    jnp.asarray([0., 20.]), jnp.asarray([0., 2.]))
```

The angular axes are boresight-relative offsets, not geographic azimuth and
elevation. Convert station/satellite directions into the antenna's local
boresight coordinate frame before evaluating the pattern. The implementation
currently supports rectangular grids and bilinear interpolation; irregular
meshes, frequency-dependent multi-slice patterns and spherical interpolation
are not yet included. See `docs/TABULATED_ANTENNA_PATTERNS.md`.

## Model provenance and SVG diagnostics (0.6.0)

Implemented physical models are indexed in a machine-readable recommendation
registry. Query it from Python:

```python
from pyitu.registry import list_models, get_model, model_info

for model in list_models():
    print(model.id, model.recommendation, model.status, model.functions)
print(model_info("itu-r-p.676-13-annex-1"))
```

The registry pins the recommendation revision and approval date, source URL,
implemented functions, validation references, coverage status, and known
limitations. Status is an implementation-coverage statement, not a live ITU
status feed. A `partial` or `needs-audit` entry must not be treated as full
recommendation coverage.

Install plotting support with `pip install 'pyitu[plots]'`. Generate the P.676
reference spectra for a selected P.835-7 Annex 1 geometric height:

```bash
pyitu-plot p676 --height-km 5 --output-dir artifacts
```

This writes SVG spectra for 1–1000 GHz and 50–70 GHz at the selected height,
plus the classic surface and multi-altitude reference plots. To render a
user-supplied tabulated antenna pattern saved with `AntennaPattern.to_npz`:

```bash
pyitu-plot antenna-3d --input my_antenna.npz --output artifacts/my_antenna.svg --polarization co --azimuth-samples 121 --elevation-samples 61
```

The 3-D surface maps boresight-relative azimuth/elevation to a sphere; radial
magnitude is linear field amplitude relative to peak gain, clipped at a
configurable dB floor, while surface colour reports gain in dBi. This is a
visual diagnostic, not a replacement for numerical pattern evaluation.


### Numerical precision (0.11.1; retained in 0.12.0)

Use `pyitu.resolve_precision("auto", *atmospheric_arrays)` once per execution.
For JAX, call `pyitu.configure_jax_precision(policy)` before creating device
arrays or compiling kernels. `prepare_jax_field(field, policy)` transfers an
atmospheric tile using the resolved dtype. JAX x64 is process-wide; do not
switch it per concurrently running study. See `ATMOSPHERE.md` for details.

### Atmospheric interpolation with missing vertical levels

The P.835/ERA5 atmospheric sampler uses a joint validity mask across
geometric altitude, pressure, temperature and water-vapour density before
vertical interpolation. This prevents a thermodynamic state from being
assembled from different subsets of source model levels. Interpolation still
requires at least two strictly ordered jointly valid levels and never
extrapolates beyond their common vertical domain. The NumPy and JAX samplers
follow the same rule.

## Propagation result contract

The shared deterministic/statistical/stochastic result envelope is documented
in [`docs/PROPAGATION_RESULT_CONTRACT.md`](docs/PROPAGATION_RESULT_CONTRACT.md)
and exposed as `pyitu.PropagationResult` and `pyitu.ExceedanceCurve`.

### P.452 / P.619 applicability status

`pyitu.capabilities` currently exposes strict applicability metadata for
ITU-R P.452-18 and P.619-6. These records validate recommendation-level
frequency/time/path bounds and deliberately report `implementation_status="not_implemented"`.
They are guards for study configuration, not propagation algorithms. Calls to
`require_implemented()` fail closed until the corresponding numerical model
and reference validation suite are delivered. In particular, P.452-18 must
not be extrapolated above 50 GHz (so it is not a valid E-band substitute for
space-to-Earth propagation).


## Terrain and diffraction documentation

See [`docs/TERRAIN_DIFFRACTION_GUIDE.md`](docs/TERRAIN_DIFFRACTION_GUIDE.md) for the P.619/P.526/P.452 usage guide, model-selection criteria, input conventions, limitations, and the `satellitic`-facing result contract. The machine-readable contract schema is [`docs/terrain-diffraction-result.schema.json`](docs/terrain-diffraction-result.schema.json).
