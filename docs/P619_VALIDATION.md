# P.619-6 implementation status

## Implemented components

- Attachment C gaseous attenuation, equations 29-47, for ascending
  Earth-space rays at positive and negative apparent Earth-terminal elevation
  angles, and descending space-Earth rays.
- Negative-elevation virtual-terminal altitude from equations 44-47, using a
  Newton iteration and explicit profile/sea-level coverage checks. The
  spherical-Earth model does not assess terrain obstruction.
- Layer path lengths with P.619's lower-boundary refractive-index geometry,
  P.676-13 line-by-line specific attenuation and P.453-14 refractivity.
- Attachment D short-term tropospheric scintillation, equations 48-50,
  including aperture averaging and signed enhancement/fade quantiles. Its
  statistical fade tail is exposed through the common exceedance-curve result
  contract; requested signed quantiles remain in diagnostics.
- P.619 equation (1) free-space basic transmission loss plus Attachment C gas
  loss via `p619_clear_air_basic_transmission_loss`.
- P.619 equation (14) single-entry clear-air loss composition via
  `p619_single_entry_clear_air_basic_transmission_loss`, including free-space,
  supplied depolarization, supplied gas quantile, P.834 beam spreading, signed
  scintillation quantile and supplied ducting-enhanced diffraction.
- P.619 §2.4.2 beam-spreading loss using the referenced P.834-9 §5 equations
  (15)-(16), exposed separately as `p619_beam_spreading_loss`.
- P.619 §2.2.1 XPD-to-cross/co-polar attenuation conversion, equations (2a,b).
- P.619 §2.2.2 Faraday rotation angle and polarization-component attenuations,
  equations (3)-(4), using caller-supplied TEC and path-average magnetic field.
- P.619 §2.2.3 hydrometeor depolarization attenuation, equation (6), from
  caller-supplied XPD. The P.618 rain/ice XPD predictor is not included.
- Attachment E ray clearance profile, equations (51)-(59), using the 1 km
  low-angle ray integration (apparent elevation <=5 degrees) and the direct
  geometric expression above 5 degrees. Terrain distances and azimuthal
  profile remain caller-supplied; the low-angle trace is bounded to 10 km
  ray altitude.
- P.619 §2.6 single-dominant wide-terrain knife-edge diffraction using
  equations (11)-(12) and P.526-16 §4.1 equation (31), with the P.619
  Earth-space far-terminal approximation and first-Fresnel clearance rule.
- P.619 §2.6 ducting-enhanced diffraction equation (13), including its
  percentage-time, latitude, frequency and horizon-geometry terms.
- Frequency vectors, input/profile validation, provenance and explicit
  partial-implementation capability status.

## Important interpretation and limitations

- Gaseous attenuation is a path loss. Scintillation is a statistical
  single-path fluctuation and can be either an enhancement or a fade. It must
  not be applied as a deterministic per-frame loss or independently to every
  member of a multi-entry aggregate; P.619 notes that scintillation tends to
  cancel among similar-strength aggregated signals.
- P.619's overall frequency scope is 0.1-100 GHz, but each mechanism has its
  own applicability. Attachment C gas attenuation is ignored below 1 GHz as
  directed by P.619 §2.3. The Attachment D scintillation implementation uses
  4-100 GHz and 5-90 degree free-space elevation bounds.
- Ionospheric refraction/scintillation, prediction of hydrometeor XPD from
  rain/ice conditions and full polarization-vector coupling are not implemented.
- Terrain diffraction currently implements only the P.619 single-dominant,
  wide-terrain knife-edge approximation. It is not the complete P.526-16
  §4.6 slant-path model for multi-edge or rolling terrain. Rounded obstacles,
  multiple isolated cylinders, finite-width screens and building-specific
  diffraction remain outside the implementation.
- Attachment E requires the caller to obtain terrain elevations and select the
  azimuthal profile. The ray trace is a sampled clearance profile, not a DEM
  reader, geodesic/azimuth engine or full ray tracer through measured
  refractivity profiles.
- Equation (13) requires caller-supplied horizon elevation and distance. P.619
  cites P.452-18 equations (137) and (141) for those quantities; those horizon
  calculations are not included. No P.452 propagation loss is used or
  extrapolated to E-band.
- Clutter, building entry, precipitation scatter, differential rain
  attenuation and multiple-entry procedures remain unimplemented.
- Faraday rotation is implemented only as the P.619 equation conversion from
  supplied TEC and path-average magnetic-field magnitude. The magnetic-field
  orientation and complete propagation/antenna polarization geometry are not
  inferred.
- The P.619-6 Figure 3/4 scenarios have now been recreated as regression
  checks: 30 GHz, 1 km Earth station, 100 km space station, and the specified
  exponential water-vapour profile. Figure 3 checkpoints span 90° to 1°;
  Figure 4 checks the reverse path at -10° and the no-Earth-intersection
  boundary near -9.946°. These are implementation regression checkpoints,
  not digitized official plot coordinates or independent reference vectors.
  Exact pixel-digitized curve comparison and an independent implementation
  remain desirable validation work.

The equation (14) composer implements the normative additive structure but
does not itself predict every input: gas quantiles, depolarization and
ducting-enhanced diffraction remain caller-supplied; scintillation quantiles
are supplied from the separate Attachment D API or another applicable model.
The scintillation term is signed and is included in the total while retained in
diagnostics (rather than non-negative `components_db`). Clutter and building
entry are intentionally excluded from single-entry equation (14).

The `itu-r-p.619-6` capability therefore remains `partial`, and
`require_implemented("itu-r-p.619-6")` intentionally raises. The component
APIs are available for controlled development and validation, not as a claim
of complete normative P.619 coverage.

## Terrain and ducting validation

Attachment E is checked against the P.619-6 Figure 10 scenario (50 m station,
-0.1 degree apparent elevation), for which the published ray height at 24 km
is approximately 39.7 m AMSL. The high-angle branch is checked directly against
equation (59). The terrain-loss test checks the P.619 practical diffraction
parameter and P.526-16 equation (31), including an unobstructed profile. The
ducting test checks the unchanged-loss branch for p >= beta, the low-p
reduction, and the latitude dependence of beta. These are equation-level and
published-geometry checks, not independent field validation or a full
multi-edge terrain comparison.

The terrain implementation selects the strongest sampled knife-edge
obstruction. It is deliberately marked partial and must not be used as a
replacement for P.526-16 §4.6 on rolling or multi-edge terrain. For building
obstructions where a lower-loss path around the sides is possible, use a
finite-width screen treatment rather than this terrain approximation.

## Depolarization validation

The XPD conversions are tested directly against P.619-6 equations (2a), (2b)
and (6). Faraday rotation is tested against equations (3) and (4), including
frequency-squared scaling and input-domain checks. These are equation-level
unit tests, not independent environmental validation of the supplied XPD, TEC,
or geomagnetic-field inputs. The hydrometeor XPD predictor remains delegated
to a future P.618 implementation.

## Figure 3/4 regression scenario

For the global-mean case, sea-level water-vapour density is 7.5 g/m³ and the
profile is scaled as \(\rho(h)=7.5e^{-h/2}\) g/m³, as specified in P.619-6.
Using the P.835 standard pressure/temperature profile, the current numerical
checkpoints for Figure 3 are approximately 0.156, 0.220, 0.454, 0.886,
1.704 and 5.529 dB at 90°, 45°, 20°, 10°, 5° and 1° respectively. These
values are reproducibility checks, not values transcribed from the plotted
figure.

Figure 4 is exercised in the reciprocal space-to-Earth direction at -10°;
rays shallower than the geometric intersection boundary are rejected rather
than assigned a fictitious path.

## ## References

- ITU-R P.619-6 (09/2025), Annex 1 §2.2, equations (2)-(6), and §3.1,
  equation (14): https://www.itu.int/rec/R-REC-P.619-6-202509-I/en

- ITU-R P.619-6 (09/2025), Annex 1 §§2.1-2.6, Attachments C-E:
  https://www.itu.int/rec/R-REC-P.619-6-202509-I/en
- ITU-R P.526-16 (11/2025), Annex 1 §§4.1 and 4.6:
  https://www.itu.int/rec/R-REC-P.526-16-202511-I/en
- ITU-R P.618-12 §2.4.1, scintillation intensity method referenced by P.619-6
  Attachment D.
- ITU-R P.453-14, wet refractivity:
  https://www.itu.int/rec/R-REC-P.453-14-201908-I/en

## Terrain workflow example

The caller obtains a terrain profile in the path azimuth, traces the ray, then
calculates the local obstruction loss and (if a time percentage is required)
applies the ducting adjustment. The following illustrates the intended
separation of responsibilities:

```python
import numpy as np
from pyitu.p619 import (
    p619_beam_clearance_profile,
    p619_terrain_diffraction_loss,
    p619_ducting_enhanced_diffraction_loss,
)

# Distances and elevations from a caller-supplied terrain profile.
d_km = np.array([0.0, 1.0, 5.0, 10.0, 20.0, 30.0])
terrain_m_amsl = np.array([50.0, 55.0, 70.0, 120.0, 180.0, 140.0])
ray = p619_beam_clearance_profile(0.05, 2.0, d_km)
local = p619_terrain_diffraction_loss(
    d_km, terrain_m_amsl, ray.diagnostics["ray_height_km_amsl"], 30.0
)
# Supply horizon geometry calculated by a suitable, separately validated
# method; these values are deliberately not inferred by pyitu here.
ldtb = p619_ducting_enhanced_diffraction_loss(
    local.attenuation_db, 1.0, 59.3, 30.0,
    horizon_elevation_mrad=1.2, horizon_distance_km=18.0,
)
```

The numeric terrain and horizon values above are illustrative only, not a
reference scenario. The diffraction result is a dominant-edge estimate; do
not use it as the final model for multi-edge or rolling terrain.

## Terrain profile and P.452 horizon geometry

The terrain-preparation layer deliberately separates path-coordinate generation
from the digital elevation model (DEM). For example:

```python
from pyitu import prepare_terrain_profile, p452_horizon_geometry

profile = prepare_terrain_profile(
    59.3, 18.0, 60.0, 19.0, 501,
    terrain_sampler=my_dem_sampler,  # returns metres AMSL
)
horizon = p452_horizon_geometry(
    profile.distance_km, profile.terrain_height_m_amsl,
    tx_antenna_height_m_amsl=35.0,
    rx_antenna_height_m_amsl=40.0,
    effective_earth_radius_km=8500.0,
    frequency_ghz=83.5,
)
# Feed these P.452-derived geometric quantities into P.619 equation (13):
# horizon_elevation_mrad=horizon.diagnostics["horizon_elevation_mrad"]
# horizon_distance_km=horizon.diagnostics["horizon_distance_km"]
```

This invokes P.452-18 Attachment 2 geometry only. It is not a P.452 path-loss
calculation. For frequencies above 50 GHz, the P.452 propagation procedure's
frequency scope is exceeded; the P.619 use here is limited to the referenced
profile geometry and must be treated as such. The DEM sampler must return
heights in a consistent AMSL vertical datum. Missing interior terrain samples
are not filled automatically.
