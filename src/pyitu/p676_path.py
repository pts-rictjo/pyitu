"""P.676-13 gaseous attenuation along atmospheric paths.

The standard slant-path routine implements Recommendation ITU-R P.676-13
§2.2.1, equations (13)--(19), using a vertically resolved atmospheric
profile. Spatial ray samples are integrated by a separate general routine.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .p676 import gasattenuation

EARTH_RADIUS_KM = 6371.0
P676_LAYER_COUNT = 922

@dataclass(frozen=True)
class SlantPathResult:
    attenuation_db: np.ndarray | float
    frequency_ghz: np.ndarray | float
    elevation_deg: float
    layer_bottom_km_amsl: np.ndarray
    layer_thickness_km: np.ndarray
    layer_midpoint_km_amsl: np.ndarray
    path_length_km: np.ndarray
    specific_attenuation_db_km: np.ndarray
    refractive_index: np.ndarray


def p676_layer_grid(*, station_altitude_km: float = 0.0,
                    top_altitude_km: float = 100.45668140236732):
    """Return P.676-13 exponentially increasing layer geometry.

    Layer thickness is 0.0001 exp((i-1)/100) km. The standard 922-layer
    grid is clipped to the requested station and upper altitudes. Returned
    heights are geometric altitude above mean sea level.
    """
    station_altitude_km = float(station_altitude_km)
    top_altitude_km = float(top_altitude_km)
    if not np.isfinite(station_altitude_km) or not np.isfinite(top_altitude_km):
        raise ValueError("altitudes must be finite")
    if station_altitude_km < 0 or top_altitude_km <= station_altitude_km or top_altitude_km > 100.5:
        raise ValueError("require 0 <= station altitude < top altitude <= 100.5 km")
    i = np.arange(P676_LAYER_COUNT, dtype=np.float64)
    delta = 1.0e-4 * np.exp(i / 100.0)
    bottoms = 1.0e-4 * np.expm1(i / 100.0) / np.expm1(1.0 / 100.0)
    tops = bottoms + delta
    lower = np.maximum(bottoms, station_altitude_km)
    upper = np.minimum(tops, top_altitude_km)
    keep = upper > lower
    lower, upper = lower[keep], upper[keep]
    thickness = upper - lower
    midpoint = 0.5 * (lower + upper)
    return lower, thickness, midpoint


def radio_refractive_index(pressure_dry_hpa, vapour_pressure_hpa, temperature_k):
    """P.453-14 equation (2), returning radio refractive index n."""
    pd, e, t = np.broadcast_arrays(np.asarray(pressure_dry_hpa, float),
                                   np.asarray(vapour_pressure_hpa, float),
                                   np.asarray(temperature_k, float))
    if np.any(t <= 0) or np.any(pd < 0) or np.any(e < 0):
        raise ValueError("invalid atmospheric state for refractivity")
    N = 77.6 * pd / t + 72.0 * e / t + 3.75e5 * e / (t*t)
    return 1.0 + N * 1e-6


def _profile_on_layers(profile_height_km_amsl, pressure_total_hpa,
                       temperature_k, water_vapour_density_g_m3,
                       layer_midpoint_km_amsl):
    z = np.asarray(profile_height_km_amsl, dtype=float)
    p = np.asarray(pressure_total_hpa, dtype=float)
    t = np.asarray(temperature_k, dtype=float)
    rho = np.asarray(water_vapour_density_g_m3, dtype=float)
    if z.ndim != 1 or z.size < 2 or p.shape != z.shape or t.shape != z.shape or rho.shape != z.shape:
        raise ValueError("profile arrays must be 1-D, equal length, and contain at least two levels")
    if not all(np.all(np.isfinite(a)) for a in (z,p,t,rho)):
        raise ValueError("profile arrays must be finite")
    order = np.argsort(z)
    z,p,t,rho = z[order],p[order],t[order],rho[order]
    if np.any(np.diff(z) <= 0) or np.any(t <= 0) or np.any(rho < 0):
        raise ValueError("profile heights must increase uniquely; T must be positive and rho non-negative")
    if layer_midpoint_km_amsl.min() < z[0] or layer_midpoint_km_amsl.max() > z[-1]:
        raise ValueError("profile does not cover all requested P.676 layer midpoints")
    return (np.interp(layer_midpoint_km_amsl,z,p),
            np.interp(layer_midpoint_km_amsl,z,t),
            np.interp(layer_midpoint_km_amsl,z,rho))


def slant_path_attenuation(frequency_ghz, elevation_deg,
                           profile_height_km_amsl, pressure_total_hpa,
                           temperature_k, water_vapour_density_g_m3, *,
                           station_altitude_km: float = 0.0,
                           top_altitude_km: float = 100.45668140236732,
                           earth_radius_km: float = EARTH_RADIUS_KM) -> SlantPathResult:
    """P.676-13 §2.2.1 layer integration for an ascending Earth-space path.

    The input is a vertical atmospheric profile at the station location.
    Frequency may be scalar or an array. The profile uses total pressure;
    dry pressure is derived as P-rho*T/216.7. Refraction follows P.453-14.
    """
    el = float(elevation_deg)
    if not np.isfinite(el) or not (0.0 < el <= 90.0):
        raise ValueError("elevation_deg must be in (0, 90] for an ascending path")
    f = np.asarray(frequency_ghz, dtype=float)
    if np.any(~np.isfinite(f)) or np.any((f < 1.0) | (f > 1000.0)):
        raise ValueError("frequency must be within the P.676-13 line-by-line range 1..1000 GHz")
    if earth_radius_km <= 0:
        raise ValueError("earth_radius_km must be positive")
    bottom, delta, mid = p676_layer_grid(station_altitude_km=station_altitude_km,
                                         top_altitude_km=top_altitude_km)
    pt, temp, rho = _profile_on_layers(profile_height_km_amsl, pressure_total_hpa,
                                        temperature_k, water_vapour_density_g_m3, mid)
    e = rho * temp / 216.7
    pd = pt - e
    if np.any(pd < 0):
        raise ValueError("profile has water-vapour pressure exceeding total pressure")
    n = radio_refractive_index(pd,e,temp)
    gamma = gasattenuation(f[...,None],pd,e,temp)
    beta = np.deg2rad(90.0-el)
    r = earth_radius_km + bottom
    path = np.empty_like(bottom)
    for k in range(bottom.size):
        c = np.cos(beta)
        path[k] = -r[k]*c + np.sqrt((r[k]*c)**2 + 2.0*r[k]*delta[k] + delta[k]**2)
        alpha = np.arcsin(np.clip((r[k]/(r[k]+delta[k]))*np.sin(beta),-1.0,1.0))
        n_next = n[k+1] if k+1 < n.size else n[k]
        beta = np.arcsin(np.clip(np.sin(alpha)*(n[k]/n_next),-1.0,1.0))
    attenuation = np.sum(gamma * path, axis=-1)
    return SlantPathResult(attenuation, f, el, bottom, delta, mid, path, gamma, n)


def _joint_valid_profile(z, pressure, temperature, water_vapour_density, *, context="atmospheric profile"):
    """Return sorted jointly valid profile arrays and reject internal holes.

    Invalid levels below the lowest usable level or above the highest usable
    level are permitted (for example below terrain). Missing states between
    usable levels are rejected rather than silently bridged by interpolation.
    """
    arrays = [np.asarray(x, dtype=np.float64) for x in
              (z, pressure, temperature, water_vapour_density)]
    if any(a.ndim != 1 or a.shape != arrays[0].shape for a in arrays):
        raise ValueError(f"{context} arrays must be one-dimensional and have equal lengths")
    zz, pp, tt, rr = arrays
    finite_z = np.isfinite(zz)
    valid = (finite_z & np.isfinite(pp) & np.isfinite(tt) & np.isfinite(rr) &
             (pp > 0) & (tt > 0) & (rr >= 0))
    if np.count_nonzero(valid) < 2:
        raise ValueError(f"{context} has fewer than two jointly valid levels")
    order = np.argsort(zz[valid])
    z_valid, p_valid, t_valid, rho_valid = (a[valid][order] for a in arrays)
    if np.any(np.diff(z_valid) <= 0):
        raise ValueError(f"{context} has duplicate or non-increasing jointly valid altitudes")
    internal_missing = (finite_z & ~valid & (zz > z_valid[0]) & (zz < z_valid[-1]))
    if np.any(internal_missing):
        raise ValueError(f"{context} contains missing atmospheric states inside its vertical coverage")
    return z_valid, p_valid, t_valid, rho_valid


def slant_path_from_source(source, latitude_deg, longitude_deg, frequency_ghz,
                           elevation_deg, *, station_altitude_km=0.0,
                           top_altitude_km=None):
    """Sample an AtmosphereSource at P.676 layer midpoints and integrate.

    If ``top_altitude_km`` is omitted, use the highest altitude common to the
    four neighbouring source columns, capped at the P.676 922-layer boundary.
    This avoids silently extrapolating a finite-height data product.
    """
    from .atmosphere.interpolation import sample_field
    field=source.load_region((float(latitude_deg),float(latitude_deg)),
                             (float(longitude_deg),float(longitude_deg)),margin_deg=0.25)
    la=np.asarray(field.latitudes_deg); lo=np.asarray(field.longitudes_deg)
    iy1=int(np.clip(np.searchsorted(la,latitude_deg,side="right"),1,len(la)-1)); iy0=iy1-1
    ix1=int(np.clip(np.searchsorted(lo,longitude_deg,side="right"),1,len(lo)-1)); ix0=ix1-1
    wy=(float(latitude_deg)-la[iy0])/(la[iy1]-la[iy0])
    wx=(float(longitude_deg)-lo[ix0])/(lo[ix1]-lo[ix0])
    corners=((iy0,ix0,(1-wy)*(1-wx)),(iy0,ix1,(1-wy)*wx),
             (iy1,ix0,wy*(1-wx)),(iy1,ix1,wy*wx))
    tops=[]
    for iy,ix,weight in corners:
        if weight <= 0.0:
            continue
        profile=_joint_valid_profile(field.altitude_km_amsl[iy,ix],
            field.pressure_total_hpa[iy,ix],field.temperature_k[iy,ix],
            field.water_vapour_density_g_m3[iy,ix],context=f"Annex 3 corner ({iy},{ix})")
        tops.append(float(profile[0][-1]))
    if not tops:
        raise ValueError("no positively weighted atmospheric columns cover the requested location")
    common_top=min(tops)
    requested_top=100.45668140236732 if top_altitude_km is None else float(top_altitude_km)
    actual_top=min(requested_top,common_top)
    bottom, delta, mid = p676_layer_grid(station_altitude_km=station_altitude_km,
                                         top_altitude_km=actual_top)
    state=sample_field(field,np.full(mid.shape,float(latitude_deg)),
                       np.full(mid.shape,float(longitude_deg)),mid)
    if not np.all(state.valid):
        raise ValueError("atmosphere source did not provide a valid state at every P.676 layer midpoint")
    return slant_path_attenuation(frequency_ghz,elevation_deg,mid,
        state.pressure_total_hpa,state.temperature_k,state.water_vapour_density_g_m3,
        station_altitude_km=station_altitude_km,top_altitude_km=actual_top)


@dataclass(frozen=True)
class PathBatchResult:
    """Per-ray propagation results for a padded or dense ray batch.

    The leading dimensions identify rays (for example station × satellite);
    the final input dimension is the segment dimension. Attenuation is in dB
    and is returned per ray, never aggregated across rays.
    """
    attenuation_db: np.ndarray
    path_length_km: np.ndarray
    valid_segment_count: np.ndarray


def integrate_path_batch(frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa,
                          temperature_k, segment_length_km, *,
                          valid_segment_mask=None) -> PathBatchResult:
    """Batch P.676 gaseous attenuation for many independently sampled rays.

    Atmospheric state and segment length arrays have shape ``(..., n_segment)``.
    Leading dimensions are arbitrary and typically represent ground station ×
    satellite × time/chunk. Frequency is scalar or broadcastable to those
    leading dimensions. ``valid_segment_mask`` has the same shape as the
    segment arrays and permits fixed-size padded batches; masked entries are
    ignored, including their atmospheric values.

    This routine deliberately does not construct rays, apply elevation masks,
    antenna gains, or aggregate interference. Those are scenario/geometry
    responsibilities of the calling simulator.
    """
    pd, e, t, ds = np.broadcast_arrays(
        np.asarray(pressure_dry_hpa, dtype=float),
        np.asarray(vapour_pressure_hpa, dtype=float),
        np.asarray(temperature_k, dtype=float),
        np.asarray(segment_length_km, dtype=float))
    if pd.ndim < 1:
        raise ValueError("ray arrays must have a final segment axis")
    if valid_segment_mask is None:
        mask = np.ones(pd.shape, dtype=bool)
    else:
        try:
            mask = np.broadcast_to(np.asarray(valid_segment_mask, dtype=bool), pd.shape)
        except ValueError as exc:
            raise ValueError("valid_segment_mask must broadcast to the ray segment shape") from exc
    if np.any(~np.isfinite(ds[mask])) or np.any(ds[mask] < 0):
        raise ValueError("valid segment lengths must be finite and non-negative")
    if (np.any(~np.isfinite(pd[mask])) or np.any(~np.isfinite(e[mask])) or
            np.any(~np.isfinite(t[mask])) or np.any(pd[mask] < 0) or
            np.any(e[mask] < 0) or np.any(t[mask] <= 0)):
        raise ValueError("valid atmospheric segments require finite p_dry/e >= 0 and T > 0")
    f = np.asarray(frequency_ghz, dtype=float)
    if np.any(~np.isfinite(f)) or np.any((f < 1.0) | (f > 1000.0)):
        raise ValueError("frequency must be within the P.676-13 range 1..1000 GHz")
    leading = pd.shape[:-1]
    try:
        f = np.broadcast_to(f, leading)
    except ValueError as exc:
        raise ValueError("frequency must be scalar or broadcastable to ray leading dimensions") from exc
    # Replace padded states before evaluating the nonlinear line model: NaN × 0
    # would otherwise contaminate the reduction.
    pd_safe = np.where(mask, pd, 1.0)
    e_safe = np.where(mask, e, 0.0)
    t_safe = np.where(mask, t, 288.15)
    ds_safe = np.where(mask, ds, 0.0)
    gamma = gasattenuation(f[..., None], pd_safe, e_safe, t_safe)
    attenuation = np.sum(gamma * ds_safe, axis=-1)
    return PathBatchResult(attenuation, np.sum(ds_safe, axis=-1),
                           np.sum(mask, axis=-1, dtype=np.int64))


def sample_and_integrate_path_batch(field, frequency_ghz, latitude_deg,
                                    longitude_deg, altitude_km_amsl,
                                    segment_length_km, *,
                                    valid_segment_mask=None):
    """Sample a prepared atmospheric tile and integrate a batch of ray paths.

    Coordinates and segment lengths have shape ``(..., n_segment)``. Returns
    ``(PathBatchResult, atmospheric_valid_mask)``. The supplied mask and the
    sampler's coverage/physical-validity mask are intersected. Load/cache the
    regional tile before calling this routine; it performs no file I/O.
    """
    from .atmosphere.interpolation import sample_field
    lat, lon, alt, ds = np.broadcast_arrays(
        np.asarray(latitude_deg, dtype=float),
        np.asarray(longitude_deg, dtype=float),
        np.asarray(altitude_km_amsl, dtype=float),
        np.asarray(segment_length_km, dtype=float))
    if lat.ndim < 1:
        raise ValueError("ray coordinates must have a final segment axis")
    state = sample_field(field, lat, lon, alt)
    mask = np.asarray(state.valid, dtype=bool)
    if valid_segment_mask is not None:
        try:
            mask &= np.broadcast_to(np.asarray(valid_segment_mask, dtype=bool), lat.shape)
        except ValueError as exc:
            raise ValueError("valid_segment_mask must broadcast to the ray segment shape") from exc
    result = integrate_path_batch(frequency_ghz, state.pressure_dry_hpa,
        state.water_vapour_pressure_hpa, state.temperature_k, ds,
        valid_segment_mask=mask)
    return result, mask


def integrate_path_samples(frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa,
                           temperature_k, segment_length_km):
    """Integrate specific attenuation over externally constructed ray samples.

    This is the spatially resolved extension: the caller supplies the
    atmospheric state at each ray segment and its geometric path length.
    The final axis is the segment axis; all preceding axes broadcast.
    """
    pd,e,t,ds = np.broadcast_arrays(np.asarray(pressure_dry_hpa,float),
                                    np.asarray(vapour_pressure_hpa,float),
                                    np.asarray(temperature_k,float),
                                    np.asarray(segment_length_km,float))
    if pd.ndim == 0 or np.any(ds < 0) or np.any(~np.isfinite(ds)):
        raise ValueError("segment lengths must be finite, non-negative arrays with a segment axis")
    gamma = gasattenuation(np.asarray(frequency_ghz)[...,None],pd,e,t)
    return np.sum(gamma*ds,axis=-1)

@dataclass(frozen=True)
class ExternalValidationResult:
    pyitu_attenuation_db: float
    itur_attenuation_db: float
    difference_db: float
    relative_difference: float
    passed: bool
    reference: str = "ITU-Rpy 0.4.0, ITU-R P.676-13 exact slant-path mode"


def compare_slant_path_with_itur(frequency_ghz, elevation_deg,
                                 profile_height_km_amsl, pressure_total_hpa,
                                 temperature_k, water_vapour_density_g_m3, *,
                                 rtol=2e-6, atol_db=2e-5):
    """Compare a P.835 Annex 1 sea-level profile against ITU-Rpy P.676-13.

    Requires the optional ``itur`` package. This benchmark intentionally
    targets ITU-Rpy's P.676-13 exact slant-path implementation, which uses
    the P.835 standard atmosphere internally. It is not a validator for
    arbitrary spatially varying ERA5 ray paths.
    """
    try:
        from itur.models import itu676
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise ImportError("Install pyitu[external-validation] to compare with ITU-Rpy") from exc
    if not np.isscalar(frequency_ghz):
        raise ValueError("external ITU-Rpy slant comparison currently accepts one frequency at a time")
    if not np.isclose(float(np.asarray(profile_height_km_amsl).min()),0.0,atol=1e-10):
        raise ValueError("ITU-Rpy standard-atmosphere comparison requires a sea-level profile beginning at 0 km")
    ours=slant_path_attenuation(frequency_ghz,elevation_deg,profile_height_km_amsl,
        pressure_total_hpa,temperature_k,water_vapour_density_g_m3)
    rho0=float(np.asarray(water_vapour_density_g_m3)[np.argmin(np.asarray(profile_height_km_amsl))])
    P0=float(np.asarray(pressure_total_hpa)[np.argmin(np.asarray(profile_height_km_amsl))])
    T0=float(np.asarray(temperature_k)[np.argmin(np.asarray(profile_height_km_amsl))])
    itu676.change_version(13)
    raw=itu676.gaseous_attenuation_slant_path(float(frequency_ghz),float(elevation_deg),
                                               rho0,P0,T0,mode="exact")
    reference=float(np.asarray(getattr(raw,"value",raw),dtype=float))
    actual=float(np.asarray(ours.attenuation_db))
    difference=actual-reference
    relative=abs(difference)/max(abs(reference),1e-30)
    return ExternalValidationResult(actual,reference,difference,relative,
                                    abs(difference)<=atol_db+rtol*abs(reference))

@dataclass(frozen=True)
class GridInterpolatedSlantPathResult:
    attenuation_db: float | np.ndarray
    corner_attenuation_db: np.ndarray
    corner_latitudes_deg: np.ndarray
    corner_longitudes_deg: np.ndarray
    weights: np.ndarray
    corner_ground_altitudes_km: np.ndarray


def slant_path_grid_interpolated(field, latitude_deg, longitude_deg,
                                 frequency_ghz, elevation_deg, *,
                                 top_altitude_km=100.45668140236732):
    """P.676-13 §5-style grid-point slant attenuation and bilinear blending.

    Four surrounding ERA5 grid columns are each integrated independently
    from their own lowest model-level altitude. The resulting attenuations,
    not the atmospheric state variables, are bilinearly interpolated. This
    preserves the distinction from reconstructing a continuous 3-D field
    and integrating one ray through it.
    """
    lat=float(latitude_deg); lon=float(longitude_deg)
    la=np.asarray(field.latitudes_deg,float); lo=np.asarray(field.longitudes_deg,float)
    if not (la[0] <= lat <= la[-1] and lo[0] <= lon <= lo[-1]):
        raise ValueError("requested point lies outside the prepared atmospheric tile")
    if not np.isfinite(lat+lon):
        raise ValueError("latitude and longitude must be finite")
    iy1=int(np.clip(np.searchsorted(la,lat,side="right"),1,len(la)-1)); iy0=iy1-1
    ix1=int(np.clip(np.searchsorted(lo,lon,side="right"),1,len(lo)-1)); ix0=ix1-1
    wy=(lat-la[iy0])/(la[iy1]-la[iy0]); wx=(lon-lo[ix0])/(lo[ix1]-lo[ix0])
    corners=((iy0,ix0,(1-wy)*(1-wx)),(iy0,ix1,(1-wy)*wx),
             (iy1,ix0,wy*(1-wx)),(iy1,ix1,wy*wx))
    profiles=[]; weights=[]; clat=[]; clon=[]; grounds=[]
    for iy,ix,w in corners:
        if w <= 0.0:
            continue
        profile=_joint_valid_profile(field.altitude_km_amsl[iy,ix],
            field.pressure_total_hpa[iy,ix],field.temperature_k[iy,ix],
            field.water_vapour_density_g_m3[iy,ix],context=f"ERA5 corner ({iy},{ix})")
        z,p,t,rho=profile
        ground=float(z[0])
        profiles.append(profile); weights.append(w)
        clat.append(la[iy]); clon.append(lo[ix]); grounds.append(ground)
    # Use the highest jointly valid altitude common to all positively weighted
    # columns, not merely the highest finite altitude coordinate.
    common_top=min(float(top_altitude_km),min(float(item[0][-1]) for item in profiles))
    if np.any(np.asarray(grounds) >= common_top):
        raise ValueError("corner terrain altitude reaches or exceeds common atmospheric top")
    results=[]
    for (z,p,t,rho),ground in zip(profiles,grounds):
        result=slant_path_attenuation(frequency_ghz,elevation_deg,z,p,t,rho,
                                      station_altitude_km=ground,
                                      top_altitude_km=common_top)
        results.append(np.asarray(result.attenuation_db))
    weights=np.asarray(weights,float)
    corner=np.stack(results,axis=0)
    attenuation=np.tensordot(weights,corner,axes=(0,0))
    return GridInterpolatedSlantPathResult(attenuation,corner,np.asarray(clat),
        np.asarray(clon),weights,np.asarray(grounds))
