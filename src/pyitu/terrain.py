"""Backend-neutral terrain profile geometry and preparation helpers.

The array kernels use only broadcasting, reductions and gather operations over
fixed-shape arrays. They are intentionally written in a NumPy/JAX-translatable
style: no SciPy, Python iteration over profile samples, or data-dependent
control flow occurs in the numerical kernels.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable
import numpy as np

from .results import PropagationResult

MEAN_EARTH_RADIUS_KM = 6371.0


@dataclass(frozen=True)
class TerrainProfile:
    """Prepared path profile; heights are metres above mean sea level."""
    distance_km: np.ndarray
    latitude_deg: np.ndarray
    longitude_deg: np.ndarray
    terrain_height_m_amsl: np.ndarray
    valid: np.ndarray
    diagnostics: dict


def great_circle_profile_coordinates(
    start_latitude_deg: float, start_longitude_deg: float,
    end_latitude_deg: float, end_longitude_deg: float,
    sample_count: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return equally spaced great-circle distances and coordinates.

    Spherical interpolation (slerp) is used on a mean-radius Earth. The
    endpoints are included. This is coordinate geometry, not a terrain source
    or an ellipsoidal geodesic solver.
    """
    vals = np.asarray([start_latitude_deg, start_longitude_deg,
                       end_latitude_deg, end_longitude_deg], dtype=np.float64)
    if np.any(~np.isfinite(vals)) or np.any(np.abs(vals[[0, 2]]) > 90.0):
        raise ValueError("latitudes must be within +/-90 degrees and coordinates finite")
    if not isinstance(sample_count, (int, np.integer)) or sample_count < 2:
        raise ValueError("sample_count must be an integer >=2")
    lat1, lon1, lat2, lon2 = np.deg2rad(vals)
    def unit(lat, lon):
        return np.stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))
    a, b = unit(lat1, lon1), unit(lat2, lon2)
    omega = np.arctan2(np.linalg.norm(np.cross(a, b)), np.clip(np.dot(a, b), -1.0, 1.0))
    t = np.linspace(0.0, 1.0, int(sample_count), dtype=np.float64)
    if omega < 1e-12:
        xyz = (1.0-t)[None, :]*a[:, None] + t[None, :]*b[:, None]
    else:
        xyz = (np.sin((1.0-t)*omega)/np.sin(omega))[None, :]*a[:, None] + (np.sin(t*omega)/np.sin(omega))[None, :]*b[:, None]
    xyz /= np.linalg.norm(xyz, axis=0, keepdims=True)
    lat = np.rad2deg(np.arctan2(xyz[2], np.hypot(xyz[0], xyz[1])))
    lon = (np.rad2deg(np.arctan2(xyz[1], xyz[0])) + 180.0) % 360.0 - 180.0
    distance = t * MEAN_EARTH_RADIUS_KM * omega
    return distance, lat, lon


def prepare_terrain_profile(
    start_latitude_deg: float, start_longitude_deg: float,
    end_latitude_deg: float, end_longitude_deg: float,
    sample_count: int, terrain_sampler: Callable[[np.ndarray, np.ndarray], np.ndarray],
    *, max_nodata_fraction: float = 0.0,
) -> TerrainProfile:
    """Prepare a regularly sampled profile using a caller-provided DEM sampler.

    ``terrain_sampler(latitudes, longitudes)`` must return metres AMSL with
    shape ``(sample_count,)``. Missing values are retained in ``valid``; this
    function never silently interpolates across nodata. The sampler owns DEM
    projection, datum conversion, tile acquisition and vertical-datum policy.
    """
    if not 0.0 <= max_nodata_fraction < 1.0:
        raise ValueError("max_nodata_fraction must be in [0,1)")
    d, lat, lon = great_circle_profile_coordinates(
        start_latitude_deg, start_longitude_deg, end_latitude_deg,
        end_longitude_deg, sample_count)
    h = np.asarray(terrain_sampler(lat, lon), dtype=np.float64)
    if h.shape != d.shape:
        raise ValueError("terrain_sampler must return one height per coordinate")
    valid = np.isfinite(h)
    nodata_fraction = 1.0 - float(np.mean(valid))
    if not valid[0] or not valid[-1]:
        raise ValueError("terrain profile must contain valid terrain at both endpoints")
    if nodata_fraction > max_nodata_fraction:
        raise ValueError("terrain nodata fraction exceeds max_nodata_fraction; no implicit gap filling is performed")
    return TerrainProfile(d, lat, lon, h, valid,
        {"sample_count": int(sample_count), "nodata_fraction": nodata_fraction,
         "spacing_km": float(d[1]-d[0]), "earth_model": "sphere, mean radius 6371 km",
         "height_reference": "metres AMSL; caller must ensure consistent vertical datum"})


def _p452_horizon_geometry_kernel(xp, d, h, ht, hr, ae, f, mask):
    """Pure array kernel shared by NumPy wrapper and JAX translations/tests."""
    total = xp.max(xp.where(mask, d, -xp.inf), axis=-1)
    interior = mask & (d > 0.0) & (d < total[..., None])
    di = xp.maximum(d, 1e-12)
    theta_i = 1000.0 * xp.arctan((h-ht[..., None])/(1000.0*di) - di/(2.0*ae[..., None]))
    theta_i = xp.where(interior, theta_i, -xp.inf)
    theta_max = xp.max(theta_i, axis=-1)
    theta_terminal = 1000.0 * xp.arctan((hr-ht)/(1000.0*total) - total/(2.0*ae))
    theta_horizon = xp.maximum(theta_max, theta_terminal)
    transhorizon = theta_max > theta_terminal
    lam = 0.299792458 / f
    di_safe = xp.maximum(d, 1e-12)
    d2_safe = xp.maximum(total[..., None]-di_safe, 1e-12)
    v = (h + 500.0 * (1.0/ae)[..., None] * di * (total[..., None]-di)
         - (ht[..., None]*(total[..., None]-di)+hr[..., None]*di)/total[..., None])
    v *= xp.sqrt(0.002*total[..., None]/(lam[..., None]*di_safe*d2_safe))
    v = xp.where(interior, v, -xp.inf)
    idx_trans = xp.argmax(theta_i, axis=-1)
    idx_los = xp.argmax(v, axis=-1)
    idx = xp.where(transhorizon, idx_trans, idx_los)
    dist_horizon = xp.take_along_axis(d, idx[..., None], axis=-1)[..., 0]
    return theta_horizon, dist_horizon, theta_max, theta_terminal, transhorizon, idx


def p452_horizon_geometry(
    profile_distance_km, terrain_height_m_amsl, tx_antenna_height_m_amsl,
    rx_antenna_height_m_amsl, effective_earth_radius_km, frequency_ghz,
    *, valid_mask=None, direction: str = "tx",
) -> PropagationResult:
    """P.452-18 Attachment 2 equations (137)-(141) horizon geometry.

    Computes the horizon elevation angle and distance seen from either end of
    a terrestrial profile. Arrays may be batched with the profile sample axis
    last; profiles must have a common padded length and use ``valid_mask`` to
    mark real samples. ``frequency_ghz`` is used only for the P.452 LoS
    horizon-distance tie-break (eq. 141a), not for a propagation-loss model.

    This is a geometric helper only. P.452's propagation procedure is limited
    to 50 GHz and must not be inferred to be applicable to E-band links.
    """
    d, h = np.broadcast_arrays(np.asarray(profile_distance_km, dtype=np.float64),
                               np.asarray(terrain_height_m_amsl, dtype=np.float64))
    if d.ndim < 1 or d.shape[-1] < 3:
        raise ValueError("profile arrays need at least three samples on the last axis")
    ht, hr, ae, f = np.broadcast_arrays(
        np.asarray(tx_antenna_height_m_amsl, dtype=np.float64),
        np.asarray(rx_antenna_height_m_amsl, dtype=np.float64),
        np.asarray(effective_earth_radius_km, dtype=np.float64),
        np.asarray(frequency_ghz, dtype=np.float64))
    lead = d.shape[:-1]
    try:
        ht, hr, ae, f = [np.broadcast_to(v, lead) for v in (ht, hr, ae, f)]
    except ValueError as exc:
        raise ValueError("terminal heights, effective radius and frequency must broadcast to profile batch shape") from exc
    mask = np.ones(d.shape, dtype=bool) if valid_mask is None else np.broadcast_to(np.asarray(valid_mask, dtype=bool), d.shape)
    if direction not in ("tx", "rx"):
        raise ValueError("direction must be 'tx' or 'rx'")
    if direction == "rx":
        nvalid = np.sum(mask, axis=-1)
        n = d.shape[-1]
        positions = np.arange(n)
        source = np.where(positions < nvalid[..., None], nvalid[..., None]-1-positions, positions)
        d = np.take_along_axis(d, source, axis=-1)
        h = np.take_along_axis(h, source, axis=-1)
        mask = np.take_along_axis(mask, source, axis=-1)
        total_rx = np.max(np.where(mask, d, -np.inf), axis=-1)
        d = np.where(mask, total_rx[..., None]-d, d)
        ht, hr = hr, ht
    if np.any(~np.isfinite(d[mask])) or np.any(~np.isfinite(h[mask])):
        raise ValueError("valid profile samples must be finite")
    # A valid mask must describe a contiguous prefix (padding only at the end).
    if np.any(mask[..., 1:] & ~mask[..., :-1]):
        raise ValueError("valid_mask must describe a contiguous profile prefix")
    if np.any(np.diff(np.where(mask, d, np.inf), axis=-1)[..., :-1] <= 0.0):
        raise ValueError("valid profile distances must be strictly increasing")
    last_idx = np.sum(mask, axis=-1) - 1
    last_d = np.take_along_axis(d, last_idx[..., None], axis=-1)[..., 0]
    if np.any(last_idx < 2) or np.any(np.abs(d[..., 0]) > 1e-8) or np.any(np.abs(last_d - np.max(np.where(mask, d, -np.inf), axis=-1)) > 1e-8):
        raise ValueError("profile must start at 0 km and contain >=3 valid samples")
    if np.any(~np.isfinite(ht+hr+ae+f)) or np.any(ae <= 0) or np.any(f <= 0):
        raise ValueError("terminal heights must be finite; effective radius and frequency must be positive")
    theta_horizon, dist_horizon, theta_max, theta_terminal, transhorizon, idx = _p452_horizon_geometry_kernel(
        np, d, h, ht, hr, ae, f, mask)
    return PropagationResult(
        model="itu-r-p.452-18-path-profile-horizon-geometry", mode="deterministic", edition="18",
        attenuation_db=np.zeros_like(theta_horizon), status="partial",
        validity={"frequency_ghz_geometry_only": [float(np.min(f)), float(np.max(f))]},
        provenance={"recommendation": "ITU-R P.452-18", "attachment": "2", "equations": [137, 138, 139, 140, 141, "141a"]},
        diagnostics={"horizon_elevation_mrad": theta_horizon, "horizon_distance_km": dist_horizon,
                     "terrain_max_elevation_mrad": theta_max, "terminal_elevation_mrad": theta_terminal,
                     "is_transhorizon": transhorizon, "horizon_sample_index": idx,
                     "direction": direction},
        warnings=("Geometric profile analysis only; not a P.452 propagation-loss prediction. P.452 propagation scope is 0.1-50 GHz.",))


def _p452_smooth_earth_kernel(xp, d, h, mask, htg, hrg, dlt, dlr):
    """P.452-18 Attachment 2 eqs. (146)-(157), array-only kernel."""
    total = xp.max(xp.where(mask, d, -xp.inf), axis=-1)
    dd = d[..., 1:] - d[..., :-1]
    pair = mask[..., 1:] & mask[..., :-1]
    d0, d1 = d[..., :-1], d[..., 1:]
    h0, h1 = h[..., :-1], h[..., 1:]
    v1 = xp.sum(xp.where(pair, dd * (h1 + h0), 0.0), axis=-1)
    v2_terms = dd * (h1 * (2.0*d1 + d0) + h0 * (d1 + 2.0*d0))
    v2 = xp.sum(xp.where(pair, v2_terms, 0.0), axis=-1)
    hst = (2.0*v1*total - v2) / total**2
    hsr = (v2 - v1*total) / total**2
    smooth = hst[..., None] + (hsr-hst)[..., None] * d / total[..., None]
    interior = mask & (d > 0.0) & (d < total[..., None])
    H = xp.where(interior, h-smooth, -xp.inf)
    hobs = xp.max(H, axis=-1)
    alpha_t = xp.max(xp.where(interior, H/xp.maximum(d, 1e-12), -xp.inf), axis=-1)
    alpha_r = xp.max(xp.where(interior, H/xp.maximum(total[..., None]-d, 1e-12), -xp.inf), axis=-1)
    denom = xp.maximum(alpha_t + alpha_r, 1e-30)
    gt, gr = alpha_t/denom, alpha_r/denom
    hstp = xp.where(hobs <= 0.0, hst, hst-hobs*gt)
    hsrp = xp.where(hobs <= 0.0, hsr, hsr-hobs*gr)
    ground_t = h[..., 0]
    last_index = xp.sum(mask, axis=-1)-1
    ground_r = xp.take_along_axis(h, last_index[..., None], axis=-1)[..., 0]
    hstd = xp.minimum(hstp, ground_t)
    hsrd = xp.minimum(hsrp, ground_r)
    # Ducting-model smooth-earth surface is independently clipped (eqs. 154-155).
    hst_duct = xp.minimum(hst, ground_t)
    hsr_duct = xp.minimum(hsr, ground_r)
    slope = (hsr_duct-hst_duct)/total
    hte = htg + ground_t - hst_duct
    hre = hrg + ground_r - hsr_duct
    d_rx_horizon = total[..., None] - d
    between = mask & (d >= dlt[..., None]) & (d <= (total-dlr)[..., None])
    rough = h - (hst_duct[..., None] + slope[..., None]*d)
    hm = xp.max(xp.where(between, rough, -xp.inf), axis=-1)
    return (hst, hsr, hstd, hsrd, hte, hre, slope, hm, hobs,
            alpha_t, alpha_r, d_rx_horizon, hst_duct, hsr_duct)


def p452_smooth_earth_profile_analysis(
    profile_distance_km, terrain_height_m_amsl,
    tx_antenna_height_m_agl, rx_antenna_height_m_agl,
    tx_horizon_distance_km, rx_horizon_distance_km,
    *, valid_mask=None,
) -> PropagationResult:
    """P.452-18 Attachment 2 smooth-Earth/effective-height analysis.

    Implements equations (146)-(157). Arrays may be batched with the sample
    axis last and padded with ``valid_mask`` (valid samples must form a prefix).
    Horizon distances are measured outward from their respective terminals.
    No propagation loss is calculated. The returned diffraction-model heights
    (h_std/h_srd) and ducting-model heights (h_te/h_re/h_m) are distinct, as
    required by P.452.

    The array kernel is deliberately limited to broadcasting, reductions,
    elementwise operations and gathers, making it directly translatable to
    ``jax.numpy`` and suitable for ``jax.jit``/``jax.vmap``.
    """
    d, h = np.broadcast_arrays(np.asarray(profile_distance_km, dtype=np.float64),
                               np.asarray(terrain_height_m_amsl, dtype=np.float64))
    if d.ndim < 1 or d.shape[-1] < 3:
        raise ValueError("profile arrays need at least three samples on the last axis")
    lead = d.shape[:-1]
    htg, hrg, dlt, dlr = [np.broadcast_to(np.asarray(x, dtype=np.float64), lead)
                           for x in (tx_antenna_height_m_agl, rx_antenna_height_m_agl,
                                     tx_horizon_distance_km, rx_horizon_distance_km)]
    mask = np.ones(d.shape, dtype=bool) if valid_mask is None else np.broadcast_to(np.asarray(valid_mask, dtype=bool), d.shape)
    if np.any(mask[..., 1:] & ~mask[..., :-1]):
        raise ValueError("valid_mask must describe a contiguous profile prefix")
    n = np.sum(mask, axis=-1)
    last = np.take_along_axis(d, (n-1)[..., None], axis=-1)[..., 0]
    first_h = h[..., 0]
    last_h = np.take_along_axis(h, (n-1)[..., None], axis=-1)[..., 0]
    if np.any(n < 3) or np.any(~np.isfinite(d[mask])) or np.any(~np.isfinite(h[mask])):
        raise ValueError("each profile needs >=3 finite valid samples")
    if np.any(np.abs(d[..., 0]) > 1e-8) or np.any(np.abs(last - np.max(np.where(mask,d,-np.inf),axis=-1)) > 1e-8):
        raise ValueError("profile must start at 0 km and end at its total path distance")
    if np.any(np.diff(np.where(mask, d, np.inf), axis=-1)[..., :-1] <= 0.0):
        raise ValueError("valid profile distances must be strictly increasing")
    if np.any(~np.isfinite(htg+hrg+dlt+dlr)) or np.any(htg < 0) or np.any(hrg < 0):
        raise ValueError("antenna AGL heights and horizon distances must be finite; heights nonnegative")
    if np.any(dlt < 0) or np.any(dlr < 0) or np.any(dlt+dlr > last):
        raise ValueError("horizon distances must be nonnegative and their horizon interval non-empty")
    horizon_interval = mask & (d >= dlt[..., None]) & (d <= (last-dlr)[..., None])
    if np.any(~np.any(horizon_interval, axis=-1)):
        raise ValueError("each profile must contain at least one terrain sample between the supplied horizon points")
    values = _p452_smooth_earth_kernel(np, d, h, mask, htg, hrg, dlt, dlr)
    (hst, hsr, hstd, hsrd, hte, hre, slope, hm, hobs,
     alpha_t, alpha_r, _, hst_duct, hsr_duct) = values
    return PropagationResult(
        model="itu-r-p.452-18-smooth-earth-profile-analysis", mode="deterministic", edition="18",
        attenuation_db=np.zeros_like(hst), status="partial",
        provenance={"recommendation":"ITU-R P.452-18", "attachment":"2", "equations":[146,147,148,149,150,151,152,153,154,155,156,157]},
        diagnostics={"smooth_earth_tx_amsl_m":hst, "smooth_earth_rx_amsl_m":hsr,
          "smooth_earth_tx_diffraction_amsl_m":hstd, "smooth_earth_rx_diffraction_amsl_m":hsrd,
          "smooth_earth_tx_ducting_amsl_m":hst_duct, "smooth_earth_rx_ducting_amsl_m":hsr_duct,
          "effective_tx_height_diffraction_m": htg+first_h-hstd,
          "effective_rx_height_diffraction_m": hrg+last_h-hsrd,
          "effective_tx_height_ducting_m":hte, "effective_rx_height_ducting_m":hre,
          "smooth_earth_slope_m_per_km":slope, "terrain_roughness_hm_m":hm,
          "highest_obstruction_above_smooth_earth_m":hobs,
          "obstruction_horizon_angle_tx_mrad":alpha_t,
          "obstruction_horizon_angle_rx_mrad":alpha_r},
        warnings=("Path-profile geometry only; no P.452 propagation loss is calculated.",
          "P.452-18 defines separate effective-height conventions for diffraction and ducting; do not interchange them."))
