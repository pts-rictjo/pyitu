"""Reference NumPy interpolation for prepared atmospheric tiles."""
from __future__ import annotations
import numpy as np
from .fields import AtmosphericField, AtmosphericState

def _bracket(axis, values):
    i1 = np.searchsorted(axis, values, side="right")
    i1 = np.clip(i1, 1, len(axis)-1)
    i0 = i1-1
    w = (values-axis[i0])/(axis[i1]-axis[i0])
    return i0, i1, w

def _vertical(z, values, target):
    # ERA5 levels may be ordered top-to-surface; sort each column by altitude.
    order = np.argsort(z)
    zz = z[order]
    vv = values[order]
    if np.any(~np.isfinite(zz)) or np.any(np.diff(zz) <= 0):
        return np.nan
    return np.interp(target, zz, vv, left=np.nan, right=np.nan)

def sample_field(field: AtmosphericField, latitude_deg, longitude_deg, altitude_km_amsl) -> AtmosphericState:
    lat, lon, alt = np.broadcast_arrays(np.asarray(latitude_deg, float), np.asarray(longitude_deg, float), np.asarray(altitude_km_amsl, float))
    shape = lat.shape
    latf, lonf, altf = lat.ravel(), lon.ravel(), alt.ravel()
    lat0, lat1, wy = _bracket(field.latitudes_deg, latf)
    lon0, lon1, wx = _bracket(field.longitudes_deg, lonf)
    inside = ((latf >= field.latitudes_deg[0]) & (latf <= field.latitudes_deg[-1]) &
              (lonf >= field.longitudes_deg[0]) & (lonf <= field.longitudes_deg[-1]))
    outputs = [np.full(latf.shape, np.nan, dtype=float) for _ in range(3)]
    for k in range(latf.size):
        if not inside[k]:
            continue
        corners = ((lat0[k],lon0[k],(1-wy[k])*(1-wx[k])),
                   (lat0[k],lon1[k],(1-wy[k])*wx[k]),
                   (lat1[k],lon0[k],wy[k]*(1-wx[k])),
                   (lat1[k],lon1[k],wy[k]*wx[k]))
        for out_idx, array in enumerate((field.pressure_total_hpa, field.temperature_k, field.water_vapour_density_g_m3)):
            acc = 0.0
            for iy, ix, weight in corners:
                if weight == 0:
                    continue
                v = _vertical(field.altitude_km_amsl[iy,ix], array[iy,ix], altf[k])
                if not np.isfinite(v):
                    acc = np.nan
                    break
                acc += weight*v
            outputs[out_idx][k] = acc
    p,t,rho = [x.reshape(shape) for x in outputs]
    e = rho*t/216.7
    valid = np.isfinite(p) & np.isfinite(t) & np.isfinite(rho) & (p >= e) & (rho >= 0)
    return AtmosphericState(p,t,rho,np.broadcast_to(alt,shape),e,p-e,valid)
