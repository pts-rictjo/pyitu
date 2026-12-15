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
    """Interpolate one vertical column without treating missing levels as fatal.

    P.835 Annex 3 ERA5 columns can contain missing values at individual model
    levels (for example levels below local terrain).  A missing level must not
    invalidate the entire column when the requested altitude is bracketed by
    two valid levels.  Filter altitude/value pairs together, then retain the
    no-extrapolation and strictly-increasing-coordinate requirements.
    """
    z = np.asarray(z, dtype=np.float64)
    values = np.asarray(values, dtype=np.float64)
    finite = np.isfinite(z) & np.isfinite(values)
    if np.count_nonzero(finite) < 2:
        return np.nan
    zz = z[finite]
    vv = values[finite]
    order = np.argsort(zz)
    zz = zz[order]
    vv = vv[order]
    if np.any(np.diff(zz) <= 0):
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
    extension_used = np.zeros(latf.shape, dtype=bool)
    extension_mask = (None if field.lower_boundary_extension_mask is None else
                      np.asarray(field.lower_boundary_extension_mask, dtype=bool))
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
                z_column = field.altitude_km_amsl[iy,ix]
                values_column = array[iy,ix]
                v = _vertical(z_column, values_column, altf[k])
                if extension_mask is not None:
                    marked = extension_mask[iy, ix] & np.isfinite(z_column) & np.isfinite(values_column)
                    native = (~extension_mask[iy, ix]) & np.isfinite(z_column) & np.isfinite(values_column)
                    if np.any(marked) and np.any(native):
                        z_marked = float(np.min(np.asarray(z_column)[marked]))
                        z_native = float(np.min(np.asarray(z_column)[native]))
                        if z_marked <= altf[k] < z_native:
                            extension_used[k] = True
                if not np.isfinite(v):
                    acc = np.nan
                    break
                acc += weight*v
            outputs[out_idx][k] = acc
    p,t,rho = [x.reshape(shape) for x in outputs]
    e = rho*t/216.7
    valid = np.isfinite(p) & np.isfinite(t) & np.isfinite(rho) & (p >= e) & (rho >= 0)
    return AtmosphericState(p,t,rho,np.broadcast_to(alt,shape),e,p-e,valid,
                            extension_used.reshape(shape))

def extend_field_lower_boundary(field: AtmosphericField, minimum_altitude_km_amsl: float,
                                *, max_extension_m: float = 50.0):
    """Return a field with an explicit, short lower-boundary bridge.

    For each horizontal column independently, a synthetic state is added at
    ``minimum_altitude_km_amsl`` only when that level lies below the lowest
    *jointly valid* (z, pressure, temperature, water-vapour-density) level and
    the gap is no larger than ``max_extension_m``. Temperature and water-vapour
    density are held constant at their lowest valid values; total pressure is
    continued hydrostatically using the moist virtual temperature.

    This is a configurable engineering boundary approximation, not an ITU-R
    P.835 extrapolation and not a substitute for ERA5 surface fields. The
    caller must choose the target altitude and maximum gap. Columns that
    already cover the target are unchanged; columns outside the permitted gap
    remain uncovered. The original arrays are not mutated.

    Returns ``(extended_field, report)``. The report is JSON-serialisable.
    """
    target = float(minimum_altitude_km_amsl)
    limit = float(max_extension_m)
    if not np.isfinite(target):
        raise ValueError("minimum_altitude_km_amsl must be finite")
    if not np.isfinite(limit) or limit < 0:
        raise ValueError("max_extension_m must be finite and non-negative")

    z0 = np.asarray(field.altitude_km_amsl, dtype=np.float64)
    p0 = np.asarray(field.pressure_total_hpa, dtype=np.float64)
    t0 = np.asarray(field.temperature_k, dtype=np.float64)
    r0 = np.asarray(field.water_vapour_density_g_m3, dtype=np.float64)
    jointly_valid = (np.isfinite(z0) & np.isfinite(p0) & np.isfinite(t0) &
                     np.isfinite(r0) & (p0 > 0) & (t0 > 0) & (r0 >= 0))
    ny, nx, _ = z0.shape
    synthetic_z = np.full((ny, nx, 1), np.nan, dtype=np.float64)
    synthetic_p = np.full_like(synthetic_z, np.nan)
    synthetic_t = np.full_like(synthetic_z, np.nan)
    synthetic_r = np.full_like(synthetic_z, np.nan)
    synthetic_mask = np.zeros((ny, nx, 1), dtype=bool)
    extended = []
    rejected = []
    already_covered = 0
    g = 9.80665
    rd = 287.05

    for iy in range(ny):
        for ix in range(nx):
            valid_indices = np.flatnonzero(jointly_valid[iy, ix])
            if valid_indices.size < 2:
                rejected.append({"latitude_deg": float(field.latitudes_deg[iy]),
                                 "longitude_deg": float(field.longitudes_deg[ix]),
                                 "reason": "fewer_than_two_jointly_valid_levels"})
                continue
            k = valid_indices[np.argmin(z0[iy, ix, valid_indices])]
            z_bottom = float(z0[iy, ix, k])
            gap_m = (z_bottom - target) * 1000.0
            if gap_m <= 0:
                already_covered += 1
                continue
            if gap_m > limit:
                rejected.append({"latitude_deg": float(field.latitudes_deg[iy]),
                                 "longitude_deg": float(field.longitudes_deg[ix]),
                                 "reason": "extension_limit_exceeded",
                                 "gap_m": float(gap_m)})
                continue
            pressure = float(p0[iy, ix, k])
            temperature = float(t0[iy, ix, k])
            rho = float(r0[iy, ix, k])
            vapour_hpa = rho * temperature / 216.7
            virtual_temperature = temperature * (1.0 + 0.6077 * vapour_hpa / pressure)
            pressure_target = pressure * np.exp(
                -g * ((target - z_bottom) * 1000.0) / (rd * virtual_temperature)
            )
            synthetic_z[iy, ix, 0] = target
            synthetic_p[iy, ix, 0] = pressure_target
            synthetic_t[iy, ix, 0] = temperature
            synthetic_r[iy, ix, 0] = rho
            synthetic_mask[iy, ix, 0] = True
            extended.append({"latitude_deg": float(field.latitudes_deg[iy]),
                             "longitude_deg": float(field.longitudes_deg[ix]),
                             "gap_m": float(gap_m),
                             "source_altitude_km_amsl": z_bottom,
                             "target_altitude_km_amsl": target})

    result = AtmosphericField(
        np.asarray(field.latitudes_deg), np.asarray(field.longitudes_deg),
        np.concatenate((synthetic_z, z0), axis=2),
        np.concatenate((synthetic_p, p0), axis=2),
        np.concatenate((synthetic_t, t0), axis=2),
        np.concatenate((synthetic_r, r0), axis=2), field.metadata,
        np.concatenate((synthetic_mask,
                        np.zeros_like(z0, dtype=bool) if field.lower_boundary_extension_mask is None
                        else np.asarray(field.lower_boundary_extension_mask, dtype=bool)), axis=2))
    report = {"method": "constant_temperature_constant_water_vapour_density_hydrostatic_pressure",
              "is_itu_r_p835_extrapolation": False,
              "minimum_altitude_km_amsl": target,
              "max_extension_m": limit,
              "extended_column_count": len(extended),
              "already_covered_column_count": already_covered,
              "rejected_column_count": len(rejected),
              "max_applied_extension_m": max((x["gap_m"] for x in extended), default=0.0),
              "extended_columns": extended, "rejected_columns": rejected}
    return result, report

