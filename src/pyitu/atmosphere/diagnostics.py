"""Diagnostics for atmospheric-field spatial and vertical coverage.

These helpers do not change sampling behaviour or permit extrapolation. They
explain which interpolation corners and variables prevent a sample.
"""
from __future__ import annotations

import numpy as np

_VARIABLES = {
    "pressure_total_hpa": "pressure_total_hpa",
    "temperature_k": "temperature_k",
    "water_vapour_density_g_m3": "water_vapour_density_g_m3",
}


def diagnose_field_coverage(field, latitude_deg, longitude_deg, altitude_km_amsl):
    """Return a JSON-serialisable coverage diagnosis for each requested point.

    A corner contributes only when its bilinear weight is positive, matching
    :func:`sample_field`. Vertical ranges are computed independently for each
    variable using finite altitude/value pairs. No interpolation or
    extrapolation is performed by this diagnostic.
    """
    lat, lon, alt = np.broadcast_arrays(
        np.asarray(latitude_deg, dtype=float),
        np.asarray(longitude_deg, dtype=float),
        np.asarray(altitude_km_amsl, dtype=float),
    )
    latf, lonf, altf = lat.ravel(), lon.ravel(), alt.ravel()
    lat_axis = np.asarray(field.latitudes_deg, dtype=float)
    lon_axis = np.asarray(field.longitudes_deg, dtype=float)
    results = []

    for n, (la, lo, z_req) in enumerate(zip(latf, lonf, altf)):
        item = {"flat_index": int(n), "latitude_deg": float(la),
                "longitude_deg": float(lo), "requested_altitude_km": float(z_req),
                "inside_horizontal_tile": bool(
                    lat_axis[0] <= la <= lat_axis[-1]
                    and lon_axis[0] <= lo <= lon_axis[-1]),
                "corners": [], "valid": False, "reasons": []}
        if not item["inside_horizontal_tile"]:
            item["reasons"].append("outside_horizontal_tile")
            results.append(item)
            continue

        iy1 = int(np.clip(np.searchsorted(lat_axis, la, side="right"), 1, len(lat_axis)-1))
        ix1 = int(np.clip(np.searchsorted(lon_axis, lo, side="right"), 1, len(lon_axis)-1))
        iy0, ix0 = iy1 - 1, ix1 - 1
        wy = (la - lat_axis[iy0]) / (lat_axis[iy1] - lat_axis[iy0])
        wx = (lo - lon_axis[ix0]) / (lon_axis[ix1] - lon_axis[ix0])
        corners = ((iy0, ix0, (1-wy)*(1-wx)), (iy0, ix1, (1-wy)*wx),
                   (iy1, ix0, wy*(1-wx)), (iy1, ix1, wy*wx))
        for iy, ix, weight in corners:
            if weight <= 0.0:
                continue
            corner = {"latitude_deg": float(lat_axis[iy]),
                      "longitude_deg": float(lon_axis[ix]),
                      "bilinear_weight": float(weight), "variables": {}}
            z = np.asarray(field.altitude_km_amsl[iy, ix], dtype=float)
            arrays = {key: np.asarray(getattr(field, attr)[iy, ix], dtype=float)
                      for key, attr in _VARIABLES.items()}
            joint = (np.isfinite(z) & np.isfinite(arrays["pressure_total_hpa"]) &
                     np.isfinite(arrays["temperature_k"]) &
                     np.isfinite(arrays["water_vapour_density_g_m3"]) &
                     (arrays["pressure_total_hpa"] > 0) &
                     (arrays["temperature_k"] > 0) &
                     (arrays["water_vapour_density_g_m3"] >= 0))
            joint_levels = z[joint]
            joint_covered = bool(joint_levels.size >= 2 and
                                 np.min(joint_levels) <= z_req <= np.max(joint_levels))
            for key, values in arrays.items():
                finite = joint
                levels = z[finite]
                if levels.size:
                    lo_km, hi_km = float(np.min(levels)), float(np.max(levels))
                    detail = {"finite_level_count": int(levels.size),
                              "min_altitude_km": lo_km, "max_altitude_km": hi_km,
                              "covers_requested_altitude": joint_covered,
                              "validity_basis": "joint_pressure_temperature_water_vapour_altitude"}
                else:
                    detail = {"finite_level_count": 0, "min_altitude_km": None,
                              "max_altitude_km": None, "covers_requested_altitude": False,
                              "validity_basis": "joint_pressure_temperature_water_vapour_altitude"}
                if not joint_covered:
                    if joint_levels.size < 2:
                        reason = "no_common_jointly_valid_vertical_bracket"
                    elif z_req < np.min(levels):
                        reason = f"{key}_below_range"
                    elif z_req > np.max(levels):
                        reason = f"{key}_above_range"
                    else:
                        reason = "no_common_jointly_valid_vertical_bracket"
                    item["reasons"].append(reason)
                corner["variables"][key] = detail
            item["corners"].append(corner)
        item["reasons"] = sorted(set(item["reasons"]))
        item["valid"] = not item["reasons"]
        results.append(item)

    return {"shape": list(lat.shape), "samples": results}
