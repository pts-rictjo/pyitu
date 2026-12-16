#!/usr/bin/env python3
"""Study P.835 Annex 3 vertical coverage and P.676 slant-path attenuation.

This is an experimental validation example, not a normative ITU-R method.
It compares three atmospheric inputs on identical straight-ray geometry and
with the same P.676 specific-attenuation integration:
  * Annex 1 reference atmosphere over the complete path;
  * Annex 3 spatial climatology truncated at its common jointly-valid top;
  * Annex 3 below that top, continued with Annex 1 above it.

Input is a prepared pyitu atmospheric tile (see the README). No data are
silently extrapolated. The study deliberately reports profile mismatch at the
transition rather than hiding it with an arbitrary smoothing operation.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from pyitu.atmosphere.cache import load_tile
from pyitu.atmosphere.interpolation import sample_field, extend_field_lower_boundary
from pyitu.p676 import gasattenuation
from pyitu.p835 import atmosphere_environment

EARTH_RADIUS_KM = 6371.0
PATH_TOP_KM = 100.0


def destination_point(lat_deg: float, lon_deg: float, azimuth_deg: float,
                      central_angle_rad: np.ndarray):
    """Great-circle destination coordinates for distance/R = central angle."""
    lat1, lon1, bearing = np.deg2rad([lat_deg, lon_deg, azimuth_deg])
    lat2 = np.arcsin(np.sin(lat1) * np.cos(central_angle_rad) +
                     np.cos(lat1) * np.sin(central_angle_rad) * np.cos(bearing))
    lon2 = lon1 + np.arctan2(np.sin(bearing) * np.sin(central_angle_rad) * np.cos(lat1),
                             np.cos(central_angle_rad) - np.sin(lat1) * np.sin(lat2))
    return np.rad2deg(lat2), (np.rad2deg(lon2) + 540.0) % 360.0 - 180.0


def ray_samples(latitude_deg: float, longitude_deg: float, elevation_deg: float,
                azimuth_deg: float, n_segments: int):
    """Midpoint samples along a straight ray in a spherical-Earth frame."""
    el = np.deg2rad(float(elevation_deg))
    r0 = EARTH_RADIUS_KM
    r_top = EARTH_RADIUS_KM + PATH_TOP_KM
    # Solve |r0 + s*u| = r_top, with u's radial component sin(elevation).
    s_top = -r0 * np.sin(el) + np.sqrt((r0 * np.sin(el))**2 + r_top**2 - r0**2)
    edges = np.linspace(0.0, s_top, int(n_segments) + 1)
    s = 0.5 * (edges[:-1] + edges[1:])
    ds = np.diff(edges)
    radial = np.sqrt(r0*r0 + s*s + 2.0*r0*s*np.sin(el))
    altitude = radial - r0
    central = np.arctan2(s*np.cos(el), r0 + s*np.sin(el))
    lat, lon = destination_point(latitude_deg, longitude_deg, azimuth_deg, central)
    return lat, lon, altitude, ds


def _joint_top_for_column(field, iy, ix):
    z = np.asarray(field.altitude_km_amsl[iy, ix], dtype=float)
    p = np.asarray(field.pressure_total_hpa[iy, ix], dtype=float)
    t = np.asarray(field.temperature_k[iy, ix], dtype=float)
    rho = np.asarray(field.water_vapour_density_g_m3[iy, ix], dtype=float)
    valid = (np.isfinite(z) & np.isfinite(p) & np.isfinite(t) & np.isfinite(rho) &
             (p > 0) & (t > 0) & (rho >= 0))
    if np.count_nonzero(valid) < 2:
        return np.nan
    levels = np.sort(z[valid])
    if np.any(np.diff(levels) <= 0):
        return np.nan
    return float(levels[-1])


def joint_common_top(field, latitude_deg, longitude_deg):
    """Conservative top common to all positively weighted bilinear corners."""
    lat_axis = np.asarray(field.latitudes_deg, dtype=float)
    lon_axis = np.asarray(field.longitudes_deg, dtype=float)
    lat, lon = float(latitude_deg), float(longitude_deg)
    if not (lat_axis[0] <= lat <= lat_axis[-1] and lon_axis[0] <= lon <= lon_axis[-1]):
        return np.nan
    iy1 = int(np.clip(np.searchsorted(lat_axis, lat, side="right"), 1, len(lat_axis)-1))
    ix1 = int(np.clip(np.searchsorted(lon_axis, lon, side="right"), 1, len(lon_axis)-1))
    iy0, ix0 = iy1-1, ix1-1
    wy = (lat-lat_axis[iy0])/(lat_axis[iy1]-lat_axis[iy0])
    wx = (lon-lon_axis[ix0])/(lon_axis[ix1]-lon_axis[ix0])
    corners = ((iy0,ix0,(1-wy)*(1-wx)), (iy0,ix1,(1-wy)*wx),
               (iy1,ix0,wy*(1-wx)), (iy1,ix1,wy*wx))
    tops = [_joint_top_for_column(field, iy, ix) for iy,ix,w in corners if w > 0.0]
    if not tops or not np.all(np.isfinite(tops)):
        return np.nan
    return float(min(tops))


def annex1_state(altitude_km):
    p, e, t, _ = atmosphere_environment(Z=np.asarray(altitude_km, dtype=float))
    rho = np.asarray(e) * 216.7 / np.asarray(t)
    return np.asarray(p), np.asarray(t), rho


def integrate_state(frequency_ghz, pressure_total, temperature, rho, ds, mask=None):
    p = np.asarray(pressure_total, dtype=float)
    t = np.asarray(temperature, dtype=float)
    r = np.asarray(rho, dtype=float)
    e = r*t/216.7
    pd = p-e
    valid = np.isfinite(pd) & np.isfinite(e) & np.isfinite(t) & (pd >= 0) & (e >= 0) & (t > 0)
    if mask is not None:
        valid &= np.asarray(mask, dtype=bool)
    if not np.any(valid):
        return np.nan
    gamma = np.zeros_like(ds, dtype=float)
    gamma[valid] = gasattenuation(float(frequency_ghz), pd[valid], e[valid], t[valid])
    return float(np.sum(gamma * np.asarray(ds, dtype=float)))


def run_case(field, *, latitude_deg, longitude_deg, elevation_deg, azimuth_deg,
             frequency_ghz, n_segments=2048):
    lat, lon, altitude, ds = ray_samples(latitude_deg, longitude_deg,
                                         elevation_deg, azimuth_deg, n_segments)
    # Conservative transition: every positively weighted interpolation column
    # encountered along the ray must jointly cover the complete lower region.
    tops = np.asarray([joint_common_top(field, a, o) for a, o in zip(lat, lon)])
    if not np.all(np.isfinite(tops)):
        raise ValueError("Annex 3 tile does not cover every ray sample horizontally or vertically")
    transition = float(np.min(tops))
    if transition <= 0.0:
        raise ValueError(f"No usable Annex 3 vertical coverage above 0 km (top={transition:.6f} km)")

    annex3 = sample_field(field, lat, lon, altitude)
    annex3_valid = np.asarray(annex3.valid, dtype=bool)
    lower_mask = (altitude <= transition) & annex3_valid
    if not np.all(lower_mask[altitude <= transition]):
        raise ValueError("Annex 3 contains invalid samples below the conservative transition altitude")

    p_ref, t_ref, rho_ref = annex1_state(altitude)
    p3 = np.asarray(annex3.pressure_total_hpa)
    t3 = np.asarray(annex3.temperature_k)
    rho3 = np.asarray(annex3.water_vapour_density_g_m3)

    reference_db = integrate_state(frequency_ghz, p_ref, t_ref, rho_ref, ds)
    annex1_lower_db = integrate_state(frequency_ghz, p_ref, t_ref, rho_ref, ds,
                                      mask=(altitude <= transition))
    annex1_upper_db = integrate_state(frequency_ghz, p_ref, t_ref, rho_ref, ds,
                                      mask=(altitude > transition))
    annex3_lower_db = integrate_state(frequency_ghz, p3, t3, rho3, ds,
                                      mask=(altitude <= transition) & annex3_valid)
    truncated_db = annex3_lower_db
    hybrid_p = np.where(altitude <= transition, p3, p_ref)
    hybrid_t = np.where(altitude <= transition, t3, t_ref)
    hybrid_rho = np.where(altitude <= transition, rho3, rho_ref)
    hybrid_db = integrate_state(frequency_ghz, hybrid_p, hybrid_t, hybrid_rho, ds)

    # Compare Annex 3 and Annex 1 state at the transition at the station's
    # horizontal position. This is diagnostic only; no smoothing is applied.
    transition_state = sample_field(field, lat, lon,
                                    np.full(lat.shape, transition, dtype=float))
    p1_t, t1_t, rho1_t = annex1_state(np.asarray([transition]))
    state1 = (float(p1_t[0]), float(t1_t[0]), float(rho1_t[0]))
    state3_arrays = (np.asarray(transition_state.pressure_total_hpa),
                     np.asarray(transition_state.temperature_k),
                     np.asarray(transition_state.water_vapour_density_g_m3))
    state_names = ("pressure_total_hpa", "temperature_k", "water_vapour_density_g_m3")
    mismatch_station = {name: float(values[0]-reference)
                        for name, values, reference in zip(state_names, state3_arrays, state1)}
    mismatch_max_abs = {name: float(np.max(np.abs(values-reference)))
                        for name, values, reference in zip(state_names, state3_arrays, state1)}
    return {
        "latitude_deg": float(latitude_deg), "longitude_deg": float(longitude_deg),
        "elevation_deg": float(elevation_deg), "azimuth_deg": float(azimuth_deg),
        "frequency_ghz": float(frequency_ghz), "n_segments": int(n_segments),
        "transition_altitude_km": transition,
        "annex1_reference_attenuation_db": reference_db,
        "annex1_lower_path_contribution_db": annex1_lower_db,
        "annex1_upper_path_contribution_db": annex1_upper_db,
        "annex3_truncated_lower_path_attenuation_db": truncated_db,
        "annex3_plus_annex1_hybrid_attenuation_db": hybrid_db,
        "annex1_reference_minus_annex3_truncated_db": reference_db-truncated_db,
        "hybrid_minus_annex1_db": hybrid_db-reference_db,
        "hybrid_minus_reference_relative_percent": 100.0*(hybrid_db-reference_db)/max(abs(reference_db),1e-30),
        "transition_state_mismatch_at_first_ray_sample": mismatch_station,
        "transition_state_mismatch_max_abs_along_ray": mismatch_max_abs,
        "ray_top_altitude_km": float(np.max(altitude)),
        "annex3_sample_valid_fraction": float(np.mean(annex3_valid)),
        "geometry": "straight_ray_spherical_earth_fixed_azimuth",
        "propagation_model": "p676_13_spatial_straight_ray_specific_attenuation",
    }


def run_study(field, config):
    extension_report = None
    max_extension = config.get("lower_boundary_extension_max_m")
    if max_extension is not None:
        field, extension_report = extend_field_lower_boundary(
            field, 0.0, max_extension_m=float(max_extension))
    results = []
    for loc in config["locations"]:
        for az in config.get("azimuths_deg", [0.0]):
            for el in config["elevations_deg"]:
                for f in config["frequencies_ghz"]:
                    for n_segments in config.get("segment_counts", [config.get("n_segments", 2048)]):
                        results.append(run_case(field, latitude_deg=loc["latitude_deg"],
                            longitude_deg=loc["longitude_deg"], elevation_deg=el,
                            azimuth_deg=az, frequency_ghz=f,
                            n_segments=int(n_segments)))
    return {"study": "P.835 Annex 3 vertical coverage and P.676 slant-path attenuation",
            "status": "experimental_engineering_study_not_normative",
            "pyitu_version": "0.12.6",
            "atmosphere_metadata": field.metadata.__dict__,
            "lower_boundary_extension": extension_report,
            "method_notes": [
                "All three cases use identical straight-ray geometry and P.676 specific-attenuation integration.",
                "Annex 1 is a comparison reference, not ground truth for spatially resolved Annex 3 climatology.",
                "The hybrid uses Annex 3 below the conservative common top and Annex 1 above it; no smoothing is applied.",
                "This experiment does not implement P.676-13 refracted layered slant-path geometry.",
                "No rain, cloud liquid water, scintillation, terrain blockage or instantaneous weather is included."],
            "results": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tile", required=True, help="Prepared pyitu atmospheric tile directory")
    parser.add_argument("--config", default=str(Path(__file__).with_name("stockholm_reduced.json")))
    parser.add_argument("--output", default="p835_vertical_coverage_results.json")
    args = parser.parse_args()
    config = json.loads(Path(args.config).read_text(encoding="utf-8"))
    field = load_tile(args.tile)
    report = run_study(field, config)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    csv_path = out.with_suffix(".csv")
    rows = report["results"]
    if rows:
        with csv_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=[k for k,v in rows[0].items() if not isinstance(v, dict)])
            writer.writeheader()
            for row in rows:
                writer.writerow({k:v for k,v in row.items() if not isinstance(v, dict)})
    print(f"Wrote {len(rows)} cases to {out} and {csv_path}")
    print("No claim of normative equivalence or physical validation is made.")


if __name__ == "__main__":
    main()
