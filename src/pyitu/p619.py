"""Selected ITU-R P.619-6 Earth-space propagation mechanisms.

Implemented components include Attachment C gaseous attenuation, Attachment D
tropospheric scintillation, Attachment E ray clearance, selected §2.6 terrain
knife-edge and ducting calculations, P.526-16 §4.6 slant-path diffraction, P.834 beam spreading, selected P.619
depolarization conversions, and a partial single-entry loss composer. The full
recommendation and general P.526 slant-path terrain model are not implemented.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .p676 import gasattenuation
from .p676_path import p676_layer_grid, radio_refractive_index, _profile_on_layers
from .results import PropagationResult, ExceedanceCurve, TerrainDiffractionResult

EARTH_RADIUS_KM = 6371.0
ATMOSPHERE_TOP_KM = 100.45668140236732


@dataclass(frozen=True)
class P619GasPath:
    """Numerical details for a P.619-6 Attachment C gaseous path."""
    result: PropagationResult
    frequency_ghz: np.ndarray
    layer_bottom_km: np.ndarray
    layer_thickness_km: np.ndarray
    layer_midpoint_km: np.ndarray
    layer_path_length_km: np.ndarray
    specific_attenuation_db_km: np.ndarray
    refractive_index: np.ndarray
    incident_elevation_deg: float | None




def p619_beam_clearance_profile(
    earth_station_altitude_km: float, apparent_elevation_deg: float,
    terrain_distance_km, *, max_ray_altitude_km: float = 10.0,
) -> PropagationResult:
    """Trace an Earth-space ray for P.619-6 Attachment E clearance checks.

    ``terrain_distance_km`` gives the horizontal distances at which ray heights
    are required. For apparent elevation <=5 degrees the Attachment E
    1-km stepping equations (51)-(58) are integrated and linearly interpolated
    onto the requested distances. Above 5 degrees equation (59) is used.
    The ray trace is frequency-independent and is valid only up to 10 km ray
    altitude; it does not fetch terrain or determine azimuth.
    """
    ht = float(earth_station_altitude_km)
    theta = float(apparent_elevation_deg)
    d = np.asarray(terrain_distance_km, dtype=np.float64)
    hmax = float(max_ray_altitude_km)
    if not np.isfinite(ht) or ht < 0.0:
        raise ValueError("earth_station_altitude_km must be finite and non-negative")
    if not np.isfinite(theta) or not -90.0 <= theta <= 90.0:
        raise ValueError("apparent_elevation_deg must be finite and within -90..90")
    if d.ndim != 1 or d.size == 0 or np.any(~np.isfinite(d)) or np.any(d < 0.0) or np.any(np.diff(d) <= 0.0):
        raise ValueError("terrain_distance_km must be a non-empty, strictly increasing 1-D array >= 0")
    if not np.isfinite(hmax) or hmax <= ht or hmax > 10.0:
        raise ValueError("max_ray_altitude_km must be greater than station altitude and <=10 km")

    if theta > 5.0:
        ray_h = ht + d * np.tan(np.deg2rad(theta)) + d * d / (2.0 * EARTH_RADIUS_KM)
        method = "P.619-6 Attachment E equation (59)"
        trace_d, trace_h = d.copy(), ray_h.copy()
    else:
        # Attachment E equations (51)-(58): fixed 1 km steps. The loop is
        # continued to the end of the supplied terrain profile, or until the
        # specified 10-km ceiling is reached.
        nstep = int(np.ceil(float(d[-1])))
        trace_d = np.arange(nstep + 1, dtype=np.float64)
        trace_h = np.empty(trace_d.size, dtype=np.float64)
        trace_h[0] = ht
        epsilon = np.deg2rad(theta)
        h = ht
        for i in range(1, trace_d.size):
            delta_epsilon = (1.0 / EARTH_RADIUS_KM
                             - 4.28715e-5 * np.exp(-h / 7.348))
            h = h + epsilon  # delta_d = 1 km, equation (56)
            epsilon = epsilon + delta_epsilon
            trace_h[i] = h
            if h > hmax:
                trace_d = trace_d[:i + 1]
                trace_h = trace_h[:i + 1]
                break
        if d[-1] > trace_d[-1]:
            raise ValueError("ray trace reached its altitude limit before the last terrain sample")
        ray_h = np.interp(d, trace_d, trace_h)
        method = "P.619-6 Attachment E equations (51)-(58), 1-km step"

    if np.any(~np.isfinite(ray_h)):
        raise ValueError("ray trace produced non-finite heights")
    return PropagationResult(
        model="itu-r-p.619-6-attachment-e-ray-clearance", mode="deterministic",
        edition="6", attenuation_db=np.zeros_like(ray_h), status="ok",
        validity={"apparent_elevation_deg": theta, "ray_altitude_limit_km": hmax},
        provenance={"recommendation": "ITU-R P.619-6", "attachment": "E",
                    "equations": [51, 52, 53, 54, 55, 56, 57, 58] if theta <= 5.0 else [59]},
        diagnostics={"distance_km": d, "ray_height_km_amsl": ray_h,
                     "trace_distance_km": trace_d, "trace_height_km_amsl": trace_h,
                     "method": method, "frequency_independent": True},
        warnings=("Ray clearance only: terrain data, azimuth selection and diffraction loss are not included.",),
    )


def p619_terrain_diffraction_loss(
    terrain_distance_km, terrain_height_m_amsl, ray_height_km_amsl, frequency_ghz,
) -> PropagationResult:
    """Estimate terrain diffraction from the dominant obstruction on an
    Earth-space path using P.619-6 eqs. (11)-(12) and P.526-16 eq. (31).

    This is the P.619 single-dominant, wide-terrain knife-edge case. It is not
    a substitute for the complete P.526-16 §4.6 slant-path model on rolling or
    multi-edge terrain, nor for the finite-width screen model for buildings.
    Distances are horizontal km; terrain heights are metres AMSL; ray heights
    are km AMSL.
    """
    f = np.asarray(frequency_ghz, dtype=np.float64)
    if f.ndim != 0:
        raise ValueError("frequency_ghz must be scalar for one terrain profile")
    d, terrain, ray = np.broadcast_arrays(
        np.asarray(terrain_distance_km, dtype=np.float64),
        np.asarray(terrain_height_m_amsl, dtype=np.float64),
        np.asarray(ray_height_km_amsl, dtype=np.float64),
    )
    if d.ndim != 1 or d.size < 2 or np.any(~np.isfinite(d)) or np.any(np.diff(d) <= 0.0):
        raise ValueError("terrain distances must be a strictly increasing 1-D array with >=2 samples")
    if any(np.any(~np.isfinite(a)) for a in (terrain, ray, f)):
        raise ValueError("terrain, ray and frequency inputs must be finite")
    if np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("P.619-6 diffraction applicability is 0.1..100 GHz")
    if np.any(d < 0.0) or not np.any(d > 0.0):
        raise ValueError("terrain distances must be non-negative with at least one sample beyond the station")
    obstruction_m = terrain - 1000.0 * ray
    # P.619 eq. (12a) is the far-space-terminal approximation. The station
    # sample at d=0 is not a candidate diffraction edge.
    v = np.full(d.shape, -1.0, dtype=np.float64)
    positive = d > 0.0
    v[positive] = 0.08168 * obstruction_m[positive] * np.sqrt(float(f) / d[positive])
    v_eff = np.where(v > -0.78, v, -0.78)
    j = 6.9 + 20.0 * np.log10(np.sqrt((v_eff - 0.1) ** 2 + 1.0) + v_eff - 0.1)
    j = np.where(v > -0.78, np.maximum(j, 0.0), 0.0)
    # Select the strongest candidate obstruction, excluding the station sample.
    j_candidate = np.where(positive, j, -np.inf)
    idx = int(np.argmax(j_candidate))
    loss = float(j_candidate[idx])
    v_peak = float(v[idx])
    d_peak = float(d[idx])
    h_peak = float(obstruction_m[idx])
    fresnel = 17.314 * np.sqrt(d_peak / float(f))
    return TerrainDiffractionResult(
        model="itu-r-p.619-6-terrain-diffraction-single-knife-edge",
        mode="deterministic", edition="6", attenuation_db=loss,
        components_db={"terrain_diffraction": loss}, status="partial",
        validity={"frequency_ghz": float(f),
                  "recommendation_scope_ghz": [0.1, 100.0]},
        provenance={"recommendation": "ITU-R P.619-6", "section": "2.6",
                    "equations": [11, "12a", "12b"],
                    "knife_edge": "ITU-R P.526-16 section 4.1 equation (31)"},
        diagnostics={"obstruction_height_m": obstruction_m, "diffraction_parameter_v": v,
                     "dominant_sample_index": idx, "dominant_diffraction_parameter_v": v_peak,
                     "dominant_obstruction_height_m": h_peak,
                     "dominant_obstruction_distance_km": d_peak,
                     "first_fresnel_radius_m": fresnel,
                     "fresnel_clearance_rule": "0.6 first-zone clearance; J(v)=0 for v<=-0.78"},
        warnings=("Single dominant wide-terrain knife-edge approximation only. Multi-edge/rolling terrain requires P.526-16 §4.6; finite-width buildings require §5.1.",),
        mechanism="single_dominant_terrain_edge", frequency_ghz=f,
        geometry={"terrain_distance_km": d, "terrain_height_m_amsl": terrain, "ray_height_km_amsl": ray},
        applicability={"recommendation": "ITU-R P.619-6", "section": "2.6", "equations": [11, "12a", "12b"]},
    )



def p619_slant_path_diffraction_loss(
    terrain_distance_km, terrain_height_m_amsl, ray_height_km_amsl,
    frequency_ghz, apparent_elevation_deg, slant_path_length_km,
    *, allow_negative_elevation: bool = False,
) -> PropagationResult:
    """P.526-16 §4.6 complete blended slant-path terrain diffraction model.

    Implements the Earth-space Bullington construction (§4.6.1), effective
    plane-Earth construction (§4.6.2), and blend in equations (69)-(70).
    Terrain samples are supplied as horizontal ground distance from the Earth
    station, terrain AMSL height, and the P.619 Attachment-E refracted ray
    height AMSL.  The profile is projected into the local direct-ray frame:
    along-ray distance = horizontal distance / cos(elevation), and
    perpendicular obstruction = (terrain - ray height) * cos(elevation).

    ``slant_path_length_km`` is the Earth-station-to-space-terminal path
    length. The method is intended for the terrain in the lower-end region. Negative
    apparent elevation is opt-in and requires a validated caller-supplied ray
    profile. It does not model buildings/screens or atmospheric ducting; add
    the statistical ducting adjustment separately when appropriate.
    """
    f = float(frequency_ghz)
    theta = float(apparent_elevation_deg)
    D = float(slant_path_length_km)
    x, terrain, ray = np.broadcast_arrays(
        np.asarray(terrain_distance_km, dtype=np.float64),
        np.asarray(terrain_height_m_amsl, dtype=np.float64),
        np.asarray(ray_height_km_amsl, dtype=np.float64),
    )
    if x.ndim != 1 or x.size < 3 or np.any(~np.isfinite(x)) or np.any(np.diff(x) <= 0):
        raise ValueError("terrain profile must be finite, strictly increasing and contain >=3 samples")
    if abs(float(x[0])) > 1e-9:
        raise ValueError("terrain profile must include the Earth-station origin at distance 0 km")
    if np.any(~np.isfinite(terrain)) or np.any(~np.isfinite(ray)):
        raise ValueError("terrain and ray heights must be finite")
    if not np.isfinite(f) or not 0.1 <= f <= 100.0:
        raise ValueError("frequency_ghz must be within P.619 scope 0.1..100 GHz")
    if not np.isfinite(theta) or not -90.0 < theta < 90.0:
        raise ValueError("apparent_elevation_deg must be finite and strictly between -90 and 90 degrees")
    if theta < 0.0 and not allow_negative_elevation:
        raise ValueError("negative apparent elevation requires allow_negative_elevation=True and a validated refracted ray profile")
    if not np.isfinite(D) or D <= 0:
        raise ValueError("slant_path_length_km must be finite and positive")
    if x[0] < 0 or x[-1] <= 0 or x[-1] >= D:
        raise ValueError("terrain distances must lie in [0, slant_path_length_km)")

    c = max(float(np.cos(np.deg2rad(theta))), 1e-12)
    s = x / c
    if s[-1] >= D:
        raise ValueError("projected terrain samples must lie before the space terminal along the slant path")
    h = (terrain - 1000.0 * ray) * c  # perpendicular to direct ray, metres
    interior = s > 0.0
    s, h = s[interior], h[interior]
    if s.size < 2:
        raise ValueError("at least two terrain samples beyond the station are required")
    d2 = D - s
    valid = d2 > 0.0
    s, h, d2 = s[valid], h[valid], d2[valid]
    if s.size < 2:
        raise ValueError("at least two terrain samples must precede the space terminal")

    wavelength_km = 0.299792458 / f
    v = h / 1000.0 * np.sqrt(2.0 * (s + d2) / (wavelength_km * s * d2))
    idx = int(np.argmax(v))
    v_peak = float(v[idx])
    if v_peak <= -0.78:
        return TerrainDiffractionResult(
            model="itu-r-p.619-6-p.526-16-slant-path-diffraction",
            mode="deterministic", edition="P.619-6/P.526-16", attenuation_db=0.0,
            components_db={"terrain_diffraction": 0.0}, status="partial" if theta < 0.0 else "ok",
            validity={"frequency_ghz": f, "apparent_elevation_deg": theta,
                      "negative_elevation_opt_in": bool(allow_negative_elevation),
                      "slant_path_length_km": D},
            provenance={"recommendations": ["ITU-R P.619-6", "ITU-R P.526-16"],
                        "section": "P.526-16 §4.6", "equations": [26, 31, 67, 69, 70]},
            diagnostics={"maximum_bullington_v": v_peak, "bullington_loss_db": 0.0,
                         "effective_plane_earth_loss_db": 0.0, "blend_factor": 0.0},
            warnings=("P.526-16 §4.6 specifies zero diffraction when the Bullington parameter does not exceed -0.78.",) + (("Negative apparent elevation was explicitly enabled; validate the supplied ray geometry and note the smooth-terrain beyond-line-of-sight underestimation caveat.",) if theta < 0.0 else ()),
            mechanism="earth_space_slant_profile", frequency_ghz=f,
            geometry={"terrain_distance_km": x, "terrain_height_m_amsl": terrain, "ray_height_km_amsl": ray,
                      "apparent_elevation_deg": theta, "slant_path_length_km": D},
            applicability={"recommendation": "ITU-R P.526-16", "section": "4.6", "equations": [26, 31, 67, 69, 70]},
        )

    # Bullington knife-edge loss J(v), P.526-16 equation (31).
    j = 6.9 + 20.0 * np.log10(np.sqrt((v_peak - 0.1) ** 2 + 1.0) + v_peak - 0.1)
    j = max(float(j), 0.0)

    # Effective plane-Earth model: raise each terrain point by R_(1/pi),
    # then determine the tangent slopes from both path terminals.
    r_1pi_m = 1000.0 * np.sqrt(wavelength_km * s * d2 / (np.pi * (s + d2)))
    raised = h + r_1pi_m
    alpha1 = float(np.max(raised / (1000.0 * s)))
    alpha2 = float(np.max(raised / (1000.0 * d2)))
    alpha1, alpha2 = max(alpha1, 0.0), max(alpha2, 0.0)
    q = np.pi * alpha1 * alpha2 * (D / wavelength_km)
    # Stable equivalent of -40 log10(sqrt(q+1)-sqrt(q)).
    le = 40.0 * np.log10(np.sqrt(q + 1.0) + np.sqrt(q))
    kb = max((le - 26.0) / 70.0, 0.0)
    blended = kb * j + (1.0 - kb) * le
    blended = max(float(blended), 0.0)

    return TerrainDiffractionResult(
        model="itu-r.p619-6-p.526-16-slant-path-diffraction",
        mode="deterministic", edition="P.619-6/P.526-16", attenuation_db=blended,
        components_db={"terrain_diffraction": blended}, status="partial",
        validity={"frequency_ghz": f, "frequency_scope_ghz": [0.1, 100.0],
                  "apparent_elevation_deg": theta,
                  "supported_elevation_deg": [-90.0, 90.0] if allow_negative_elevation else [0.0, 90.0],
                  "negative_elevation_opt_in": bool(allow_negative_elevation),
                  "slant_path_length_km": D},
        provenance={"recommendations": ["ITU-R P.619-6", "ITU-R P.526-16"],
                    "section": "P.526-16 §4.6", "equations": [26, 31, 67, 69, 70]},
        diagnostics={"profile_distance_along_ray_km": s, "perpendicular_obstruction_height_m": h,
                     "bullington_v_profile": v, "dominant_sample_index": idx,
                     "maximum_bullington_v": v_peak, "bullington_loss_db": j,
                     "effective_plane_earth_alpha1_rad": alpha1,
                     "effective_plane_earth_alpha2_rad": alpha2,
                     "effective_plane_earth_loss_db": le, "blend_factor": kb,
                     "fresnel_raise_1_over_pi_m": r_1pi_m,
                     "effective_plane_earth_loss_unclipped_db": le},
        warnings=("Uses caller-supplied P.619 Attachment-E ray heights projected into the P.526 slant-path frame; terrain must cover the near-terminal diffraction region.",) + (("Negative-elevation results are opt-in and potentially under-estimated over smooth beyond-line-of-sight terrain; validate against the applicable path geometry and reference method.",) if theta < 0.0 else ("Finite-width screens and statistical ducting are separate mechanisms.",)),
        mechanism="earth_space_slant_profile", frequency_ghz=f,
        geometry={"terrain_distance_km": x, "terrain_height_m_amsl": terrain, "ray_height_km_amsl": ray,
                  "apparent_elevation_deg": theta, "slant_path_length_km": D},
        applicability={"recommendation": "ITU-R P.526-16", "section": "4.6", "equations": [26, 31, 67, 69, 70]},
    )


def p526_finite_width_screen_diffraction_loss(
    edge_height_m, distance_tx_km, distance_rx_km, frequency_ghz,
) -> PropagationResult:
    """P.526-16 §5.1 finite-width screen diffraction estimate.

    The final axis of each geometry input contains exactly three edges in the
    order ``(top, left_side, right_side)``. Heights are signed relative to the
    direct ray (positive into its shadow); terminal-to-edge distances are km.
    Returns both the minimum and average diffraction estimates from equations
    (71) and (72). The two estimates represent different interference
    assumptions and must not be interchanged silently.
    """
    h, d1, d2, f = np.broadcast_arrays(
        np.asarray(edge_height_m, dtype=np.float64),
        np.asarray(distance_tx_km, dtype=np.float64),
        np.asarray(distance_rx_km, dtype=np.float64),
        np.asarray(frequency_ghz, dtype=np.float64),
    )
    if h.ndim < 1 or h.shape[-1] != 3:
        raise ValueError("edge geometry must have a final axis of length 3: top, left, right")
    if any(np.any(~np.isfinite(a)) for a in (h, d1, d2, f)):
        raise ValueError("screen geometry and frequency must be finite")
    if np.any(d1 <= 0.0) or np.any(d2 <= 0.0):
        raise ValueError("both terminal-to-edge distances must be positive")
    if np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("P.619/P.526 Earth-space screen frequency scope is 0.1..100 GHz")
    wavelength_m = 0.299792458 / f
    d1_m, d2_m = d1 * 1000.0, d2 * 1000.0
    v = h * np.sqrt(2.0 * (d1_m + d2_m) / (wavelength_m * d1_m * d2_m))
    v_eff = np.maximum(v, -0.78)
    j_db = 6.9 + 20.0 * np.log10(np.sqrt((v_eff - 0.1)**2 + 1.0) + v_eff - 0.1)
    j_db = np.where(v <= -0.78, 0.0, np.maximum(j_db, 0.0))
    edge_amplitude = 10.0 ** (j_db / 20.0)
    inverse_amplitude_sum = np.sum(1.0 / edge_amplitude, axis=-1)
    inverse_power_sum = np.sum(1.0 / edge_amplitude**2, axis=-1)
    minimum_db = np.maximum(-20.0 * np.log10(inverse_amplitude_sum), 0.0)
    average_db = np.maximum(-10.0 * np.log10(inverse_power_sum), 0.0)
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-finite-width-screen-diffraction",
        mode="deterministic", edition="16", attenuation_db=average_db,
        components_db={"minimum_diffraction_estimate": minimum_db,
                       "average_diffraction_estimate": average_db}, status="partial",
        validity={"frequency_ghz": [float(np.min(f)), float(np.max(f))],
                  "frequency_scope_ghz": [0.1, 100.0],
                  "edge_order": ["top", "left_side", "right_side"]},
        provenance={"recommendation": "ITU-R P.526-16", "section": "5.1",
                    "equations": [26, 31, 71, 72]},
        diagnostics={"diffraction_parameter_v": v, "single_edge_loss_db": j_db,
                     "minimum_diffraction_loss_db": minimum_db,
                     "average_diffraction_loss_db": average_db,
                     "aggregation": "amplitude sum for minimum; power sum for average"},
        warnings=("Three independent knife-edge contributions approximate a thin finite-width screen; edge positions and signed heights must represent the actual screen geometry.",
                  "This is not a full-wave/UTD solution and does not model transmission through, reflection from, or material properties of the screen."),
        mechanism="finite_width_screen", frequency_ghz=f,
        geometry={"edge_height_m": h, "distance_tx_km": d1, "distance_rx_km": d2},
        applicability={"recommendation": "ITU-R P.526-16", "section": "5.1", "equations": [26, 31, 71, 72]},
    )


def p619_ducting_enhanced_diffraction_loss(
    diffraction_loss_db, percentage_time, latitude_deg, frequency_ghz,
    horizon_elevation_mrad, horizon_distance_km,
) -> PropagationResult:
    """Apply P.619-6 §2.6 equation (13) to a local diffraction loss.

    Horizon angle and distance are caller-supplied (P.619 cites P.452-18
    equations 137 and 141 for these geometrical quantities). This function
    does not implement the P.452 propagation model.
    """
    ld, p, lat, f, th, dh = np.broadcast_arrays(
        np.asarray(diffraction_loss_db, dtype=np.float64),
        np.asarray(percentage_time, dtype=np.float64),
        np.asarray(latitude_deg, dtype=np.float64),
        np.asarray(frequency_ghz, dtype=np.float64),
        np.asarray(horizon_elevation_mrad, dtype=np.float64),
        np.asarray(horizon_distance_km, dtype=np.float64),
    )
    if any(np.any(~np.isfinite(a)) for a in (ld, p, lat, f, th, dh)):
        raise ValueError("all ducting/diffraction inputs must be finite")
    if np.any(ld < 0.0) or np.any((p < 0.001) | (p > 50.0)):
        raise ValueError("diffraction loss must be >=0 and percentage_time within 0.001..50%")
    if np.any(np.abs(lat) > 90.0) or np.any((f < 0.1) | (f > 100.0)) or np.any(dh <= 0.0):
        raise ValueError("latitude must be within +/-90, frequency 0.1..100 GHz and horizon distance >0")
    dn = 600.0 / (1.0 + f)
    beta = np.where(np.abs(lat) <= 70.0, 10.0 ** (-0.015 * np.abs(lat) + 1.67), 4.17)
    logb = np.log10(beta)
    gamma = (1.076 / (2.0058 - logb) ** 1.012) * np.exp(
        -(9.51 - 4.8 * logb + 0.198 * logb ** 2) * 1e-6 * dn ** 1.13)
    theta2 = th - 0.1 * dh
    ads = np.where(
        theta2 > 0.0,
        20.0 * np.log10(1.0 + 0.361 * np.maximum(theta2, 0.0) * np.sqrt(f * dh))
        + 0.264 * np.maximum(theta2, 0.0) * f ** (1.0 / 3.0),
        0.0,
    )
    ratio = np.minimum(p / beta, 1.0)
    a_p = np.where(
        p < beta,
        (1.2 + 3.7e-3 * dn) * np.log10(ratio) + 12.0 * (ratio ** gamma - 1.0),
        0.0,
    )
    total = np.where(p < beta, np.maximum(ld + np.minimum(a_p + ads, 0.0), 0.0), ld)
    return PropagationResult(
        model="itu-r-p.619-6-ducting-enhanced-diffraction", mode="deterministic",
        edition="6", attenuation_db=total,
        components_db={"ducting_enhanced_diffraction": total}, status="partial",
        validity={"frequency_ghz": [float(np.min(f)), float(np.max(f))],
                  "percentage_time": [float(np.min(p)), float(np.max(p))],
                  "recommendation_scope_ghz": [0.1, 100.0]},
        provenance={"recommendation": "ITU-R P.619-6", "section": "2.6",
                    "equations": ["13", "13a", "13b", "13c", "13d", "13e"],
                    "horizon_geometry": "caller supplied; P.619 cites P.452-18 equations (137), (141)"},
        diagnostics={"nominal_distance_dn_km": dn, "beta_percent": beta,
                     "gamma": gamma, "theta_double_prime_mrad": theta2,
                     "ducting_statistical_adjustment_a_p_db": a_p,
                     "ducting_spreading_adjustment_a_ds_db": ads,
                     "local_diffraction_loss_db": ld},
        warnings=("Ducting adjustment requires caller-supplied horizon geometry; P.452-18 horizon calculations are not included.",
                  "This result is partial until terrain diffraction is evaluated with an appropriate P.526 model for the actual profile.",),
    )

def p619_cross_polar_discrimination_attenuation(xpd_db) -> PropagationResult:
    """Convert XPD to cross-/co-polar attenuation using P.619-6 eqs. (2a,b).

    ``xpd_db`` is the co-polar to cross-polar power ratio in dB. The returned
    ``components_db`` contains both attenuations; the primary
    ``attenuation_db`` is the cross-polar attenuation A_x. This is a conversion
    only: it does not predict XPD from rain, ice, antennas, or geometry.
    """
    xpd = np.asarray(xpd_db, dtype=np.float64)
    if xpd.size == 0 or np.any(~np.isfinite(xpd)):
        raise ValueError("xpd_db must contain finite, non-empty values")
    # logaddexp avoids overflow for very large positive/negative XPD.
    cross = 10.0 / np.log(10.0) * np.logaddexp(0.0, xpd * np.log(10.0) / 10.0)
    co = 10.0 / np.log(10.0) * np.logaddexp(0.0, -xpd * np.log(10.0) / 10.0)
    return PropagationResult(
        model="itu-r-p.619-6-xpd-attenuation", mode="deterministic",
        edition="6", attenuation_db=cross,
        components_db={"cross_polar": cross, "co_polar": co}, status="ok",
        validity={"xpd_db": [float(np.min(xpd)), float(np.max(xpd))]},
        provenance={"recommendation": "ITU-R P.619-6", "section": "2.2.1",
                    "equations": ["2a", "2b"]},
        diagnostics={"xpd_db": xpd},
        warnings=("Converts caller-supplied XPD to attenuation; does not predict XPD.",),
    )


def p619_hydrometeor_depolarization_loss(xpd_db) -> PropagationResult:
    """Calculate P.619-6 equation (6) loss from caller-supplied hydrometeor XPD.

    The XPD prediction itself is not included; P.619-6 refers to the P.618
    rain/ice depolarization procedure for obtaining it.
    """
    xpd = np.asarray(xpd_db, dtype=np.float64)
    if xpd.size == 0 or np.any(~np.isfinite(xpd)):
        raise ValueError("xpd_db must contain finite, non-empty values")
    # -20 log10(cos(arctan(10**(-XPD/20)))) evaluated stably.
    loss = 10.0 / np.log(10.0) * np.logaddexp(0.0, -xpd * np.log(10.0) / 10.0)
    return PropagationResult(
        model="itu-r-p.619-6-hydrometeor-depolarization", mode="deterministic",
        edition="6", attenuation_db=loss,
        components_db={"hydrometeor_depolarization": loss}, status="partial",
        validity={"xpd_db": [float(np.min(xpd)), float(np.max(xpd))]},
        provenance={"recommendation": "ITU-R P.619-6", "section": "2.2.3",
                    "equations": [6], "xpd_source": "caller supplied; P.618 procedure referenced"},
        diagnostics={"xpd_db": xpd},
        warnings=("P.619 equation (6) is evaluated from supplied XPD. Rain/ice XPD prediction is not implemented here.",),
    )


def p619_faraday_rotation_depolarization(
    frequency_ghz, total_electron_content_e_m2, mean_magnetic_field_t
) -> PropagationResult:
    """Calculate P.619-6 Faraday rotation and polarization losses (eqs. 3-4).

    Inputs are frequency in GHz, total electron content in electrons/m², and
    path-average geomagnetic field magnitude in tesla. The returned
    components follow the recommendation's labels A_xF and A_cF exactly.
    The method is physically relevant primarily below 10 GHz.
    """
    f, tec, bav = np.broadcast_arrays(
        np.asarray(frequency_ghz, dtype=np.float64),
        np.asarray(total_electron_content_e_m2, dtype=np.float64),
        np.asarray(mean_magnetic_field_t, dtype=np.float64),
    )
    if f.size == 0 or any(np.any(~np.isfinite(a)) for a in (f, tec, bav)):
        raise ValueError("Faraday inputs must be finite and non-empty")
    if np.any((f < 0.1) | (f > 100.0)) or np.any(tec < 0.0) or np.any(bav < 0.0):
        raise ValueError("frequency must be 0.1..100 GHz; TEC and magnetic field must be non-negative")
    angle = 2.36e-14 * bav * tec / (f * f)
    c, si = np.abs(np.cos(angle)), np.abs(np.sin(angle))
    if np.any(c < 1e-14) or np.any(si < 1e-14):
        raise ValueError("Faraday rotation gives a singular polarization component (infinite attenuation)")
    axf = -20.0 * np.log10(c)
    acf = -20.0 * np.log10(si)
    return PropagationResult(
        model="itu-r-p.619-6-faraday-depolarization", mode="deterministic",
        edition="6", attenuation_db=axf,
        components_db={"A_xF": axf, "A_cF": acf}, status="partial",
        validity={"frequency_ghz": [float(np.min(f)), float(np.max(f))],
                  "faraday_significance": "primarily below 10 GHz"},
        provenance={"recommendation": "ITU-R P.619-6", "section": "2.2.2",
                    "equations": [3, 4]},
        diagnostics={"faraday_rotation_rad": angle,
                     "total_electron_content_e_m2": tec,
                     "mean_magnetic_field_t": bav},
        warnings=("Faraday rotation is generally negligible at and above 10 GHz.",
                  "The supplied magnetic field is a path-average magnitude; field orientation and full polarization geometry are not modelled."),
    )

def _profile_layers(profile_height_km_amsl, pressure_total_hpa, temperature_k,
                    water_vapour_density_g_m3, earth_station_altitude_km,
                    space_station_altitude_km, earth_radius_km):
    """Prepare P.676 layers and atmospheric states without extrapolation."""
    z = np.asarray(profile_height_km_amsl, dtype=np.float64)
    if z.ndim != 1 or z.size < 2 or float(np.nanmin(z)) > earth_station_altitude_km or float(np.nanmax(z)) < earth_station_altitude_km:
        raise ValueError("atmospheric profile must cover the Earth-station altitude")
    top = min(float(space_station_altitude_km), ATMOSPHERE_TOP_KM)
    if top <= earth_station_altitude_km:
        raise ValueError("space station must be above the earth station and atmosphere top")
    bottom, thickness, midpoint = p676_layer_grid(
        station_altitude_km=float(earth_station_altitude_km), top_altitude_km=top)
    pt, temp, rho = _profile_on_layers(
        profile_height_km_amsl, pressure_total_hpa, temperature_k,
        water_vapour_density_g_m3, midpoint)
    vapour = rho * temp / 216.7
    dry = pt - vapour
    if np.any(dry < 0):
        raise ValueError("water-vapour partial pressure exceeds total pressure")
    refractivity = radio_refractive_index(dry, vapour, temp)
    # The space terminal is outside the neutral atmosphere for normal satellite
    # links. Above the highest atmospheric layer n is taken as unity.
    return bottom, thickness, midpoint, dry, vapour, temp, refractivity


def p619_gaseous_attenuation(
    frequency_ghz,
    profile_height_km_amsl,
    pressure_total_hpa,
    temperature_k,
    water_vapour_density_g_m3,
    *,
    earth_station_altitude_km: float = 0.0,
    space_station_altitude_km: float = 1000.0,
    direction: str = "earth_to_space",
    earth_elevation_deg: float | None = None,
    space_elevation_deg: float | None = None,
    earth_beamwidth_deg: float | None = None,
    space_beamwidth_deg: float | None = None,
    earth_radius_km: float = EARTH_RADIUS_KM,
) -> P619GasPath:
    """Calculate P.619-6 Attachment C gaseous attenuation (equations 29-43).

    Parameters use GHz, km AMSL, hPa, K, and g/m³. ``earth_elevation_deg`` is
    the apparent Earth-terminal main-beam elevation above the local horizontal
    (-90..90 degrees). ``space_elevation_deg`` follows P.619's descending-ray
    convention: -90 degrees is nadir and 0 degrees is horizontal.

    Negative Earth-elevation rays use the virtual-terminal construction in
    Attachment C equations 44-47. This requires the atmospheric profile to
    cover the tangent altitude and assumes a smooth spherical Earth; terrain
    obstruction is not assessed. The returned loss is gaseous attenuation
    only; free-space loss and other P.619 mechanisms are separate components.
    """
    f = np.asarray(frequency_ghz, dtype=np.float64)
    if f.size == 0 or np.any(~np.isfinite(f)) or np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("P.619-6 overall frequency scope is 0.1..100 GHz")
    he, hs = float(earth_station_altitude_km), float(space_station_altitude_km)
    re = float(earth_radius_km)
    if not np.all(np.isfinite([he, hs, re])) or he < 0 or hs <= he or re <= 0:
        raise ValueError("require finite altitudes, 0 <= earth altitude < space altitude, and positive Earth radius")
    if direction not in {"earth_to_space", "space_to_earth"}:
        raise ValueError("direction must be 'earth_to_space' or 'space_to_earth'")

    bottom, delta, mid, dry, vapour, temp, n_layer = _profile_layers(
        profile_height_km_amsl, pressure_total_hpa, temperature_k,
        water_vapour_density_g_m3, he, hs, re)
    # P.619 equation (1) of P.676 Annex 1: layer-centre specific attenuation.
    # P.619-6 §2.3 states that gaseous attenuation can be ignored below
    # 1 GHz. Attachment C's line-by-line method is evaluated from 1 GHz.
    f_flat = f.reshape(-1)
    gamma_flat = np.zeros((f_flat.size, mid.size), dtype=np.float64)
    active = f_flat >= 1.0
    if np.any(active):
        gamma_flat[active] = np.asarray(
            gasattenuation(f_flat[active, None], dry, vapour, temp), dtype=np.float64)
    gamma = gamma_flat.reshape(f.shape + (mid.size,))
    r_lower = re + bottom
    r_upper = r_lower + delta
    r_earth = re + he
    # Refractive index at the Earth terminal is interpolated from the supplied
    # profile. It must be covered by the input profile; no surface extrapolation.
    z = np.asarray(profile_height_km_amsl, dtype=np.float64)
    pt = np.asarray(pressure_total_hpa, dtype=np.float64)
    tk = np.asarray(temperature_k, dtype=np.float64)
    rho = np.asarray(water_vapour_density_g_m3, dtype=np.float64)
    order = np.argsort(z)
    z, pt, tk, rho = z[order], pt[order], tk[order], rho[order]
    if he < z[0] or he > z[-1]:
        raise ValueError("atmospheric profile must cover the Earth-station altitude")
    pe = float(np.interp(he, z, pt)); te = float(np.interp(he, z, tk)); reho = float(np.interp(he, z, rho))
    ee = reho * te / 216.7
    ne = float(radio_refractive_index(pe - ee, ee, te))

    incident_elevation = None
    virtual_terminal_altitude = None
    if direction == "earth_to_space":
        if earth_elevation_deg is None:
            raise ValueError("earth_elevation_deg is required for earth_to_space")
        phi_e = float(earth_elevation_deg)
        if not np.isfinite(phi_e) or not (-90.0 <= phi_e <= 90.0):
            raise ValueError("earth_elevation_deg must be within [-90, 90]")
        ns = 1.0
        if phi_e >= 0.0:
            invariant = ne * r_earth * np.cos(np.deg2rad(phi_e))
            radicand_lower = r_lower**2 - (invariant / n_layer)**2
            radicand_upper = r_upper**2 - (invariant / n_layer)**2
            tol = 1e-10 * np.maximum(r_upper**2, 1.0)
            if np.any(radicand_lower < -tol) or np.any(radicand_upper < -tol):
                raise ValueError("ray is not real through all atmospheric layers; check elevation and refractivity profile")
            path = np.sqrt(np.maximum(radicand_upper, 0.0)) - np.sqrt(np.maximum(radicand_lower, 0.0))
            cos_phi_s = invariant / ((re + hs) * ns)
            if cos_phi_s > 1.0 + 1e-10:
                raise ValueError("Earth-space ray does not reach the requested space-station altitude")
            incident_elevation = float(np.rad2deg(np.arccos(np.clip(cos_phi_s, -1.0, 1.0))))
        else:
            # P.619-6 Attachment C Case 2, equations (44)-(47): locate the
            # tangent altitude Hmin, then integrate the Earth->Hmin and
            # Hmin->space legs. The Newton iteration is performed on
            # (R+h)n(h) - (R+He)n(He)cos(phi_e) = 0.
            order = np.argsort(z)
            zp, pp, tp, rhop = z[order], pt[order], tk[order], rho[order]
            if np.any(np.diff(zp) <= 0) or not all(np.all(np.isfinite(a)) for a in (zp, pp, tp, rhop)):
                raise ValueError("atmospheric profile heights must be finite and unique")
            ep = rhop * tp / 216.7
            if np.any(ep > pp):
                raise ValueError("water-vapour partial pressure exceeds total pressure")
            np_profile = radio_refractive_index(pp - ep, ep, tp)
            dn_dh = np.gradient(np_profile, zp, edge_order=2 if zp.size >= 3 else 1)
            target = r_earth * ne * np.cos(np.deg2rad(phi_e))
            hmin = he
            converged = False
            for _ in range(100):
                if hmin < zp[0]:
                    if hmin < 0.0:
                        raise ValueError("P.619 virtual-terminal altitude is below sea level; terrain-aware geometry is required")
                    raise ValueError("atmospheric profile does not cover the P.619 virtual-terminal altitude")
                if hmin > zp[-1]:
                    raise ValueError("atmospheric profile does not cover the P.619 virtual-terminal altitude")
                nmin = float(np.interp(hmin, zp, np_profile))
                dnmin = float(np.interp(hmin, zp, dn_dh))
                denominator = nmin + (re + hmin) * dnmin
                if not np.isfinite(denominator) or abs(denominator) < 1e-12:
                    raise ValueError("P.619 virtual-terminal iteration has a singular derivative")
                next_h = hmin - ((re + hmin) * nmin - target) / denominator
                if not np.isfinite(next_h):
                    raise ValueError("P.619 virtual-terminal iteration diverged")
                if abs(next_h - hmin) <= abs(next_h + hmin) * 1e-9:
                    hmin = next_h
                    converged = True
                    break
                hmin = next_h
            if not converged:
                raise ValueError("P.619 virtual-terminal iteration did not converge")
            if hmin < 0.0 or hmin >= he:
                raise ValueError("P.619 virtual-terminal altitude is below sea level or not below the Earth station; terrain-aware geometry is required")
            virtual_terminal_altitude = float(hmin)
            top = min(hs, ATMOSPHERE_TOP_KM)
            if zp[0] > hmin:
                raise ValueError("atmospheric profile must cover the virtual-terminal altitude")

            # Rebuild the P.676 layer grid from Hmin and split exactly at He.
            _, _, base_mid = p676_layer_grid(station_altitude_km=hmin, top_altitude_km=top)
            base_bottom, base_delta, _ = p676_layer_grid(station_altitude_km=hmin, top_altitude_km=top)
            edges = np.concatenate((base_bottom, [top, he]))
            edges = np.unique(edges[(edges >= hmin) & (edges <= top)])
            edges.sort()
            if edges[0] != hmin:
                edges = np.insert(edges, 0, hmin)
            if edges[-1] != top:
                edges = np.append(edges, top)
            bottom = edges[:-1]
            delta = np.diff(edges)
            mid = bottom + 0.5 * delta
            pt_l, temp_l, rho_l = _profile_on_layers(zp, pp, tp, rhop, mid)
            vapour_l = rho_l * temp_l / 216.7
            dry_l = pt_l - vapour_l
            if np.any(dry_l < 0):
                raise ValueError("water-vapour partial pressure exceeds total pressure")
            n_layer = radio_refractive_index(dry_l, vapour_l, temp_l)
            gamma_flat = np.zeros((f_flat.size, mid.size), dtype=np.float64)
            if np.any(active):
                gamma_flat[active] = np.asarray(gasattenuation(f_flat[active, None], dry_l, vapour_l, temp_l), dtype=np.float64)
            gamma = gamma_flat.reshape(f.shape + (mid.size,))
            r_lower = re + bottom
            r_upper = r_lower + delta
            b = (re + hmin) * nmin
            # Equation (40) uses n_n at the lower boundary of each layer.
            # Using midpoint n here can make the tangent-layer radicand
            # spuriously negative in a normally decreasing refractivity profile.
            pt_b = np.interp(bottom, zp, pp)
            temp_b = np.interp(bottom, zp, tp)
            rho_b = np.interp(bottom, zp, rhop)
            vapour_b = rho_b * temp_b / 216.7
            n_boundary = radio_refractive_index(pt_b - vapour_b, vapour_b, temp_b)
            radicand_lower = r_lower**2 - (b / n_boundary)**2
            radicand_upper = r_upper**2 - (b / n_boundary)**2
            tol = 1e-10 * np.maximum(r_upper**2, 1.0)
            if np.any(radicand_lower < -tol) or np.any(radicand_upper < -tol):
                raise ValueError("virtual-terminal ray is not real through all atmospheric layers")
            path = np.sqrt(np.maximum(radicand_upper, 0.0)) - np.sqrt(np.maximum(radicand_lower, 0.0))
            # The Hmin->He segment is traversed twice (down and back up);
            # Hmin->space is traversed once. He is an exact layer boundary.
            path = np.where(bottom < he - 1e-10, 2.0 * path, path)
            invariant = target
            cos_phi_s = invariant / ((re + hs) * ns)
            if cos_phi_s > 1.0 + 1e-10:
                raise ValueError("virtual-terminal ray does not reach the requested space-station altitude")
            incident_elevation = float(np.rad2deg(np.arccos(np.clip(cos_phi_s, -1.0, 1.0))))
            # Replace profile diagnostics with the virtual-terminal grid.
            ducted = False
        if space_beamwidth_deg is not None:
            if space_elevation_deg is None or float(space_beamwidth_deg) <= 0:
                raise ValueError("space_elevation_deg and positive space_beamwidth_deg are required together")
            if abs(incident_elevation - float(space_elevation_deg)) > float(space_beamwidth_deg) / 2:
                raise ValueError("refracted incident ray falls outside the space-station half-power beamwidth")
    else:
        if space_elevation_deg is None:
            raise ValueError("space_elevation_deg is required for space_to_earth")
        phi_s = float(space_elevation_deg)
        if not np.isfinite(phi_s) or not (-90.0 <= phi_s <= 0.0):
            raise ValueError("space_elevation_deg must follow P.619 descending convention [-90, 0]")
        ns = 1.0
        invariant = ns * (re + hs) * np.cos(np.deg2rad(phi_s))
        radicand_lower = r_lower**2 - (invariant / n_layer)**2
        radicand_upper = r_upper**2 - (invariant / n_layer)**2
        tol = 1e-10 * np.maximum(r_upper**2, 1.0)
        if np.any(radicand_lower < -tol) or np.any(radicand_upper < -tol):
            raise ValueError("descending ray is ducted or does not intersect the atmospheric layers")
        path = np.sqrt(np.maximum(radicand_upper, 0.0)) - np.sqrt(np.maximum(radicand_lower, 0.0))
        # P.619 eq. (35): elevation at the Earth terminal.
        cos_phi_e = ((re + hs) * ns / (r_earth * ne)) * np.cos(np.deg2rad(phi_s))
        if cos_phi_e > 1.0 + 1e-10:
            raise ValueError("descending ray does not intersect the Earth-station altitude")
        incident_elevation = float(np.rad2deg(np.arccos(np.clip(cos_phi_e, -1.0, 1.0))))
        if earth_beamwidth_deg is not None:
            if earth_elevation_deg is None or float(earth_beamwidth_deg) <= 0:
                raise ValueError("earth_elevation_deg and positive earth_beamwidth_deg are required together")
            if abs(incident_elevation - float(earth_elevation_deg)) > float(earth_beamwidth_deg) / 2:
                raise ValueError("refracted incident ray falls outside the Earth-station half-power beamwidth")

    if np.any(path < 0) or np.any(~np.isfinite(path)):
        raise ValueError("computed P.619 layer path lengths are invalid")
    attenuation = np.sum(gamma * path, axis=-1)
    # The standard atmosphere has no ducting. For user-supplied arbitrary
    # profiles, the P.619 layer-boundary ducting test is applied explicitly.
    if direction == "space_to_earth":
        duct_metric = ((re + hs) * ns / (r_lower * n_layer)) * np.cos(np.deg2rad(phi_s))
        ducted = np.any(duct_metric >= 1.0 + 1e-10)
    elif phi_e >= 0.0:
        # P.619 equation (43): cos(phi_s) >= r_n n_n / (r_s n_s).
        duct_limit = (r_lower * n_layer) / ((re + hs) * ns)
        ducted = bool(np.any(np.cos(np.deg2rad(incident_elevation)) >= duct_limit + 1e-10))
    if ducted:
        raise ValueError("P.619 layer-boundary ducting condition detected; this implementation does not model ducted paths")

    result = PropagationResult(
        model="itu-r-p.619-6-attachment-c-gases", mode="deterministic", edition="6",
        attenuation_db=attenuation,
        components_db={"gaseous": attenuation},
        status="ok",
        validity={"frequency_ghz": [float(np.min(f)), float(np.max(f))],
                  "recommendation_scope_ghz": [0.1, 100.0],
                  "attachment_c_frequency_ghz": [1.0, 100.0],
                  "below_1_ghz_gas_attenuation": "ignored as directed by P.619-6 section 2.3",
                  "direction": direction, "negative_elevation_case": bool(direction == "earth_to_space" and earth_elevation_deg is not None and float(earth_elevation_deg) < 0.0),
                  "mechanisms_included": ["atmospheric_gases"]},
        provenance={"recommendation": "ITU-R P.619-6", "attachment": "C",
                    "equations": ([29, 30, 31, 32, 33, 34, 39, 40, 41, 42, 43]
                                  if not (direction == "earth_to_space" and earth_elevation_deg is not None and float(earth_elevation_deg) < 0.0)
                                  else [29, 39, 40, 44, 45, 46, 47]),
                    "gaseous_specific_attenuation": "ITU-R P.676 line-by-line",
                    "refractivity": "ITU-R P.453-14 equation 2"},
        diagnostics={"layer_bottom_km": bottom, "layer_thickness_km": delta,
                     "layer_midpoint_km": mid, "layer_path_length_km": path,
                     "specific_attenuation_db_km": gamma,
                     "refractive_index": n_layer,
                     "incident_elevation_deg": incident_elevation,
                     "virtual_terminal_altitude_km": virtual_terminal_altitude},
        warnings=("Gaseous attenuation only; free-space loss and other P.619 mechanisms are not included.",
                  "Negative Earth-elevation paths use the Attachment C virtual-terminal method and assume a spherically smooth Earth; terrain obstruction is not assessed."),
    )
    return P619GasPath(result, f, bottom, delta, mid, path, gamma, n_layer, incident_elevation)


def p619_clear_air_basic_transmission_loss(
    distance_km, frequency_ghz, profile_height_km_amsl,
    pressure_total_hpa, temperature_k, water_vapour_density_g_m3, **path_kwargs,
) -> PropagationResult:
    """P.619-6 single-entry clear-air basic loss with free-space and gas terms.

    This is a deliberately limited two-component result: P.619 equation (1)
    free-space basic transmission loss plus Attachment C gaseous attenuation.
    It is not the complete P.619 clear-air model because depolarization, beam
    spreading, scintillation and obstruction-related mechanisms are omitted.
    ``distance_km`` is the straight-line Earth-space endpoint distance from
    Attachment A geometry or an equivalent externally validated calculation.
    """
    d = np.asarray(distance_km, dtype=np.float64)
    f = np.asarray(frequency_ghz, dtype=np.float64)
    if d.size == 0 or np.any(~np.isfinite(d)) or np.any(d <= 0):
        raise ValueError("distance_km must contain finite positive values")
    if f.size == 0 or np.any(~np.isfinite(f)) or np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("P.619-6 overall frequency scope is 0.1..100 GHz")
    gas = p619_gaseous_attenuation(
        f, profile_height_km_amsl, pressure_total_hpa, temperature_k,
        water_vapour_density_g_m3, **path_kwargs)
    try:
        d_b, f_b, gas_b = np.broadcast_arrays(d, f, gas.result.attenuation_db)
    except ValueError as exc:
        raise ValueError("distance_km and frequency_ghz must be broadcast-compatible") from exc
    free_space = 92.45 + 20.0 * np.log10(f_b * d_b)
    total = free_space + gas_b
    return PropagationResult(
        model="itu-r-p.619-6-clear-air-basic-loss-partial", mode="deterministic", edition="6",
        attenuation_db=total,
        components_db={"free_space": free_space, "gaseous": gas_b},
        status="partial",
        validity={**dict(gas.result.validity), "distance_km": [float(np.min(d_b)), float(np.max(d_b))]},
        provenance={**dict(gas.result.provenance), "free_space": "ITU-R P.619-6 equation 1"},
        diagnostics={**dict(gas.result.diagnostics), "distance_km": d_b},
        warnings=gas.result.warnings + (
            "Partial P.619 basic loss: depolarization, beam spreading, scintillation, diffraction, clutter, building entry and precipitation scatter are not included.",),
    )



def p619_single_entry_clear_air_basic_transmission_loss(
    distance_km,
    frequency_ghz,
    gaseous_attenuation_db,
    free_space_elevation_deg,
    lower_station_altitude_km,
    *,
    depolarization_db=0.0,
    scintillation_db=0.0,
    ducting_diffraction_db=0.0,
    p1_percent: float | None = None,
    p2_percent: float | None = None,
) -> PropagationResult:
    """Compose P.619-6 equation (14) for one clear-air Earth-space path.

    This is the single-entry loss *composer*: gas attenuation is supplied by
    the caller (normally from :func:`p619_gaseous_attenuation` for the chosen
    ``p1`` weather percentile), and the signed scintillation quantile is
    supplied by :func:`p619_tropospheric_scintillation` for ``p2``.  The
    composer adds free-space loss, P.834 beam spreading, depolarization,
    scintillation and ducting-enhanced diffraction in equation (14).

    ``scintillation_db`` is signed: negative values are enhancements and
    positive values are fades.  It is retained in diagnostics rather than
    ``components_db`` because the shared result contract represents component
    path losses as non-negative quantities.  The total still includes its
    signed contribution.

    The three optional mechanism values default to zero, meaning explicitly
    that the caller has elected not to model that mechanism.  This is not a
    claim that the physical mechanism is always absent.  Clutter and building
    entry are excluded from single-entry equation (14).

    Beam spreading follows P.834-9 §5 for free-space elevation below 10° and
    is set to zero at/above 10°, outside the empirical equation's domain.
    """
    d, f, gas, theta, height, axp, ass, ldtb = np.broadcast_arrays(
        np.asarray(distance_km, dtype=np.float64),
        np.asarray(frequency_ghz, dtype=np.float64),
        np.asarray(gaseous_attenuation_db, dtype=np.float64),
        np.asarray(free_space_elevation_deg, dtype=np.float64),
        np.asarray(lower_station_altitude_km, dtype=np.float64),
        np.asarray(depolarization_db, dtype=np.float64),
        np.asarray(scintillation_db, dtype=np.float64),
        np.asarray(ducting_diffraction_db, dtype=np.float64),
    )
    arrays = (d, f, gas, theta, height, axp, ass, ldtb)
    if d.size == 0 or any(np.any(~np.isfinite(a)) for a in arrays):
        raise ValueError("all P.619 single-entry inputs must be finite and non-empty")
    if np.any(d <= 0.0):
        raise ValueError("distance_km must be positive")
    if np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("P.619-6 overall frequency scope is 0.1..100 GHz")
    if np.any(gas < 0.0) or np.any(axp < 0.0) or np.any(ldtb < 0.0):
        raise ValueError("gaseous, depolarization and diffraction losses must be non-negative")
    if np.any((theta < 0.0) | (theta > 90.0)):
        raise ValueError("free_space_elevation_deg must be within 0..90 degrees")
    if np.any(height < 0.0):
        raise ValueError("lower_station_altitude_km must be non-negative")
    if np.any((theta < 10.0) & (height > 5.0)):
        raise ValueError("P.834-9 beam spreading requires lower-station altitude <=5 km when elevation is below 10 degrees")
    for name, value in (("p1_percent", p1_percent), ("p2_percent", p2_percent)):
        if value is not None and (not np.isfinite(float(value)) or not 0.001 <= float(value) <= 99.999):
            raise ValueError(f"{name} must be within 0.001..99.999 percent")

    beam = np.zeros(theta.shape, dtype=np.float64)
    low = theta < 10.0
    if np.any(low):
        beam[low] = np.asarray(
            p619_beam_spreading_loss(theta[low], height[low]).attenuation_db,
            dtype=np.float64,
        )
    free_space = 92.45 + 20.0 * np.log10(f * d)
    total = free_space + axp + gas + beam + ass + ldtb
    if np.any(~np.isfinite(total)) or np.any(total <= 0.0):
        raise ValueError("composed P.619 basic transmission loss is not physically valid")

    return PropagationResult(
        model="itu-r-p.619-6-single-entry-clear-air-equation-14",
        mode="deterministic", edition="6", attenuation_db=total,
        components_db={"free_space": free_space, "depolarization": axp,
                       "gaseous": gas, "beam_spreading": beam,
                       "ducting_diffraction": ldtb},
        status="partial",
        validity={"frequency_ghz": [float(np.min(f)), float(np.max(f))],
                  "recommendation_scope_ghz": [0.1, 100.0],
                  "free_space_elevation_deg": [float(np.min(theta)), float(np.max(theta))],
                  "lower_station_altitude_km": [float(np.min(height)), float(np.max(height))],
                  "p1_percent": p1_percent, "p2_percent": p2_percent,
                  "equation": "P.619-6 Annex 1 equation (14)"},
        provenance={"recommendation": "ITU-R P.619-6", "section": "3.1",
                    "equations": [1, 14], "beam_spreading": "ITU-R P.834-9 section 5 equations (15)-(16)"},
        diagnostics={"distance_km": d, "frequency_ghz": f,
                     "scintillation_signed_db": ass,
                     "scintillation_included_in_total": True,
                     "omitted_mechanisms_assumed_zero": {
                         "depolarization": bool(np.all(axp == 0.0)),
                         "scintillation": bool(np.all(ass == 0.0)),
                         "ducting_diffraction": bool(np.all(ldtb == 0.0))}},
        warnings=(
            "Single-entry equation (14) composition. Gas attenuation and statistical quantiles must be supplied consistently for p1 and p2.",
            "A zero-valued optional mechanism means it was not modelled; it does not establish that the physical effect is absent.",
            "Scintillation is signed and may enhance the received signal; its signed value is recorded in diagnostics and included in total loss.",
            "Result remains partial: the caller is responsible for deriving gas, depolarization, scintillation and ducting-diffraction inputs with applicable models.",
        ),
    )

def p619_tropospheric_scintillation(
    frequency_ghz,
    free_space_elevation_deg: float,
    percentage_time,
    wet_refractivity_n_units: float,
    *,
    effective_antenna_diameter_m: float | None = None,
    antenna_gain_dbi: float | None = None,
) -> PropagationResult:
    """Predict P.619-6 Attachment D short-term tropospheric scintillation.

    ``percentage_time`` is the percentage of time for which the signed
    scintillation attenuation is not exceeded. Negative values represent
    enhancements and positive values represent fades. ``wet_refractivity``
    is the surface wet term Nwet in N-units, normally obtained from P.453.

    Supply either the effective antenna diameter in metres or the antenna
    gain (dBi) in the direction of the path. The latter is converted using
    P.619-6 equation (48). The model is a statistical single-path variability
    model, not a deterministic attenuation to apply independently to every
    frame or every member of an aggregate.
    """
    f, p = np.broadcast_arrays(np.asarray(frequency_ghz, dtype=np.float64),
                               np.asarray(percentage_time, dtype=np.float64))
    if f.size == 0 or np.any(~np.isfinite(f)) or np.any((f < 4.0) | (f > 100.0)):
        raise ValueError("P.619-6 tropospheric scintillation applicability is 4..100 GHz")
    if np.any(~np.isfinite(p)) or np.any((p < 0.001) | (p > 99.999)):
        raise ValueError("percentage_time must be within 0.001..99.999%")
    theta = float(free_space_elevation_deg)
    nwet = float(wet_refractivity_n_units)
    if not np.isfinite(theta) or not (5.0 <= theta <= 90.0):
        raise ValueError("P.619-6 tropospheric scintillation requires free-space elevation 5..90 degrees")
    if not np.isfinite(nwet) or nwet < 0.0:
        raise ValueError("wet_refractivity_n_units must be finite and non-negative")
    if (effective_antenna_diameter_m is None) == (antenna_gain_dbi is None):
        raise ValueError("supply exactly one of effective_antenna_diameter_m or antenna_gain_dbi")
    if antenna_gain_dbi is not None:
        gain = float(antenna_gain_dbi)
        if not np.isfinite(gain):
            raise ValueError("antenna_gain_dbi must be finite")
        deff = 0.3 * 10.0 ** (0.05 * gain) / (np.pi * f)
    else:
        deff = np.asarray(effective_antenna_diameter_m, dtype=np.float64)
        if np.any(~np.isfinite(deff)) or np.any(deff <= 0.0):
            raise ValueError("effective_antenna_diameter_m must be finite and positive")
        deff = np.broadcast_to(deff, f.shape)

    theta_rad = np.deg2rad(theta)
    h_l = 1000.0  # P.618-12 §2.4.1 / P.619 Attachment D
    path_length_m = 2.0 * h_l / (
        np.sqrt(np.sin(theta_rad) ** 2 + 2.35e-4) + np.sin(theta_rad))
    x = 1.22 * deff ** 2 * (f / path_length_m)
    sigma_ref = 3.6e-3 + 1.0e-4 * nwet
    g_argument = (3.86 * (x ** 2 + 1.0) ** (11.0 / 12.0)
                  * np.sin((11.0 / 6.0) * np.arctan2(1.0, x))
                  - 7.08 * x ** (5.0 / 6.0))
    g = np.where(x >= 7.0, 0.0, np.sqrt(np.maximum(g_argument, 0.0)))
    sigma = sigma_ref * f ** (7.0 / 12.0) * g / np.sin(theta_rad) ** 1.2

    log_p = np.log10(np.where(p <= 50.0, p, 100.0 - p))
    enhancement_factor = (2.672 - 1.258 * log_p - 0.0835 * log_p ** 2
                          - 0.0597 * log_p ** 3)
    fade_factor = (3.0 - 1.71 * log_p + 0.072 * log_p ** 2
                   - 0.061 * log_p ** 3)
    signed_attenuation = np.where(p <= 50.0,
                                  -sigma * enhancement_factor,
                                  sigma * fade_factor)
    # The common result contract represents statistical attenuation as a
    # non-negative exceedance curve. Keep the requested signed quantiles in
    # diagnostics (enhancements are negative), and expose the fade tail as a
    # conventional attenuation exceedance curve.
    fade_q = np.array([0.001, 0.01, 0.1, 1.0, 5.0, 10.0, 20.0, 30.0, 40.0, 49.999])
    fade_log_q = np.log10(fade_q)
    fade_factor_curve = (3.0 - 1.71 * fade_log_q + 0.072 * fade_log_q ** 2
                         - 0.061 * fade_log_q ** 3)
    # The curve uses the same sigma as the requested frequency batch.
    fade_curve = sigma[..., None] * fade_factor_curve
    return PropagationResult(
        model="itu-r-p.619-6-attachment-d-tropospheric-scintillation",
        mode="statistical", edition="6", attenuation_db=None,
        exceedance_curves={"tropospheric_scintillation_fades": ExceedanceCurve(
            probability_percent=fade_q, attenuation_db=fade_curve,
            statistic="short_term", component="tropospheric_scintillation")},
        status="ok",
        validity={"frequency_ghz": [float(np.min(f)), float(np.max(f))],
                  "recommendation_scope_ghz": [0.1, 100.0],
                  "mechanism_frequency_ghz": [4.0, 100.0],
                  "free_space_elevation_deg": theta,
                  "percentage_time": [float(np.min(p)), float(np.max(p))],
                  "percentage_time_supported": [0.001, 99.999]},
        provenance={"recommendation": "ITU-R P.619-6", "attachment": "D",
                    "equations": [48, 49, 50],
                    "scintillation_intensity": "ITU-R P.618-12 section 2.4.1",
                    "wet_refractivity": "ITU-R P.453"},
        diagnostics={"sigma_db": sigma, "sigma_reference_db": sigma_ref,
                     "effective_path_length_m": path_length_m,
                     "effective_antenna_diameter_m": deff,
                     "aperture_averaging_x": x,
                     "aperture_averaging_factor": g,
                     "enhancement_factor": enhancement_factor,
                     "fade_factor": fade_factor,
                     "requested_percentage_time": p,
                     "requested_signed_variability_db": signed_attenuation,
                     "wet_refractivity_n_units": nwet},
        warnings=("Signed statistical single-path scintillation variability; negative values are enhancements.",
                  "Do not apply independently to each signal in a multi-entry aggregate; scintillation tends to cancel between similar-strength entries."),
    )


def p619_beam_spreading_loss(
    free_space_elevation_deg,
    lower_station_altitude_km,
) -> PropagationResult:
    """Calculate Earth-space beam-spreading loss using P.834-9 §5.

    The empirical P.834-9 equations (15)-(16), referenced by P.619-6 §2.4.2,
    apply for free-space elevation ``theta_0 < 10 deg`` and lower-terminal
    altitude ``h <= 5 km``. The effect is stated to be insignificant above
    5 degrees elevation; the function nevertheless evaluates the published
    expression through its stated 10-degree angular limit rather than silently
    forcing it to zero. This is a non-ohmic loss and is independent of radio
    frequency.

    Inputs are broadcast together. Elevation is in degrees and altitude is
    kilometres above mean sea level.
    """
    theta, height = np.broadcast_arrays(
        np.asarray(free_space_elevation_deg, dtype=np.float64),
        np.asarray(lower_station_altitude_km, dtype=np.float64),
    )
    if theta.size == 0 or np.any(~np.isfinite(theta)) or np.any(~np.isfinite(height)):
        raise ValueError("elevation and lower-station altitude must be finite and non-empty")
    if np.any((theta < 0.0) | (theta >= 10.0)):
        raise ValueError("P.834-9 beam-spreading equation requires 0 <= free-space elevation < 10 degrees")
    if np.any((height < 0.0) | (height > 5.0)):
        raise ValueError("P.834-9 beam-spreading equation requires lower-station altitude 0..5 km AMSL")

    numerator = (
        0.5411 + 0.07446 * theta
        + height * (0.06272 + 0.0276 * theta)
        + height**2 * 0.008288
    )
    denominator = (
        1.728 + 0.5411 * theta + 0.03723 * theta**2
        + height * (0.1815 + 0.06272 * theta + 0.01380 * theta**2)
        + height**2 * (0.01727 + 0.008288 * theta)
    )
    beam_factor = 1.0 - numerator / denominator**2
    if np.any(~np.isfinite(beam_factor)) or np.any((beam_factor <= 0.0) | (beam_factor > 1.0)):
        raise ValueError("P.834-9 beam-spreading factor is outside its physical range")
    loss = -10.0 * np.log10(beam_factor)
    return PropagationResult(
        model="itu-r-p.619-6-beam-spreading-p.834-9", mode="deterministic",
        edition="6", attenuation_db=loss,
        components_db={"beam_spreading": loss}, status="ok",
        validity={"free_space_elevation_deg": [float(np.min(theta)), float(np.max(theta))],
                  "lower_station_altitude_km_amsl": [float(np.min(height)), float(np.max(height))],
                  "equation_domain_elevation_deg": [0.0, 10.0],
                  "equation_domain_altitude_km": [0.0, 5.0],
                  "effect_insignificant_above_elevation_deg": 5.0},
        provenance={"recommendation": "ITU-R P.619-6", "section": "2.4.2",
                    "method": "ITU-R P.834-9 section 5", "equations": [15, 16]},
        diagnostics={"beam_spreading_factor": beam_factor,
                     "free_space_elevation_deg": theta,
                     "lower_station_altitude_km": height},
        warnings=("Empirical beam-spreading expression; P.834-9 states the effect is insignificant above 5 degrees elevation.",
                  "Do not add this loss to another model that already includes P.834 beam spreading."),
    )
