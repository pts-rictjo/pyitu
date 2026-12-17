"""Selected ITU-R P.526-16 isolated-obstacle diffraction methods.

Distances are metres unless a parameter name explicitly carries ``_km``.
Heights are signed metres relative to the relevant direct/sub-path ray.
"""
from __future__ import annotations

import numpy as np

from .results import PropagationResult, TerrainDiffractionResult


def _knife_edge_j(v):
    v = np.asarray(v, dtype=np.float64)
    ve = np.maximum(v, -0.78)
    j = 6.9 + 20.0 * np.log10(np.sqrt((ve - 0.1) ** 2 + 1.0) + ve - 0.1)
    return np.where(v <= -0.78, 0.0, np.maximum(j, 0.0))


def p526_single_rounded_obstacle_diffraction_loss(
    obstacle_height_m, distance_tx_km, distance_rx_km, frequency_ghz,
    radius_m,
) -> TerrainDiffractionResult:
    """P.526-16 Annex 1 §4.2 single rounded obstacle, equations (31)-(36).

    ``obstacle_height_m`` is the positive vertex height above the direct ray;
    both distances are measured to that vertex. Radius is the fitted apex
    radius of curvature. Inputs broadcast in the usual NumPy manner.
    """
    h, d1, d2, f, radius = np.broadcast_arrays(
        np.asarray(obstacle_height_m, dtype=np.float64),
        np.asarray(distance_tx_km, dtype=np.float64),
        np.asarray(distance_rx_km, dtype=np.float64),
        np.asarray(frequency_ghz, dtype=np.float64),
        np.asarray(radius_m, dtype=np.float64),
    )
    if any(np.any(~np.isfinite(x)) for x in (h, d1, d2, f, radius)):
        raise ValueError("rounded-obstacle inputs must be finite")
    if np.any(h < 0) or np.any(d1 <= 0) or np.any(d2 <= 0) or np.any(radius <= 0):
        raise ValueError("obstacle height must be >=0; distances and radius must be >0")
    if np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("frequency must be within the P.619/P.526 supported 0.1..100 GHz envelope")
    wavelength = 0.299792458 / f  # metres
    d1m, d2m = d1 * 1000.0, d2 * 1000.0
    v = h * np.sqrt(2.0 * (d1m + d2m) / (wavelength * d1m * d2m))
    m = radius * ((d1m + d2m) / (d1m * d2m)) / ((np.pi * radius / wavelength) ** (1.0 / 3.0))
    n = h * (np.pi * radius / wavelength) ** (2.0 / 3.0) / radius
    mn = m * n
    t_low = 7.2*np.sqrt(m) - (2.0 - 12.5*n)*m + 3.6*m**1.5 - 0.8*m**2
    t_high = (-6.0 - 20.0*np.log10(np.maximum(mn, 1e-300)) + 7.2*np.sqrt(m)
              - (2.0 - 17.0*n)*m + 3.6*m**1.5 - 0.8*m**2)
    t = np.where(mn <= 4.0, t_low, t_high)
    j = _knife_edge_j(v)
    loss = np.maximum(j + t, 0.0)
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-single-rounded-obstacle", mode="deterministic", edition="16",
        attenuation_db=loss, components_db={"knife_edge_equivalent": j, "curvature_correction": t},
        status="partial", mechanism="isolated_rounded_obstacle", frequency_ghz=f,
        geometry={"obstacle_height_m": h, "distance_tx_km": d1, "distance_rx_km": d2, "radius_m": radius},
        applicability={"recommendation": "ITU-R P.526-16", "section": "4.2", "equations": [31, 32, 33, 34, 35, 36],
                       "frequency_range_ghz": [0.1, 100.0], "isolated_obstacle_assumption": True},
        provenance={"recommendation": "ITU-R P.526-16", "section": "Annex 1 §4.2", "equations": [31, 32, 33, 34, 35, 36]},
        diagnostics={"diffraction_parameter_v": v, "m": m, "n": n, "mn": mn,
                     "knife_edge_loss_db": j, "curvature_correction_db": t},
        warnings=("The obstacle must be isolated: surrounding terrain should clear at least 0.6 of the first Fresnel radius and terminal/obstacle penumbra regions should not overlap.",
                  "Radius is the apex curvature fitted over a vertical extent of order the local first Fresnel radius; it is not a plan-view building radius."),
    )


def p526_double_isolated_edges_diffraction_loss(
    height_edge1_m, height_edge2_m, distance_a_km, distance_b_km,
    distance_c_km, frequency_ghz,
) -> TerrainDiffractionResult:
    """P.526-16 Annex 1 §4.3 two similar isolated knife edges, eqs. (39)-(40).

    Heights are measured above the overall Tx-Rx direct ray. The function
    constructs the two successive sub-path heights. P.526 states that the
    correction is valid when *both* individual edge losses exceed about 15 dB;
    inputs outside that regime are rejected rather than extrapolated.
    """
    h1, h2, a, b, c, f = np.broadcast_arrays(*[
        np.asarray(v, dtype=np.float64) for v in
        (height_edge1_m, height_edge2_m, distance_a_km, distance_b_km, distance_c_km, frequency_ghz)
    ])
    if any(np.any(~np.isfinite(x)) for x in (h1, h2, a, b, c, f)):
        raise ValueError("double-edge inputs must be finite")
    if np.any(h1 <= 0) or np.any(h2 <= 0) or np.any(a <= 0) or np.any(b <= 0) or np.any(c <= 0):
        raise ValueError("edge heights and all three path sections must be positive")
    if np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("frequency must be within 0.1..100 GHz")
    total = a + b + c
    h1p = h1 - h2 * a / (a + b)
    h2p = h2 - h1 * c / (b + c)
    wavelength_m = 0.299792458 / f
    # P.526 eq. (33) practical form: h metres, distances km, lambda metres.
    v1 = 0.0316 * h1p * np.sqrt(2.0 * (a + b) / (wavelength_m * a * b))
    v2 = 0.0316 * h2p * np.sqrt(2.0 * (b + c) / (wavelength_m * b * c))
    l1, l2 = _knife_edge_j(v1), _knife_edge_j(v2)
    if np.any(l1 <= 15.0) or np.any(l2 <= 15.0):
        raise ValueError("P.526-16 eqs. (39)-(40) require both sequential edge losses to exceed about 15 dB")
    correction = 10.0 * np.log10(((a+b)*(b+c)) / (b*total))
    loss = l1 + l2 + correction
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-double-isolated-edges", mode="deterministic", edition="16",
        attenuation_db=loss, components_db={"edge_1": l1, "edge_2": l2, "separation_correction": correction},
        status="partial", mechanism="double_isolated_edges", frequency_ghz=f,
        geometry={"height_edge1_m": h1, "height_edge2_m": h2, "distance_a_km": a, "distance_b_km": b, "distance_c_km": c,
                  "successive_height_edge1_m": h1p, "successive_height_edge2_m": h2p},
        applicability={"recommendation": "ITU-R P.526-16", "section": "4.3", "equations": [31, 39, 40],
                       "validity_condition": "both sequential knife-edge losses > approximately 15 dB"},
        provenance={"recommendation": "ITU-R P.526-16", "section": "Annex 1 §4.3", "equations": [31, 39, 40]},
        diagnostics={"v_edge1": v1, "v_edge2": v2, "edge1_loss_db": l1, "edge2_loss_db": l2,
                     "separation_correction_db": correction},
        warnings=("This is the similar-strength double-edge formulation. For a strongly predominant edge use the alternative §4.3 construction (equations 41-43), not this function.",
                  "The isolated-edge assumptions in P.526 §2.5 must be checked against the surrounding profile."),
    )


def p526_multiple_cylinder_diffraction_loss(
    height_m, radius_m, distance_left_m, distance_right_m,
    frequency_ghz, subpath_losses_db,
) -> TerrainDiffractionResult:
    """P.526-16 §4.4 cascaded-cylinder loss from already fitted cylinders.

    The final axis contains N cylinders in path order. ``subpath_losses_db``
    contains N+1 losses: Tx-to-first-cylinder followed by each cylinder-to-next
    (and final-cylinder-to-Rx) LoS subsection, as calculated with Attachment 2.
    Cylinder fitting from a raw profile (Attachment 1) is deliberately a
    separate preprocessing step; no terrain-string extraction is guessed here.
    """
    h, r, s1, s2, f = np.broadcast_arrays(*[
        np.asarray(v, dtype=np.float64) for v in (height_m, radius_m, distance_left_m, distance_right_m, frequency_ghz)
    ])
    sub = np.asarray(subpath_losses_db, dtype=np.float64)
    if h.ndim < 1 or h.shape[-1] < 1:
        raise ValueError("at least one cylinder is required on the final axis")
    if sub.shape != h.shape[:-1] + (h.shape[-1] + 1,):
        raise ValueError("subpath_losses_db must have N+1 values on its final axis")
    if any(np.any(~np.isfinite(v)) for v in (h, r, s1, s2, f, sub)):
        raise ValueError("cylinder and sub-path inputs must be finite")
    if np.any(h < 0) or np.any(r <= 0) or np.any(s1 <= 0) or np.any(s2 <= 0):
        raise ValueError("cylinder heights must be >=0; radii and adjacent distances must be >0")
    if np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("frequency must be within 0.1..100 GHz")
    if np.any(sub < 0):
        raise ValueError("sub-path diffraction losses must be non-negative; disable negative sub-path enhancements explicitly upstream")
    wavelength = 0.299792458 / f
    d1, d2 = s1, s2
    v = h * np.sqrt(2.0 * (d1+d2) / (wavelength*d1*d2))
    m = r*((d1+d2)/(d1*d2))/((np.pi*r/wavelength)**(1.0/3.0))
    n = h*(np.pi*r/wavelength)**(2.0/3.0)/r
    mn = m*n
    t0 = 7.2*np.sqrt(m) - (2.0-12.5*n)*m + 3.6*m**1.5 - 0.8*m**2
    t1 = -6.0-20.0*np.log10(np.maximum(mn,1e-300))+7.2*np.sqrt(m)-(2.0-17.0*n)*m+3.6*m**1.5-0.8*m**2
    cylinder_loss = _knife_edge_j(v) + np.where(mn <= 4.0, t0, t1)
    cylinder_loss = np.maximum(cylinder_loss, 0.0)
    # P.526 eqs. (46)-(48); all terms are positive geometric distances.
    s1_first = s1[..., 0]
    pa = s1_first * np.prod(s2, axis=-1) * (s1_first + np.sum(s2, axis=-1))
    pb = s1_first * s2[..., -1] * np.prod(s1+s2, axis=-1)
    cn = np.sqrt(pa/pb)
    correction_db = -20.0*np.log10(cn)
    sub_total = np.sum(sub, axis=-1)
    loss = np.maximum(np.sum(cylinder_loss, axis=-1) + sub_total + correction_db, 0.0)
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-multiple-isolated-cylinders", mode="deterministic", edition="16",
        attenuation_db=loss, components_db={"cylinder_diffraction": np.sum(cylinder_loss, axis=-1),
                                             "subpath_diffraction": sub_total},
        status="partial", mechanism="multiple_isolated_cylinders", frequency_ghz=f,
        geometry={"height_m": h, "radius_m": r, "distance_left_m": s1, "distance_right_m": s2,
                  "subpath_losses_db": sub},
        applicability={"recommendation": "ITU-R P.526-16", "section": "4.4", "equations": [31, 32, 34, 35, 36, 45, 46, 47, 48],
                       "cylinder_fitting": "caller supplies Attachment-1 fitted cylinder parameters",
                       "subpath_method": "caller supplies Attachment-2 subpath losses"},
        provenance={"recommendation": "ITU-R P.526-16", "section": "Annex 1 §4.4", "equations": [31, 32, 34, 35, 36, 45, 46, 47, 48]},
        diagnostics={"cylinder_v": v, "cylinder_m": m, "cylinder_n": n, "cylinder_loss_db": cylinder_loss,
                     "correction_factor_cn": cn, "correction_db": correction_db,
                     "subpath_loss_count": h.shape[-1]+1},
        warnings=("This evaluates the cascaded-cylinder equation after obstacle fitting. It does not automatically identify terrain string points or fit cylinders from a DEM profile.",
                  "Cylinder fitting is based on P.526 Attachment 1 and sub-path losses on Attachment 2; their quality remains the caller's responsibility."),
    )


def as_terrain_diffraction_result(
    result: PropagationResult, *, mechanism: str, frequency_ghz,
    geometry=None, data_quality=None, applicability=None,
) -> TerrainDiffractionResult:
    """Adapt any pyitu PropagationResult to the versioned satellitic contract."""
    if not isinstance(result, PropagationResult):
        raise TypeError("result must be a PropagationResult")
    return TerrainDiffractionResult(
        model=result.model, mode=result.mode, edition=result.edition,
        attenuation_db=result.attenuation_db, components_db=result.components_db,
        exceedance_curves=result.exceedance_curves, status=result.status,
        validity=result.validity, provenance=result.provenance, diagnostics=result.diagnostics,
        warnings=result.warnings, mechanism=mechanism, frequency_ghz=frequency_ghz,
        geometry={} if geometry is None else geometry,
        data_quality={} if data_quality is None else data_quality,
        applicability={} if applicability is None else applicability,
    )


def p526_subpath_diffraction_loss(
    profile_distance_km, profile_height_m_amsl, frequency_ghz,
    *, effective_earth_radius_km: float = 8500.0,
) -> TerrainDiffractionResult:
    """P.526-16 Attachment 2 equations (124)-(129) for one LoS subsection.

    The first and last samples are the subsection endpoints (terminal or
    cylinder contact points); endpoint heights are their path-reference
    heights AMSL. Interior profile samples are terrain AMSL. This implements
    the Attachment-2 end-slope trimming and minimum normalized-clearance
    selection. Distances need not be uniformly spaced.
    """
    d, h = np.broadcast_arrays(np.asarray(profile_distance_km, dtype=np.float64),
                               np.asarray(profile_height_m_amsl, dtype=np.float64))
    if d.ndim != 1 or d.size < 2 or np.any(~np.isfinite(d)) or np.any(~np.isfinite(h)):
        raise ValueError("sub-path profile must be finite 1-D arrays with at least two samples")
    if abs(d[0]) > 1e-9 or np.any(np.diff(d) <= 0):
        raise ValueError("sub-path distances must start at zero and increase strictly")
    f, ae = float(frequency_ghz), float(effective_earth_radius_km)
    if not np.isfinite(f) or not 0.1 <= f <= 100.0:
        raise ValueError("frequency must be within 0.1..100 GHz")
    if not np.isfinite(ae) or ae <= 0:
        raise ValueError("effective_earth_radius_km must be positive")
    n = d.size
    p = 1
    while p < n-1 and h[p] > h[p+1]:
        p += 1
    q = n-2
    while q > 0 and h[q] > h[q-1]:
        q -= 1
    if p >= q:
        cf = None
        v = None
        loss = 0.0
        idx = -1
        clearance = np.array([], dtype=np.float64)
    else:
        total_m = d[-1]*1000.0
        di = d[p:q+1]*1000.0
        div = total_m-di
        duv = total_m
        hu, hv = h[0], h[-1]
        ray = (hu*div + hv*di)/duv
        terrain_curved = h[p:q+1] + di*div/(2.0*ae*1000.0)
        hz = ray-terrain_curved
        wavelength = 0.299792458/f
        fresnel = np.sqrt(wavelength*di*div/duv)
        clearance = hz/fresnel
        local = int(np.argmin(clearance))
        cf = float(clearance[local])
        v = -cf*np.sqrt(2.0)
        loss = float(_knife_edge_j(v))
        idx = p+local
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-subpath-diffraction", mode="deterministic", edition="16",
        attenuation_db=loss, components_db={"subpath_diffraction": loss}, status="partial",
        mechanism="inter_obstacle_subpath", frequency_ghz=f,
        geometry={"profile_distance_km": d, "profile_height_m_amsl": h,
                  "effective_earth_radius_km": ae},
        applicability={"recommendation": "ITU-R P.526-16", "attachment": "2", "equations": [124,125,126,127,128,129]},
        provenance={"recommendation": "ITU-R P.526-16", "attachment": "2", "equations": [124,125,126,127,128,129]},
        diagnostics={"trimmed_start_index": p, "trimmed_end_index": q,
                     "normalized_clearance": clearance, "minimum_normalized_clearance": cf,
                     "diffraction_parameter_v": v, "dominant_profile_index": idx},
        warnings=("The supplied subsection must be a line-of-sight section between adjacent terminals/cylinder contact points.",
                  "Negative sub-path diffraction enhancement is retained by the Recommendation; this result envelope requires non-negative loss and therefore reports no negative enhancement."),
    )


def p526_double_isolated_edges_predominant_diffraction_loss(
    height_edge1_m, height_edge2_m, distance_a_km, distance_b_km,
    distance_c_km, frequency_ghz,
) -> TerrainDiffractionResult:
    """P.526-16 §4.3 predominant-edge construction, equations (31),(41)-(43).

    Both edge heights are above the overall Tx-Rx direct ray. The main edge is
    selected by the larger height/first-Fresnel-radius ratio. The second edge
    is then evaluated on the main-edge-to-terminal sub-path and corrected for
    mutual interaction using T_c. This is distinct from equations (39)-(40).
    """
    h1,h2,a,b,c,f = np.broadcast_arrays(*[
        np.asarray(v,dtype=np.float64) for v in
        (height_edge1_m,height_edge2_m,distance_a_km,distance_b_km,distance_c_km,frequency_ghz)
    ])
    if any(np.any(~np.isfinite(v)) for v in (h1,h2,a,b,c,f)):
        raise ValueError("double-edge inputs must be finite")
    if np.any(h1 <= 0) or np.any(h2 <= 0) or np.any(a <= 0) or np.any(b <= 0) or np.any(c <= 0):
        raise ValueError("edge heights and path sections must be positive")
    if np.any((f < 0.1) | (f > 100.0)):
        raise ValueError("frequency must be within 0.1..100 GHz")
    lam = 0.299792458/f
    total_km = a+b+c
    r1 = np.sqrt(lam*(a*1000.0)*((b+c)*1000.0)/(total_km*1000.0))
    r2 = np.sqrt(lam*((a+b)*1000.0)*(c*1000.0)/(total_km*1000.0))
    main1 = (h1/r1) >= (h2/r2)
    # Reverse the path when edge 2 is predominant, so the main edge is always first.
    am = np.where(main1,a,c)
    cm = np.where(main1,c,a)
    hm = np.where(main1,h1,h2)
    hs = np.where(main1,h2,h1)
    # Main-edge knife-edge path Tx -> main edge -> Rx.
    vm = hm*np.sqrt(2.0*((am+ b+cm)*1000.0)/(lam*(am*1000.0)*((b+cm)*1000.0)))
    lm = _knife_edge_j(vm)
    # Secondary edge above the line from main edge to receiver.
    hs_sub = hs - hm*cm/(b+cm)
    vs = hs_sub*np.sqrt(2.0*((b+cm)*1000.0)/(lam*(b*1000.0)*(cm*1000.0)))
    ls = _knife_edge_j(vs)
    # Equations (42a)-(42c), all distances and wavelength in metres.
    a_m,b_m,c_m = am*1000.0,b*1000.0,cm*1000.0
    total_m = a_m+b_m+c_m
    p = np.sqrt((2.0/lam)*(total_m/((b_m+c_m)*a_m)))*hm
    q = np.sqrt((2.0/lam)*(total_m/((a_m+b_m)*c_m)))*hs
    alpha = np.arctan(np.sqrt(b_m*total_m/(a_m*c_m)))
    ratio_power = np.exp(np.clip(2.0*p*np.log(np.maximum(q/p,1e-300)), -745.0, 700.0))
    tc = (12.0-20.0*np.log10(2.0/(1.0-alpha/np.pi)))*ratio_power
    loss = np.maximum(lm+ls-tc,0.0)
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-double-isolated-edges-predominant", mode="deterministic", edition="16",
        attenuation_db=loss, components_db={"main_edge":lm,"secondary_edge":ls},
        status="partial", mechanism="double_isolated_edges_predominant", frequency_ghz=f,
        geometry={"height_edge1_m":h1,"height_edge2_m":h2,"distance_a_km":a,"distance_b_km":b,"distance_c_km":c,
                  "main_edge_is_edge1":main1,"secondary_height_on_subpath_m":hs_sub},
        applicability={"recommendation":"ITU-R P.526-16","section":"4.3","equations":[31,41,42,43]},
        provenance={"recommendation":"ITU-R P.526-16","section":"Annex 1 §4.3 predominant-edge case","equations":[31,41,42,43]},
        diagnostics={"main_edge_v":vm,"secondary_edge_v":vs,"main_edge_loss_db":lm,"secondary_edge_loss_db":ls,
                     "p":p,"q":q,"alpha_rad":alpha,"interaction_correction_tc_db":tc,
                     "edge1_fresnel_radius_m":r1,"edge2_fresnel_radius_m":r2},
        warnings=("The predominant edge is selected using height divided by the first Fresnel radius. Validate the isolated-edge assumptions and the idealized two-edge geometry against the actual profile.",),
    )


def p526_profile_cylinder_diffraction_loss(
    profile_distance_km, profile_height_m_amsl, frequency_ghz,
    *, effective_earth_radius_km: float = 8500.0,
    terminal_ground_heights_m_amsl=None,
    grouping_spacing_m: float = 250.0,
) -> TerrainDiffractionResult:
    """P.526-16 §4.4 profile-to-cascaded-cylinder procedure.

    Performs the stretched-string extraction (eq. 44), groups consecutive
    string samples into obstacles using the Recommendation's <=250 m rule,
    fits cylinder geometry using Attachment 1 (eqs. 107-123), computes each
    LoS subsection with Attachment 2 (eqs. 124-129), and evaluates the §4.4
    cascade. End profile heights are terminal antenna AMSL heights. If an
    Attachment-1 p or q radius-fit sample is a terminal, supply the underlying
    terminal ground heights separately as ``terminal_ground_heights_m_amsl``.

    This is preprocessing/orchestration and intentionally uses Python loops
    over identified obstacles; the numerical per-obstacle calculations are
    vectorized by the lower-level cylinder calculator.
    """
    d_km = np.asarray(profile_distance_km, dtype=np.float64)
    h = np.asarray(profile_height_m_amsl, dtype=np.float64)
    f = float(frequency_ghz)
    ae_km = float(effective_earth_radius_km)
    group_m = float(grouping_spacing_m)
    if d_km.ndim != 1 or h.ndim != 1 or d_km.size != h.size or d_km.size < 3:
        raise ValueError("profile distance and height must be equal-length 1-D arrays with >=3 samples")
    if np.any(~np.isfinite(d_km)) or np.any(~np.isfinite(h)) or np.any(np.diff(d_km) <= 0) or abs(d_km[0]) > 1e-9:
        raise ValueError("profile must be finite, start at 0 km and have strictly increasing distances")
    if not np.isfinite(f) or not 0.1 <= f <= 100.0:
        raise ValueError("frequency must be within 0.1..100 GHz")
    if not np.isfinite(ae_km) or ae_km <= 0 or not np.isfinite(group_m) or group_m <= 0:
        raise ValueError("effective Earth radius and grouping spacing must be positive")
    ae_m = ae_km*1000.0
    d_m = d_km*1000.0
    n = d_m.size

    # P.526 Attachment-1 stretched string: select the greatest elevation
    # angle above the local horizontal from the current string point.
    string = [0]
    current = 0
    while current < n-1:
        delta = d_m[current+1:] - d_m[current]
        elev = (h[current+1:] - h[current])/delta - delta/(2.0*ae_m)
        nxt = current + 1 + int(np.argmax(elev))
        if nxt <= current:
            raise RuntimeError("stretched-string extraction did not advance")
        string.append(nxt)
        current = nxt
    if string[-1] != n-1:
        string.append(n-1)

    # Consecutive string points that are also adjacent profile samples and
    # within the grouping spacing form one multipoint obstruction.
    groups = []
    k = 1
    while k < len(string)-1:
        group = [string[k]]
        while (k+1 < len(string)-1 and string[k+1] == string[k]+1
               and (d_m[string[k+1]]-d_m[string[k]]) <= group_m):
            k += 1
            group.append(string[k])
        groups.append(group)
        k += 1

    if not groups:
        return TerrainDiffractionResult(
            model="itu-r-p.526-16-profile-multiple-cylinders", mode="deterministic", edition="16",
            attenuation_db=0.0, components_db={"cylinder_diffraction":0.0,"subpath_diffraction":0.0,
                                               "successive_cylinder_correction":0.0},
            status="ok", mechanism="multiple_isolated_cylinders", frequency_ghz=f,
            geometry={"profile_distance_km":d_km,"profile_height_m_amsl":h},
            applicability={"recommendation":"ITU-R P.526-16","section":"4.4","equations":[31,32,34,35,36,44,45,46,47,48,107,108,109,110,111,112,113,114,115,116,117,118,119,120,121,122,123,124,125,126,127,128,129]},
            provenance={"recommendation":"ITU-R P.526-16","section":"Annex 1 §4.4 and Attachments 1-2"},
            diagnostics={"stretched_string_indices":string,"obstacle_groups":[]},
            warnings=("No intermediate stretched-string obstruction was identified; diffraction from the extracted isolated-cylinder model is zero.",),
        )

    terminal_ground = None
    if terminal_ground_heights_m_amsl is not None:
        terminal_ground = np.asarray(terminal_ground_heights_m_amsl,dtype=np.float64)
        if terminal_ground.shape != (2,) or np.any(~np.isfinite(terminal_ground)):
            raise ValueError("terminal_ground_heights_m_amsl must contain finite (TX_ground, RX_ground) values")

    # First derive each obstacle's Attachment-1 w,x,y,z geometry and vertex.
    obstacle_records = []
    for gi, group in enumerate(groups):
        w = string[string.index(group[0])-1]
        z = string[string.index(group[-1])+1]
        x, y = group[0], group[-1]
        dwx, dyz, dwz, dxy = d_m[x]-d_m[w], d_m[z]-d_m[y], d_m[z]-d_m[w], d_m[y]-d_m[x]
        if min(dwx,dyz,dwz) <= 0:
            raise ValueError("invalid obstacle contact-point ordering")
        alpha_w = (h[x]-h[w])/dwx - dwx/(2.0*ae_m)
        alpha_z = (h[y]-h[z])/dyz - dyz/(2.0*ae_m)
        alpha_e = dwz/ae_m
        theta = alpha_w+alpha_z+alpha_e
        if x == y:
            dwv = dwx
            hv = h[x]
        else:
            if theta*ae_m >= dxy and abs(theta) > 1e-15:
                dwv = (((alpha_z+alpha_e/2.0)*dwz + h[z]-h[w])/theta)
            else:
                dwv = (dwx+(d_m[y]-d_m[w]))/2.0
            dwv = float(np.clip(dwv, 0.0, dwz))
            hv = dwv*alpha_w+h[w]+dwv**2/(2.0*ae_m)
        dvz = dwz-dwv
        h_cyl = hv + dwv*dvz/(2.0*ae_m) - (h[w]*dvz+h[z]*dwv)/dwz
        obstacle_records.append({"w":w,"x":x,"y":y,"z":z,"vertex_m":d_m[w]+dwv,
                                 "vertex_height_m":hv,"height_m":h_cyl,"d_wv_m":dwv,
                                 "d_vz_m":dvz,"theta_rad":theta,"alpha_w_rad":alpha_w,
                                 "alpha_z_rad":alpha_z,"alpha_e_rad":alpha_e})

    vertices = np.array([r["vertex_m"] for r in obstacle_records])
    all_vertices = np.concatenate(([d_m[0]],vertices,[d_m[-1]]))
    if np.any(np.diff(all_vertices) <= 0):
        raise ValueError("fitted obstacle vertices are not strictly ordered along the path")

    radii, s1_values, s2_values, heights = [], [], [], []
    for i, rec in enumerate(obstacle_records):
        s1 = all_vertices[i+1]-all_vertices[i]
        s2 = all_vertices[i+2]-all_vertices[i+1]
        pidx, qidx = rec["x"]-1, rec["y"]+1
        if pidx < 0 or qidx >= n:
            raise ValueError("obstacle radius fitting requires adjacent profile samples on both sides")
        hp = h[pidx]
        hq = h[qidx]
        if pidx == 0:
            if terminal_ground is None:
                raise ValueError("supply terminal_ground_heights_m_amsl when the radius-fit p sample is a terminal")
            hp = terminal_ground[0]
        if qidx == n-1:
            if terminal_ground is None:
                raise ValueError("supply terminal_ground_heights_m_amsl when the radius-fit q sample is a terminal")
            hq = terminal_ground[1]
        dpx = d_m[rec["x"]]-d_m[pidx]
        dyq = d_m[qidx]-d_m[rec["y"]]
        dpq = d_m[qidx]-d_m[pidx]
        if min(dpx,dyq,dpq,s1,s2) <= 0:
            raise ValueError("invalid adjacent profile/vertex spacing for cylinder fit")
        t = ((h[rec["x"]]-hp)/dpx + (h[rec["y"]]-hq)/dyq - dpq/ae_m)
        h_cyl = rec["height_m"]
        lam = 0.299792458/f
        nu = h_cyl*np.sqrt(2.0*(s1+s2)/(lam*s1*s2))
        if t <= 0 or nu <= 0:
            raise ValueError("profile does not define a positive rounded-cylinder curvature for an extracted obstruction")
        radius = (dpq/t)*(1.0-np.exp(-4.0*nu))**3
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError("cylinder radius fit produced a non-positive or non-finite value")
        heights.append(h_cyl); radii.append(radius); s1_values.append(s1); s2_values.append(s2)
        rec.update({"p":pidx,"q":qidx,"s1_m":s1,"s2_m":s2,"d_px_m":dpx,"d_yq_m":dyq,
                    "d_pq_m":dpq,"radius_fit_t":t,"diffraction_parameter_v":nu,"radius_m":radius})

    # Attachment-2 sub-paths: initial w-x segment, then each cylinder y-z.
    subpath_results = []
    first = obstacle_records[0]
    spans = [(first["w"],first["x"])] + [(r["y"],r["z"]) for r in obstacle_records]
    for u,v in spans:
        ds = d_km[u:v+1]-d_km[u]
        hs = h[u:v+1]
        if ds.size < 2:
            subloss = 0.0
        else:
            subresult = p526_subpath_diffraction_loss(ds,hs,f,effective_earth_radius_km=ae_km)
            subloss = float(subresult.attenuation_db)
        subpath_results.append(subloss)

    cascade = p526_multiple_cylinder_diffraction_loss(
        np.asarray(heights),np.asarray(radii),np.asarray(s1_values),np.asarray(s2_values),f,
        np.asarray(subpath_results))
    diag = dict(cascade.diagnostics)
    diag.update({"stretched_string_indices":string,"obstacle_groups":groups,
                 "fitted_obstacles":obstacle_records,"subpath_losses_db":subpath_results,
                 "effective_earth_radius_km":ae_km,"grouping_spacing_m":group_m})
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-profile-multiple-cylinders", mode="deterministic", edition="16",
        attenuation_db=cascade.attenuation_db, components_db=cascade.components_db,
        status="partial", mechanism="multiple_isolated_cylinders", frequency_ghz=f,
        geometry={"profile_distance_km":d_km,"profile_height_m_amsl":h,
                  "effective_earth_radius_km":ae_km,"fitted_cylinder_height_m":np.asarray(heights),
                  "fitted_cylinder_radius_m":np.asarray(radii),"distance_left_m":np.asarray(s1_values),
                  "distance_right_m":np.asarray(s2_values)},
        applicability={"recommendation":"ITU-R P.526-16","section":"4.4","attachments":[1,2],
                       "equations":[31,32,34,35,36,44,45,46,47,48,107,108,109,110,111,112,113,114,115,116,117,118,119,120,121,122,123,124,125,126,127,128,129]},
        provenance={"recommendation":"ITU-R P.526-16","section":"Annex 1 §4.4","attachments":[1,2]},
        diagnostics=diag,
        warnings=cascade.warnings+("Cylinder fitting and grouping are sensitive to DEM resolution and profile sampling; inspect the returned string points and fitted radii.",),
    )



def _p526_spherical_earth_first_residue_loss(
    distance_km, height1_m, height2_m, frequency_ghz, effective_earth_radius_km,
    *, polarization="horizontal", relative_permittivity=15.0, conductivity_s_m=0.005,
):
    """P.526-16 §3.1.1 first-residue approximation, returned as positive loss.

    This is the numerical smooth-Earth method used by §3.2.  The implementation
    rejects K>1, for which P.526 directs users to LFMF-SmoothEarth/P.368.
    """
    d_km, h1, h2, f, ae_km = np.broadcast_arrays(*[
        np.asarray(v, dtype=np.float64) for v in
        (distance_km, height1_m, height2_m, frequency_ghz, effective_earth_radius_km)
    ])
    if any(np.any(~np.isfinite(v)) for v in (d_km, h1, h2, f, ae_km)):
        raise ValueError("spherical-Earth inputs must be finite")
    if np.any(d_km <= 0) or np.any(h1 < 0) or np.any(h2 < 0) or np.any(h1+h2 <= 0):
        raise ValueError("distance and antenna heights must be positive (height individually may be zero)")
    if np.any(f < 0.01):
        raise ValueError("P.526-16 §3.2 requires frequency >= 10 MHz")
    if np.any(ae_km <= 0):
        raise ValueError("effective_earth_radius_km must be positive")
    pol = str(polarization).lower()
    if pol not in ("horizontal", "vertical"):
        raise ValueError("polarization must be 'horizontal' or 'vertical'")
    eps, sigma = float(relative_permittivity), float(conductivity_s_m)
    if not np.isfinite(eps) or eps <= 0 or not np.isfinite(sigma) or sigma < 0:
        raise ValueError("relative_permittivity must be >0 and conductivity_s_m >=0")

    fm = f * 1000.0
    kh = 0.36 * (ae_km * fm) ** (-1.0/3.0) * (
        (eps-1.0)**2 + (18000.0*sigma/fm)**2
    ) ** (-0.25)
    if pol == "horizontal":
        k = kh
    else:
        k = kh * np.sqrt(eps**2 + (18000.0*sigma/fm)**2)
    if np.any(k > 1.0):
        raise ValueError("P.526 §3.1.1 first-residue method is not valid for K>1; use ITU-R P.368 LFMF-SmoothEarth")
    beta_from_k = (1.0 + 1.6*k**2 + 0.67*k**4) / (1.0 + 4.5*k**2 + 1.53*k**4)
    beta = np.ones_like(k) if pol == "horizontal" else np.where(k < 0.001, 1.0, beta_from_k)
    x = 2.188 * beta * fm**(1.0/3.0) * ae_km**(-2.0/3.0) * d_km
    y1 = 9.575e-3 * beta * fm**(2.0/3.0) * ae_km**(-1.0/3.0) * h1
    y2 = 9.575e-3 * beta * fm**(2.0/3.0) * ae_km**(-1.0/3.0) * h2
    fx = np.where(x >= 1.6, 11.0 + 10.0*np.log10(np.maximum(x, 1e-300)) - 17.6*x,
                  -20.0*np.log10(np.maximum(x, 1e-300)) - 5.6488*x**1.425)

    def height_gain(y):
        b = beta*y
        g = np.where(b > 2.0,
                     17.6*np.sqrt(np.maximum(b-1.1, 0.0)) - 5.0*np.log10(np.maximum(b-1.1, 1e-300)) - 8.0,
                     20.0*np.log10(np.maximum(b + 0.1*b**3, 1e-300)))
        return np.maximum(g, 2.0 + 20.0*np.log10(np.maximum(k, 1e-300)))

    field_relative_db = fx + height_gain(y1) + height_gain(y2)

    def delta_term(y):
        by = np.maximum(beta*y, 1e-300)
        delta_zero = 0.5*(1.0 + np.tanh((0.5*np.log10(by)-0.255)/0.3))
        delta_infinite = 0.5*(1.0 + np.tanh((0.5*np.log10(by)+0.255)/0.25))
        return delta_zero + 1.779*(1.0-beta)*(delta_infinite-delta_zero)

    delta1, delta2 = delta_term(y1), delta_term(y2)
    x_limit = 1.096 - 1.280*(1.0-beta)
    x_minimum = x_limit + np.sqrt(beta*y1)*delta1 + np.sqrt(beta*y2)*delta2
    accuracy_condition = x > x_minimum
    return np.maximum(-field_relative_db, 0.0), {
        "K": k, "beta": beta, "X": x, "Y1": y1, "Y2": y2,
        "field_relative_to_free_space_db": field_relative_db,
        "first_residue_approximation": True,
        "first_residue_x_minimum_for_approximately_2db_accuracy": x_minimum,
        "first_residue_accuracy_condition_met": accuracy_condition,
    }


def p526_spherical_earth_diffraction_loss(
    distance_km, height1_m, height2_m, frequency_ghz, *,
    effective_earth_radius_km=8500.0, polarization="horizontal",
    relative_permittivity=15.0, conductivity_s_m=0.005,
) -> TerrainDiffractionResult:
    """P.526-16 Annex 1 §3.2 smooth spherical-Earth loss, eqs. (21)-(25).

    Antenna heights are above the smooth spherical surface. Distances are km,
    heights m, frequency GHz. The 10 MHz lower frequency bound is normative.
    For K>1, P.526 requires the P.368 LFMF-SmoothEarth program and this
    implementation raises rather than extrapolating the first-residue model.
    """
    d, h1, h2, f, ae = np.broadcast_arrays(*[
        np.asarray(v, dtype=np.float64) for v in
        (distance_km, height1_m, height2_m, frequency_ghz, effective_earth_radius_km)
    ])
    if any(np.any(~np.isfinite(v)) for v in (d, h1, h2, f, ae)):
        raise ValueError("spherical-Earth inputs must be finite")
    if np.any(d <= 0) or np.any(h1 < 0) or np.any(h2 < 0) or np.any(h1+h2 <= 0):
        raise ValueError("distance >0, heights >=0 and at least one height >0 are required")
    if np.any(f < 0.01):
        raise ValueError("P.526-16 §3.2 applies at 10 MHz and above")
    if np.any(ae <= 0):
        raise ValueError("effective_earth_radius_km must be positive")
    d_m, ae_m = d*1000.0, ae*1000.0
    d_los_m = np.sqrt(2.0*ae_m)*(np.sqrt(h1)+np.sqrt(h2))
    over_horizon = d_m >= d_los_m
    # Equation (22) determines the minimum curved-Earth clearance for the
    # below-horizon case. The cubic is evaluated with the prescribed cosine form.
    h_clear = np.zeros_like(d)
    d1 = np.zeros_like(d); d2 = np.zeros_like(d); b = np.zeros_like(d)
    m = d_m**2/(4.0*ae_m*(h1+h2))
    c = (h1-h2)/(h1+h2)
    arg = np.clip((3.0*c/2.0)*np.sqrt(3.0*m/(m+1.0)**3), -1.0, 1.0)
    b = 2.0*np.sqrt((m+1.0)/(3.0*m))*np.cos(np.pi/3.0 + np.arccos(arg)/3.0)
    d1 = 0.5*d_m*(1.0+b)
    d2 = d_m-d1
    h_clear = ((h1-d1**2/(2.0*ae_m))*d2 + (h2-d2**2/(2.0*ae_m))*d1)/d_m
    wavelength_m = 0.299792458/f
    h_req = 0.552*np.sqrt(np.maximum(d1*d2*wavelength_m/d_m, 0.0))
    clear = (~over_horizon) & (h_clear > h_req)
    # The notional radius makes the path marginally LoS, eq. (24).
    ae_mod_m = 0.5*(d_m/(np.sqrt(h1)+np.sqrt(h2)))**2
    ae_mod_km = ae_mod_m/1000.0
    radius_for_residue = np.where(over_horizon, ae, ae_mod_km)
    ah, residue_diag = _p526_spherical_earth_first_residue_loss(
        d, h1, h2, f, radius_for_residue, polarization=polarization,
        relative_permittivity=relative_permittivity, conductivity_s_m=conductivity_s_m)
    interpolated = np.where(over_horizon, ah,
                            np.where(clear, 0.0, np.maximum(1.0-h_clear/np.maximum(h_req, 1e-300), 0.0)*ah))
    loss = np.maximum(interpolated, 0.0)
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-spherical-earth", mode="deterministic", edition="16",
        attenuation_db=loss, components_db={"spherical_earth_diffraction": loss}, status="partial",
        mechanism="smooth_spherical_earth", frequency_ghz=f,
        geometry={"distance_km": d, "antenna_height1_m": h1, "antenna_height2_m": h2,
                  "effective_earth_radius_km": ae},
        applicability={"recommendation": "ITU-R P.526-16", "section": "3.2", "equations": [21,22,23,24,25],
                       "minimum_frequency_mhz": 10.0, "polarization": polarization,
                       "ground_relative_permittivity": relative_permittivity,
                       "ground_conductivity_s_m": conductivity_s_m},
        provenance={"recommendation": "ITU-R P.526-16", "section": "Annex 1 §3.2", "equations": [21,22,23,24,25]},
        diagnostics={"marginal_los_distance_km": d_los_m/1000.0, "is_over_horizon": over_horizon,
                    "minimum_curved_earth_clearance_m": h_clear, "required_clearance_m": h_req,
                    "modified_effective_earth_radius_km": ae_mod_km, **residue_diag},
        warnings=(("The P.526 §3.1.1 first-residue numerical approximation is used for the over-horizon and marginal-LoS calculations; its accuracy is generally within about 2 dB near/above horizon when its stated conditions hold.",)
                  + (("The P.526 §3.1.1 first-residue X/Xmin accuracy condition is not met for at least one requested value; accuracy may be worse than approximately 2 dB.",)
                     if np.any(~np.asarray(residue_diag["first_residue_accuracy_condition_met"])) else ())
                  + ("For K>1 the normative P.368 LFMF-SmoothEarth method is required and is not implemented here.",)),
    )


def _p526_bullington_profile_loss(distance_km, terrain_height_m, tx_height_m, rx_height_m,
                                  frequency_ghz, effective_earth_radius_km):
    d = float(distance_km[-1] - distance_km[0])
    x = distance_km - distance_km[0]
    h = terrain_height_m
    hts = float(h[0] + tx_height_m)
    hrs = float(h[-1] + rx_height_m)
    ce = 1.0/float(effective_earth_radius_km)
    di = x[1:-1]
    hi = h[1:-1]
    if di.size == 0:
        raise ValueError("at least one interior terrain sample is required")
    curvature = 500.0*ce*di*(d-di)
    st = (hi + curvature - hts)/di
    sr_line = (hrs-hts)/d
    st_max = float(np.max(st))
    wavelength_m = 0.299792458/float(frequency_ghz)
    if st_max < sr_line:
        v_all = (hi+curvature-(hts*(d-di)+hrs*di)/d) * np.sqrt(0.002*d/(wavelength_m*di*(d-di)))
        v = float(np.max(v_all)); bullington_distance = float(di[int(np.argmax(v_all))])
        case = "line_of_sight"
    else:
        sr = (hi+curvature-hrs)/(d-di)
        sr_max = float(np.max(sr))
        denom = st_max+sr_max
        if denom <= 0:
            return 0.0, {"case":"trans_horizon_degenerate", "bullington_distance_km":None, "v":-np.inf}
        bullington_distance = float((hrs-hts+sr_max*d)/denom)
        bullington_distance = float(np.clip(bullington_distance, 1e-9, d-1e-9))
        ray_height = hts+st_max*bullington_distance
        direct_height = (hts*(d-bullington_distance)+hrs*bullington_distance)/d
        v = float((ray_height-direct_height)*np.sqrt(0.002*d/(wavelength_m*bullington_distance*(d-bullington_distance))))
        case = "trans_horizon"
    luc = float(_knife_edge_j(v))
    lb = luc + (1.0-np.exp(-luc/6.0))*(10.0+0.02*d)
    return float(lb), {"case":case, "s_tim_m_per_km":st_max, "s_tr_m_per_km":sr_line,
                       "bullington_distance_km":bullington_distance, "v":v,
                       "knife_edge_loss_db":luc, "bullington_loss_db":float(lb)}


def p526_delta_bullington_diffraction_loss(
    profile_distance_km, terrain_height_m_amsl, tx_antenna_height_agl_m,
    rx_antenna_height_agl_m, frequency_ghz, *, effective_earth_radius_km=8500.0,
    polarization="horizontal", relative_permittivity=15.0, conductivity_s_m=0.005,
) -> TerrainDiffractionResult:
    """Complete P.526-16 §4.5 terrestrial Delta-Bullington method, eqs. 49-66.

    ``profile_distance_km`` is strictly increasing from the TX to RX terminal;
    ``terrain_height_m_amsl`` includes the ground beneath both antennas. The
    terminal antenna heights are supplied separately above local ground. Profile
    samples need not be uniformly spaced; closely spaced sampling is important.
    """
    x = np.asarray(profile_distance_km, dtype=np.float64)
    h = np.asarray(terrain_height_m_amsl, dtype=np.float64)
    if x.ndim != 1 or h.ndim != 1 or x.size != h.size or x.size < 3:
        raise ValueError("profile distance and height must be equal-length 1-D arrays with >=3 samples")
    if np.any(~np.isfinite(x)) or np.any(~np.isfinite(h)) or np.any(np.diff(x) <= 0):
        raise ValueError("profile samples must be finite and distances strictly increasing")
    txh, rxh, f, ae = map(float, (tx_antenna_height_agl_m, rx_antenna_height_agl_m,
                                   frequency_ghz, effective_earth_radius_km))
    if not all(np.isfinite(v) for v in (txh, rxh, f, ae)) or txh < 0 or rxh < 0 or f < 0.03 or ae <= 0:
        raise ValueError("antenna heights >=0, frequency >=0.03 GHz (30 MHz) and effective Earth radius >0 are required")
    if np.any(np.diff(x) <= 0):
        raise ValueError("profile distances must be strictly increasing")
    d = float(x[-1]-x[0])
    if d <= 0:
        raise ValueError("profile path length must be positive")
    actual, actual_diag = _p526_bullington_profile_loss(x, h, txh, rxh, f, ae)

    # Equations (58)-(60): least-squares smooth-Earth profile fit.
    x_local = x - x[0]
    dx = np.diff(x_local)
    v1 = float(np.sum(dx*(h[1:]+h[:-1])))
    v2 = float(np.sum(dx*(h[1:]*(2*x_local[1:]+x_local[:-1]) + h[:-1]*(x_local[1:]+2*x_local[:-1]))))
    h_stip = (2.0*v1*d-v2)/(d*d)
    h_srip = (v2-v1*d)/(d*d)
    di = x[1:-1]-x[0]
    hi = h[1:-1]
    h_ob_i = hi-( (h[0]+txh)*(d-di)+(h[-1]+rxh)*di )/d
    h_obs = float(np.max(h_ob_i))
    alpha_t = float(np.max(h_ob_i/di))
    alpha_r = float(np.max(h_ob_i/(d-di)))
    if h_obs <= 0.0:
        h_stp, h_srp = h_stip, h_srip
    else:
        denom = alpha_t+alpha_r
        if denom <= 0:
            gt = gr = 0.5
        else:
            gt, gr = alpha_t/denom, alpha_r/denom
        h_stp, h_srp = h_stip-h_obs*gt, h_srip-h_obs*gr
    h_st = min(float(h_stp), float(h[0]))
    h_sr = min(float(h_srp), float(h[-1]))
    hts_smooth = h[0]+txh-h_st
    hrs_smooth = h[-1]+rxh-h_sr
    smooth_profile = np.zeros_like(h)
    smooth, smooth_diag = _p526_bullington_profile_loss(x, smooth_profile, hts_smooth, hrs_smooth, f, ae)
    spherical = p526_spherical_earth_diffraction_loss(
        d, hts_smooth, hrs_smooth, f, effective_earth_radius_km=ae,
        polarization=polarization, relative_permittivity=relative_permittivity,
        conductivity_s_m=conductivity_s_m)
    lsph = float(np.asarray(spherical.attenuation_db))
    correction = max(lsph-smooth, 0.0)
    total = actual+correction
    return TerrainDiffractionResult(
        model="itu-r-p.526-16-delta-bullington", mode="deterministic", edition="16",
        attenuation_db=total,
        components_db={"actual_profile_bullington":actual, "spherical_earth_correction":correction},
        status="partial", mechanism="general_terrestrial_delta_bullington", frequency_ghz=f,
        geometry={"profile_distance_km":x, "terrain_height_m_amsl":h,
                  "tx_antenna_height_agl_m":txh, "rx_antenna_height_agl_m":rxh,
                  "effective_earth_radius_km":ae, "path_length_km":d},
        applicability={"recommendation":"ITU-R P.526-16", "section":"4.5", "equations":list(range(49,67)),
                       "spherical_earth_submodel":"P.526-16 §3.2", "frequency_minimum_mhz":30.0,
                       "profile_spacing":"nonuniform allowed; no interpolation is performed; retain source DEM sampling"},
        provenance={"recommendation":"ITU-R P.526-16", "section":"Annex 1 §4.5", "equations":list(range(49,67))},
        diagnostics={"actual_profile_bullington":actual_diag, "smooth_profile_bullington":smooth_diag,
                     "smooth_surface_initial_tx_m_amsl":h_stip, "smooth_surface_initial_rx_m_amsl":h_srip,
                     "maximum_obstruction_above_terminal_ray_m":h_obs,
                     "horizon_angle_tx_mrad":alpha_t, "horizon_angle_rx_mrad":alpha_r,
                     "smooth_surface_tx_m_amsl":h_st, "smooth_surface_rx_m_amsl":h_sr,
                     "smooth_path_tx_height_m":hts_smooth, "smooth_path_rx_height_m":hrs_smooth,
                     "smooth_bullington_loss_db":smooth, "spherical_earth_loss_db":lsph,
                     "spherical_earth_diagnostics":spherical.diagnostics,
                     "delta_correction_db":correction, "final_loss_db":total},
        warnings=("P.526 §4.5 does not interpolate between profile samples. DEM sampling must be sufficiently fine to resolve terrain and water/flat sections.",
                  "The spherical-Earth submodel uses the P.526 §3.1.1 first-residue approximation; K>1 is rejected and requires P.368 LFMF-SmoothEarth."),
    )
