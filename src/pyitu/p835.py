"""ITU-R P.835-7 reference atmosphere (Annex 1 global profile).

Heights are in km, pressure and vapour partial pressure in hPa, temperature
in kelvin, and water-vapour density in g/m³.  The returned pressure is the
*total* barometric pressure; P.676 requires dry-air pressure ``P - e``.
"""
from __future__ import annotations

import numpy as np

_EARTH_RADIUS_KM = 6356.766


def help() -> None:
    print(__doc__)


def _as_float_array(value):
    arr = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError("Height must contain only finite values")
    return arr


def geometric_to_geopotential(Z):
    """Convert geometric height Z (km) to geopotential height H (km')."""
    z = _as_float_array(Z)
    if np.any((z < 0) | (z > 86)):
        raise ValueError("The geopotential-height conversion is defined for 0 <= Z <= 86 km")
    return _EARTH_RADIUS_KM * z / (_EARTH_RADIUS_KM + z)


def geopotential_to_geometric(H):
    """Convert geopotential height H (km') to geometric height Z (km)."""
    h = _as_float_array(H)
    # The published 84.852 km' / 86 km correspondence is rounded; the exact
    # geometric-to-geopotential transform at 86 km is 84.85204584 km'.
    h86 = _EARTH_RADIUS_KM * 86.0 / (_EARTH_RADIUS_KM + 86.0)
    if np.any((h < 0) | (h > h86)):
        raise ValueError("P.835-7 Annex 1 geopotential regime is 0 <= H <= 84.852 km' (rounded)")
    return _EARTH_RADIUS_KM * h / (_EARTH_RADIUS_KM - h)


def water_vapour_density(Z, P, T):
    """P.835-7 Annex 1 water-vapour density profile (g/m³)."""
    z, p, t = np.broadcast_arrays(_as_float_array(Z), _as_float_array(P), _as_float_array(T))
    if np.any((z < 0) | (z > 100)):
        raise ValueError("P.835-7 Annex 1 is defined for 0 <= Z <= 100 km")
    if np.any(p <= 0) or np.any(t <= 0):
        raise ValueError("Pressure and temperature must be positive")
    rho_exp = 7.5 * np.exp(-z / 2.0)
    # Above the transition, P.835 fixes the water-vapour mixing ratio e/P.
    rho_transition = 2.0e-6 * p * 216.7 / t
    e_over_p = rho_exp * t / (216.7 * p)
    return np.where(e_over_p >= 2.0e-6, rho_exp, rho_transition)


def atmosphere_environment(H=None, Z=None):
    """Return ``[P_total, e, T, theta]`` for P.835-7 Annex 1.

    Supply exactly one of geometric height ``Z`` (km) or geopotential height
    ``H`` (km'). Scalar inputs return scalar values; array inputs are vectorized.
    """
    if (H is None) == (Z is None):
        raise ValueError("Specify exactly one of geometric height Z or geopotential height H")
    if Z is None:
        h0 = _as_float_array(H)
        z0 = geopotential_to_geometric(h0)
        z0 = np.where(h0 >= 84.852, 86.0, z0)
    else:
        z0 = _as_float_array(Z)
        if np.any((z0 < 0) | (z0 > 100)):
            raise ValueError("P.835-7 Annex 1 is defined for 0 <= Z <= 100 km")
        # Above 86 km the P.835-7 global profile uses geometric height directly.
        h0 = geometric_to_geopotential(np.minimum(z0, 86.0))

    shape = np.shape(z0)
    z = np.atleast_1d(z0).astype(float).reshape(-1)
    h = np.atleast_1d(h0).astype(float).reshape(-1)
    T = np.empty_like(h)
    P = np.empty_like(h)

    m = (h <= 11)
    T[m] = 288.15 - 6.5*h[m]
    P[m] = 1013.25*(288.15/(288.15-6.5*h[m]))**(-34.1632/6.5)
    m = (h > 11) & (h <= 20)
    T[m] = 216.65
    P[m] = 226.3226*np.exp(-34.1632*(h[m]-11)/216.65)
    m = (h > 20) & (h <= 32)
    T[m] = 216.65 + (h[m]-20)
    P[m] = 54.74980*(216.65/(216.65+(h[m]-20)))**34.1632
    m = (h > 32) & (h <= 47)
    T[m] = 228.65 + 2.8*(h[m]-32)
    P[m] = 8.680422*(228.65/(228.65+2.8*(h[m]-32)))**(34.1632/2.8)
    m = (h > 47) & (h <= 51)
    T[m] = 270.65
    P[m] = 1.109106*np.exp(-34.1632*(h[m]-47)/270.65)
    m = (h > 51) & (h <= 71)
    T[m] = 270.65 - 2.8*(h[m]-51)
    P[m] = 0.6694167*(270.65/(270.65-2.8*(h[m]-51)))**(-34.1632/2.8)
    m = (h > 71) & (h <= 84.852)
    T[m] = 214.65 - 2.0*(h[m]-71)
    P[m] = 0.03956649*(214.65/(214.65-2.0*(h[m]-71)))**(-34.1632/2.0)

    # P.835-7 Annex 1's second regime begins at geometric height 86 km.
    high = z >= 86.0
    if np.any(high):
        zh = z[high]
        a = (95.571899, -4.011801, 6.424731e-2, -4.789660e-4, 1.340543e-6)
        P[high] = np.exp(sum(ai*zh**i for i, ai in enumerate(a)))
        th = np.empty_like(zh)
        m91 = zh <= 91.0
        th[m91] = 186.8673
        m100 = ~m91
        th[m100] = 263.1905 - 76.3232*np.sqrt(1.0-((zh[m100]-91.0)/19.9429)**2)
        T[high] = th

    rho = water_vapour_density(z, P, T)
    e = rho*T/216.7
    theta = 300.0/T
    values = [P.reshape(shape), e.reshape(shape), T.reshape(shape), theta.reshape(shape)]
    if shape == ():
        return [float(v) for v in values]
    return values


def dry_air_pressure(total_pressure, water_vapour_partial_pressure):
    """Return dry-air pressure P-e (hPa), as required by P.676."""
    p, e = np.broadcast_arrays(_as_float_array(total_pressure), _as_float_array(water_vapour_partial_pressure))
    if np.any(p <= 0) or np.any(e < 0) or np.any(e >= p):
        raise ValueError("Require total pressure > water-vapour partial pressure >= 0")
    return p - e

# P.835-7 Annex 2 seasonal reference atmospheres.  Coefficients and
# piecewise boundaries are transcribed from equations (9)-(23).
def _seasonal_anchor(Z, regime, season):
    z = np.asarray(Z, dtype=float)
    t = np.empty_like(z)
    p = np.empty_like(z)
    rho = np.zeros_like(z)

    if regime == "low":
        m = z < 17; t[m] = 300.4222 - 6.3533*z[m] + 0.005886*z[m]**2
        m = (z >= 17) & (z < 47); t[m] = 194.0 + 2.533*(z[m]-17)
        m = (z >= 47) & (z < 52); t[m] = 270.0
        m = (z >= 52) & (z < 80); t[m] = 270.0 - 3.0714*(z[m]-52)
        m = z >= 80; t[m] = 184.0
        p10 = 1012.0306 - 109.0338*10 + 3.6316*10**2
        p72 = p10*np.exp(-0.147*(72-10))
        m = z <= 10; p[m] = 1012.0306 - 109.0338*z[m] + 3.6316*z[m]**2
        m = (z > 10) & (z <= 72); p[m] = p10*np.exp(-0.147*(z[m]-10))
        m = z > 72; p[m] = p72*np.exp(-0.165*(z[m]-72))
        m = z <= 15; x=z[m]; rho[m]=19.6542*np.exp(-0.2313*x-0.1122*x**2+0.01351*x**3-0.0005923*x**4)
    else:
        winter = season == "winter"
        if regime == "mid" and not winter:
            # Summer mid-latitude, equations (12)-(14).
            m=z<13; t[m]=294.9838-5.2159*z[m]-0.07109*z[m]**2
            m=(z>=13)&(z<17); t[m]=215.15
            m=(z>=17)&(z<47); t[m]=215.15*np.exp(0.008128*(z[m]-17))
            m=(z>=47)&(z<53); t[m]=275.0
            m=(z>=53)&(z<80); t[m]=275.0+111.57755*(1-np.exp(0.0237*(z[m]-53)))
            m=z>=80; t[m]=175.0
            p0,p1,p2,rate_hi=1012.8186,-111.5569,3.8646,0.165
            rv=(14.3542,-0.4174,-0.02290,0.001007,0.0,15.0)
        elif regime == "mid":
            m=z<10; t[m]=272.7241-3.6217*z[m]-0.1759*z[m]**2
            m=(z>=10)&(z<33); t[m]=218.0
            m=(z>=33)&(z<47); t[m]=218.0+3.3571*(z[m]-33)
            m=(z>=47)&(z<53); t[m]=265.0
            m=(z>=53)&(z<80); t[m]=265.0-2.0370*(z[m]-53)
            m=z>=80; t[m]=210.0
            p0,p1,p2,rate_hi=1018.8627,-124.2954,4.8307,0.155
            rv=(3.4742,-0.2697,-0.03604,0.0004489,0.0,10.0)
        elif not winter:  # high-latitude summer, equations (18)-(20)
            m=z<10; t[m]=286.8374-4.7805*z[m]-0.1402*z[m]**2
            m=(z>=10)&(z<23); t[m]=225.0
            m=(z>=23)&(z<48); t[m]=225.0*np.exp(0.008317*(z[m]-23))
            m=(z>=48)&(z<53); t[m]=277.0
            m=(z>=53)&(z<79); t[m]=277.0-4.0769*(z[m]-53)
            m=z>=79; t[m]=171.0
            p0,p1,p2,rate_hi=1008.0278,-113.2494,3.9408,0.165
            # Cubic water-vapour exponent.
            m=z<=15; x=z[m]; rho[m]=8.988*np.exp(-0.3614*x-0.005402*x**2-0.001955*x**3)
        else:  # high-latitude winter, equations (21)-(23)
            m=z<8.5; t[m]=257.4345+2.3474*z[m]-1.5479*z[m]**2+0.08473*z[m]**3
            m=(z>=8.5)&(z<30); t[m]=217.5
            m=(z>=30)&(z<50); t[m]=217.5+2.125*(z[m]-30)
            m=(z>=50)&(z<54); t[m]=260.0
            m=z>=54; t[m]=260.0-1.667*(z[m]-54)
            p0,p1,p2,rate_hi=1010.8828,-122.2411,4.554,0.150
            m=z<=10; x=z[m]; rho[m]=1.2319*np.exp(0.07481*x-0.0981*x**2+0.00281*x**3)

        p10=p0+p1*10+p2*100
        p72=p10*np.exp(-0.147*(72-10))
        m=z<=10; p[m]=p0+p1*z[m]+p2*z[m]**2
        m=(z>10)&(z<=72); p[m]=p10*np.exp(-0.147*(z[m]-10))
        m=z>72; p[m]=p72*np.exp(-rate_hi*(z[m]-72))
        if regime == "mid":
            c0,c1,c2,c3,c4,zmax=rv
            m=z<=zmax; x=z[m]
            rho[m]=c0*np.exp(c1*x+c2*x**2+c3*x**3+c4*x**4)
    return p,t,rho


def seasonal_atmosphere_environment(Z, latitude_deg, season):
    """P.835-7 Annex 2 seasonal atmosphere at geometric height Z (km).

    ``latitude_deg`` is geographic latitude. Seasons are ``summer`` or
    ``winter`` (or ``spring``/``autumn`` for |latitude| <= 15°, where Annex 2
    prescribes the same low-latitude annual profile). Southern-hemisphere
    seasons are mapped to their meteorological counterparts in the north.
    Returns [P_total_hPa, e_hPa, T_K, theta=300/T], scalar-preserving.
    """
    z0 = _as_float_array(Z)
    if np.any((z0 < 0) | (z0 > 100)):
        raise ValueError("P.835-7 Annex 2 is defined for 0 <= Z <= 100 km")
    lat = float(latitude_deg)
    if not np.isfinite(lat) or abs(lat) > 90:
        raise ValueError("latitude_deg must be finite and in [-90, 90]")
    season = str(season).lower()
    if season not in {"summer", "winter", "spring", "autumn", "fall"}:
        raise ValueError("season must be summer, winter, spring or autumn")
    if abs(lat) > 15 and season not in {"summer", "winter"}:
        raise ValueError("Annex 2 mid/high-latitude profiles are defined for summer and winter")
    if lat < 0 and season in {"summer", "winter"}:
        season = "winter" if season == "summer" else "summer"
    if abs(lat) <= 15:
        p,t,rho = _seasonal_anchor(z0, "low", "annual")
    elif abs(lat) < 45:
        lo = _seasonal_anchor(z0, "low", "annual")
        mid = _seasonal_anchor(z0, "mid", season)
        w=(abs(lat)-15.0)/30.0
        p,t,rho=[(1-w)*a+w*b for a,b in zip(lo,mid)]
    elif abs(lat) < 60:
        mid = _seasonal_anchor(z0, "mid", season)
        hi = _seasonal_anchor(z0, "high", season)
        w=(abs(lat)-45.0)/15.0
        p,t,rho=[(1-w)*a+w*b for a,b in zip(mid,hi)]
    else:
        p,t,rho = _seasonal_anchor(z0, "high", season)
    e=rho*t/216.7
    theta=300.0/t
    if np.ndim(z0)==0:
        return [float(np.asarray(v)) for v in (p,e,t,theta)]
    return [p,e,t,theta]
