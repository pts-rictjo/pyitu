"""Optional JAX implementations of selected ITU-R numerical kernels.

Importing :mod:`pyitu` does not require JAX. Install ``pyitu[jax]`` (or a
platform-specific JAX build) to use this module. Inputs use the same units as
the corresponding NumPy functions. Functions are pure and can be wrapped in
``jax.jit``/``jax.vmap`` by callers. Configure execution precision explicitly
with :func:`pyitu.configure_jax_precision` before creating arrays or tracing
kernels; JAX x64 is a process-wide setting.
"""
from __future__ import annotations

try:
    import jax
    import jax.numpy as jnp
except ImportError as exc:  # pragma: no cover - depends on optional extra
    raise ImportError("JAX backend requires JAX; install pyitu[jax]") from exc

import numpy as np
from . import p676 as _p676
from . import p838 as _p838

C0 = 299792458.0

# Immutable coefficient arrays are transferred to the active JAX device when
# first used. They are module constants, not runtime host/device conversions.
_O2 = np.asarray(_p676.table1_df, dtype=np.float64)
_H2O = np.asarray(_p676.table2_df, dtype=np.float64)

# P.838-3 regression coefficients (Tables 1–4). Keep these as immutable
# host constants and transfer them to JAX arrays inside the pure kernel.
def _p838_table(table):
    columns = ["aj", "bj", "cj"]
    linear = "mk" if "mk" in table.columns else "ma"
    offset = "ck" if "ck" in table.columns else "ca"
    return (np.asarray(table[columns], dtype=np.float64),
            float(table[linear].iloc[0]), float(table[offset].iloc[0]),
            linear == "mk")

_P838_HK = _p838_table(_p838.table1)
_P838_VK = _p838_table(_p838.table2)
_P838_HA = _p838_table(_p838.table3)
_P838_VA = _p838_table(_p838.table4)


def _line_sum(freq, p, e, temperature, table, species):
    # Coefficient tables are retained as float64 host constants, but each
    # execution follows its atmospheric input dtype. This prevents a prior
    # x64-enabled run from promoting a later float32 run unintentionally.
    dtype = p.dtype
    f0, s1, s2, s3, s4, s5, s6 = [jnp.asarray(table[:, i], dtype=dtype) for i in range(7)]
    theta = 300.0 / temperature
    ff = freq[..., None]
    if species == "oxygen":
        strength = s1 * 1e-7 * p[..., None] * theta[..., None]**3 * jnp.exp(s2 * (1.0-theta[..., None]))
        width = s3*1e-4*(p[..., None]*theta[..., None]**(0.8-s4) + 1.1*e[..., None]*theta[..., None])
        width = jnp.sqrt(width**2 + 2.25e-6)
        delta = (s5+s6*theta[..., None])*1e-4*(p+e)[..., None]*theta[..., None]**0.8
    else:
        strength = s1*1e-1*e[..., None]*theta[..., None]**3.5*jnp.exp(s2*(1.0-theta[..., None]))
        width0 = s3*1e-4*(p[..., None]*theta[..., None]**s4 + s5*e[..., None]*theta[..., None]**s6)
        width = 0.535*width0 + jnp.sqrt(0.217*width0**2 + 2.1316e-12*f0**2/theta[..., None])
        delta = 0.0
    shape = (ff/f0)*((width-delta*(f0-ff))/((f0-ff)**2+width**2) +
                     (width-delta*(f0+ff))/((f0+ff)**2+width**2))
    return jnp.sum(strength*shape, axis=-1)




# P.835-7 Annex 2 seasonal profiles. The season is a static string argument;
# height and latitude remain device-side arrays and may be batched together.
def _p835_annex2_anchor_jax(z, regime, season):
    """One Annex 2 latitude/season anchor; all branches are JAX expressions."""
    if regime == "low":
        t = jnp.select(
            [z < 17.0, z < 47.0, z < 52.0, z < 80.0],
            [300.4222-6.3533*z+0.005886*z**2,
             194.0+2.533*(z-17.0), jnp.full_like(z, 270.0),
             270.0-3.0714*(z-52.0)], default=jnp.full_like(z, 184.0))
        p10 = 1012.0306-109.0338*10.0+3.6316*100.0
        p72 = p10*jnp.exp(-0.147*(72.0-10.0))
        p = jnp.where(z <= 10.0, 1012.0306-109.0338*z+3.6316*z**2,
            jnp.where(z <= 72.0, p10*jnp.exp(-0.147*(z-10.0)),
                      p72*jnp.exp(-0.165*(z-72.0))))
        x = z
        rho = jnp.where(z <= 15.0,
            19.6542*jnp.exp(-0.2313*x-0.1122*x**2+0.01351*x**3-0.0005923*x**4), 0.0)
        return p, t, rho

    winter = season == "winter"
    if regime == "mid" and not winter:
        t = jnp.select(
            [z < 13.0, z < 17.0, z < 47.0, z < 53.0, z < 80.0],
            [294.9838-5.2159*z-0.07109*z**2, jnp.full_like(z, 215.15),
             215.15*jnp.exp(0.008128*(z-17.0)), jnp.full_like(z, 275.0),
             275.0+111.57755*(1.0-jnp.exp(0.0237*(z-53.0)))],
            default=jnp.full_like(z, 175.0))
        p0,p1,p2,rate_hi = 1012.8186,-111.5569,3.8646,0.165
        c0,c1,c2,c3,c4,zmax = 14.3542,-0.4174,-0.02290,0.001007,0.0,15.0
        rho = jnp.where(z <= zmax, c0*jnp.exp(c1*z+c2*z**2+c3*z**3+c4*z**4), 0.0)
    elif regime == "mid":
        t = jnp.select(
            [z < 10.0, z < 33.0, z < 47.0, z < 53.0, z < 80.0],
            [272.7241-3.6217*z-0.1759*z**2, jnp.full_like(z, 218.0),
             218.0+3.3571*(z-33.0), jnp.full_like(z, 265.0),
             265.0-2.0370*(z-53.0)], default=jnp.full_like(z, 210.0))
        p0,p1,p2,rate_hi = 1018.8627,-124.2954,4.8307,0.155
        c0,c1,c2,c3,c4,zmax = 3.4742,-0.2697,-0.03604,0.0004489,0.0,10.0
        rho = jnp.where(z <= zmax, c0*jnp.exp(c1*z+c2*z**2+c3*z**3+c4*z**4), 0.0)
    elif not winter:  # high-latitude summer
        t = jnp.select(
            [z < 10.0, z < 23.0, z < 48.0, z < 53.0, z < 79.0],
            [286.8374-4.7805*z-0.1402*z**2, jnp.full_like(z, 225.0),
             225.0*jnp.exp(0.008317*(z-23.0)), jnp.full_like(z, 277.0),
             277.0-4.0769*(z-53.0)], default=jnp.full_like(z, 171.0))
        p0,p1,p2,rate_hi = 1008.0278,-113.2494,3.9408,0.165
        rho = jnp.where(z <= 15.0,
            8.988*jnp.exp(-0.3614*z-0.005402*z**2-0.001955*z**3), 0.0)
    else:  # high-latitude winter
        t = jnp.select(
            [z < 8.5, z < 30.0, z < 50.0, z < 54.0],
            [257.4345+2.3474*z-1.5479*z**2+0.08473*z**3,
             jnp.full_like(z, 217.5), 217.5+2.125*(z-30.0),
             jnp.full_like(z, 260.0)],
            default=260.0-1.667*(z-54.0))
        p0,p1,p2,rate_hi = 1010.8828,-122.2411,4.554,0.150
        rho = jnp.where(z <= 10.0,
            1.2319*jnp.exp(0.07481*z-0.0981*z**2+0.00281*z**3), 0.0)

    p10 = p0+p1*10.0+p2*100.0
    p72 = p10*jnp.exp(-0.147*(72.0-10.0))
    p = jnp.where(z <= 10.0, p0+p1*z+p2*z**2,
        jnp.where(z <= 72.0, p10*jnp.exp(-0.147*(z-10.0)),
                  p72*jnp.exp(-rate_hi*(z-72.0))))
    return p, t, rho


def p835_seasonal_atmosphere_environment(height_km, latitude_deg, season="summer"):
    """P.835-7 Annex 2 seasonal profile, fully JAX-native.

    Returns ``(P_total_hPa, e_hPa, T_K, theta)``. Height in km is geometric
    altitude and latitude in degrees. ``season`` is a static compilation
    choice: ``summer`` or ``winter`` (or ``spring``/``autumn`` for the
    low-latitude annual profile). Southern-hemisphere seasons are reversed.

    Height and latitude are broadcast elementwise, so a streamed trajectory
    batch can supply one altitude and latitude per sample without host-side
    array conversion. Domain validation (height 0..100 km, latitude -90..90,
    and season/latitude compatibility) must be done once when preparing the
    scenario, not inside the compiled frame loop.
    """
    season = str(season).lower()
    if season not in {"summer", "winter", "spring", "autumn", "fall"}:
        raise ValueError("season must be summer, winter, spring or autumn")
    z, lat = jnp.broadcast_arrays(jnp.asarray(height_km), jnp.asarray(latitude_deg))
    abs_lat = jnp.abs(lat)
    low = _p835_annex2_anchor_jax(z, "low", "annual")
    if season in {"spring", "autumn", "fall"}:
        p,t,rho = low
    else:
        # Compute both seasonal anchors, then select hemisphere on-device.
        north_season = season
        south_season = "winter" if season == "summer" else "summer"
        mid_n = _p835_annex2_anchor_jax(z, "mid", north_season)
        mid_s = _p835_annex2_anchor_jax(z, "mid", south_season)
        high_n = _p835_annex2_anchor_jax(z, "high", north_season)
        high_s = _p835_annex2_anchor_jax(z, "high", south_season)
        mid = tuple(jnp.where(lat < 0.0, s, n) for n,s in zip(mid_n,mid_s))
        high = tuple(jnp.where(lat < 0.0, s, n) for n,s in zip(high_n,high_s))
        w15_45 = jnp.clip((abs_lat-15.0)/30.0, 0.0, 1.0)
        w45_60 = jnp.clip((abs_lat-45.0)/15.0, 0.0, 1.0)
        p,t,rho = tuple(jnp.where(abs_lat <= 15.0, a,
            jnp.where(abs_lat < 45.0, (1.0-w15_45)*a+w15_45*b,
                jnp.where(abs_lat < 60.0, (1.0-w45_60)*b+w45_60*c, c)))
            for a,b,c in zip(low,mid,high))
    e = rho*t/216.7
    return p, e, t, 300.0/t


def p676_nd(freq_ghz, dry_pressure_hpa, vapour_pressure_hpa, temperature_k):
    """P.676-13 dry continuum N''_D, vectorised and JIT-compatible."""
    f, p, e, t = jnp.broadcast_arrays(jnp.asarray(freq_ghz), jnp.asarray(dry_pressure_hpa),
                                      jnp.asarray(vapour_pressure_hpa), jnp.asarray(temperature_k))
    theta = 300.0/t
    d = 5.6e-4*(p+e)*theta**0.8
    debye = jnp.where(d > 0, 6.14e-5/(d*(1.0+(f/d)**2)), 0.0)
    nitrogen = 1.4e-12*p*theta**1.5/(1.0+1.9e-5*f**1.5)
    return f*p*theta**2*(debye+nitrogen)


def p676_gasattenuation(freq_ghz, dry_pressure_hpa, vapour_pressure_hpa, temperature_k):
    """P.676-13 specific gaseous attenuation in dB/km (frequency in GHz).

    This is the numerical kernel: domain/physical-input validation should be
    performed at scenario preparation time, outside a jitted simulation loop.
    """
    f, p, e, t = jnp.broadcast_arrays(jnp.asarray(freq_ghz), jnp.asarray(dry_pressure_hpa),
                                      jnp.asarray(vapour_pressure_hpa), jnp.asarray(temperature_k))
    oxygen = _line_sum(f, p, e, t, _O2, "oxygen")
    water = _line_sum(f, p, e, t, _H2O, "water")
    return 0.1820*f*(oxygen+p676_nd(f, p, e, t)+water)


def p835_geometric_to_geopotential(height_km):
    """P.835 Annex 1 geometric-to-geopotential height conversion."""
    z = jnp.asarray(height_km)
    return 6356.766*z/(6356.766+z)


def p835_atmosphere_environment(height_km):
    """JAX form of P.835-7 Annex 1 global profile.

    Returns ``(P_total_hPa, e_hPa, T_K, theta)``. ``height_km`` is geometric
    altitude. Range validation (0..100 km) belongs outside jit.
    """
    z = jnp.asarray(height_km)
    h = p835_geometric_to_geopotential(jnp.minimum(z, 86.0))
    # Each expression is well-defined over the full domain; select applies the
    # appropriate published layer without Python data-dependent branching.
    t0 = 288.15-6.5*h
    p0 = 1013.25*(288.15/t0)**(-34.1632/6.5)
    t1 = jnp.full_like(h, 216.65)
    p1 = 226.3226*jnp.exp(-34.1632*(h-11.0)/216.65)
    t2 = 216.65+(h-20.0)
    p2 = 54.74980*(216.65/t2)**34.1632
    t3 = 228.65+2.8*(h-32.0)
    p3 = 8.680422*(228.65/t3)**(34.1632/2.8)
    t4 = jnp.full_like(h, 270.65)
    p4 = 1.109106*jnp.exp(-34.1632*(h-47.0)/270.65)
    t5 = 270.65-2.8*(h-51.0)
    p5 = 0.6694167*(270.65/t5)**(-34.1632/2.8)
    t6 = 214.65-2.0*(h-71.0)
    p6 = 0.03956649*(214.65/t6)**(-34.1632/2.0)
    conditions = [h <= 11.0, h <= 20.0, h <= 32.0, h <= 47.0,
                  h <= 51.0, h <= 71.0, h <= 84.852]
    temp = jnp.select(conditions, [t0,t1,t2,t3,t4,t5,t6], default=186.8673)
    pressure = jnp.select(conditions, [p0,p1,p2,p3,p4,p5,p6], default=1.0)
    # Above geometric 86 km, Annex 1 switches to its second regime.
    zh = z
    logp = (95.571899 - 4.011801*zh + 6.424731e-2*zh**2
            - 4.789660e-4*zh**3 + 1.340543e-6*zh**4)
    p_high = jnp.exp(logp)
    t_high = jnp.where(zh <= 91.0, 186.8673,
                       263.1905-76.3232*jnp.sqrt(jnp.maximum(0.0, 1.0-((zh-91.0)/19.9429)**2)))
    pressure = jnp.where(z >= 86.0, p_high, pressure)
    temp = jnp.where(z >= 86.0, t_high, temp)
    rho_exp = 7.5*jnp.exp(-z/2.0)
    e_over_p = rho_exp*temp/(216.7*pressure)
    rho = jnp.where(e_over_p >= 2.0e-6, rho_exp, 2.0e-6*pressure*216.7/temp)
    vapour = rho*temp/216.7
    return pressure, vapour, temp, 300.0/temp


def interpolate_atmosphere_profile(height_km, profile_height_km, pressure_hpa,
                                    vapour_pressure_hpa, temperature_k):
    """Linearly interpolate a precomputed atmospheric profile with JAX.

    The three profile value arrays must share the final profile axis. The
    profile is prepared on the host once; this interpolation is JIT-friendly.
    Values outside the profile range clamp to the nearest endpoint.
    """
    z = jnp.asarray(profile_height_km)
    target = jnp.asarray(height_km)
    p = jnp.asarray(pressure_hpa)
    e = jnp.asarray(vapour_pressure_hpa)
    t = jnp.asarray(temperature_k)
    return (jnp.interp(target, z, p), jnp.interp(target, z, e), jnp.interp(target, z, t))


def f699_9(freq_ghz, phi_deg, diameter_m, gmax_db=None):
    """JAX-compatible F.699-9 recommends 2.1/2.2/2.4 kernel.

    Same implemented frequency range and conventions as
    ``pyitu.antennas.f699_9`` (1..174.8 GHz); host-side validation is expected.
    """
    f, phi = jnp.broadcast_arrays(jnp.asarray(freq_ghz), jnp.asarray(phi_deg))
    x = jnp.asarray(diameter_m)*f*1e9/C0
    gm = 20.0*jnp.log10(x)+7.7 if gmax_db is None else jnp.broadcast_to(jnp.asarray(gmax_db), f.shape)
    g1 = 2.0+15.0*jnp.log10(x)
    phim = 20.0*jnp.sqrt(jnp.maximum(gm-g1, 0.0))/x
    phir = 15.85*x**(-0.6)
    high = f >= 70.0
    large = x > 100.0
    lim = jnp.where(high, 120.0, 48.0)
    main = phi < phim
    plateau_large = (~main) & large & (phi < jnp.maximum(phim, phir))
    large_side = jnp.where(phi < lim, 32.0-25.0*jnp.log10(jnp.maximum(phi, 1e-30)),
                           jnp.where(high, -20.0, -10.0))
    theta1 = 100.0/x
    plateau_small = (~main) & (~large) & (phi < theta1)
    small_side = jnp.where(phi < lim,
                           52.0-10.0*jnp.log10(x)-25.0*jnp.log10(jnp.maximum(phi, 1e-30)),
                           -10.0*jnp.log10(x))
    return jnp.where(main, gm-2.5e-3*(x*phi)**2,
           jnp.where(large, jnp.where(plateau_large, g1, large_side),
                     jnp.where(plateau_small, g1, small_side)))


def s1528_1(freq_ghz, phi_deg, gmax_db, psi_b_deg, LN=-20.0,
             beam_axis_ratio=1.0, far_sidelobe_db=0.0, back_lobe_db=None):
    """JAX-compatible S.1528-1 recommends 1.2 angular mask.

    ``LN`` is a static model choice; use ``jax.jit(..., static_argnames=('LN',))``
    when compiling a wrapper that passes it as a keyword argument.
    """
    coeff = {-15.0: 1.4, -20.0: 1.0, -25.0: 0.6, -30.0: 0.4}[float(LN)]
    z = jnp.asarray(beam_axis_ratio)
    psi = jnp.asarray(psi_b_deg)
    phi = jnp.asarray(phi_deg)
    gm = jnp.asarray(gmax_db)
    lf = jnp.asarray(far_sidelobe_db)
    a = 2.58*jnp.sqrt(1.0-coeff*jnp.log10(z))
    b = 6.32
    lb = (jnp.maximum(15.0+LN+0.25*gm+5.0*jnp.log10(z), 0.0)
          if back_lobe_db is None else jnp.asarray(back_lobe_db))
    x = phi/psi
    y = b*psi*10.0**(0.04*(gm+LN-lf))
    return jnp.where(x <= a, gm-3.0*x**1.5,
           jnp.where(x <= 0.5*b, gm+LN+20.0*jnp.log10(z),
           jnp.where(x <= b, gm+LN,
           jnp.where(phi <= y, gm+LN+25.0*jnp.log10(b*psi)-25.0*jnp.log10(jnp.maximum(phi, 1e-30)),
           jnp.where(phi <= 90.0, lf, lb)))))


def _p838_fit(freq_ghz, coefficients):
    """P.838-3 analytic regression fit for one coefficient family."""
    terms, slope, offset, logarithmic_output = coefficients
    frequency = jnp.asarray(freq_ghz)
    terms = jnp.asarray(terms, dtype=frequency.dtype)
    x = jnp.log10(frequency)
    gaussian = jnp.sum(terms[:, 0] * jnp.exp(-((x[..., None] - terms[:, 1]) / terms[:, 2])**2), axis=-1)
    fit = gaussian + slope*x + offset
    return 10.0**fit if logarithmic_output else fit


def p838_rain_coefficients(freq_ghz, elevation_deg=90.0,
                           polarization_tilt_deg=45.0):
    """P.838-3 effective rain coefficients ``(k, alpha)``.

    Frequency is in GHz; elevation and polarization tilt are in degrees.
    Frequency dimensions precede geometry dimensions, matching
    :func:`pyitu.p838.rain_coefficients`. This is a pure JAX kernel: validate
    physical ranges before entering a jitted simulation loop.
    """
    f = jnp.asarray(freq_ghz)
    theta, tau = jnp.broadcast_arrays(jnp.asarray(elevation_deg),
                                     jnp.asarray(polarization_tilt_deg))
    kh = _p838_fit(f, _P838_HK)
    kv = _p838_fit(f, _P838_VK)
    ah = _p838_fit(f, _P838_HA)
    av = _p838_fit(f, _P838_VA)
    # Add trailing singleton dimensions so each frequency can be combined
    # with every requested elevation/tilt geometry.
    extra = (1,) * theta.ndim
    target_shape = f.shape + extra
    kh, kv, ah, av = [jnp.reshape(v, target_shape) for v in (kh, kv, ah, av)]
    c = jnp.cos(jnp.deg2rad(theta))**2 * jnp.cos(2.0*jnp.deg2rad(tau))
    k = (kh + kv + (kh-kv)*c) / 2.0
    alpha = (kh*ah + kv*av + (kh*ah-kv*av)*c) / (2.0*k)
    return jnp.squeeze(k), jnp.squeeze(alpha)


def p838_rain_gamma(freq_ghz, rain_rate_mmph, elevation_deg=90.0,
                    polarization_tilt_deg=None, pol=None):
    """P.838-3 rain specific attenuation ``gamma_R`` in dB/km.

    ``pol`` may be ``"H"``, ``"V"``, ``"C"`` or ``None``. H and V select
    0° and 90° tilt; C/None select circular polarization (45°). For arbitrary
    linear polarization pass ``polarization_tilt_deg`` instead. When wrapping
    this function in :func:`jax.jit`, mark ``pol`` static, e.g.
    ``jax.jit(p838_rain_gamma, static_argnames=("pol",))``.

    Input validation is intentionally host-side; use the NumPy reference
    implementation during scenario preparation to validate user inputs.
    """
    if pol is not None:
        pol = str(pol).upper()
        if pol not in {"H", "V", "C"}:
            raise ValueError("pol must be one of 'H', 'V', 'C', or None")
    if polarization_tilt_deg is None:
        tilt = {"H": 0.0, "V": 90.0}.get(pol, 45.0)
    else:
        if pol in {"H", "V"}:
            raise ValueError("Specify either pol or polarization_tilt_deg, not both")
        tilt = polarization_tilt_deg
    k, alpha = p838_rain_coefficients(freq_ghz, elevation_deg, tilt)
    rain = jnp.asarray(rain_rate_mmph)
    return k * rain**alpha


# Convenient compiled callables; callers may also jit larger combined kernels.
p676_gasattenuation_jit = jax.jit(p676_gasattenuation)
p838_rain_coefficients_jit = jax.jit(p838_rain_coefficients)
p838_rain_gamma_jit = jax.jit(p838_rain_gamma, static_argnames=("pol",))
p835_atmosphere_environment_jit = jax.jit(p835_atmosphere_environment)
p835_seasonal_atmosphere_environment_jit = jax.jit(
    p835_seasonal_atmosphere_environment, static_argnames=("season",))
f699_9_jit = jax.jit(f699_9)


def tabulated_pattern_gain(azimuth_offset_deg, elevation_offset_deg,
                           azimuth_grid_deg, elevation_grid_deg, gain_db,
                           *, periodic_azimuth=True, azimuth_origin=None):
    """Bilinearly interpolate a prepared antenna pattern using JAX.

    For periodic patterns the azimuth grid must already include its wrapped
    final column (as produced by ``AntennaPattern``). Grid arrays are static
    scenario data; query arrays may be arbitrarily batched and JIT compiled.
    Elevation and non-periodic azimuth clamp to grid boundaries.
    """
    azg = jnp.asarray(azimuth_grid_deg)
    elg = jnp.asarray(elevation_grid_deg)
    values = jnp.asarray(gain_db)
    aq, eq = jnp.broadcast_arrays(jnp.asarray(azimuth_offset_deg),
                                  jnp.asarray(elevation_offset_deg))
    if periodic_azimuth:
        origin = azg[0] if azimuth_origin is None else jnp.asarray(azimuth_origin)
        aq = jnp.mod(aq-origin, 360.0)+origin
    else:
        aq = jnp.clip(aq, azg[0], azg[-1])
    eq = jnp.clip(eq, elg[0], elg[-1])
    ia = jnp.clip(jnp.searchsorted(azg, aq, side="right")-1, 0, azg.shape[0]-2)
    ie = jnp.clip(jnp.searchsorted(elg, eq, side="right")-1, 0, elg.shape[0]-2)
    a0, a1 = azg[ia], azg[ia+1]
    e0, e1 = elg[ie], elg[ie+1]
    ta, te = (aq-a0)/(a1-a0), (eq-e0)/(e1-e0)
    v00, v01 = values[ie, ia], values[ie, ia+1]
    v10, v11 = values[ie+1, ia], values[ie+1, ia+1]
    return ((1-ta)*(1-te)*v00 + ta*(1-te)*v01 +
            (1-ta)*te*v10 + ta*te*v11)


def f1245_3(freq_ghz, phi_deg, diameter_m, gmax_db=None,
             polarization_advantage=False):
    """JAX kernel for ITU-R F.1245-3 main-text average co-polar pattern.

    Host-side validation should be performed with ``pyitu.antennas.f1245_3``.
    The optional polarization adjustment is Note 7's -1.7 dB inside the
    3-dB main-beam angle only.
    """
    f, phi = jnp.broadcast_arrays(jnp.asarray(freq_ghz), jnp.asarray(phi_deg))
    x = jnp.asarray(diameter_m)*f*1e9/C0
    gm = 20.0*jnp.log10(x)+7.7 if gmax_db is None else jnp.broadcast_to(jnp.asarray(gmax_db), f.shape)
    g1 = 2.0+15.0*jnp.log10(x)
    phim = 20.0/x*jnp.sqrt(jnp.maximum(gm-g1, 0.0))
    high = f >= 70.0
    large = x > 100.0
    phir = 12.02*x**(-0.6)
    end = jnp.maximum(phim, phir)
    large_gain = jnp.where(phi < phim, gm-2.5e-3*(x*phi)**2,
                 jnp.where(phi < end, g1,
                   jnp.where(phi < jnp.where(high, 120.0, 48.0),
                             29.0-25.0*jnp.log10(jnp.maximum(phi, 1e-30)),
                             jnp.where(high, -23.0, -13.0))))
    small_gain = jnp.where(phi < phim, gm-2.5e-3*(x*phi)**2,
                 jnp.where(phi < jnp.where(high, 120.0, 48.0),
                           39.0-5.0*jnp.log10(x)-25.0*jnp.log10(jnp.maximum(phi, 1e-30)),
                           jnp.where(high, -13.0, -3.0)-5.0*jnp.log10(x)))
    gain = jnp.where(large, large_gain, small_gain)
    gain = jnp.where(phi == 0.0, gm, gain)
    if polarization_advantage:
        gain = jnp.where((phi > 0.0) & (phi < 35.0/x), gain-1.7, gain)
    return gain


def f1245_3_generalized(freq_ghz, phi_deg, diameter_m, gmax_db=None):
    """JAX kernel for the F.1245-3 Annex 1 generalized spatial-statistical pattern."""
    f, phi = jnp.broadcast_arrays(jnp.asarray(freq_ghz), jnp.asarray(phi_deg))
    x = jnp.asarray(diameter_m)*f*1e9/C0
    gm = 20.0*jnp.log10(x)+7.7 if gmax_db is None else jnp.broadcast_to(jnp.asarray(gmax_db), f.shape)
    g1 = 2.0+15.0*jnp.log10(x)
    high = f >= 70.0
    large = x > 100.0

    xr = 15.85*x**(-0.6)
    fr = 10.0*jnp.log10(0.9*jnp.sin(jnp.pi*phi/(2.0*xr))**2+0.1)
    ga = gm-2.5e-3*(x*phi)**2
    gb = g1+fr
    large_inner = jnp.maximum(ga, gb)
    large_outer = jnp.where(phi < jnp.where(high,120.0,48.0),
                            32.0-25.0*jnp.log10(jnp.maximum(phi,1e-30))+fr,
                            jnp.where(high,-20.0,-10.0)+fr)
    large_gain = jnp.where(phi < xr, large_inner, large_outer)

    xr_s = 39.8*x**(-0.8)
    fr_s = 10.0*jnp.log10(0.9*jnp.sin(jnp.pi*phi/(2.0*xr_s))**2+0.1)
    ga_s = gm-2.5e-3*(x*phi)**2
    gb_s = g1+fr_s
    small_inner = jnp.maximum(ga_s, gb_s)
    small_outer = jnp.where(phi < jnp.where(high,120.0,48.0),
                            42.0-5.0*jnp.log10(x)-25.0*jnp.log10(jnp.maximum(phi,1e-30))+fr_s,
                            jnp.where(high,-10.0,-5.0)-5.0*jnp.log10(x)+fr_s)
    small_gain = jnp.where(phi < xr_s, small_inner, small_outer)
    gain = jnp.where(large, large_gain, small_gain)
    return jnp.where(phi == 0.0, gm, gain)


f1245_3_jit = jax.jit(f1245_3, static_argnames=("polarization_advantage",))
f1245_3_generalized_jit = jax.jit(f1245_3_generalized)
