"""Pure JAX numerical kernels for selected ITU-R P.619-6 mechanisms.

Profile loading, interpolation, layer-grid construction and PropagationResult
assembly remain host-side. Prepared layer states and per-ray geometry can be
passed to these functions and evaluated inside jit/vmap without NumPy copies.
"""
from __future__ import annotations

try:
    import jax
    import jax.numpy as jnp
except ImportError as exc:  # pragma: no cover - optional dependency
    raise ImportError("P.619 JAX kernels require pyitu[jax]") from exc

from .jax_backend import p676_gasattenuation


def p619_xpd_attenuation_jax(xpd_db):
    """P.619-6 eqs. (2a,b): return (cross-polar, co-polar) attenuation dB."""
    x = jnp.asarray(xpd_db)
    scale = jnp.asarray(10.0 / jnp.log(10.0), dtype=x.dtype)
    ln10 = jnp.asarray(jnp.log(10.0), dtype=x.dtype)
    cross = scale * jnp.logaddexp(jnp.asarray(0.0, x.dtype), x * ln10 / 10.0)
    co = scale * jnp.logaddexp(jnp.asarray(0.0, x.dtype), -x * ln10 / 10.0)
    return cross, co


def p619_hydrometeor_depolarization_jax(xpd_db):
    """P.619-6 eq. (6) attenuation from caller-supplied hydrometeor XPD."""
    x = jnp.asarray(xpd_db)
    return (10.0 / jnp.log(10.0)) * jnp.logaddexp(
        jnp.asarray(0.0, x.dtype), -x * jnp.log(10.0) / 10.0)


def p619_faraday_depolarization_jax(frequency_ghz, total_electron_content_e_m2,
                                    mean_magnetic_field_t):
    """P.619-6 eqs. (3)-(4); returns (rotation rad, AxF dB, AcF dB)."""
    f, tec, b = jnp.broadcast_arrays(jnp.asarray(frequency_ghz),
        jnp.asarray(total_electron_content_e_m2), jnp.asarray(mean_magnetic_field_t))
    angle = 2.36e-14 * b * tec / (f * f)
    c, s = jnp.abs(jnp.cos(angle)), jnp.abs(jnp.sin(angle))
    return angle, -20.0 * jnp.log10(c), -20.0 * jnp.log10(s)


def p619_beam_spreading_loss_jax(free_space_elevation_deg,
                                lower_station_altitude_km):
    """P.834-9 §5 equations (15)-(16), referenced by P.619-6."""
    theta, h = jnp.broadcast_arrays(jnp.asarray(free_space_elevation_deg),
        jnp.asarray(lower_station_altitude_km))
    numerator = (0.5411 + 0.07446*theta + h*(0.06272 + 0.0276*theta)
                 + h*h*0.008288)
    denominator = (1.728 + 0.5411*theta + 0.03723*theta*theta
        + h*(0.1815 + 0.06272*theta + 0.01380*theta*theta)
        + h*h*(0.01727 + 0.008288*theta))
    factor = 1.0 - numerator / (denominator*denominator)
    return factor, -10.0*jnp.log10(factor)


def p619_gaseous_attenuation_from_layers_jax(
    frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa, temperature_k,
    layer_path_length_km, valid_layer_mask=None,
):
    """P.619 Attachment C gas loss over a prepared ray/layer path.

    This is the device-side numerical core, not a profile/geometry builder.
    Atmospheric profile interpolation, P.676 layer-grid construction and
    P.619 refracted ray geometry are prepared by the caller on the host (or
    supplied as already-computed device arrays). Layer arrays have final axis
    ``n_layer`` and may have arbitrary leading ray-batch dimensions. Frequency
    may be scalar or broadcastable to the leading dimensions. Below 1 GHz the
    P.619 §2.3 gas term is zero. A mask supports padded fixed-shape batches.
    Returns attenuation dB, path length km and valid-layer count.
    """
    pd, e, t, ds = jnp.broadcast_arrays(jnp.asarray(pressure_dry_hpa),
        jnp.asarray(vapour_pressure_hpa), jnp.asarray(temperature_k),
        jnp.asarray(layer_path_length_km))
    if valid_layer_mask is None:
        mask = jnp.ones(ds.shape, dtype=jnp.bool_)
    else:
        mask = jnp.broadcast_to(jnp.asarray(valid_layer_mask, dtype=jnp.bool_), ds.shape)
    # Replace padding before evaluating line-by-line absorption, preventing
    # NaN sentinels in padded atmospheric layers from contaminating the sum.
    pd_safe = jnp.where(mask, pd, 1.0)
    e_safe = jnp.where(mask, e, 0.0)
    t_safe = jnp.where(mask, t, 273.15)
    ds_safe = jnp.where(mask, ds, 0.0)
    f = jnp.asarray(frequency_ghz)
    # Frequencies form leading independent output dimensions; ray/layer
    # dimensions are retained after them. This avoids ambiguous broadcasting
    # when both a frequency vector and a ray batch are supplied.
    f_view = jnp.reshape(f, f.shape + (1,) * (pd.ndim + 0))
    expand = (1,) * f.ndim
    pd_view, e_view, t_view = (jnp.reshape(a, expand + a.shape)
                               for a in (pd_safe, e_safe, t_safe))
    ds_view = jnp.reshape(ds_safe, expand + ds_safe.shape)
    gamma = p676_gasattenuation(f_view, pd_view, e_view, t_view)
    active = f >= 1.0
    active_view = jnp.reshape(active, active.shape + (1,) * (pd.ndim - 1))
    attenuation = jnp.sum(jnp.where(active_view[..., None], gamma, 0.0)*ds_view, axis=-1)
    if f.ndim == 0 and attenuation.ndim > 0:
        attenuation = attenuation[0]
    return attenuation, jnp.sum(ds_safe, axis=-1), jnp.sum(mask, axis=-1)


p619_xpd_attenuation_jit = jax.jit(p619_xpd_attenuation_jax)
p619_hydrometeor_depolarization_jit = jax.jit(p619_hydrometeor_depolarization_jax)
p619_faraday_depolarization_jit = jax.jit(p619_faraday_depolarization_jax)
p619_beam_spreading_loss_jit = jax.jit(p619_beam_spreading_loss_jax)
p619_gaseous_attenuation_from_layers_jit = jax.jit(p619_gaseous_attenuation_from_layers_jax)


def _p619_layer_path_from_invariant_jax(invariant, earth_radius_km,
                                        layer_lower_altitude_km,
                                        layer_upper_altitude_km,
                                        layer_refractive_index,
                                        valid_layer_mask=None):
    """Shared spherical, stratified-atmosphere path-length calculation."""
    r0 = jnp.asarray(earth_radius_km) + jnp.asarray(layer_lower_altitude_km)
    r1 = jnp.asarray(earth_radius_km) + jnp.asarray(layer_upper_altitude_km)
    n = jnp.asarray(layer_refractive_index)
    r0, r1, n = jnp.broadcast_arrays(r0, r1, n)
    b = jnp.asarray(invariant)[..., None]
    q0 = r0 * r0 - (b / n) ** 2
    q1 = r1 * r1 - (b / n) ** 2
    tol = 1e-10 * jnp.maximum(r1 * r1, 1.0)
    layer_ok = (q0 >= -tol) & (q1 >= -tol) & jnp.isfinite(q0) & jnp.isfinite(q1)
    path = jnp.sqrt(jnp.maximum(q1, 0.0)) - jnp.sqrt(jnp.maximum(q0, 0.0))
    if valid_layer_mask is not None:
        mask = jnp.broadcast_to(jnp.asarray(valid_layer_mask, dtype=jnp.bool_), path.shape)
        path = jnp.where(mask, path, 0.0)
        layer_ok = jnp.where(mask, layer_ok, True)
    return path, jnp.all(layer_ok, axis=-1)


def p619_attachment_c_ascending_geometry_jax(
    earth_elevation_deg, earth_station_altitude_km, space_station_altitude_km,
    earth_refractive_index, earth_radius_km, layer_lower_altitude_km,
    layer_upper_altitude_km, layer_refractive_index, valid_layer_mask=None,
):
    """P.619-6 Attachment C non-negative Earth-to-space ray geometry.

    Inputs are prepared layer boundaries (km AMSL) and layer-centre refractive
    indices. The final axis is the fixed layer dimension; preceding axes are
    independent rays. Returns ``(path_length_km, space_incident_elevation_deg,
    ray_invariant_km, valid)``. The space incident elevation is positive above
    the local horizontal; negate it for P.619's descending ``space_elevation``
    convention. Invalid/ducted geometry is reported by ``valid``; this traced
    kernel does not raise Python exceptions.
    """
    dtype = jnp.result_type(earth_elevation_deg, earth_station_altitude_km,
                           earth_refractive_index, layer_refractive_index,
                           jnp.float32)
    phi = jnp.asarray(earth_elevation_deg, dtype=dtype)
    he = jnp.asarray(earth_station_altitude_km, dtype=dtype)
    hs = jnp.asarray(space_station_altitude_km, dtype=dtype)
    ne = jnp.asarray(earth_refractive_index, dtype=dtype)
    re = jnp.asarray(earth_radius_km, dtype=dtype)
    invariant = ne * (re + he) * jnp.cos(jnp.deg2rad(phi))
    path, layers_valid = _p619_layer_path_from_invariant_jax(
        invariant, re, layer_lower_altitude_km, layer_upper_altitude_km,
        layer_refractive_index, valid_layer_mask)
    cos_space = invariant / (re + hs)
    endpoint_valid = (jnp.abs(cos_space) <= 1.0 + 1e-10)
    incident = jnp.rad2deg(jnp.arccos(jnp.clip(cos_space, -1.0, 1.0)))
    # Attachment C equation (43), for the non-negative apparent-elevation case.
    r0 = re + jnp.asarray(layer_lower_altitude_km, dtype=dtype)
    n = jnp.asarray(layer_refractive_index, dtype=dtype)
    r0, n = jnp.broadcast_arrays(r0, n)
    duct_limit = r0 * n / (re + hs) + jnp.zeros_like(cos_space[..., None])
    if valid_layer_mask is not None:
        mask = jnp.broadcast_to(jnp.asarray(valid_layer_mask, dtype=jnp.bool_), duct_limit.shape)
        ducted = jnp.any(mask & (cos_space[..., None] >= duct_limit + 1e-10), axis=-1)
    else:
        ducted = jnp.any(cos_space[..., None] >= duct_limit + 1e-10, axis=-1)
    angle_valid = (phi >= 0.0) & (phi <= 90.0)
    altitude_valid = (hs > he) & (he >= 0.0) & (re > 0.0)
    valid = layers_valid & endpoint_valid & angle_valid & altitude_valid & (~ducted)
    path = jnp.where(valid[..., None], path, jnp.nan)
    return path, incident, invariant, valid


def p619_attachment_c_descending_geometry_jax(
    space_elevation_deg, earth_station_altitude_km, space_station_altitude_km,
    earth_refractive_index, earth_radius_km, layer_lower_altitude_km,
    layer_upper_altitude_km, layer_refractive_index, valid_layer_mask=None,
):
    """P.619-6 Attachment C non-negative-path Space-to-Earth ray geometry.

    ``space_elevation_deg`` follows P.619's descending convention [-90, 0]
    (nadir to horizontal). Array shapes and outputs match the ascending kernel.
    For reciprocal geometry, use the negative of the ascending kernel's
    returned space incident elevation. Invalid/ducted geometry is reported by
    ``valid`` rather than raising inside JIT.
    """
    dtype = jnp.result_type(space_elevation_deg, earth_station_altitude_km,
                           earth_refractive_index, layer_refractive_index,
                           jnp.float32)
    phi_s = jnp.asarray(space_elevation_deg, dtype=dtype)
    he = jnp.asarray(earth_station_altitude_km, dtype=dtype)
    hs = jnp.asarray(space_station_altitude_km, dtype=dtype)
    ne = jnp.asarray(earth_refractive_index, dtype=dtype)
    re = jnp.asarray(earth_radius_km, dtype=dtype)
    invariant = (re + hs) * jnp.cos(jnp.deg2rad(phi_s))  # n_space = 1
    path, layers_valid = _p619_layer_path_from_invariant_jax(
        invariant, re, layer_lower_altitude_km, layer_upper_altitude_km,
        layer_refractive_index, valid_layer_mask)
    cos_earth = ((re + hs) / ((re + he) * ne)) * jnp.cos(jnp.deg2rad(phi_s))
    endpoint_valid = jnp.abs(cos_earth) <= 1.0 + 1e-10
    incident = jnp.rad2deg(jnp.arccos(jnp.clip(cos_earth, -1.0, 1.0)))
    r0 = re + jnp.asarray(layer_lower_altitude_km, dtype=dtype)
    n = jnp.asarray(layer_refractive_index, dtype=dtype)
    r0, n = jnp.broadcast_arrays(r0, n)
    duct_metric = ((re + hs) / (r0 * n)) * jnp.cos(jnp.deg2rad(phi_s))[..., None]
    duct_metric = duct_metric + jnp.zeros_like(phi_s[..., None])
    if valid_layer_mask is not None:
        mask = jnp.broadcast_to(jnp.asarray(valid_layer_mask, dtype=jnp.bool_), duct_metric.shape)
        ducted = jnp.any(mask & (duct_metric >= 1.0 + 1e-10), axis=-1)
    else:
        ducted = jnp.any(duct_metric >= 1.0 + 1e-10, axis=-1)
    angle_valid = (phi_s >= -90.0) & (phi_s <= 0.0)
    altitude_valid = (hs > he) & (he >= 0.0) & (re > 0.0)
    valid = layers_valid & endpoint_valid & angle_valid & altitude_valid & (~ducted)
    path = jnp.where(valid[..., None], path, jnp.nan)
    return path, incident, invariant, valid


p619_attachment_c_ascending_geometry_jit = jax.jit(
    p619_attachment_c_ascending_geometry_jax)
p619_attachment_c_descending_geometry_jit = jax.jit(
    p619_attachment_c_descending_geometry_jax)


def _p619_attachment_c_gas_from_geometry_jax(
    frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa, temperature_k,
    geometry, valid_layer_mask=None,
):
    """Compose Attachment C ray geometry and P.676 gas loss on-device."""
    path, opposite_elevation, invariant, geometry_valid = geometry
    # Invalid rays are excluded before the spectral calculation so NaN path
    # sentinels do not poison otherwise valid rays in a batch.
    if valid_layer_mask is None:
        layer_mask = jnp.ones(path.shape, dtype=jnp.bool_)
    else:
        layer_mask = jnp.broadcast_to(
            jnp.asarray(valid_layer_mask, dtype=jnp.bool_), path.shape)
    combined_mask = layer_mask & geometry_valid[..., None]
    safe_path = jnp.where(combined_mask, path, 0.0)
    attenuation, total_path, layer_count = p619_gaseous_attenuation_from_layers_jax(
        frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa, temperature_k,
        safe_path, combined_mask,
    )
    attenuation = jnp.where(geometry_valid, attenuation, jnp.nan)
    total_path = jnp.where(geometry_valid, total_path, jnp.nan)
    layer_count = jnp.where(geometry_valid, layer_count, 0)
    return (attenuation, total_path, opposite_elevation, invariant,
            geometry_valid, layer_count)


def p619_attachment_c_ascending_gas_jax(
    frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa, temperature_k,
    earth_elevation_deg, earth_station_altitude_km, space_station_altitude_km,
    earth_refractive_index, earth_radius_km, layer_lower_altitude_km,
    layer_upper_altitude_km, layer_refractive_index, valid_layer_mask=None,
):
    """Fused ascending Attachment C geometry plus P.676 gaseous attenuation.

    Atmospheric thermodynamic states and refractive indices are prepared by
    the caller. The final axis is the fixed layer dimension; preceding axes
    batch rays. Returns ``(gas_loss_db, path_length_km,
    space_incident_elevation_deg, ray_invariant_km, valid, layer_count)``.
    This pure function can be wrapped in a caller-specific ``jax.jit`` or use
    the provided ``*_jit`` alias.
    """
    geometry = p619_attachment_c_ascending_geometry_jax(
        earth_elevation_deg, earth_station_altitude_km, space_station_altitude_km,
        earth_refractive_index, earth_radius_km, layer_lower_altitude_km,
        layer_upper_altitude_km, layer_refractive_index, valid_layer_mask,
    )
    return _p619_attachment_c_gas_from_geometry_jax(
        frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa, temperature_k,
        geometry, valid_layer_mask,
    )


def p619_attachment_c_descending_gas_jax(
    frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa, temperature_k,
    space_elevation_deg, earth_station_altitude_km, space_station_altitude_km,
    earth_refractive_index, earth_radius_km, layer_lower_altitude_km,
    layer_upper_altitude_km, layer_refractive_index, valid_layer_mask=None,
):
    """Fused descending Attachment C geometry plus P.676 gaseous attenuation.

    ``space_elevation_deg`` follows P.619's descending convention [-90, 0].
    Returns the same tuple as :func:`p619_attachment_c_ascending_gas_jax`,
    with the opposite-terminal elevation being the apparent Earth elevation.
    """
    geometry = p619_attachment_c_descending_geometry_jax(
        space_elevation_deg, earth_station_altitude_km, space_station_altitude_km,
        earth_refractive_index, earth_radius_km, layer_lower_altitude_km,
        layer_upper_altitude_km, layer_refractive_index, valid_layer_mask,
    )
    return _p619_attachment_c_gas_from_geometry_jax(
        frequency_ghz, pressure_dry_hpa, vapour_pressure_hpa, temperature_k,
        geometry, valid_layer_mask,
    )


p619_attachment_c_ascending_gas_jit = jax.jit(p619_attachment_c_ascending_gas_jax)
p619_attachment_c_descending_gas_jit = jax.jit(p619_attachment_c_descending_gas_jax)
