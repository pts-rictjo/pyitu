"""JAX kernels for P.676-13 layer and spatial-ray integration.

Atmospheric data loading and layer-grid construction stay outside jit. All
per-layer absorption, refraction geometry and summation run on the device.
"""
from __future__ import annotations
try:
    import jax
    import jax.numpy as jnp
except ImportError as exc:  # pragma: no cover
    raise ImportError("JAX propagation requires pyitu[jax]") from exc
from ...jax_backend import p676_gasattenuation


def p676_slant_path_jax(frequency_ghz, pressure_total_hpa, temperature_k,
                         water_vapour_density_g_m3, layer_bottom_km_amsl,
                         layer_thickness_km, elevation_deg,
                         earth_radius_km=6371.0):
    """P.676-13 §2.2.1 equations (13)--(19), using prepared layer states.

    All layer arrays have shape ``(n_layer,)``. Frequency may be scalar or
    vector. Returns attenuation in dB. Layer arrays should be produced by
    sampling the atmospheric source at P.676 layer midpoints.
    """
    pt=jnp.asarray(pressure_total_hpa)
    t=jnp.asarray(temperature_k)
    rho=jnp.asarray(water_vapour_density_g_m3)
    bottom=jnp.asarray(layer_bottom_km_amsl)
    delta=jnp.asarray(layer_thickness_km)
    e=rho*t/216.7
    pd=pt-e
    N=77.6*pd/t+72.0*e/t+3.75e5*e/(t*t)
    n=1.0+N*1e-6
    gamma=p676_gasattenuation(jnp.asarray(frequency_ghz)[...,None],pd,e,t)
    beta=jnp.deg2rad(90.0-jnp.asarray(elevation_deg))
    r=jnp.asarray(earth_radius_km)+bottom

    def step(carry, xs):
        beta_i, total = carry
        ri, di, ni, nnext, gi = xs
        a=-ri*jnp.cos(beta_i)+jnp.sqrt((ri*jnp.cos(beta_i))**2+2.0*ri*di+di**2)
        alpha=jnp.arcsin(jnp.clip((ri/(ri+di))*jnp.sin(beta_i),-1.0,1.0))
        beta_next=jnp.arcsin(jnp.clip(jnp.sin(alpha)*(ni/nnext),-1.0,1.0))
        total=total+gi*a
        return (beta_next,total),a

    nnext=jnp.concatenate((n[1:],n[-1:]))
    xs=(r,delta,n,nnext,jnp.moveaxis(gamma,-1,0))
    initial=(beta,jnp.zeros(gamma.shape[:-1],dtype=gamma.dtype))
    (_,attenuation),path=jax.lax.scan(step,initial,xs)
    return attenuation

p676_slant_path_jit = jax.jit(p676_slant_path_jax)


def integrate_path_samples_jax(frequency_ghz, pressure_dry_hpa,
                               vapour_pressure_hpa, temperature_k,
                               segment_length_km):
    """JAX integration over supplied spatial ray samples; final axis is path."""
    pd,e,t,ds=jnp.broadcast_arrays(jnp.asarray(pressure_dry_hpa),
        jnp.asarray(vapour_pressure_hpa),jnp.asarray(temperature_k),
        jnp.asarray(segment_length_km))
    gamma=p676_gasattenuation(jnp.asarray(frequency_ghz)[...,None],pd,e,t)
    return jnp.sum(gamma*ds,axis=-1)

integrate_path_samples_jit=jax.jit(integrate_path_samples_jax)


def integrate_path_batch_jax(frequency_ghz, pressure_dry_hpa,
                             vapour_pressure_hpa, temperature_k,
                             segment_length_km, valid_segment_mask=None):
    """Vectorised P.676 path integration over arbitrary ray batch dimensions.

    Segment arrays have shape ``(..., n_segment)`` and frequency is scalar or
    broadcastable to ``...``. The optional mask supports fixed-size padded
    batches. Returns ``(attenuation_db, path_length_km, valid_segment_count)``
    with one value per ray. Invalid padded atmospheric values are replaced
    before evaluating the gas model, so NaN padding cannot leak into results.
    """
    pd,e,t,ds=jnp.broadcast_arrays(jnp.asarray(pressure_dry_hpa),
        jnp.asarray(vapour_pressure_hpa),jnp.asarray(temperature_k),
        jnp.asarray(segment_length_km))
    if valid_segment_mask is None:
        mask=jnp.ones(pd.shape,dtype=jnp.bool_)
    else:
        mask=jnp.broadcast_to(jnp.asarray(valid_segment_mask,dtype=jnp.bool_),pd.shape)
    pd=jnp.where(mask,pd,1.0)
    e=jnp.where(mask,e,0.0)
    t=jnp.where(mask,t,288.15)
    ds=jnp.where(mask,ds,0.0)
    frequency=jnp.broadcast_to(jnp.asarray(frequency_ghz),pd.shape[:-1])
    gamma=p676_gasattenuation(frequency[...,None],pd,e,t)
    attenuation=jnp.sum(gamma*ds,axis=-1)
    return attenuation,jnp.sum(ds,axis=-1),jnp.sum(mask,axis=-1)

integrate_path_batch_jit=jax.jit(integrate_path_batch_jax)


def sample_and_integrate_path_batch_jax(field, frequency_ghz, latitude_deg,
                                        longitude_deg, altitude_km_amsl,
                                        segment_length_km,
                                        valid_segment_mask=None):
    """Sample a prepared device-resident atmospheric tile and integrate rays.

    Coordinates and lengths have shape ``(..., n_segment)``. Returns the
    per-ray attenuation, path length, valid-segment count and effective mask.
    The effective mask combines caller padding with atmospheric tile coverage.
    No file access or host conversion occurs in this function.
    """
    from .sampling import sample_jax
    _, temperature, _, vapour, dry, atmosphere_valid = sample_jax(
        field, latitude_deg, longitude_deg, altitude_km_amsl)
    if valid_segment_mask is None:
        effective_mask = atmosphere_valid
    else:
        effective_mask = jnp.asarray(valid_segment_mask, dtype=jnp.bool_) & atmosphere_valid
    attenuation, path_length, count = integrate_path_batch_jax(
        frequency_ghz, dry, vapour, temperature, segment_length_km,
        effective_mask)
    return attenuation, path_length, count, effective_mask

sample_and_integrate_path_batch_jit=jax.jit(sample_and_integrate_path_batch_jax)


def p676_grid_point_slant_path_jax(frequency_ghz, corner_pressure_total_hpa,
                                  corner_temperature_k,
                                  corner_water_vapour_density_g_m3,
                                  layer_bottom_km_amsl, layer_thickness_km,
                                  elevation_deg, bilinear_weights,
                                  earth_radius_km=6371.0):
    """Integrate four corner profiles, then bilinearly blend path losses.

    Corner atmospheric arrays have shape ``(4, n_layer)`` and weights shape
    ``(4,)``. This mirrors the P.676 grid-point attenuation interpolation
    route: interpolation is applied to attenuation results, not profiles.
    """
    corner_attenuation=jax.vmap(lambda p,t,r: p676_slant_path_jax(
        frequency_ghz,p,t,r,layer_bottom_km_amsl,layer_thickness_km,
        elevation_deg,earth_radius_km))(corner_pressure_total_hpa,
        corner_temperature_k,corner_water_vapour_density_g_m3)
    return jnp.tensordot(jnp.asarray(bilinear_weights),corner_attenuation,axes=(0,0))

p676_grid_point_slant_path_jit=jax.jit(p676_grid_point_slant_path_jax)
