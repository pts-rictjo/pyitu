"""JAX sampler for prepared atmospheric tiles (no file I/O or host callbacks)."""
from __future__ import annotations
from typing import NamedTuple
try:
    import jax
    import jax.numpy as jnp
except ImportError as exc:  # pragma: no cover
    raise ImportError("JAX atmospheric sampling requires pyitu[jax]") from exc

class JAXAtmosphericField(NamedTuple):
    latitudes_deg: object
    longitudes_deg: object
    altitude_km_amsl: object
    pressure_total_hpa: object
    temperature_k: object
    water_vapour_density_g_m3: object

def prepare_jax_field(field, precision="auto"):
    """Transfer a prepared tile once using an explicit execution precision.

    ``auto`` follows the widest floating source field. For float64, JAX x64
    is enabled before any arrays are created; retain the returned field for
    the lifetime of the execution.
    """
    from ...precision import resolve_precision, configure_jax_precision, jax_array
    policy = resolve_precision(precision, field.altitude_km_amsl,
        field.pressure_total_hpa, field.temperature_k, field.water_vapour_density_g_m3)
    configure_jax_precision(policy)
    return JAXAtmosphericField(*(jax_array(x, policy) for x in (
        field.latitudes_deg,field.longitudes_deg,field.altitude_km_amsl,
        field.pressure_total_hpa,field.temperature_k,field.water_vapour_density_g_m3)))

def _bracket(axis, x):
    i1=jnp.clip(jnp.searchsorted(axis,x,side="right"),1,axis.shape[0]-1)
    i0=i1-1
    w=(x-axis[i0])/(axis[i1]-axis[i0])
    return i0,i1,w

def _vertical_joint(z, p, t, rho, target):
    finite=(jnp.isfinite(z)&jnp.isfinite(p)&jnp.isfinite(t)&jnp.isfinite(rho)&
            (p>0)&(t>0)&(rho>=0))
    keys=jnp.where(finite,z,jnp.inf)
    order=jnp.argsort(keys)
    zz=keys[order]
    arrays=[jnp.where(finite,a,jnp.nan)[order] for a in (p,t,rho)]
    count=jnp.sum(finite.astype(jnp.int32))
    safe_last=jnp.maximum(count-1,0)
    zmin=zz[0]; zmax=zz[safe_last]
    i1=jnp.searchsorted(zz,target,side="right")
    i1=jnp.clip(i1,1,jnp.maximum(count-1,1))
    i0=i1-1
    dz=zz[i1]-zz[i0]
    weight=(target-zz[i0])/dz
    values=[a[i0]+weight*(a[i1]-a[i0]) for a in arrays]
    diffs=jnp.diff(zz)
    unique=jnp.all(jnp.where(jnp.arange(diffs.shape[0])<count-1,diffs>0,True))
    valid=(count>=2)&unique&(target>=zmin)&(target<=zmax)
    return tuple(jnp.where(valid,v,jnp.nan) for v in values)

def _one(field, lat, lon, alt):
    la0,la1,wy=_bracket(field.latitudes_deg,lat)
    lo0,lo1,wx=_bracket(field.longitudes_deg,lon)
    corners=((la0,lo0,(1-wy)*(1-wx)),(la0,lo1,(1-wy)*wx),(la1,lo0,wy*(1-wx)),(la1,lo1,wy*wx))
    out=[jnp.asarray(0.0,dtype=field.pressure_total_hpa.dtype) for _ in range(3)]
    failed=jnp.asarray(False)
    for iy,ix,w in corners:
        values=_vertical_joint(field.altitude_km_amsl[iy,ix],
            field.pressure_total_hpa[iy,ix],field.temperature_k[iy,ix],
            field.water_vapour_density_g_m3[iy,ix],alt)
        corner_valid=jnp.all(jnp.isfinite(jnp.stack(values)))
        failed=failed|((w>0.0)&(~corner_valid))
        out=[acc+jnp.where(w>0.0,w*v,0.0) for acc,v in zip(out,values)]
    out=[jnp.where(failed,jnp.nan,v) for v in out]
    p,t,rho=out
    e=rho*t/216.7
    valid=(lat>=field.latitudes_deg[0])&(lat<=field.latitudes_deg[-1])&(lon>=field.longitudes_deg[0])&(lon<=field.longitudes_deg[-1])&jnp.isfinite(p)&jnp.isfinite(t)&jnp.isfinite(rho)&(rho>=0)&(p>=e)
    nan=jnp.asarray(jnp.nan,dtype=p.dtype)
    p=jnp.where(valid,p,nan); t=jnp.where(valid,t,nan); rho=jnp.where(valid,rho,nan)
    e=jnp.where(valid,e,nan)
    return p,t,rho,e,p-e,valid

def sample_jax(field: JAXAtmosphericField, latitude_deg, longitude_deg, altitude_km_amsl):
    """Sample a prepared tile. Returns P, T, rho, e, P_dry, valid mask.

    Inputs broadcast elementwise. Tile-boundary and altitude extrapolation
    produce NaNs and a false validity mask; validation belongs outside jit.
    """
    lat,lon,alt=jnp.broadcast_arrays(jnp.asarray(latitude_deg),jnp.asarray(longitude_deg),jnp.asarray(altitude_km_amsl))
    flat=jax.vmap(lambda a,b,c:_one(field,a,b,c))(lat.reshape(-1),lon.reshape(-1),alt.reshape(-1))
    return tuple(x.reshape(lat.shape) for x in flat)
