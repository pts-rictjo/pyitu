import numpy as np
import pytest

from pyitu.p676_path import (p676_layer_grid, radio_refractive_index,
    slant_path_attenuation, integrate_path_samples)
from pyitu.p835 import atmosphere_environment, water_vapour_density


def _profile():
    z=np.linspace(0.0,100.0,1001)
    P,e,T,_=atmosphere_environment(Z=z)
    rho=water_vapour_density(z,P,T)
    return z,P,T,rho


def test_p676_layer_grid_matches_recommendation_equations():
    bottom,delta,mid=p676_layer_grid()
    assert bottom.shape == delta.shape == mid.shape == (922,)
    assert bottom[0] == pytest.approx(0.0)
    assert delta[0] == pytest.approx(1e-4)
    assert delta[-1] == pytest.approx(0.9996596859437876)
    assert bottom[-1] == pytest.approx(99.4570217164)
    assert mid[-1] < 100.0


def test_refractive_index_uses_p453_dry_and_wet_terms():
    pd,e,t=1000.0,10.0,288.15
    expected=1+(77.6*pd/t+72*e/t+3.75e5*e/t**2)*1e-6
    assert radio_refractive_index(pd,e,t) == pytest.approx(expected)


def test_slant_path_is_finite_nonnegative_and_increases_at_lower_elevation():
    z,P,T,rho=_profile()
    zenith=slant_path_attenuation(60.0,90.0,z,P,T,rho)
    low=slant_path_attenuation(60.0,10.0,z,P,T,rho)
    assert np.isfinite(zenith.attenuation_db) and zenith.attenuation_db > 0
    assert low.attenuation_db > zenith.attenuation_db
    assert np.all(zenith.path_length_km > 0)
    assert zenith.path_length_km.shape == (922,)


def test_frequency_vector_and_station_altitude_clipping():
    z,P,T,rho=_profile()
    result=slant_path_attenuation([22.23508,60.0,183.31],45.0,z,P,T,rho,
                                  station_altitude_km=1.0)
    assert result.attenuation_db.shape == (3,)
    assert np.all(np.isfinite(result.attenuation_db))
    assert result.layer_bottom_km_amsl[0] == pytest.approx(1.0)


def test_spatial_path_sample_integration():
    pd=np.array([1000.,900.,800.]); e=np.array([10.,5.,2.]); t=np.array([288.,280.,270.])
    ds=np.array([0.1,0.2,0.3])
    out=integrate_path_samples(20.0,pd,e,t,ds)
    from pyitu.p676 import gasattenuation
    expected=np.sum(gasattenuation(20.0,pd,e,t)*ds)
    assert out == pytest.approx(expected)


def test_invalid_profile_and_elevation_are_rejected():
    z,P,T,rho=_profile()
    with pytest.raises(ValueError):
        slant_path_attenuation(10.0,0.0,z,P,T,rho)
    with pytest.raises(ValueError):
        slant_path_attenuation(10.0,30.0,z,P,T,rho[:-1])


def test_jax_slant_path_matches_numpy_and_jit():
    jax=pytest.importorskip("jax")
    jnp=pytest.importorskip("jax.numpy")
    from pyitu.atmosphere.jax.propagation import p676_slant_path_jax,p676_slant_path_jit
    z,P,T,rho=_profile()
    result=slant_path_attenuation([22.23508,60.0,183.31],25.0,z,P,T,rho)
    args=(jnp.array([22.23508,60.0,183.31]),
          jnp.interp(jnp.array(result.layer_midpoint_km_amsl),jnp.array(z),jnp.array(P)),
          jnp.interp(jnp.array(result.layer_midpoint_km_amsl),jnp.array(z),jnp.array(T)),
          jnp.interp(jnp.array(result.layer_midpoint_km_amsl),jnp.array(z),jnp.array(rho)),
          jnp.array(result.layer_bottom_km_amsl),jnp.array(result.layer_thickness_km),25.0)
    eager=p676_slant_path_jax(*args)
    compiled=p676_slant_path_jit(*args)
    np.testing.assert_allclose(np.asarray(eager),result.attenuation_db,rtol=4e-4,atol=1e-4)
    np.testing.assert_allclose(np.asarray(compiled),result.attenuation_db,rtol=4e-4,atol=1e-4)
    from pyitu.atmosphere.jax.propagation import p676_grid_point_slant_path_jit
    p4=jnp.broadcast_to(args[1],(4,args[1].shape[0]))
    t4=jnp.broadcast_to(args[2],(4,args[2].shape[0]))
    r4=jnp.broadcast_to(args[3],(4,args[3].shape[0]))
    grid_jax=p676_grid_point_slant_path_jit(args[0],p4,t4,r4,args[4],args[5],25.0,
                                             jnp.array([0.1,0.2,0.3,0.4]))
    np.testing.assert_allclose(np.asarray(grid_jax),result.attenuation_db,rtol=4e-4,atol=1e-4)


def test_optional_independent_iturpy_slant_path_comparison():
    pytest.importorskip("itur")
    from pyitu.p676_path import compare_slant_path_with_itur, p676_layer_grid
    bottom,delta,mid=p676_layer_grid()
    z=np.concatenate(([0.0],mid))
    P,e,T,_=atmosphere_environment(Z=z)
    rho=water_vapour_density(z,P,T)
    for f in (10.0,22.23508,60.0,118.750334,183.310087,325.152888):
        result=compare_slant_path_with_itur(f,30.0,z,P,T,rho)
        assert result.passed, (f,result)


def test_grid_point_method_interpolates_corner_attenuations_not_profiles():
    from pyitu.atmosphere.fields import AtmosphereMetadata, AtmosphericField
    from pyitu.p676_path import slant_path_grid_interpolated
    z=np.linspace(0.0,100.0,1001)
    P,e,T,_=atmosphere_environment(Z=z); rho=water_vapour_density(z,P,T)
    shape=(2,2,z.size)
    # Identical columns make the four corner attenuations equal; the result
    # must therefore be invariant to the bilinear interpolation weights.
    field=AtmosphericField(np.array([0.,1.]),np.array([10.,11.]),
        np.broadcast_to(z,shape).copy(),np.broadcast_to(P,shape).copy(),
        np.broadcast_to(T,shape).copy(),np.broadcast_to(rho,shape).copy(),
        AtmosphereMetadata("synthetic","test","annual",None))
    result=slant_path_grid_interpolated(field,0.25,10.75,60.0,30.0)
    assert result.weights.sum() == pytest.approx(1.0)
    assert result.attenuation_db == pytest.approx(result.corner_attenuation_db[0])


def test_source_driven_slant_path_uses_prepared_atmosphere_field():
    from pyitu.atmosphere.fields import AtmosphereMetadata, AtmosphericField
    from pyitu.p676_path import slant_path_from_source
    z=np.linspace(0.0,100.0,1001)
    P,e,T,_=atmosphere_environment(Z=z); rho=water_vapour_density(z,P,T)
    shape=(2,2,z.size)
    field=AtmosphericField(np.array([0.,1.]),np.array([10.,11.]),
        np.broadcast_to(z,shape).copy(),np.broadcast_to(P,shape).copy(),
        np.broadcast_to(T,shape).copy(),np.broadcast_to(rho,shape).copy(),
        AtmosphereMetadata("synthetic","test","annual",None))
    class Source:
        def load_region(self,*args,**kwargs): return field
    result=slant_path_from_source(Source(),0.25,10.75,60.0,30.0)
    assert np.isfinite(result.attenuation_db)
    assert result.attenuation_db > 0


def test_joint_profile_top_ignores_invalid_high_altitude_levels_and_rejects_internal_holes():
    from pyitu.p676_path import _joint_valid_profile
    z = np.array([0.0, 1.0, 2.0, 3.0])
    p = np.array([1000.0, 900.0, 800.0, np.nan])
    t = np.array([280.0, 270.0, 260.0, 250.0])
    rho = np.array([7.0, 6.0, 5.0, 4.0])
    profile = _joint_valid_profile(z, p, t, rho)
    assert profile[0][-1] == pytest.approx(2.0)

    p[1] = np.nan
    with pytest.raises(ValueError, match="missing atmospheric states inside"):
        _joint_valid_profile(z, p, t, rho)


def test_source_driven_slant_path_uses_highest_jointly_valid_corner_coverage():
    from pyitu.atmosphere.fields import AtmosphereMetadata, AtmosphericField
    from pyitu.p676_path import slant_path_from_source
    z = np.linspace(0.0, 100.0, 1001)
    P, e, T, _ = atmosphere_environment(Z=z)
    rho = water_vapour_density(z, P, T)
    shape = (2, 2, z.size)
    p = np.broadcast_to(P, shape).copy()
    # One positively weighted corner has no jointly valid state above 40 km.
    p[1, 1, z > 40.0] = np.nan
    field = AtmosphericField(np.array([0., 1.]), np.array([10., 11.]),
        np.broadcast_to(z, shape).copy(), p,
        np.broadcast_to(T, shape).copy(), np.broadcast_to(rho, shape).copy(),
        AtmosphereMetadata("synthetic", "joint coverage", "annual", None))

    class Source:
        def load_region(self, *args, **kwargs):
            return field

    result = slant_path_from_source(Source(), 0.25, 10.25, 60.0, 30.0)
    assert np.max(result.layer_midpoint_km_amsl) < 40.0
