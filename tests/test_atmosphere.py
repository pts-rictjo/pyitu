import json
import numpy as np
import pytest
from pyitu.atmosphere.fields import AtmosphereMetadata, AtmosphericField
from pyitu.atmosphere.interpolation import sample_field
from pyitu.atmosphere.cache import save_tile, load_tile, tile_cache_key


def make_field():
    lat=np.array([0.,1.]); lon=np.array([10.,11.])
    # Deliberately different altitude coordinates at each corner, top-to-surface order.
    z=np.empty((2,2,3)); p=np.empty_like(z); t=np.empty_like(z); rho=np.empty_like(z)
    for i in range(2):
        for j in range(2):
            z[i,j]=[10.+i+j,5.+i+j,0.+i+j]
            p[i,j]=[100.+i+j,500.+i+j,1000.+i+j]
            t[i,j]=[220.+i+j,260.+i+j,290.+i+j]
            rho[i,j]=[0.,2.+i+j,8.+i+j]
    meta=AtmosphereMetadata("test","synthetic",None,None,0.25,0.25,3)
    return AtmosphericField(lat,lon,z,p,t,rho,meta)


def test_spatial_vertical_interpolation_and_pressure_conversion():
    f=make_field()
    s=sample_field(f,0.5,10.5,5.5)
    assert bool(s.valid)
    assert 550 < float(s.pressure_total_hpa) < 560
    assert float(s.temperature_k) > 260
    assert float(s.water_vapour_pressure_hpa) == pytest.approx(float(s.water_vapour_density_g_m3)*float(s.temperature_k)/216.7)
    assert float(s.pressure_dry_hpa) == pytest.approx(float(s.pressure_total_hpa)-float(s.water_vapour_pressure_hpa))


def test_outside_altitude_and_tile_are_invalid():
    f=make_field()
    assert not bool(sample_field(f,0.5,10.5,50.).valid)
    assert not bool(sample_field(f,5.,10.5,5.).valid)


def test_tile_cache_roundtrip(tmp_path):
    f=make_field(); key=tile_cache_key("abc",(0,1),(10,11),.25)
    path=save_tile(f,tmp_path,key); loaded=load_tile(path)
    np.testing.assert_array_equal(loaded.altitude_km_amsl,f.altitude_km_amsl)
    np.testing.assert_array_equal(loaded.pressure_total_hpa,f.pressure_total_hpa)
    assert loaded.metadata.source_id == "test"


def test_era5_annex3_binary_layout_and_regional_read(tmp_path, monkeypatch):
    import pyitu.atmosphere.sources.era5_annex3 as mod
    monkeypatch.setattr(mod,"N_LEVEL",3); monkeypatch.setattr(mod,"N_LAT",5); monkeypatch.setattr(mod,"N_LON",7)
    monkeypatch.setattr(mod,"MAP_SHAPE",(7,5,3)); monkeypatch.setattr(mod,"MAP_BYTES",7*5*3*4)
    # Values encode longitude, latitude and level; raw order is (lon,lat,level).
    grid=np.empty((7,5,3),dtype='<f4')
    for x in range(7):
        for y in range(5):
            grid[x,y]=[100*x+10*y+0,100*x+10*y+1,100*x+10*y+2]
    for filename in ("P.bin","T.bin","WV.bin","Z.bin"):
        grid.tofile(tmp_path/filename)
    src=mod.ERA5Annex3Source(tmp_path,verify_size=True)
    # Latitude -89.75 -> row 1; longitude -179.75 -> col 1.
    tile=src.load_region((-89.75,-89.5),(-179.75,-179.5),margin_deg=0)
    assert tile.pressure_total_hpa[0,0,0] == pytest.approx(110.)
    assert tile.pressure_total_hpa[0,0,2] == pytest.approx(112.)


def test_jax_sampler_matches_numpy_and_jit():
    jax=pytest.importorskip("jax")
    from pyitu.atmosphere.jax import prepare_jax_field, sample_jax
    f=make_field(); jf=prepare_jax_field(f)
    expected=sample_field(f,np.array([.25,.75]),np.array([10.25,10.75]),np.array([5.5,6.5]))
    fn=jax.jit(lambda a,b,c: sample_jax(jf,a,b,c))
    got=fn(np.array([.25,.75]),np.array([10.25,10.75]),np.array([5.5,6.5]))
    np.testing.assert_allclose(np.asarray(got[0]),expected.pressure_total_hpa,rtol=1e-6)
    np.testing.assert_allclose(np.asarray(got[1]),expected.temperature_k,rtol=1e-6)
    np.testing.assert_allclose(np.asarray(got[2]),expected.water_vapour_density_g_m3,rtol=1e-6)
    assert np.asarray(got[-1]).all()
def test_vertical_interpolation_ignores_missing_levels_but_does_not_extrapolate():
    f=make_field()
    # One corner has a missing below-ground level and one missing field value.
    # Valid bracketing levels must still support interpolation at 5.5 km.
    z=f.altitude_km_amsl.copy()
    p=f.pressure_total_hpa.copy()
    t=f.temperature_k.copy()
    rho=f.water_vapour_density_g_m3.copy()
    z[0,0,2]=np.nan
    p[0,0,2]=np.nan
    t[0,0,2]=np.nan
    rho[0,0,2]=np.nan
    z[0,1,0]=np.nan
    p[0,1,0]=np.nan
    t[0,1,0]=np.nan
    rho[0,1,0]=np.nan
    from pyitu.atmosphere.fields import AtmosphericField
    field=AtmosphericField(f.latitudes_deg,f.longitudes_deg,z,p,t,rho,f.metadata)
    state=sample_field(field,0.5,10.5,5.5)
    assert bool(state.valid)
    assert np.isfinite(float(state.pressure_total_hpa))
    assert not bool(sample_field(field,0.5,10.5,50.0).valid)


def test_vertical_interpolation_rejects_columns_with_fewer_than_two_valid_pairs():
    f=make_field()
    z=f.altitude_km_amsl.copy()
    p=f.pressure_total_hpa.copy()
    t=f.temperature_k.copy()
    rho=f.water_vapour_density_g_m3.copy()
    # Invalidate all but one pair at every spatial corner.
    z[...,1:]=np.nan
    p[...,1:]=np.nan
    t[...,1:]=np.nan
    rho[...,1:]=np.nan
    from pyitu.atmosphere.fields import AtmosphericField
    field=AtmosphericField(f.latitudes_deg,f.longitudes_deg,z,p,t,rho,f.metadata)
    assert not bool(sample_field(field,0.5,10.5,5.5).valid)


def test_jax_sampler_matches_numpy_with_missing_vertical_levels():
    jax=pytest.importorskip("jax")
    from pyitu.atmosphere.jax import prepare_jax_field, sample_jax
    from pyitu.atmosphere.fields import AtmosphericField
    f=make_field()
    z=f.altitude_km_amsl.copy(); p=f.pressure_total_hpa.copy()
    t=f.temperature_k.copy(); rho=f.water_vapour_density_g_m3.copy()
    z[0,0,2]=np.nan; p[0,0,2]=np.nan; t[0,0,2]=np.nan; rho[0,0,2]=np.nan
    field=AtmosphericField(f.latitudes_deg,f.longitudes_deg,z,p,t,rho,f.metadata)
    expected=sample_field(field,0.5,10.5,5.5)
    jf=prepare_jax_field(field)
    fn=jax.jit(lambda a,b,c: sample_jax(jf,a,b,c))
    got=fn(0.5,10.5,5.5)
    assert bool(np.asarray(got[-1])) == bool(expected.valid)
    np.testing.assert_allclose(np.asarray(got[0]),expected.pressure_total_hpa,rtol=1e-6)



def test_vertical_interpolation_filters_missing_values_per_variable():
    f = make_field()
    z = f.altitude_km_amsl.copy()
    p = f.pressure_total_hpa.copy()
    t = f.temperature_k.copy()
    rho = f.water_vapour_density_g_m3.copy()
    # A missing pressure value must not invalidate temperature or humidity,
    # and pressure may still be interpolated from its remaining valid levels.
    p[0, 0, 1] = np.nan
    from pyitu.atmosphere.fields import AtmosphericField
    field = AtmosphericField(f.latitudes_deg, f.longitudes_deg, z, p, t, rho, f.metadata)
    state = sample_field(field, 0.5, 10.5, 5.5)
    assert bool(state.valid)
    assert np.isfinite(float(state.pressure_total_hpa))
    assert np.isfinite(float(state.temperature_k))
    assert np.isfinite(float(state.water_vapour_density_g_m3))


def test_era5_source_exposes_cache_fingerprint(tmp_path, monkeypatch):
    import pyitu.atmosphere.sources.era5_annex3 as mod
    monkeypatch.setattr(mod, "N_LEVEL", 3)
    monkeypatch.setattr(mod, "N_LAT", 5)
    monkeypatch.setattr(mod, "N_LON", 7)
    monkeypatch.setattr(mod, "MAP_SHAPE", (7, 5, 3))
    monkeypatch.setattr(mod, "MAP_BYTES", 7 * 5 * 3 * 4)
    grid = np.zeros((7, 5, 3), dtype="<f4")
    for filename in ("P.bin", "T.bin", "WV.bin", "Z.bin"):
        grid.tofile(tmp_path / filename)
    source = mod.ERA5Annex3Source(tmp_path)
    assert source.source_fingerprint == source._fingerprint
    assert len(source.source_fingerprint) == 64


def test_jax_sampler_matches_numpy_when_field_value_missing_at_finite_altitude():
    jax = pytest.importorskip("jax")
    from pyitu.atmosphere.jax import prepare_jax_field, sample_jax
    from pyitu.atmosphere.fields import AtmosphericField
    f = make_field()
    p = f.pressure_total_hpa.copy()
    # Keep altitude finite while invalidating a middle pressure sample. This
    # catches unsorted trailing coordinates in the JAX vertical search.
    p[0, 0, 1] = np.nan
    field = AtmosphericField(f.latitudes_deg, f.longitudes_deg,
        f.altitude_km_amsl, p, f.temperature_k,
        f.water_vapour_density_g_m3, f.metadata)
    expected = sample_field(field, 0.5, 10.5, 5.5)
    jf = prepare_jax_field(field)
    fn = jax.jit(lambda a, b, c: sample_jax(jf, a, b, c))
    got = fn(0.5, 10.5, 5.5)
    assert bool(np.asarray(got[-1])) == bool(expected.valid)
    np.testing.assert_allclose(np.asarray(got[0]), expected.pressure_total_hpa, rtol=1e-6)
    np.testing.assert_allclose(np.asarray(got[1]), expected.temperature_k, rtol=1e-6)


def test_coverage_diagnostic_reports_per_corner_lower_altitude_and_variable():
    from pyitu.atmosphere.diagnostics import diagnose_field_coverage
    f = make_field()
    # Distinct lower boundaries and a variable-specific missing value.
    z = f.altitude_km_amsl.copy()
    p = f.pressure_total_hpa.copy()
    t = f.temperature_k.copy()
    rho = f.water_vapour_density_g_m3.copy()
    z[0, 0, 2] = 0.04
    z[0, 1, 2] = 0.03
    z[1, 0, 2] = 0.02
    z[1, 1, 2] = 0.01
    field = AtmosphericField(f.latitudes_deg, f.longitudes_deg, z, p, t, rho, f.metadata)
    report = diagnose_field_coverage(field, 0.5, 10.5, 0.025)
    sample = report["samples"][0]
    assert not sample["valid"]
    assert len(sample["corners"]) == 4
    assert "pressure_total_hpa_below_range" in sample["reasons"]
    # At least one corner is above the requested altitude boundary.
    assert any(not c["variables"]["pressure_total_hpa"]["covers_requested_altitude"]
               for c in sample["corners"])
    # Diagnostic is observational: the strict sampler remains invalid.
    assert not bool(sample_field(field, 0.5, 10.5, 0.025).valid)


def test_coverage_diagnostic_ignores_zero_weight_corners():
    from pyitu.atmosphere.diagnostics import diagnose_field_coverage
    f = make_field()
    z = f.altitude_km_amsl.copy()
    p = f.pressure_total_hpa.copy()
    t = f.temperature_k.copy()
    rho = f.water_vapour_density_g_m3.copy()
    # Query exactly on the first latitude/longitude grid point: only one
    # corner has non-zero interpolation weight and should be diagnosed.
    z[1, 1, :] = np.nan
    field = AtmosphericField(f.latitudes_deg, f.longitudes_deg, z, p, t, rho, f.metadata)
    report = diagnose_field_coverage(field, 0.0, 10.0, 5.0)
    assert report["samples"][0]["valid"]
    assert len(report["samples"][0]["corners"]) == 1
