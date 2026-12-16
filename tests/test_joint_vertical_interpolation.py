import numpy as np

from pyitu.atmosphere.fields import AtmosphericField, AtmosphereMetadata
from pyitu.atmosphere.interpolation import sample_field
from pyitu.atmosphere.diagnostics import diagnose_field_coverage


def _field():
    lat = np.array([0.0, 1.0])
    lon = np.array([0.0, 1.0])
    z = np.broadcast_to(np.array([0.0, 1.0, 2.0]), (2, 2, 3)).copy()
    p = np.broadcast_to(np.array([1000.0, 900.0, 800.0]), (2, 2, 3)).copy()
    t = np.broadcast_to(np.array([280.0, 270.0, 260.0]), (2, 2, 3)).copy()
    rho = np.broadcast_to(np.array([7.0, 6.0, 5.0]), (2, 2, 3)).copy()
    return lat, lon, z, p, t, rho


def test_interpolation_uses_one_joint_set_of_vertical_levels():
    lat, lon, z, p, t, rho = _field()
    # Each variable independently has two valid levels, but there is only one
    # level where all three atmospheric variables and altitude are valid.
    p[:, :, 1] = np.nan
    t[:, :, 2] = np.nan
    rho[:, :, 1] = np.nan
    field = AtmosphericField(lat, lon, z, p, t, rho,
        AtmosphereMetadata("test", "synthetic", None, None))
    state = sample_field(field, 0.5, 0.5, 0.5)
    assert not bool(state.valid)
    assert np.isnan(state.pressure_total_hpa)
    diagnosis = diagnose_field_coverage(field, 0.5, 0.5, 0.5)
    assert not diagnosis["samples"][0]["valid"]
    assert "no_common_jointly_valid_vertical_bracket" in diagnosis["samples"][0]["reasons"]


def test_interpolation_uses_common_levels_when_valid():
    lat, lon, z, p, t, rho = _field()
    p[:, :, 1] = np.nan
    t[:, :, 1] = np.nan
    rho[:, :, 1] = np.nan
    field = AtmosphericField(lat, lon, z, p, t, rho,
        AtmosphereMetadata("test", "synthetic", None, None))
    state = sample_field(field, 0.5, 0.5, 1.0)
    assert bool(state.valid)
    assert np.isclose(state.pressure_total_hpa, 900.0)
    assert np.isclose(state.temperature_k, 270.0)
    assert np.isclose(state.water_vapour_density_g_m3, 6.0)
