import numpy as np
import pytest
from pyitu.p835 import seasonal_atmosphere_environment


def test_annex2_anchor_profiles_have_expected_surface_values():
    expected = {
        (15, "summer"): (1012.0306, 300.4222),
        (45, "summer"): (1012.8186, 294.9838),
        (45, "winter"): (1018.8627, 272.7241),
        (60, "summer"): (1008.0278, 286.8374),
        (60, "winter"): (1010.8828, 257.4345),
    }
    for (lat, season), (p, t) in expected.items():
        actual = seasonal_atmosphere_environment(0.0, lat, season)
        assert actual[0] == pytest.approx(p)
        assert actual[2] == pytest.approx(t)
        assert actual[1] > 0


def test_annex2_latitude_interpolation_endpoints_and_midpoint():
    z = 5.0
    low = seasonal_atmosphere_environment(z, 15, "summer")
    mid = seasonal_atmosphere_environment(z, 45, "summer")
    at30 = seasonal_atmosphere_environment(z, 30, "summer")
    # Annex 2 interpolates P, T and rho. e and theta are derived afterwards.
    expected_p = (low[0] + mid[0]) / 2
    expected_t = (low[2] + mid[2]) / 2
    assert at30[0] == pytest.approx(expected_p)
    assert at30[2] == pytest.approx(expected_t)
    assert seasonal_atmosphere_environment(z, 45, "summer") == pytest.approx(mid)


def test_annex2_southern_season_mapping_and_low_latitude_all_seasons():
    assert seasonal_atmosphere_environment(2, -60, "summer") == pytest.approx(
        seasonal_atmosphere_environment(2, 60, "winter"))
    assert seasonal_atmosphere_environment(2, 10, "spring") == pytest.approx(
        seasonal_atmosphere_environment(2, 10, "autumn"))


def test_annex2_arrays_and_physical_ranges():
    z = np.array([0., 10., 15., 50., 80., 100.])
    p, e, t, theta = seasonal_atmosphere_environment(z, 62, "winter")
    assert p.shape == e.shape == t.shape == theta.shape == z.shape
    assert np.all(p > 0) and np.all(t > 0) and np.all(e >= 0) and np.all(e < p)
    assert np.all(theta > 0)


@pytest.mark.parametrize("lat,season", [(91,"summer"), (45,"spring"), (60,"autumn")])
def test_annex2_rejects_unsupported_latitude_or_season(lat, season):
    with pytest.raises(ValueError):
        seasonal_atmosphere_environment(0, lat, season)


def test_annex2_rejects_height_outside_profile():
    with pytest.raises(ValueError):
        seasonal_atmosphere_environment(101, 60, "summer")
