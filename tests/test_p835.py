import numpy as np
import pytest

from pyitu.p835 import (
    atmosphere_environment,
    dry_air_pressure,
    geometric_to_geopotential,
    geopotential_to_geometric,
    water_vapour_density,
)


def test_surface_reference_atmosphere():
    p, e, t, theta = atmosphere_environment(Z=0.0)
    assert p == pytest.approx(1013.25, abs=1e-10)
    assert t == pytest.approx(288.15, abs=1e-10)
    assert e == pytest.approx(7.5 * t / 216.7, rel=1e-12)
    assert theta == pytest.approx(300.0 / t)


def test_geometric_geopotential_round_trip():
    z = np.array([0.0, 1.0, 10.0, 50.0, 86.0])
    assert geopotential_to_geometric(geometric_to_geopotential(z)) == pytest.approx(z)


def test_high_altitude_pressure_is_positive_and_exponential_polynomial():
    p, _, t, _ = atmosphere_environment(Z=np.array([86.0, 90.0, 95.0, 100.0]))
    assert np.all(p > 0)
    assert np.all(np.diff(p) < 0)
    assert t[0] == pytest.approx(186.8673)
    assert t[-1] == pytest.approx(195.0813443, rel=1e-8)
    # P.835-7 Annex 1 Eq. (5), evaluated independently from the function.
    z = 90.0
    coeff = [95.571899, -4.011801, 6.424731e-2, -4.789660e-4, 1.340543e-6]
    expected = np.exp(sum(a*z**i for i, a in enumerate(coeff)))
    assert atmosphere_environment(Z=z)[0] == pytest.approx(expected, rel=1e-12)


def test_water_vapour_mixing_ratio_transition():
    z = np.array([0.0, 20.0, 40.0, 80.0])
    p, e, t, _ = atmosphere_environment(Z=z)
    rho = water_vapour_density(z, p, t)
    ratio = e/p
    assert ratio[0] > 2e-6
    assert ratio[-1] == pytest.approx(2e-6, rel=1e-12)
    assert rho[-1] == pytest.approx(2e-6*p[-1]*216.7/t[-1])


def test_total_to_dry_pressure_conversion():
    assert dry_air_pressure(1013.25, 10.0) == pytest.approx(1003.25)
    with pytest.raises(ValueError):
        dry_air_pressure(10.0, 10.0)


def test_invalid_height_arguments_raise_value_error():
    with pytest.raises(ValueError):
        atmosphere_environment()
    with pytest.raises(ValueError):
        atmosphere_environment(Z=1, H=1)
    with pytest.raises(ValueError):
        atmosphere_environment(Z=101)


def test_86_km_regime_boundary_is_consistent_for_H_and_Z_inputs():
    by_z = atmosphere_environment(Z=86.0)
    by_h = atmosphere_environment(H=84.852)
    assert by_h[0] == pytest.approx(by_z[0], rel=1e-8)
    assert by_h[2] == pytest.approx(by_z[2], abs=1e-10)
