import numpy as np
import pytest

from pyitu.p676 import ND, NbisO, gasattenuation
from pyitu.p835 import atmosphere_environment, dry_air_pressure


def _surface(dry=False):
    P, e, T, _ = atmosphere_environment(Z=0.0)
    if dry:
        e = 0.0
    return dry_air_pressure(P, e), e, T


def test_scalar_and_vector_frequencies_agree():
    p, e, t = _surface()
    f = np.array([1.0, 10.0, 22.23508, 60.0, 118.750334, 183.310087, 325.152888, 1000.0])
    vector = gasattenuation(f, p, e, t)
    scalar = np.array([gasattenuation(float(x), p, e, t) for x in f])
    assert vector.shape == f.shape
    assert vector == pytest.approx(scalar, rel=2e-13, abs=1e-14)
    assert np.all(np.isfinite(vector))
    assert np.all(vector >= 0)


def test_absorption_resonances_are_present():
    p, e, t = _surface()
    f = np.array([20.0, 22.23508, 30.0, 60.0, 70.0, 118.750334, 183.310087, 325.152888])
    g = gasattenuation(f, p, e, t)
    assert g[1] > g[0]
    assert g[3] > g[2]
    assert g[5] > g[4]
    assert g[6] > g[5]


def test_dry_continuum_is_not_mixed_into_oxygen_line_sum_when_disabled():
    p, e, t = _surface()
    f = np.array([1.0, 10.0, 60.0, 118.75, 500.0])
    with_continuum = NbisO(f, p, e, t, bNitrogen=True)
    oxygen_only = NbisO(f, p, e, t, bNitrogen=False)
    assert np.all(with_continuum >= oxygen_only)
    assert np.all(oxygen_only > 0)
    assert np.allclose(with_continuum-oxygen_only, ND(f, p, e, t))


def test_dry_air_versus_standard_atmosphere():
    p_std, e_std, t_std = _surface()
    p_dry, e_dry, t_dry = _surface(dry=True)
    f = np.array([22.23508, 60.0, 118.750334, 183.310087, 325.152888])
    standard = gasattenuation(f, p_std, e_std, t_std)
    dry = gasattenuation(f, p_dry, e_dry, t_dry)
    assert np.all(standard > dry)


def test_frequency_range_is_enforced():
    with pytest.raises(ValueError):
        gasattenuation(0.99)
    with pytest.raises(ValueError):
        gasattenuation(1000.01)


def test_p676_equation_8_dry_continuum():
    f, p, e, T = 10.0, 1000.0, 10.0, 288.15
    theta = 300.0/T
    d = 5.6e-4*(p+e)*theta**0.8
    expected = f*p*theta**2*(
        6.14e-5/(d*(1+(f/d)**2)) +
        1.4e-12*p*theta**1.5/(1+1.9e-5*f**1.5)
    )
    assert ND(f, p, e, T) == pytest.approx(expected, rel=1e-13)


def test_vector_atmospheric_profiles_broadcast_with_vector_frequencies():
    heights = np.array([0.0, 5.0, 10.0, 20.0])
    P, e, T, _ = atmosphere_environment(Z=heights)
    p = dry_air_pressure(P, e)
    f = np.full(heights.shape, 60.0)
    result = gasattenuation(f, p, e, T)
    assert result.shape == heights.shape
    assert np.all(np.isfinite(result))


def test_zero_pressure_is_rejected_but_zero_water_vapour_is_valid():
    assert gasattenuation(10.0, p=1013.25, e=0.0, T=288.15) > 0
    with pytest.raises(ValueError):
        gasattenuation(10.0, p=0.0, e=0.0, T=288.15)
