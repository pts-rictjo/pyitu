import numpy as np
import pytest
from pyitu.p838 import rain_coefficients, rain_gamma, table5


def test_p838_regression_reproduces_table5_reference_values():
    for f in [1, 10, 20, 50, 100, 1000]:
        kh, ah = rain_coefficients(f, 0, 0)
        kv, av = rain_coefficients(f, 0, 90)
        assert kh == pytest.approx(float(table5.loc[f, "kH"]), rel=0.012)
        assert ah == pytest.approx(float(table5.loc[f, "alphaH"]), rel=0.012)
        assert kv == pytest.approx(float(table5.loc[f, "kV"]), rel=0.012)
        assert av == pytest.approx(float(table5.loc[f, "alphaV"]), rel=0.012)


def test_p838_circular_and_tilted_coefficients():
    kh, ah = rain_coefficients(30, 45, 0)
    kv, av = rain_coefficients(30, 45, 90)
    kc, ac = rain_coefficients(30, 45, 45)
    assert kc == pytest.approx((kh + kv) / 2)
    assert ac == pytest.approx((kh*ah + kv*av)/(kh+kv))


def test_p838_gamma_scalar_vector_and_polarizations():
    assert rain_gamma(20, 0) == 0
    assert rain_gamma(20, 25, pol="H") > 0
    assert rain_gamma(20, 25, pol="V") > 0
    assert rain_gamma([10, 20], 25).shape == (2,)
    assert np.all(rain_gamma([10, 20], [10, 20]) > 0)


@pytest.mark.parametrize("args", [
    ((0.5, 10), {}), ((1001, 10), {}), ((10, -1), {}),
    ((10, 1), {"pol": "X"}), ((10, 1), {"elevation_deg": 91}),
])
def test_p838_rejects_invalid_inputs(args):
    positional, kwargs = args
    with pytest.raises(ValueError):
        rain_gamma(*positional, **kwargs)


def test_p838_frequency_by_geometry_broadcasting():
    k, a = rain_coefficients([10, 20, 30], [10, 30], [0, 45])
    assert k.shape == (3, 2)
    assert a.shape == (3, 2)
    assert np.all(k > 0)
    assert np.all((a > 0) & (a < 2))
