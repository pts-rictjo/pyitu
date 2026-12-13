"""Optional independent comparison with ITU-Rpy's P.676-13 implementation.

Install with: pip install 'pyitu[external-validation]'
ITU-Rpy is an independent implementation and is pinned to P.676-13 here.
"""
import numpy as np
import pytest

itur = pytest.importorskip("itur")
from itur.models import itu676

from pyitu.p676 import gasattenuation
from pyitu.p835 import atmosphere_environment, dry_air_pressure, water_vapour_density


def test_against_independent_iturpy_p676_13():
    itu676.change_version(13)
    P, e, T, _ = atmosphere_environment(Z=0.0)
    p_dry = dry_air_pressure(P, e)
    rho = water_vapour_density(0.0, P, T)
    frequencies = np.array([1.0, 10.0, 22.23508, 50.0, 60.0, 70.0,
                            118.750334, 183.310087, 325.152888, 500.0, 834.145546, 1000.0])
    expected_raw = itu676.gamma_exact(frequencies, p_dry, rho, T)
    expected = np.asarray(getattr(expected_raw, "value", expected_raw), dtype=float)
    actual = gasattenuation(frequencies, p_dry, e, T)
    # Same P.676-13 equations and tables, allowing for floating-point summation.
    np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=1e-12)
