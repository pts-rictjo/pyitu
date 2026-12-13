import numpy as np
import pytest

jax = pytest.importorskip("jax")
import jax.numpy as jnp

from pyitu.p835 import seasonal_atmosphere_environment
from pyitu.jax_backend import (
    p835_seasonal_atmosphere_environment,
    p835_seasonal_atmosphere_environment_jit,
)


@pytest.mark.parametrize("latitude,season", [
    (0.0, "summer"), (15.0, "winter"), (30.0, "summer"),
    (30.0, "winter"), (45.0, "summer"), (45.0, "winter"),
    (52.5, "summer"), (52.5, "winter"), (60.0, "summer"),
    (75.0, "winter"), (-30.0, "summer"), (-52.5, "winter"),
    (10.0, "spring"), (10.0, "autumn"),
])
def test_jax_seasonal_matches_numpy(latitude, season):
    z = np.array([0.0, 1.0, 5.0, 10.0, 15.0, 17.0, 30.0, 47.0,
                  52.0, 53.0, 72.0, 80.0, 90.0, 100.0])
    expected = seasonal_atmosphere_environment(z, latitude, season)
    actual = p835_seasonal_atmosphere_environment(jnp.asarray(z), latitude, season)
    for a, e in zip(actual, expected):
        np.testing.assert_allclose(np.asarray(a), e, rtol=2e-6, atol=2e-6)


def test_jax_seasonal_jit_and_elementwise_broadcasting():
    z = jnp.array([0.0, 5.0, 12.0, 30.0, 55.0, 80.0])
    lat = jnp.array([0.0, 20.0, 35.0, 47.0, 60.0, -70.0])
    compiled = p835_seasonal_atmosphere_environment_jit(z, lat, season="summer")
    eager = p835_seasonal_atmosphere_environment(z, lat, season="summer")
    for a, b in zip(compiled, eager):
        np.testing.assert_allclose(np.asarray(a), np.asarray(b), rtol=1e-6)
    assert all(isinstance(v, jax.Array) for v in compiled)


def test_jax_seasonal_vmap():
    z = jnp.array([0.0, 5.0, 15.0, 40.0, 75.0])
    latitudes = jnp.array([-65.0, -45.0, 0.0, 45.0, 65.0])
    vmapped = jax.jit(jax.vmap(lambda lat: p835_seasonal_atmosphere_environment(
        z, lat, season="winter")))(latitudes)
    for i, lat in enumerate(np.asarray(latitudes)):
        expected = seasonal_atmosphere_environment(np.asarray(z), float(lat), "winter")
        for k in range(4):
            np.testing.assert_allclose(np.asarray(vmapped[k][i]), expected[k], rtol=2e-6, atol=2e-6)
