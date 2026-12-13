"""Parity and transformation tests for the optional JAX kernels."""
import numpy as np
import pytest

jax = pytest.importorskip("jax")
import jax.numpy as jnp

from pyitu import antennas
from pyitu.p835 import atmosphere_environment
from pyitu.p676 import gasattenuation
from pyitu.jax_backend import (
    p676_gasattenuation, p676_gasattenuation_jit,
    p835_atmosphere_environment, p835_atmosphere_environment_jit,
    f699_9, f699_9_jit, s1528_1,
)


def test_jax_p676_matches_numpy_scalar_and_vector():
    z = np.array([0.0, 5.0, 12.0, 20.0, 35.0])
    P, e, T, _ = atmosphere_environment(Z=z)
    p = P-e
    f = np.array([10.0, 22.23508, 60.0, 118.750334, 183.310087])
    expected = gasattenuation(f, p, e, T)
    actual = np.asarray(p676_gasattenuation(jnp.asarray(f), jnp.asarray(p), jnp.asarray(e), jnp.asarray(T)))
    compiled = np.asarray(p676_gasattenuation_jit(f, p, e, T))
    assert actual == pytest.approx(expected, rel=3e-6, abs=1e-10)
    assert compiled == pytest.approx(expected, rel=3e-6, abs=1e-10)


def test_jax_p676_broadcasts_frequency_and_atmosphere_axes():
    f = jnp.array([10.0, 60.0, 118.75])
    result = p676_gasattenuation(f, 900.0, 5.0, 280.0)
    assert result.shape == (3,)
    assert np.all(np.isfinite(np.asarray(result)))


def test_jax_p835_matches_numpy_profile_across_layer_boundaries():
    z = np.array([0.0, 5.0, 11.0, 11.01, 20.0, 32.0, 47.0, 51.0,
                  71.0, 84.0, 86.0, 90.0, 95.0, 100.0])
    expected = atmosphere_environment(Z=z)
    actual = p835_atmosphere_environment_jit(jnp.asarray(z))
    for got, want in zip(actual, expected):
        assert np.asarray(got) == pytest.approx(want, rel=2e-6, abs=2e-7)


def test_jax_f699_9_matches_numpy_and_jits():
    f = np.array([10.0, 80.0, 120.0])
    phi = np.array([0.0, 12.0, 60.0])
    expected = antennas.f699_9(f, phi, 1.2)
    actual = np.asarray(f699_9_jit(f, phi, 1.2))
    assert actual == pytest.approx(expected, rel=2e-6, abs=2e-6)


def test_jax_s1528_1_matches_numpy_and_vmaps():
    phi = np.array([0.0, 1.0, 3.0, 10.0, 30.0, 100.0])
    expected = antennas.s1528_1(18.8, phi, 35.0, 1.6, LN=-20, far_sidelobe=0.0)
    fn = jax.jit(lambda x: s1528_1(18.8, x, 35.0, 1.6, LN=-20.0, far_sidelobe_db=0.0))
    assert np.asarray(fn(jnp.asarray(phi))) == pytest.approx(expected, rel=2e-6, abs=2e-6)
    batched = jax.jit(jax.vmap(lambda x: s1528_1(18.8, x, 35.0, 1.6, LN=-20.0)))(jnp.asarray(phi))
    assert np.asarray(batched) == pytest.approx(expected, rel=2e-6, abs=2e-6)


def test_jax_p676_supports_station_satellite_frequency_broadcasting():
    # (station, satellite, frequency) is a convenient batched layout.
    freq = jnp.array([10.0, 60.0, 118.75])[None, None, :]
    pressure = jnp.array([[900.0, 800.0], [950.0, 850.0]])[:, :, None]
    vapour = jnp.array([[5.0, 4.0], [7.0, 3.0]])[:, :, None]
    temperature = jnp.array([[280.0, 270.0], [285.0, 265.0]])[:, :, None]
    result = jax.jit(p676_gasattenuation)(freq, pressure, vapour, temperature)
    assert result.shape == (2, 2, 3)
    assert np.all(np.isfinite(np.asarray(result)))


def test_p838_jax_coefficients_and_gamma_match_numpy():
    from pyitu.p838 import rain_coefficients, rain_gamma
    from pyitu.jax_backend import p838_rain_coefficients, p838_rain_gamma

    frequencies = np.array([1.0, 10.0, 20.0, 50.0, 100.0, 1000.0])
    elevations = np.array([0.0, 15.0, 45.0, 90.0])
    tilts = np.array([0.0, 30.0, 45.0, 90.0])
    for actual, expected in zip(
        p838_rain_coefficients(frequencies, elevations, tilts),
        rain_coefficients(frequencies, elevations, tilts),
    ):
        np.testing.assert_allclose(np.asarray(actual), expected, rtol=2e-6, atol=1e-10)

    for pol, tilt in [("H", 0.0), ("V", 90.0), ("C", 45.0), (None, 45.0)]:
        actual = p838_rain_gamma(frequencies, 25.0, elevation_deg=37.0, pol=pol)
        expected = rain_gamma(frequencies, 25.0, elevation_deg=37.0, pol=pol)
        np.testing.assert_allclose(np.asarray(actual), expected, rtol=2e-6, atol=1e-10)

    tilted = p838_rain_gamma(frequencies, 12.0, elevation_deg=22.0,
                             polarization_tilt_deg=17.5)
    expected = rain_gamma(frequencies, 12.0, elevation_deg=22.0,
                          polarization_tilt_deg=17.5)
    np.testing.assert_allclose(np.asarray(tilted), expected, rtol=2e-6, atol=1e-10)


def test_p838_jax_jit_vmap_and_frequency_geometry_broadcasting():
    import jax
    from pyitu.jax_backend import p838_rain_coefficients, p838_rain_gamma

    frequencies = jnp.array([10.0, 20.0, 30.0])
    elevations = jnp.array([10.0, 30.0])
    tilts = jnp.array([0.0, 45.0])
    compiled = jax.jit(p838_rain_coefficients)
    k, alpha = compiled(frequencies, elevations, tilts)
    assert k.shape == (3, 2)
    assert alpha.shape == (3, 2)
    assert np.all(np.asarray(k) > 0)

    vmapped = jax.vmap(lambda f: p838_rain_gamma(f, 20.0, pol="C"))(frequencies)
    compiled_gamma = jax.jit(p838_rain_gamma, static_argnames=("pol",))
    direct = compiled_gamma(frequencies, 20.0, pol="C")
    np.testing.assert_allclose(np.asarray(vmapped), np.asarray(direct), rtol=2e-6, atol=1e-7)
