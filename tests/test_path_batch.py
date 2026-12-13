import numpy as np
import pytest

from pyitu.atmosphere import integrate_path_batch, integrate_path_samples


def _states(shape):
    pd = np.full(shape, 900.0, dtype=np.float64)
    e = np.full(shape, 8.0, dtype=np.float64)
    t = np.full(shape, 280.0, dtype=np.float64)
    ds = np.full(shape, 0.25, dtype=np.float64)
    return pd, e, t, ds


def test_batch_matches_individual_spatial_integrations():
    shape = (2, 3, 5)  # stations, satellites, path segments
    pd, e, t, ds = _states(shape)
    frequencies = np.array([[12.0, 20.0, 30.0], [12.0, 20.0, 30.0]])
    result = integrate_path_batch(frequencies, pd, e, t, ds)
    expected = np.empty(shape[:-1])
    for i in range(shape[0]):
        for j in range(shape[1]):
            expected[i, j] = integrate_path_samples(
                frequencies[i, j], pd[i, j], e[i, j], t[i, j], ds[i, j])
    np.testing.assert_allclose(result.attenuation_db, expected, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(result.path_length_km, 1.25)
    np.testing.assert_array_equal(result.valid_segment_count, 5)


def test_batch_scalar_frequency_and_padded_nan_segments():
    shape = (2, 4)
    pd, e, t, ds = _states(shape)
    mask = np.array([[1, 1, 1, 0], [1, 0, 0, 0]], dtype=bool)
    pd[~mask] = np.nan
    e[~mask] = np.nan
    t[~mask] = np.nan
    ds[~mask] = np.nan
    result = integrate_path_batch(20.0, pd, e, t, ds, valid_segment_mask=mask)
    reference = np.array([
        integrate_path_samples(20.0, np.full(3, 900.0), np.full(3, 8.0),
                               np.full(3, 280.0), np.full(3, 0.25)),
        integrate_path_samples(20.0, np.array([900.0]), np.array([8.0]),
                               np.array([280.0]), np.array([0.25])),
    ])
    np.testing.assert_allclose(result.attenuation_db, reference, rtol=1e-12)
    np.testing.assert_allclose(result.path_length_km, [0.75, 0.25])
    np.testing.assert_array_equal(result.valid_segment_count, [3, 1])


def test_batch_rejects_bad_frequency_shape_and_negative_lengths():
    pd, e, t, ds = _states((2, 3))
    with pytest.raises(ValueError, match="frequency"):
        integrate_path_batch(np.ones(4) * 20, pd, e, t, ds)
    ds[0, 0] = -1
    with pytest.raises(ValueError, match="segment lengths"):
        integrate_path_batch(20.0, pd, e, t, ds)


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_jax_batch_matches_numpy(dtype):
    pytest.importorskip("jax")
    import jax.numpy as jnp
    from pyitu import configure_jax_precision
    from pyitu.atmosphere.jax import integrate_path_batch_jit
    configure_jax_precision("float64")
    shape = (2, 3, 5)
    pd, e, t, ds = (x.astype(dtype) for x in _states(shape))
    frequencies = np.array([[12.0, 20.0, 30.0], [12.0, 20.0, 30.0]], dtype=dtype)
    expected = integrate_path_batch(frequencies, pd, e, t, ds)
    got = integrate_path_batch_jit(*(jnp.asarray(x) for x in
        (frequencies, pd, e, t, ds)))
    np.testing.assert_allclose(np.asarray(got[0]), expected.attenuation_db,
                               rtol=5e-5 if dtype is np.float32 else 2e-8,
                               atol=5e-7 if dtype is np.float32 else 2e-9)
    np.testing.assert_allclose(np.asarray(got[1]), expected.path_length_km)
    np.testing.assert_array_equal(np.asarray(got[2]), expected.valid_segment_count)


def _atmosphere_tile():
    from pyitu.atmosphere.fields import AtmosphereMetadata, AtmosphericField
    lat = np.array([0.0, 1.0])
    lon = np.array([10.0, 11.0])
    z = np.broadcast_to(np.array([0.0, 5.0, 10.0]), (2, 2, 3)).copy()
    p = np.broadcast_to(np.array([1000.0, 500.0, 100.0]), (2, 2, 3)).copy()
    t = np.broadcast_to(np.array([290.0, 260.0, 220.0]), (2, 2, 3)).copy()
    rho = np.broadcast_to(np.array([8.0, 2.0, 0.0]), (2, 2, 3)).copy()
    return AtmosphericField(lat, lon, z, p, t, rho,
                            AtmosphereMetadata("unit-test", "synthetic", None, None))


def test_sample_and_integrate_numpy_batch():
    from pyitu.atmosphere import sample_and_integrate_path_batch
    field = _atmosphere_tile()
    lat = np.array([[0.25, 0.25, 0.25], [0.75, 0.75, 0.75]])
    lon = np.array([[10.25, 10.25, 10.25], [10.75, 10.75, 10.75]])
    alt = np.array([[1.0, 3.0, 6.0], [1.0, 3.0, 6.0]])
    ds = np.full_like(alt, 0.2)
    result, valid = sample_and_integrate_path_batch(field, 20.0, lat, lon, alt, ds)
    assert valid.all()
    assert result.attenuation_db.shape == (2,)
    assert result.path_length_km.tolist() == pytest.approx([0.6, 0.6])


def test_sample_and_integrate_jax_batch():
    pytest.importorskip("jax")
    import jax.numpy as jnp
    from pyitu.atmosphere.jax import (prepare_jax_field,
        sample_and_integrate_path_batch_jit)
    from pyitu import configure_jax_precision
    configure_jax_precision("float64")
    field = prepare_jax_field(_atmosphere_tile(), precision="float64")
    lat = jnp.array([[0.25, 0.25, 0.25], [0.75, 0.75, 0.75]])
    lon = jnp.array([[10.25, 10.25, 10.25], [10.75, 10.75, 10.75]])
    alt = jnp.array([[1.0, 3.0, 6.0], [1.0, 3.0, 6.0]])
    ds = jnp.full_like(alt, 0.2)
    got = sample_and_integrate_path_batch_jit(field, 20.0, lat, lon, alt, ds)
    assert np.asarray(got[3]).all()
    assert np.asarray(got[0]).shape == (2,)
    np.testing.assert_allclose(np.asarray(got[1]), [0.6, 0.6])
