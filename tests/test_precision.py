import numpy as np
import pytest
from pyitu.precision import resolve_precision, configure_jax_precision


def test_resolve_precision_auto_from_inputs():
    assert resolve_precision('auto', np.ones(3, np.float32)).name == 'float32'
    assert resolve_precision('auto', np.ones(3, np.float64)).name == 'float64'
    assert resolve_precision('auto', np.ones(3, np.float32), np.ones(2, np.float64)).name == 'float64'


def test_explicit_precision_overrides_input():
    assert resolve_precision('float64', np.ones(3, np.float32)).numpy_dtype == np.dtype('float64')
    assert resolve_precision('float32', np.ones(3, np.float64)).numpy_dtype == np.dtype('float32')


def test_invalid_precision_rejected():
    with pytest.raises(ValueError):
        resolve_precision('float16')


def test_jax_field_preparation_preserves_selected_precision():
    jax = pytest.importorskip('jax')
    jnp = pytest.importorskip('jax.numpy')
    from types import SimpleNamespace
    from pyitu.atmosphere.jax.sampling import prepare_jax_field
    field = SimpleNamespace(
        latitudes_deg=np.array([0, 1], dtype=np.float32),
        longitudes_deg=np.array([0, 1], dtype=np.float32),
        altitude_km_amsl=np.ones((2, 2, 2), dtype=np.float32),
        pressure_total_hpa=np.ones((2, 2, 2), dtype=np.float32),
        temperature_k=np.ones((2, 2, 2), dtype=np.float32)*280,
        water_vapour_density_g_m3=np.ones((2, 2, 2), dtype=np.float32),
    )
    f32 = prepare_jax_field(field, 'float32')
    assert all(x.dtype == jnp.float32 for x in f32)
    f64 = prepare_jax_field(field, 'float64')
    assert all(x.dtype == jnp.float64 for x in f64)
    # Demonstrate that conversion is real, while documenting source precision:
    x = np.asarray([1.0000000001], dtype=np.float64)
    assert np.asarray(jnp.asarray(x, dtype=jnp.float64))[0] == x[0]


def test_p676_jax_path_returns_selected_dtype():
    pytest.importorskip('jax')
    import jax.numpy as jnp
    from pyitu.precision import configure_jax_precision
    from pyitu.atmosphere.jax.propagation import p676_slant_path_jax
    for name, dtype in [('float32', jnp.float32), ('float64', jnp.float64)]:
        policy = configure_jax_precision(name)
        result = p676_slant_path_jax(
            jnp.asarray(20.0, dtype=dtype),
            jnp.full((3,), 1013.0, dtype=dtype),
            jnp.full((3,), 280.0, dtype=dtype),
            jnp.full((3,), 7.5, dtype=dtype),
            jnp.asarray([0.0, 0.1, 0.2], dtype=dtype),
            jnp.full((3,), 0.1, dtype=dtype),
            jnp.asarray(30.0, dtype=dtype),
        )
        assert result.dtype == dtype
        assert np.isfinite(np.asarray(result)).all()


def test_p838_jax_coefficients_follow_input_dtype():
    pytest.importorskip('jax')
    import jax.numpy as jnp
    from pyitu.jax_backend import p838_rain_coefficients
    for dtype in (jnp.float32, jnp.float64):
        result = p838_rain_coefficients(jnp.asarray([10.0, 30.0], dtype=dtype))
        assert all(x.dtype == dtype for x in result)
