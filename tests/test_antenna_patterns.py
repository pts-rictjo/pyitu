import numpy as np
import pytest

from pyitu.antenna_patterns import AntennaPattern


def make_pattern(periodic=True):
    az = np.array([-180., -90., 0., 90.])
    el = np.array([-10., 0., 10.])
    # Smooth analytic surface: bilinear interpolation is exact within cells.
    aa, ee = np.meshgrid(az, el)
    co = 20.0 - 0.01 * aa + 0.2 * ee
    cross = co - 25.0
    return AntennaPattern(az, el, co, cross, periodic_azimuth=periodic,
                          metadata={"source": "synthetic test"})


def test_bilinear_interpolation_exact_for_plane():
    p = make_pattern()
    assert p.evaluate(45.0, 5.0) == pytest.approx(20 - .45 + 1.0)
    assert p.evaluate(np.array([0., 45.]), np.array([0., 5.])).shape == (2,)


def test_periodic_azimuth_wraps_across_seam():
    p = make_pattern()
    # -181 and +179 refer to the same direction.
    assert p.evaluate(-181., 0.) == pytest.approx(p.evaluate(179., 0.))
    assert p.evaluate(539., 0.) == pytest.approx(p.evaluate(179., 0.))


def test_nonperiodic_grid_clamps():
    p = make_pattern(periodic=False)
    assert p.evaluate(-500., 0.) == pytest.approx(p.evaluate(-180., 0.))
    assert p.evaluate(500., 20.) == pytest.approx(p.evaluate(90., 10.))


def test_cross_polar_selection_and_missing_data():
    p = make_pattern()
    assert p.evaluate(0., 0., polarization="cross") == pytest.approx(-5.)
    with pytest.raises(ValueError):
        AntennaPattern([-1, 1], [-1, 1], np.zeros((2, 2))).evaluate(0, 0, polarization="cross")


def test_validation_rejects_bad_grid_and_shape():
    with pytest.raises(ValueError):
        AntennaPattern([0, 0], [-1, 1], np.zeros((2, 2)))
    with pytest.raises(ValueError):
        AntennaPattern([-1, 1], [-1, 1], np.zeros((3, 2)))


def test_npz_roundtrip(tmp_path):
    p = make_pattern()
    path = tmp_path / "pattern.npz"
    p.to_npz(path)
    q = AntennaPattern.from_npz(path)
    assert q.metadata == p.metadata
    assert q.periodic_azimuth is True
    assert np.array_equal(q.co_polar_db, p.co_polar_db)
    assert np.array_equal(q.cross_polar_db, p.cross_polar_db)


def test_jax_evaluator_matches_numpy_and_jits():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    p = make_pattern()
    az = np.array([-181., -90., 22.5, 179., 541.])
    el = np.array([-12., -5., 3., 12., 0.])
    expected = p.evaluate(az, el)
    actual = np.asarray(p.evaluate_jax(jnp.asarray(az), jnp.asarray(el)))
    compiled = np.asarray(jax.jit(lambda a, e: p.evaluate_jax(a, e))(jnp.asarray(az), jnp.asarray(el)))
    assert actual == pytest.approx(expected, abs=5e-6)
    assert compiled == pytest.approx(expected, abs=5e-6)


def test_jax_vmap_batched_patterns():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    p = make_pattern()
    fn = jax.jit(jax.vmap(lambda a, e: p.evaluate_jax(a, e)))
    got = np.asarray(fn(jnp.array([0., 45., 90.]), jnp.array([0., 2., 4.])))
    want = p.evaluate([0., 45., 90.], [0., 2., 4.])
    assert got == pytest.approx(want, abs=5e-6)


def test_prepared_pattern_arrays_are_read_only():
    p = make_pattern()
    with pytest.raises(ValueError):
        p.co_polar_db[0, 0] = 123.0
    with pytest.raises(TypeError):
        p.metadata["new"] = "mutation"
