import numpy as np
import pytest

from pyitu import antennas


def _reference_average(freq, phi, diameter):
    """Independent transcription of F.1245-3 main-text equations."""
    lam = antennas.c0/(freq*1e9)
    x = diameter/lam
    gm = 20*np.log10(x)+7.7
    g1 = 2+15*np.log10(x)
    phim = 20/x*np.sqrt(gm-g1)
    high = freq >= 70
    if x > 100:
        phir = 12.02*x**(-0.6)
        if phi < phim:
            return gm-2.5e-3*(x*phi)**2
        if phi < max(phim, phir):
            return g1
        if phi < (120 if high else 48):
            return 29-25*np.log10(phi)
        return -23 if high else -13
    if phi < phim:
        return gm-2.5e-3*(x*phi)**2
    if phi < (120 if high else 48):
        return 39-5*np.log10(x)-25*np.log10(phi)
    return (-13 if high else -3)-5*np.log10(x)


def test_f1245_3_ai110_dish_regimes_and_reference_equations():
    # 75.75 GHz: 0.2 m is D/lambda <= 100; 0.6 m is > 100.
    for diameter in (0.2, 0.6):
        for phi in (0.0, 0.2, 1.0, 5.0, 20.0, 47.0, 80.0, 121.0, 180.0):
            assert antennas.f1245_3(75.75, phi, diameter) == pytest.approx(
                _reference_average(75.75, phi, diameter), abs=1e-10)


def test_f1245_3_frequency_and_angle_boundaries():
    assert antennas.f1245_3(70.0, 0.0, 0.2) == pytest.approx(antennas.f1245_3(70.0, 0.0, 0.2))
    with pytest.raises(ValueError, match="1 to 86 GHz"):
        antennas.f1245_3(86.01, 1.0, 0.2)
    with pytest.raises(ValueError):
        antennas.f1245_3(75.75, 181.0, 0.2)
    with pytest.raises(ValueError):
        antennas.f1245_3(75.75, 1.0, 0.0)


def test_f1245_3_generalized_is_distinct_and_finite():
    for diameter in (0.2, 0.6):
        values = antennas.f1245_3_generalized(75.75, np.array([0., .2, 1., 5., 20., 80., 180.]), diameter)
        assert values.shape == (7,)
        assert np.all(np.isfinite(values))
    assert antennas.f1245_3_generalized(75.75, 20.0, 0.2) != pytest.approx(
        antennas.f1245_3(75.75, 20.0, 0.2))


def test_f1245_note7_polarization_adjustment_is_explicit_and_bounded():
    x = 0.2*75.75e9/antennas.c0
    phi3 = 35.0/x
    normal = antennas.f1245_3(75.75, phi3/2, 0.2)
    adjusted = antennas.f1245_3(75.75, phi3/2, 0.2, polarization_advantage=True)
    assert adjusted == pytest.approx(normal-1.7)
    assert antennas.f1245_3(75.75, phi3*1.1, 0.2, polarization_advantage=True) == pytest.approx(
        antennas.f1245_3(75.75, phi3*1.1, 0.2))


def test_f1245_3_numpy_jax_parity_and_jit():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from pyitu.jax_backend import f1245_3, f1245_3_generalized
    phi = np.array([0., .2, 1., 5., 20., 80., 121., 180.])
    for d in (0.2, 0.6):
        for numpy_fn, jax_fn in ((antennas.f1245_3, f1245_3),
                                 (antennas.f1245_3_generalized, f1245_3_generalized)):
            expected = numpy_fn(75.75, phi, d)
            actual = np.asarray(jax.jit(jax_fn)(75.75, jnp.asarray(phi), d))
            assert actual == pytest.approx(expected, abs=6e-4)


def test_f1245_registry_metadata():
    from pyitu.registry import get_model
    model = get_model("itu-r-f.1245-3")
    assert model.revision == "3"
    assert "f1245_3" in model.functions
    assert model.status == "implemented-with-caveats"


def test_f1245_3_accepts_explicit_study_peak_gains():
    # PTB AI 1.10 nominal gains differ slightly from the geometric aperture
    # estimate; study configurations should pass their documented Gmax.
    assert antennas.f1245_3(75.75, 0.0, 0.2, Gmax=41.5) == pytest.approx(41.5)
    assert antennas.f1245_3(75.75, 0.0, 0.6, Gmax=51.0) == pytest.approx(51.0)


def test_f1245_generalized_annex1_outer_sidelobe_equations():
    # Independently evaluate Annex 1 equations (1b1) and (3b1) at 75.75 GHz.
    f, phi = 75.75, 20.0
    for diameter in (0.2, 0.6):
        x = diameter*f*1e9/antennas.c0
        if x > 100:
            phi_r = 15.85*x**(-0.6)
            F = 10*np.log10(0.9*np.sin(np.pi*phi/(2*phi_r))**2+0.1)
            expected = 32-25*np.log10(phi)+F
        else:
            phi_r = 39.8*x**(-0.8)
            F = 10*np.log10(0.9*np.sin(np.pi*phi/(2*phi_r))**2+0.1)
            expected = 42-5*np.log10(x)-25*np.log10(phi)+F
        assert antennas.f1245_3_generalized(f, phi, diameter) == pytest.approx(expected)
