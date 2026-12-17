import pytest
from pyitu import antennas


def test_reference_patterns_have_finite_boresight_values():
    assert antennas.f699(10.0, 0.0, 1.0) > 0
    assert antennas.ap8(12.0, 0.0, 1.0) > 0
    assert antennas.ap30B(12.0, 0.0, 1.0) > 0
    assert antennas.ap30Baeq29(12.0, 0.0, 1.0) > 0
    assert antennas.s672(40.0, 0.0, 0.5) == pytest.approx(40.0)
    assert antennas.s1528(40.0, 0.0) == pytest.approx(40.0)


def test_f699_rejects_out_of_domain_and_has_explicit_legacy_range():
    with pytest.raises(ValueError):
        antennas.f699(100.0, 1.0, 1.0)
    with pytest.raises(ValueError):
        antennas.f699(10.0, 181.0, 1.0)


def test_s465_uses_off_axis_angle_not_frequency_for_48_degree_breakpoint():
    # With a 1 m dish at 10 GHz, phi_min is below 48 degrees.
    assert antennas.p465(10.0, 20.0, 1.0) == pytest.approx(32-25*__import__('math').log10(20))
    assert antennas.p465(10.0, 60.0, 1.0) == pytest.approx(-10.0)


def test_s465_rejects_angles_outside_sidelobe_pattern_domain():
    with pytest.raises(ValueError):
        antennas.p465(10.0, 0.1, 1.0)


def test_s672_4_uses_itu_half_power_beamwidth_convention():
    # At psi=2.58*psi0 the -20 dB plateau begins (S.672-4 Annex 1, Fig. 1).
    assert antennas.s672_4(40.0, 0.0, 0.5, -20) == pytest.approx(40.0)
    assert antennas.s672_4(40.0, 2.58*0.5, 0.5, -20) == pytest.approx(20.0308)
    assert antennas.s672(40.0, 2.58*0.5, 1.0, -20) == pytest.approx(20.0308)


def test_piecewise_pattern_values_defined_at_breakpoints():
    # The former strict > comparisons left exact breakpoints without a value.
    value = antennas.ap30B(12.0, 10**(42/25), 1.0)
    assert value == pytest.approx(value)


def test_s465_note5_uses_2p5_degree_minimum_for_small_aperture():
    # D/lambda = 20 at 10 GHz; S.465-6 Note 5 specifies phi_min = 2.5 degrees.
    with pytest.raises(ValueError, match="phi_min=2.5"):
        antennas.p465(10.0, 2.0, 20*antennas.c0/(10e9))
    assert antennas.p465(10.0, 2.5, 20*antennas.c0/(10e9)) == pytest.approx(32-25*__import__('math').log10(2.5))


def test_versioned_legacy_aliases_are_available():
    assert antennas.f699_8 is antennas.f699
    assert antennas.s1528_0 is antennas.s1528


def test_f699_9_published_equation_regions_and_domain():
    import numpy as np
    # D/lambda <= 100 branch: transition is at 100 lambda/D.
    f = 10.0
    D = 0.09
    x = D*f*1e9/antennas.c0
    g1 = 2 + 15*np.log10(x)
    phi1 = 100/x
    assert antennas.f699_9(f, 0.0, D) == pytest.approx(20*np.log10(x)+7.7)
    assert antennas.f699_9(f, phi1*0.96, D) == pytest.approx(g1)
    expected = 52 - 10*np.log10(x) - 25*np.log10(phi1*1.1)
    assert antennas.f699_9(f, phi1*1.1, D) == pytest.approx(expected)
    assert antennas.f699_9(f, np.array([0.0, 10.0]), D).shape == (2,)
    with pytest.raises(ValueError):
        antennas.f699_9(200.0, 1.0, D)


def test_s1528_1_matches_annex1_meo_example_values():
    # Corrected name below avoids relying on the former S.1528-0 function.
    assert antennas.s1528_1(18.8, 0.0, 35.0, 1.6, LN=-20, far_sidelobe=0.0) == pytest.approx(35.0)
    # S.1528-1 Annex 1 example: LEO, Gm=35 dBi, psi_b=1.6 deg,
    # Ls=-6.75 dB, Y=2.4 deg, Z=20.4 deg, LF=5 dBi.
    assert antennas.s1528_1_orbit_class(18.8, 2.4, 35.0, 1.6, "LEO", far_sidelobe=5.0) == pytest.approx(28.25)
    assert antennas.s1528_1_orbit_class(18.8, 20.4, 35.0, 1.6, "LEO", far_sidelobe=5.0) == pytest.approx(5.0, abs=0.02)
    # MEO Annex 1 example: Y=3.2 deg, Ls=-12 dB.
    assert antennas.s1528_1_orbit_class(18.8, 3.2, 35.0, 1.6, "MEO", far_sidelobe=3.0) == pytest.approx(23.0)


def test_s1528_1_array_and_validation():
    import numpy as np
    g = antennas.s1528_1(12.0, np.array([0.0, 10.0, 100.0]), 40.0, 1.0)
    assert g.shape == (3,)
    assert np.all(np.isfinite(g))
    with pytest.raises(ValueError):
        antennas.s1528_1(30.0, 1.0, 40.0, 1.0)


def test_s1528_1_transition_to_far_sidelobe_is_continuous():
    import math
    gm, psi_b, ln, lf = 35.0, 1.6, -20.0, 0.0
    y = 6.32*psi_b*10**(0.04*(gm+ln-lf))
    assert antennas.s1528_1(18.8, y, gm, psi_b, LN=ln, far_sidelobe=lf) == pytest.approx(lf)
    assert antennas.s1528_1(18.8, y+1e-5, gm, psi_b, LN=ln, far_sidelobe=lf) == pytest.approx(lf)


def test_s1528_1_out_of_scope_override_is_explicit():
    # The model remains protected by default but can be deliberately forced
    # by a higher-level study configuration that records the extrapolation.
    with pytest.raises(ValueError, match="below 30 GHz"):
        antennas.s1528_1(75.75, 5.0, 40.0, 1.0)
    forced = antennas.s1528_1(75.75, 5.0, 40.0, 1.0, allow_out_of_scope=True)
    assert __import__("math").isfinite(forced)
    with pytest.raises(ValueError, match="below 30 GHz"):
        antennas.s1528_1_orbit_class(75.75, 5.0, 40.0, 1.0)
    forced_orbit = antennas.s1528_1_orbit_class(75.75, 5.0, 40.0, 1.0,
                                                allow_out_of_scope=True)
    assert __import__("math").isfinite(forced_orbit)
