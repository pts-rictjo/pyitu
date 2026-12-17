import numpy as np
import pytest

from pyitu import (p526_delta_bullington_diffraction_loss,
                   p526_spherical_earth_diffraction_loss)


def test_p526_spherical_earth_short_path_clear_and_transhorizon_loss():
    clear = p526_spherical_earth_diffraction_loss(10.0, 30.0, 30.0, 1.0)
    shadow = p526_spherical_earth_diffraction_loss(80.0, 30.0, 30.0, 1.0)
    assert float(clear.attenuation_db) == pytest.approx(0.0, abs=1e-12)
    assert float(shadow.attenuation_db) > 0.0
    assert "first_residue_accuracy_condition_met" in shadow.diagnostics
    assert shadow.provenance["equations"] == [21, 22, 23, 24, 25]


def test_p526_delta_bullington_smooth_profile_reduces_to_spherical_earth():
    distance = np.linspace(0.0, 50.0, 251)
    terrain = np.full_like(distance, 125.0)
    delta = p526_delta_bullington_diffraction_loss(distance, terrain, 30.0, 30.0, 1.0)
    smooth = p526_spherical_earth_diffraction_loss(50.0, 30.0, 30.0, 1.0)
    assert float(delta.attenuation_db) == pytest.approx(float(smooth.attenuation_db), abs=1e-8)
    assert float(delta.components_db["spherical_earth_correction"]) >= 0.0
    assert delta.applicability["equations"] == list(range(49, 67))


def test_p526_delta_bullington_ridge_and_amsl_translation_invariance():
    distance = np.linspace(0.0, 20.0, 201)
    base = np.full_like(distance, 80.0)
    ridge = base + 35.0*np.exp(-0.5*((distance-10.0)/0.55)**2)
    clear = p526_delta_bullington_diffraction_loss(distance, base, 25.0, 25.0, 10.0)
    obstructed = p526_delta_bullington_diffraction_loss(distance, ridge, 25.0, 25.0, 10.0)
    translated = p526_delta_bullington_diffraction_loss(distance, ridge+1375.0, 25.0, 25.0, 10.0)
    assert float(obstructed.attenuation_db) >= float(clear.attenuation_db)
    assert float(obstructed.attenuation_db) > 0.0
    assert float(translated.attenuation_db) == pytest.approx(float(obstructed.attenuation_db), abs=1e-8)
    assert obstructed.diagnostics["actual_profile_bullington"]["case"] in ("line_of_sight", "trans_horizon")


def test_p526_delta_bullington_nonuniform_profile_and_input_guards():
    distance = np.array([0.0, 0.2, 0.8, 2.0, 4.5, 7.0, 10.0])
    terrain = np.array([20.0, 20.0, 24.0, 80.0, 30.0, 22.0, 20.0])
    result = p526_delta_bullington_diffraction_loss(distance, terrain, 12.0, 15.0, 2.4)
    assert np.isfinite(float(result.attenuation_db))
    assert result.geometry["path_length_km"] == pytest.approx(10.0)
    with pytest.raises(ValueError, match="strictly increasing"):
        p526_delta_bullington_diffraction_loss([0, 1, 1], [0, 1, 0], 10, 10, 1)
    with pytest.raises(ValueError, match="10 MHz"):
        p526_spherical_earth_diffraction_loss(10, 10, 10, 0.005)


def test_p526_spherical_earth_rejects_out_of_domain_surface_admittance():
    # Very low frequency/highly conducting vertical-polarization case drives K>1.
    with pytest.raises(ValueError, match="K>1"):
        p526_spherical_earth_diffraction_loss(
            100.0, 10.0, 10.0, 0.01, polarization="vertical",
            relative_permittivity=80.0, conductivity_s_m=10.0)


def _scalar_bullington_reference(distance, terrain, tx_agl, rx_agl, frequency_ghz, ae_km):
    """Independent scalar transcription of P.526-16 equations 49-57."""
    d = float(distance[-1]-distance[0])
    x = [float(v-distance[0]) for v in distance]
    hts = float(terrain[0]+tx_agl)
    hrs = float(terrain[-1]+rx_agl)
    ce = 1.0/ae_km
    interior = range(1, len(distance)-1)
    st = [(terrain[i]+500*ce*x[i]*(d-x[i])-hts)/x[i] for i in interior]
    str_ = (hrs-hts)/d
    stim = max(st)
    wavelength = 0.299792458/frequency_ghz
    if stim < str_:
        v = max((terrain[i]+500*ce*x[i]*(d-x[i])-
                 (hts*(d-x[i])+hrs*x[i])/d)*
                 np.sqrt(0.002*d/(wavelength*x[i]*(d-x[i]))) for i in interior)
        case = "line_of_sight"
    else:
        sr = [(terrain[i]+500*ce*x[i]*(d-x[i])-hrs)/(d-x[i]) for i in interior]
        srim = max(sr)
        db = (hrs-hts+srim*d)/(stim+srim)
        v = (hts+stim*db-(hts*(d-db)+hrs*db)/d)*np.sqrt(
            0.002*d/(wavelength*db*(d-db)))
        case = "trans_horizon"
    luc = 0.0 if v <= -0.78 else 6.9+20*np.log10(np.sqrt((v-0.1)**2+1)+v-0.1)
    lb = luc+(1-np.exp(-luc/6))*(10+0.02*d)
    return case, stim, str_, v, lb


@pytest.mark.parametrize("distance,terrain", [
    (np.array([0., 5., 10., 15., 20.]), np.array([100., 100., 150., 100., 100.])),
    (np.linspace(0., 50., 51), np.full(51, 100.)),
])
def test_p526_delta_bullington_actual_profile_matches_independent_scalar_equations(distance, terrain):
    tx, rx, frequency, ae = 30.0, 30.0, 1.0, 8500.0
    expected = _scalar_bullington_reference(distance, terrain, tx, rx, frequency, ae)
    result = p526_delta_bullington_diffraction_loss(
        distance, terrain, tx, rx, frequency, effective_earth_radius_km=ae)
    actual = result.diagnostics["actual_profile_bullington"]
    assert actual["case"] == expected[0]
    assert actual["s_tim_m_per_km"] == pytest.approx(expected[1], rel=1e-12)
    assert actual["s_tr_m_per_km"] == pytest.approx(expected[2], rel=1e-12)
    assert actual["v"] == pytest.approx(expected[3], rel=1e-11)
    assert actual["bullington_loss_db"] == pytest.approx(expected[4], rel=1e-11)


def test_p526_spherical_earth_first_residue_matches_independent_scalar_case():
    # This path is below marginal LoS, so equations (22)-(25) are exercised.
    d_km, h1, h2, f_ghz, ae_km = 40.0, 30.0, 30.0, 1.0, 8500.0
    result = p526_spherical_earth_diffraction_loss(d_km, h1, h2, f_ghz,
                                                   effective_earth_radius_km=ae_km)
    d_m, ae_m = d_km*1000.0, ae_km*1000.0
    m = d_m**2/(4*ae_m*(h1+h2))
    c = (h1-h2)/(h1+h2)
    b = 2*np.sqrt((m+1)/(3*m))*np.cos(np.pi/3+np.arccos(
        (3*c/2)*np.sqrt(3*m/(m+1)**3))/3)
    d1 = d_m/2*(1+b); d2 = d_m-d1
    h = ((h1-d1**2/(2*ae_m))*d2+(h2-d2**2/(2*ae_m))*d1)/d_m
    wavelength = 0.299792458/f_ghz
    hreq = 0.552*np.sqrt(d1*d2*wavelength/d_m)
    aem_km = 0.5*(d_m/(np.sqrt(h1)+np.sqrt(h2)))**2/1000
    fm = f_ghz*1000
    x = 2.188*fm**(1/3)*aem_km**(-2/3)*d_km
    y = 9.575e-3*fm**(2/3)*aem_km**(-1/3)*h1
    fx = 11+10*np.log10(x)-17.6*x if x >= 1.6 else -20*np.log10(x)-5.6488*x**1.425
    g = 17.6*np.sqrt(y-1.1)-5*np.log10(y-1.1)-8 if y > 2 else 20*np.log10(y+0.1*y**3)
    field = fx+2*g
    ah = max(-field, 0.0)
    expected = max((1-h/hreq)*ah, 0.0)
    assert float(result.attenuation_db) == pytest.approx(expected, rel=1e-10, abs=1e-10)


def test_p526_delta_bullington_los_branch_matches_independent_scalar_equations():
    distance = np.array([0.0, 2.0, 5.0, 8.0, 10.0])
    terrain = np.array([100.0, 100.0, 125.0, 100.0, 100.0])
    tx, rx, frequency, ae = 500.0, 450.0, 2.4, 8500.0
    expected = _scalar_bullington_reference(distance, terrain, tx, rx, frequency, ae)
    result = p526_delta_bullington_diffraction_loss(
        distance, terrain, tx, rx, frequency, effective_earth_radius_km=ae)
    actual = result.diagnostics["actual_profile_bullington"]
    assert expected[0] == "line_of_sight"
    assert actual["case"] == expected[0]
    assert actual["v"] == pytest.approx(expected[3], rel=1e-11)
    assert actual["bullington_loss_db"] == pytest.approx(expected[4], rel=1e-11)
