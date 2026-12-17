import numpy as np
import pytest

from pyitu.p619 import p619_gaseous_attenuation
from pyitu.p676_path import radio_refractive_index
from pyitu.p835 import atmosphere_environment, water_vapour_density


def _profile():
    z = np.linspace(0.0, 100.0, 1001)
    pressure, _, temperature, _ = atmosphere_environment(Z=z)
    rho = water_vapour_density(z, pressure, temperature)
    return z, pressure, temperature, rho


def test_p619_nadir_earth_space_and_space_earth_are_reciprocal():
    z, p, t, rho = _profile()
    up = p619_gaseous_attenuation(83.5, z, p, t, rho,
        earth_station_altitude_km=0.0, space_station_altitude_km=1000.0,
        direction="earth_to_space", earth_elevation_deg=90.0)
    down = p619_gaseous_attenuation(83.5, z, p, t, rho,
        earth_station_altitude_km=0.0, space_station_altitude_km=1000.0,
        direction="space_to_earth", space_elevation_deg=-90.0)
    assert float(up.result.attenuation_db) > 0
    assert float(down.result.attenuation_db) == pytest.approx(float(up.result.attenuation_db), rel=1e-10)
    np.testing.assert_allclose(up.layer_path_length_km, up.layer_thickness_km, rtol=0, atol=1e-12)
    np.testing.assert_allclose(down.layer_path_length_km, down.layer_thickness_km, rtol=0, atol=1e-12)
    assert up.result.model == "itu-r-p.619-6-attachment-c-gases"
    assert up.result.edition == "6"


def test_p619_oblique_reciprocal_ray_geometry():
    z, p, t, rho = _profile()
    he, hs, earth_el = 0.5, 1200.0, 35.0
    pe = np.interp(he, z, p); te = np.interp(he, z, t); reho = np.interp(he, z, rho)
    ne = float(radio_refractive_index(pe-reho*te/216.7, reho*te/216.7, te))
    cos_space = (6371.0+he)*ne*np.cos(np.deg2rad(earth_el))/(6371.0+hs)
    space_phi = -float(np.rad2deg(np.arccos(cos_space)))
    up = p619_gaseous_attenuation(60.0, z, p, t, rho,
        earth_station_altitude_km=he, space_station_altitude_km=hs,
        direction="earth_to_space", earth_elevation_deg=earth_el)
    down = p619_gaseous_attenuation(60.0, z, p, t, rho,
        earth_station_altitude_km=he, space_station_altitude_km=hs,
        direction="space_to_earth", space_elevation_deg=space_phi)
    assert float(up.result.attenuation_db) == pytest.approx(float(down.result.attenuation_db), rel=2e-8)
    # For the reciprocal ray, the descending-ray terminal incidence is the
    # Earth-side elevation supplied to the ascending calculation.
    assert down.incident_elevation_deg == pytest.approx(earth_el, abs=1e-7)


def test_p619_frequency_vector_and_provenance():
    z, p, t, rho = _profile()
    out = p619_gaseous_attenuation([71.0, 83.5, 86.0], z, p, t, rho,
        direction="earth_to_space", earth_elevation_deg=20.0)
    assert out.result.attenuation_db.shape == (3,)
    assert np.all(np.isfinite(out.result.attenuation_db))
    assert out.result.provenance["recommendation"] == "ITU-R P.619-6"
    assert "gaseous" in out.result.components_db


@pytest.mark.parametrize("kwargs", [
    {"direction": "earth_to_space"},
    {"direction": "earth_to_space", "earth_elevation_deg": -1.0},
    {"direction": "space_to_earth", "space_elevation_deg": 1.0},
])
def test_p619_rejects_unsupported_or_missing_geometry(kwargs):
    z, p, t, rho = _profile()
    with pytest.raises(ValueError):
        p619_gaseous_attenuation(83.5, z, p, t, rho, **kwargs)


def test_p619_rejects_profile_without_station_coverage():
    z, p, t, rho = _profile()
    with pytest.raises(ValueError, match="cover the Earth-station altitude"):
        p619_gaseous_attenuation(83.5, z, p, t, rho,
            earth_station_altitude_km=101.0, space_station_altitude_km=1200.0,
            direction="earth_to_space", earth_elevation_deg=90.0)


def test_p619_below_one_ghz_gas_attenuation_is_ignored_and_scope_is_enforced():
    z, p, t, rho = _profile()
    out = p619_gaseous_attenuation([0.1, 0.5, 1.0], z, p, t, rho,
        direction="earth_to_space", earth_elevation_deg=90.0)
    assert out.result.attenuation_db[0] == 0.0
    assert out.result.attenuation_db[1] == 0.0
    assert out.result.attenuation_db[2] > 0.0
    with pytest.raises(ValueError, match="overall frequency scope"):
        p619_gaseous_attenuation(101.0, z, p, t, rho,
            direction="earth_to_space", earth_elevation_deg=90.0)


def test_p619_clear_air_basic_loss_combines_free_space_and_gases():
    from pyitu.p619 import p619_clear_air_basic_transmission_loss
    z, p, t, rho = _profile()
    result = p619_clear_air_basic_transmission_loss(
        1200.0, [71.0, 83.5], z, p, t, rho,
        direction="earth_to_space", earth_elevation_deg=45.0)
    expected_fs = 92.45 + 20*np.log10(np.array([71.0, 83.5])*1200.0)
    np.testing.assert_allclose(result.components_db["free_space"], expected_fs)
    np.testing.assert_allclose(result.attenuation_db,
        result.components_db["free_space"] + result.components_db["gaseous"])
    assert result.status == "partial"
    assert "not included" in result.warnings[-1]


def test_p619_negative_elevation_virtual_terminal_path_is_finite_and_validated():
    z, p, t, rho = _profile()
    out = p619_gaseous_attenuation(
        83.5, z, p, t, rho,
        earth_station_altitude_km=5.0,
        space_station_altitude_km=1200.0,
        direction="earth_to_space",
        earth_elevation_deg=-0.5,
    )
    hmin = out.result.diagnostics["virtual_terminal_altitude_km"]
    assert 0.0 < hmin < 5.0
    assert out.result.validity["negative_elevation_case"] is True
    assert out.result.attenuation_db > 0.0
    assert np.all(np.isfinite(out.layer_path_length_km))
    assert np.all(out.layer_path_length_km >= 0.0)
    assert out.layer_bottom_km[0] == pytest.approx(hmin, abs=1e-8)
    # The virtual-terminal segment is traversed twice below the Earth
    # station altitude and once above it.
    below = out.layer_bottom_km < 5.0 - 1e-10
    assert np.any(below)
    assert np.all(out.layer_path_length_km[below] > 0.0)
    assert 44 in out.result.provenance["equations"]
    assert 47 in out.result.provenance["equations"]


def test_p619_negative_elevation_rejects_virtual_terminal_below_profile_or_sea_level():
    z, p, t, rho = _profile()
    with pytest.raises(ValueError, match="below sea level"):
        p619_gaseous_attenuation(
            83.5, z, p, t, rho,
            earth_station_altitude_km=0.5,
            space_station_altitude_km=1200.0,
            direction="earth_to_space",
            earth_elevation_deg=-1.0,
        )


def test_p619_tropospheric_scintillation_signed_statistics_and_gain_aperture():
    from pyitu.p619 import p619_tropospheric_scintillation
    out = p619_tropospheric_scintillation(
        [20.0, 40.0], 30.0, [1.0, 99.0], 300.0,
        antenna_gain_dbi=45.0,
    )
    assert out.status == "ok"
    assert out.mode == "statistical"
    assert out.attenuation_db is None  # statistical result uses exceedance curves
    signed = out.diagnostics["requested_signed_variability_db"]
    assert signed[0] < 0.0  # enhancement for p <= 50%
    assert signed[1] > 0.0  # fade for p > 50%
    assert out.diagnostics["sigma_db"].shape == (2,)
    curve = out.exceedance_curves["tropospheric_scintillation_fades"]
    assert np.all(np.diff(curve.probability_percent) > 0)
    assert np.all(np.diff(curve.attenuation_db, axis=-1) <= 1e-8)
    assert 50 in out.provenance["equations"]


def test_p619_tropospheric_scintillation_validates_inputs():
    from pyitu.p619 import p619_tropospheric_scintillation
    with pytest.raises(ValueError, match="4..100 GHz"):
        p619_tropospheric_scintillation(101.0, 30.0, 1.0, 300.0,
                                       effective_antenna_diameter_m=1.0)
    with pytest.raises(ValueError, match="5..90 degrees"):
        p619_tropospheric_scintillation(83.5, 4.9, 1.0, 300.0,
                                       effective_antenna_diameter_m=1.0)
    with pytest.raises(ValueError, match="exactly one"):
        p619_tropospheric_scintillation(83.5, 30.0, 1.0, 300.0)



def test_p619_beam_spreading_matches_p834_equation_reference_values():
    from pyitu.p619 import p619_beam_spreading_loss
    # Independently evaluated P.834-9 equations (15)-(16), h=0.1 km.
    out = p619_beam_spreading_loss([1.0, 5.0, 9.0], 0.1)
    theta = np.array([1.0, 5.0, 9.0])
    h = 0.1
    numerator = 0.5411 + 0.07446*theta + h*(0.06272+0.0276*theta) + h*h*0.008288
    denominator = 1.728 + 0.5411*theta + 0.03723*theta**2 + h*(0.1815+0.06272*theta+0.01380*theta**2) + h*h*(0.01727+0.008288*theta)
    expected = -10.0*np.log10(1.0-numerator/denominator**2)
    np.testing.assert_allclose(out.attenuation_db, expected, rtol=1e-12, atol=1e-12)
    assert out.provenance["method"] == "ITU-R P.834-9 section 5"
    assert out.status == "ok"


def test_p619_beam_spreading_broadcast_and_domain_validation():
    from pyitu.p619 import p619_beam_spreading_loss
    out = p619_beam_spreading_loss(np.array([[0.0], [3.0]]), np.array([0.0, 1.0, 5.0]))
    assert out.attenuation_db.shape == (2, 3)
    assert np.all(out.attenuation_db > 0.0)
    for theta, h in [(10.0, 1.0), (2.0, -0.1), (2.0, 5.1)]:
        with pytest.raises(ValueError):
            p619_beam_spreading_loss(theta, h)


def test_p619_attachment_c_figure3_reference_scenario_regression():
    """Recreate P.619-6 Fig. 3 input scenario and guard the computed curve.

    These are regression checkpoints from the implementation, not digitized
    official plot coordinates; the atmospheric water-vapour profile follows
    the Recommendation's rho=rho0*exp(-h/2) prescription.
    """
    z = np.linspace(0.0, 100.0, 2001)
    pressure, _, temperature, _ = atmosphere_environment(Z=z)
    rho = 7.5 * np.exp(-z / 2.0)
    elevations = [90.0, 45.0, 20.0, 10.0, 5.0, 1.0]
    values = []
    for elevation in elevations:
        result = p619_gaseous_attenuation(
            30.0, z, pressure, temperature, rho,
            earth_station_altitude_km=1.0, space_station_altitude_km=100.0,
            direction="earth_to_space", earth_elevation_deg=elevation,
        )
        values.append(float(result.result.attenuation_db))
    np.testing.assert_allclose(
        values, [0.156, 0.220, 0.454, 0.886, 1.704, 5.529],
        rtol=0.012, atol=0.002,
    )
    assert np.all(np.diff(values) > 0.0)


def test_p619_attachment_c_figure4_reverse_path_and_earth_intersection():
    z = np.linspace(0.0, 100.0, 2001)
    pressure, _, temperature, _ = atmosphere_environment(Z=z)
    rho = 7.5 * np.exp(-z / 2.0)
    result = p619_gaseous_attenuation(
        30.0, z, pressure, temperature, rho,
        earth_station_altitude_km=1.0, space_station_altitude_km=100.0,
        direction="space_to_earth", space_elevation_deg=-10.0,
    )
    assert float(result.result.attenuation_db) == pytest.approx(5.401, rel=0.01)
    with pytest.raises(ValueError, match="does not intersect"):
        p619_gaseous_attenuation(
            30.0, z, pressure, temperature, rho,
            earth_station_altitude_km=1.0, space_station_altitude_km=100.0,
            direction="space_to_earth", space_elevation_deg=-9.9,
        )


def test_p619_single_entry_equation14_composition_includes_all_signed_terms():
    from pyitu.p619 import (p619_single_entry_clear_air_basic_transmission_loss,
                            p619_beam_spreading_loss)
    distance = np.array([1000.0, 1200.0])
    frequency = np.array([71.0, 83.5])
    gas = np.array([0.8, 1.1])
    theta = np.array([3.0, 12.0])
    depol = np.array([0.2, 0.3])
    scint = np.array([-0.15, 0.25])  # enhancement then fade
    diffraction = np.array([0.0, 2.0])
    out = p619_single_entry_clear_air_basic_transmission_loss(
        distance, frequency, gas, theta, 0.5,
        depolarization_db=depol, scintillation_db=scint,
        ducting_diffraction_db=diffraction, p1_percent=50.0,
        p2_percent=0.1,
    )
    fs = 92.45 + 20*np.log10(frequency*distance)
    beam = np.zeros(2)
    beam[0] = p619_beam_spreading_loss(3.0, 0.5).attenuation_db
    expected = fs + depol + gas + beam + scint + diffraction
    np.testing.assert_allclose(out.attenuation_db, expected)
    np.testing.assert_allclose(out.diagnostics["scintillation_signed_db"], scint)
    np.testing.assert_allclose(out.components_db["free_space"], fs)
    assert out.provenance["equations"] == [1, 14]
    assert out.status == "partial"


def test_p619_single_entry_equation14_scalar_and_input_validation():
    from pyitu.p619 import p619_single_entry_clear_air_basic_transmission_loss
    out = p619_single_entry_clear_air_basic_transmission_loss(
        1200.0, 83.5, 1.0, 4.0, 0.2,
        scintillation_db=-0.1,
    )
    assert np.asarray(out.attenuation_db).shape == ()
    with pytest.raises(ValueError, match="non-negative"):
        p619_single_entry_clear_air_basic_transmission_loss(
            1200.0, 83.5, -0.1, 4.0, 0.2)
    with pytest.raises(ValueError, match="p2_percent"):
        p619_single_entry_clear_air_basic_transmission_loss(
            1200.0, 83.5, 1.0, 4.0, 0.2, p2_percent=0.0)


def test_p619_single_entry_high_elevation_does_not_apply_beam_spreading_domain():
    from pyitu.p619 import p619_single_entry_clear_air_basic_transmission_loss
    out = p619_single_entry_clear_air_basic_transmission_loss(
        1000.0, 20.0, 0.1, 30.0, 8.0)
    assert out.components_db["beam_spreading"] == pytest.approx(0.0)


def test_p619_xpd_conversion_matches_equations_2a_and_2b():
    from pyitu.p619 import p619_cross_polar_discrimination_attenuation
    out = p619_cross_polar_discrimination_attenuation(np.array([-20.0, 0.0, 20.0]))
    expected_cross = 10.0 * np.log10(1.0 + 10.0 ** (np.array([-20.0, 0.0, 20.0]) / 10.0))
    expected_co = 10.0 * np.log10(1.0 + 10.0 ** (-np.array([-20.0, 0.0, 20.0]) / 10.0))
    np.testing.assert_allclose(out.attenuation_db, expected_cross)
    np.testing.assert_allclose(out.components_db["co_polar"], expected_co)
    assert out.provenance["equations"] == ["2a", "2b"]


def test_p619_hydrometeor_depolarization_equation6_from_supplied_xpd():
    from pyitu.p619 import p619_hydrometeor_depolarization_loss
    xpd = np.array([0.0, 10.0, 20.0])
    out = p619_hydrometeor_depolarization_loss(xpd)
    expected = 10.0 * np.log10(1.0 + 10.0 ** (-xpd / 10.0))
    np.testing.assert_allclose(out.attenuation_db, expected)
    assert out.status == "partial"
    assert "caller supplied" in out.provenance["xpd_source"]


def test_p619_faraday_rotation_equations_3_and_4_and_frequency_scope():
    from pyitu.p619 import p619_faraday_rotation_depolarization
    f = np.array([1.0, 5.0])
    tec = np.array([1.0e17, 1.0e17])
    b = 50e-6
    out = p619_faraday_rotation_depolarization(f, tec, b)
    angle = 2.36e-14 * b * tec / f**2
    np.testing.assert_allclose(out.diagnostics["faraday_rotation_rad"], angle)
    np.testing.assert_allclose(out.components_db["A_xF"], -20*np.log10(np.abs(np.cos(angle))))
    np.testing.assert_allclose(out.components_db["A_cF"], -20*np.log10(np.abs(np.sin(angle))))
    with pytest.raises(ValueError, match="frequency"):
        p619_faraday_rotation_depolarization(0.05, 1e17, b)


def test_p619_depolarization_apis_reject_nonfinite_inputs():
    from pyitu.p619 import (p619_cross_polar_discrimination_attenuation,
                            p619_hydrometeor_depolarization_loss,
                            p619_faraday_rotation_depolarization)
    with pytest.raises(ValueError):
        p619_cross_polar_discrimination_attenuation(np.nan)
    with pytest.raises(ValueError):
        p619_hydrometeor_depolarization_loss(np.inf)
    with pytest.raises(ValueError):
        p619_faraday_rotation_depolarization(1.0, -1.0, 50e-6)


def test_p619_attachment_c_independent_equation29_quadrature_against_layer_sum():
    """Cross-check the layer algorithm with direct quadrature of equation (29).

    This is an independent numerical integration of the governing path
    integral, using dense altitude sampling rather than the P.676 layer grid.
    It shares the same validated gas and refractivity kernels, so it is not an
    independent implementation of those underlying physical models.
    """
    from pyitu.p835 import atmosphere_environment
    from pyitu.p676 import gasattenuation
    z = np.linspace(1.0, 100.0, 10001)
    pressure, _, temperature, _ = atmosphere_environment(Z=z)
    rho = 7.5 * np.exp(-z / 2.0)
    vapour = rho * temperature / 216.7
    dry = pressure - vapour
    refractive_index = radio_refractive_index(dry, vapour, temperature)
    gamma = np.asarray(gasattenuation(30.0, dry, vapour, temperature), dtype=np.float64)
    earth_n = float(np.interp(1.0, z, refractive_index))
    for elevation in (90.0, 45.0, 20.0, 10.0, 5.0, 1.0):
        cosine = ((6371.0 + 1.0) * earth_n * np.cos(np.deg2rad(elevation)) /
                  ((6371.0 + z) * refractive_index))
        sine = np.sqrt(np.maximum(1.0 - cosine**2, 0.0))
        direct_integral = float(np.trapezoid(gamma / sine, z))
        layered = p619_gaseous_attenuation(
            30.0, z, pressure, temperature, rho,
            earth_station_altitude_km=1.0, space_station_altitude_km=100.0,
            direction="earth_to_space", earth_elevation_deg=elevation,
        )
        assert float(layered.result.attenuation_db) == pytest.approx(
            direct_integral, rel=3e-4, abs=1e-5)


def test_p619_attachment_e_ray_profile_high_angle_equation_59():
    from pyitu.p619 import p619_beam_clearance_profile
    out = p619_beam_clearance_profile(0.1, 10.0, [0.0, 10.0, 20.0])
    expected = 0.1 + np.array([0.0, 10.0, 20.0]) * np.tan(np.deg2rad(10.0))
    expected += np.array([0.0, 10.0, 20.0]) ** 2 / (2.0 * 6371.0)
    np.testing.assert_allclose(out.diagnostics["ray_height_km_amsl"], expected)
    assert out.provenance["equations"] == [59]


def test_p619_attachment_e_ray_profile_low_angle_reference_step():
    from pyitu.p619 import p619_beam_clearance_profile
    out = p619_beam_clearance_profile(0.05, -0.1, [0.0, 1.0, 10.0, 24.0, 30.0])
    # P.619 Figure 10 uses a 50 m station, -0.1 degree apparent elevation;
    # at 24 km the ray is approximately 39.7 m AMSL.
    ray = out.diagnostics["ray_height_km_amsl"]
    assert ray[3] == pytest.approx(0.0397, abs=0.003)
    assert out.provenance["equations"] == [51, 52, 53, 54, 55, 56, 57, 58]


def test_p619_single_knife_edge_and_clearance():
    from pyitu.p619 import p619_terrain_diffraction_loss
    d = np.array([1.0, 10.0, 20.0, 30.0])
    ray = np.full(4, 0.1)
    terrain = np.array([100.0, 100.0, 180.0, 100.0])
    out = p619_terrain_diffraction_loss(d, terrain, ray, 30.0)
    assert out.attenuation_db > 0.0
    assert out.diagnostics["dominant_sample_index"] == 2
    clear = p619_terrain_diffraction_loss(d, np.zeros(4), ray, 30.0)
    assert clear.attenuation_db == 0.0


def test_p619_ducting_enhanced_diffraction_equation_13():
    from pyitu.p619 import p619_ducting_enhanced_diffraction_loss
    # At p >= beta, equation (13) leaves the local diffraction loss unchanged.
    out = p619_ducting_enhanced_diffraction_loss(12.0, 50.0, 60.0, 30.0, 5.0, 20.0)
    assert out.attenuation_db == pytest.approx(12.0)
    # At low p the statistical adjustment can only reduce, never increase, Ld.
    low = p619_ducting_enhanced_diffraction_loss(12.0, 0.01, 60.0, 30.0, 0.0, 20.0)
    assert 0.0 <= low.attenuation_db <= 12.0
    assert low.diagnostics["beta_percent"] == pytest.approx(10 ** (1.67 - 0.015 * 60))


def test_p619_new_terrain_models_reject_invalid_inputs():
    from pyitu.p619 import (p619_beam_clearance_profile,
                            p619_terrain_diffraction_loss,
                            p619_ducting_enhanced_diffraction_loss)
    with pytest.raises(ValueError):
        p619_beam_clearance_profile(0.1, 6.0, [1.0, 0.5])
    p619_terrain_diffraction_loss([0.0, 1.0], [100.0, 100.0], [0.1, 0.1], 30.0)
    with pytest.raises(ValueError):
        p619_ducting_enhanced_diffraction_loss(1.0, 0.0, 0.0, 30.0, 1.0, 10.0)


def test_p619_p526_knife_edge_reference_v_zero_and_clearance_threshold():
    from pyitu.p619 import p619_terrain_diffraction_loss
    d = np.array([0.0, 10.0, 20.0])
    ray = np.full(3, 0.1)
    # At the middle sample the terrain just touches the ray: v=0 and
    # P.526-16 equation (31) gives approximately 6.03 dB.
    terrain = np.array([100.0, 100.0, 100.0])
    out = p619_terrain_diffraction_loss(d, terrain, ray, 30.0)
    assert out.diagnostics["dominant_diffraction_parameter_v"] == pytest.approx(0.0)
    assert out.attenuation_db == pytest.approx(6.03, abs=0.02)

    # More than the 0.6-Fresnel clearance criterion: no diffraction.
    clear = p619_terrain_diffraction_loss(d, terrain - 100.0, ray, 30.0)
    assert clear.attenuation_db == 0.0



def test_p619_complete_slant_path_diffraction_blend_equations_69_70():
    from pyitu.p619 import p619_slant_path_diffraction_loss
    d = np.linspace(0.0, 25.0, 101)
    ray = np.full_like(d, 0.1)
    terrain = np.full_like(d, 100.0)
    terrain[(d >= 8.0) & (d <= 12.0)] += 350.0
    out = p619_slant_path_diffraction_loss(
        d, terrain, ray, 30.0, 20.0, 1000.0)
    assert out.attenuation_db > 0.0
    diag = out.diagnostics
    assert diag["maximum_bullington_v"] > -0.78
    assert diag["effective_plane_earth_loss_db"] >= 0.0
    assert 0.0 <= diag["blend_factor"]
    expected = (diag["blend_factor"] * diag["bullington_loss_db"] +
                (1.0 - diag["blend_factor"]) * diag["effective_plane_earth_loss_db"])
    assert out.attenuation_db == pytest.approx(expected)
    assert out.provenance["equations"] == [26, 31, 67, 69, 70]


def test_p619_complete_slant_path_clearance_and_input_domain():
    from pyitu.p619 import p619_slant_path_diffraction_loss
    d = np.linspace(0.0, 10.0, 11)
    ray = np.full_like(d, 1.0)
    terrain = np.zeros_like(d)
    clear = p619_slant_path_diffraction_loss(d, terrain, ray, 30.0, 30.0, 500.0)
    assert clear.attenuation_db == 0.0
    with pytest.raises(ValueError):
        p619_slant_path_diffraction_loss(d, terrain, ray, 30.0, -1.0, 500.0)
    with pytest.raises(ValueError):
        p619_slant_path_diffraction_loss(d, terrain, ray, 30.0, 30.0, 5.0)


def test_p619_attachment_e_to_p526_slant_path_pipeline():
    from pyitu.p619 import (p619_beam_clearance_profile,
                            p619_slant_path_diffraction_loss)
    distance = np.linspace(0.0, 30.0, 301)
    ray = p619_beam_clearance_profile(0.05, 5.0, distance).diagnostics["ray_height_km_amsl"]
    terrain = 1000.0 * ray - 50.0
    terrain[(distance > 8.0) & (distance < 10.0)] += 120.0
    result = p619_slant_path_diffraction_loss(
        distance, terrain, ray, 30.0, 5.0, 1000.0)
    assert np.isfinite(result.attenuation_db)
    assert result.attenuation_db > 0.0
    assert result.diagnostics["maximum_bullington_v"] > -0.78


def test_p452_horizon_geometry_los_and_transhorizon_and_reverse():
    from pyitu.terrain import p452_horizon_geometry
    d = np.linspace(0.0, 20.0, 101)
    flat = np.zeros_like(d)
    los = p452_horizon_geometry(d, flat, 30.0, 30.0, 8500.0, 10.0)
    assert bool(los.diagnostics["is_transhorizon"]) is False
    assert np.isfinite(los.diagnostics["horizon_elevation_mrad"])
    assert 0.0 < float(los.diagnostics["horizon_distance_km"]) < 20.0
    hill = flat.copy(); hill[45] = 900.0
    trans = p452_horizon_geometry(d, hill, 30.0, 30.0, 8500.0, 10.0)
    assert bool(trans.diagnostics["is_transhorizon"]) is True
    assert float(trans.diagnostics["horizon_distance_km"]) == pytest.approx(d[45])
    reverse = p452_horizon_geometry(d, hill, 30.0, 30.0, 8500.0, 10.0, direction="rx")
    assert float(reverse.diagnostics["horizon_distance_km"]) == pytest.approx(d[-1]-d[45])


def test_p452_horizon_geometry_batched_and_padded_mask():
    from pyitu.terrain import p452_horizon_geometry
    d = np.array([[0., 1., 2., 3., 4.], [0., 1., 2., 3., 4.]])
    h = np.array([[0., 0., 100., 0., 0.], [0., 0., 0., 0., np.nan]])
    mask = np.array([[1, 1, 1, 1, 1], [1, 1, 1, 1, 0]], dtype=bool)
    out = p452_horizon_geometry(d, h, np.array([10., 10.]), np.array([10., 10.]),
                                8500., 10., valid_mask=mask)
    assert out.diagnostics["horizon_elevation_mrad"].shape == (2,)
    assert np.all(np.isfinite(out.diagnostics["horizon_distance_km"]))


def test_geodesic_profile_and_terrain_sampler_quality_control():
    from pyitu.terrain import great_circle_profile_coordinates, prepare_terrain_profile
    d, lat, lon = great_circle_profile_coordinates(59.3, 18.0, 60.0, 19.0, 11)
    assert d.shape == lat.shape == lon.shape == (11,)
    assert d[0] == 0.0 and d[-1] > 90.0
    assert lat[0] == pytest.approx(59.3) and lat[-1] == pytest.approx(60.0)
    profile = prepare_terrain_profile(59.3, 18.0, 60.0, 19.0, 11,
                                      lambda la, lo: 20.0 + 2.0*la)
    assert np.all(profile.valid)
    assert profile.terrain_height_m_amsl.shape == (11,)
    with pytest.raises(ValueError, match="nodata fraction"):
        prepare_terrain_profile(59.3, 18.0, 60.0, 19.0, 11,
                                lambda la, lo: np.where(np.arange(11) == 5, np.nan, 10.0))


def test_p452_horizon_geometry_matches_equation_138_for_transhorizon_profile():
    from pyitu.terrain import p452_horizon_geometry
    d = np.array([0.0, 1.0, 2.0, 3.0])
    h = np.array([0.0, 0.0, 250.0, 0.0])
    ht, hr, ae = 20.0, 20.0, 8500.0
    out = p452_horizon_geometry(d, h, ht, hr, ae, 12.0)
    theta_i = 1000.0*np.arctan((h[2]-ht)/(1000.0*d[2])-d[2]/(2.0*ae))
    assert float(out.diagnostics["horizon_elevation_mrad"]) == pytest.approx(theta_i, rel=1e-13)
    assert float(out.diagnostics["horizon_distance_km"]) == pytest.approx(2.0)


def test_p452_horizon_array_kernel_jax_jit_matches_numpy_when_available():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from pyitu.terrain import _p452_horizon_geometry_kernel
    d = np.array([[0., 1., 2., 3., 4.], [0., 1., 2., 3., 4.]])
    h = np.array([[0., 0., 250., 0., 0.], [0., 0., 0., 0., 0.]])
    mask = np.ones_like(d, dtype=bool)
    ht = np.array([20., 20.]); hr = np.array([20., 20.])
    ae = np.array([8500., 8500.]); f = np.array([12., 12.])
    expected = _p452_horizon_geometry_kernel(np, d, h, ht, hr, ae, f, mask)
    compiled = jax.jit(lambda dd, hh, tt, rr, aa, ff, mm:
        _p452_horizon_geometry_kernel(jnp, dd, hh, tt, rr, aa, ff, mm))
    actual = compiled(jnp.asarray(d), jnp.asarray(h), jnp.asarray(ht),
                      jnp.asarray(hr), jnp.asarray(ae), jnp.asarray(f), jnp.asarray(mask))
    for got, want in zip(actual, expected):
        np.testing.assert_allclose(np.asarray(got), np.asarray(want), rtol=2e-5, atol=2e-5)


def test_p452_smooth_earth_profile_analysis_equations_and_distinct_heights():
    from pyitu.terrain import p452_smooth_earth_profile_analysis
    d = np.array([0., 1., 2., 3., 4.])
    h = np.array([100., 110., 130., 115., 105.])
    out = p452_smooth_earth_profile_analysis(d, h, 30., 25., 1., 1.)
    diag = out.diagnostics
    # Independent scalar trapezoidal evaluation of equations (147)-(150).
    v1 = sum((d[i]-d[i-1])*(h[i]+h[i-1]) for i in range(1,len(d)))
    v2 = sum((d[i]-d[i-1])*(h[i]*(2*d[i]+d[i-1])+h[i-1]*(d[i]+2*d[i-1])) for i in range(1,len(d)))
    hst = (2*v1*d[-1]-v2)/d[-1]**2
    hsr = (v2-v1*d[-1])/d[-1]**2
    assert diag["smooth_earth_tx_amsl_m"] == pytest.approx(hst)
    assert diag["smooth_earth_rx_amsl_m"] == pytest.approx(hsr)
    assert diag["effective_tx_height_ducting_m"] == pytest.approx(30.+h[0]-min(hst,h[0]))
    assert diag["effective_rx_height_ducting_m"] == pytest.approx(25.+h[-1]-min(hsr,h[-1]))
    assert out.status == "partial"


def test_p452_smooth_earth_profile_analysis_batched_mask_and_validation():
    from pyitu.terrain import p452_smooth_earth_profile_analysis
    d = np.array([[0.,1.,2.,3.,4.,4.], [0.,1.,2.,3.,4.,4.]])
    h = np.array([[100.,110.,130.,115.,105.,np.nan], [90.,95.,100.,95.,90.,np.nan]])
    mask = np.array([[1,1,1,1,1,0],[1,1,1,1,1,0]], dtype=bool)
    out = p452_smooth_earth_profile_analysis(d,h,30.,25.,1.,1.,valid_mask=mask)
    assert np.asarray(out.diagnostics["terrain_roughness_hm_m"]).shape == (2,)
    assert np.all(np.isfinite(out.diagnostics["effective_tx_height_ducting_m"]))
    with pytest.raises(ValueError):
        p452_smooth_earth_profile_analysis(d,h,30.,25.,3.,3.,valid_mask=mask)


def test_p452_smooth_earth_kernel_jax_translation_when_available():
    jax = pytest.importorskip("jax")
    import jax.numpy as jnp
    from pyitu.terrain import _p452_smooth_earth_kernel
    d = np.array([[0.,1.,2.,3.,4.]])
    h = np.array([[100.,110.,130.,115.,105.]])
    mask = np.ones_like(d,dtype=bool)
    args = (d,h,mask,np.array([30.]),np.array([25.]),np.array([1.]),np.array([1.]))
    npout = _p452_smooth_earth_kernel(np,*args)
    jout = jax.jit(lambda dd,hh,mm,ht,hr,dlt,dlr: _p452_smooth_earth_kernel(jnp,dd,hh,mm,ht,hr,dlt,dlr))(*map(jnp.asarray,args))
    for a,b in zip(npout,jout):
        np.testing.assert_allclose(np.asarray(a),b,rtol=1e-10,atol=1e-10)


def test_terrain_sampling_count_quality_and_station_surroundings():
    from pyitu.terrain_sources import (recommended_profile_sample_count,
        TerrainProfileQuality, assess_terrain_profile_quality, StationSurroundings)
    from pyitu.terrain import TerrainProfile
    assert recommended_profile_sample_count(10.0, 30.0) == 335
    assert recommended_profile_sample_count(10.0, 30.0, max_samples=100) == 100
    p = TerrainProfile(np.array([0., .03, .06, .09]), np.zeros(4), np.zeros(4),
        np.array([10., 12., 500., 15.]), np.array([1, 1, 1, 1], bool), {})
    qc = assess_terrain_profile_quality(p, dem_resolution_m=30., abrupt_step_threshold_m=100.)
    assert isinstance(qc, TerrainProfileQuality)
    assert qc.abrupt_step_indices == (2, 3)
    assert "large adjacent terrain steps" in qc.warnings[-1]
    assert isinstance(StationSurroundings, type)


def test_rasterio_terrain_source_reprojects_and_samples_with_explicit_vertical_datum():
    rasterio = pytest.importorskip("rasterio")
    from rasterio.io import MemoryFile
    from rasterio.transform import from_origin
    from pyproj import Transformer
    from pyitu.terrain_sources import RasterioTerrainSource, prepare_raster_terrain_profile, sample_station_surroundings
    data = np.arange(100, dtype=np.float32).reshape(10, 10) + 100.
    profile = {"driver":"GTiff", "height":10, "width":10, "count":1,
               "dtype":"float32", "crs":"EPSG:32633",
               "transform":from_origin(500000., 6600000., 30., 30.), "nodata":-9999.}
    with MemoryFile() as mem:
        with mem.open(**profile) as ds:
            ds.write(data, 1)
        with RasterioTerrainSource(mem.name, vertical_datum="EVRF2019") as source:
            assert source.resolution_m == pytest.approx(30., rel=1e-6)
            tr = Transformer.from_crs("EPSG:32633", "EPSG:4326", always_xy=True)
            lon0, lat0 = tr.transform(500015., 6599985.)
            value = source.sample(np.array([lat0]), np.array([lon0]))
            assert value.shape == (1,) and np.isfinite(value[0])
            # A local path entirely within the test raster exercises endpoint-inclusive sampling.
            lon1, lat1 = tr.transform(500255., 6599985.)
            path = prepare_raster_terrain_profile(source, lat0, lon0, lat1, lon1, max_samples=12)
            assert path.terrain_height_m_amsl.shape == (9,)
            assert path.diagnostics["vertical_datum"] == "EVRF2019"
            around = sample_station_surroundings(source, lat0, lon0, radii_m=(30., 60.), azimuth_count=8)
            assert around.terrain_height_m_amsl.shape == (2, 8)
            assert "not inserted" in around.diagnostics["relationship_to_path_profile"]


def test_rasterio_terrain_source_requires_declared_vertical_datum():
    from pyitu.terrain_sources import RasterioTerrainSource
    with pytest.raises(ValueError, match="vertical_datum"):
        RasterioTerrainSource("not-opened.tif", vertical_datum="")
    with pytest.raises(ValueError, match="ellipsoidal"):
        RasterioTerrainSource("not-opened.tif", vertical_datum="WGS84 ellipsoidal")


def test_p526_finite_width_screen_equations_71_72_and_edge_order():
    from pyitu import p526_finite_width_screen_diffraction_loss
    h = np.array([25.0, 10.0, 15.0])
    d1 = np.array([2.0, 2.2, 1.8])
    d2 = np.array([8.0, 7.8, 8.2])
    f = 10.0
    out = p526_finite_width_screen_diffraction_loss(h, d1, d2, f)
    wavelength = 0.299792458 / f
    v = h * np.sqrt(2.0 * ((d1+d2)*1000.0) /
                    (wavelength * d1*1000.0 * d2*1000.0))
    j = 6.9 + 20*np.log10(np.sqrt((v-0.1)**2+1.0)+v-0.1)
    j = np.maximum(j, 0.0)
    inv_a = np.sum(10.0**(-j/20.0))
    inv_p = np.sum(10.0**(-j/10.0))
    assert float(out.diagnostics["minimum_diffraction_loss_db"]) == pytest.approx(-20*np.log10(inv_a))
    assert float(out.diagnostics["average_diffraction_loss_db"]) == pytest.approx(-10*np.log10(inv_p))
    assert out.provenance["equations"] == [26, 31, 71, 72]
    assert out.status == "partial"


def test_p526_finite_width_screen_batching_and_validation():
    from pyitu import p526_finite_width_screen_diffraction_loss
    h = np.array([[20., 5., 8.], [30., 12., 15.]])
    d1 = np.array([2., 3., 2.5])
    d2 = np.array([8., 7., 7.5])
    out = p526_finite_width_screen_diffraction_loss(h, d1, d2, np.array([10., 20.])[:, None])
    assert out.attenuation_db.shape == (2,)
    with pytest.raises(ValueError, match="final axis of length 3"):
        p526_finite_width_screen_diffraction_loss([1., 2.], [1., 1.], [2., 2.], 10.)
    with pytest.raises(ValueError, match="positive"):
        p526_finite_width_screen_diffraction_loss([1., 2., 3.], [1., 0., 1.], 2., 10.)


def test_p619_slant_path_negative_elevation_requires_explicit_opt_in():
    from pyitu import p619_slant_path_diffraction_loss
    d = np.array([0., 1., 2., 3.])
    terrain = np.array([0., 100., 110., 0.])
    ray = np.array([0.05, 0.04, 0.03, 0.02])
    with pytest.raises(ValueError, match="allow_negative_elevation=True"):
        p619_slant_path_diffraction_loss(d, terrain, ray, 10., -3., 100.)
    out = p619_slant_path_diffraction_loss(
        d, terrain, ray, 10., -3., 100., allow_negative_elevation=True)
    assert out.validity["apparent_elevation_deg"] == -3.0
    assert out.validity["negative_elevation_opt_in"] is True
    assert any("Negative-elevation" in w for w in out.warnings)


def test_p619_slant_path_positive_elevation_default_contract_unchanged():
    from pyitu import p619_slant_path_diffraction_loss
    d = np.array([0., 1., 2., 3.])
    terrain = np.array([0., 100., 110., 0.])
    ray = np.array([0.05, 0.04, 0.03, 0.02])
    out = p619_slant_path_diffraction_loss(d, terrain, ray, 10., 5., 100.)
    assert out.validity["negative_elevation_opt_in"] is False
    assert out.validity["supported_elevation_deg"] == [0.0, 90.0]


def test_terrain_profile_nodata_policy_is_explicit_bounded_and_non_mutating():
    from pyitu import TerrainProfile, resolve_terrain_profile_nodata
    d = np.arange(6, dtype=float)
    h = np.array([10., 20., np.nan, np.nan, 50., 60.])
    valid = np.isfinite(h)
    profile = TerrainProfile(d, d*0+59., d*0+18., h, valid, {"source": "synthetic"})
    with pytest.raises(ValueError, match="choose an explicit"):
        resolve_terrain_profile_nodata(profile)
    with pytest.raises(ValueError, match="requires max_gap_samples"):
        resolve_terrain_profile_nodata(profile, policy="linear")
    with pytest.raises(ValueError, match="exceeds max_gap_samples"):
        resolve_terrain_profile_nodata(profile, policy="linear", max_gap_samples=1)
    out = resolve_terrain_profile_nodata(profile, policy="linear", max_gap_samples=2)
    np.testing.assert_allclose(out.terrain_height_m_amsl, [10., 20., 30., 40., 50., 60.])
    assert np.all(out.valid)
    assert out.diagnostics["filled_sample_indices"] == [2, 3]
    assert np.isnan(profile.terrain_height_m_amsl[2])


def test_terrain_profile_nodata_policy_never_extrapolates_endpoints():
    from pyitu import TerrainProfile, resolve_terrain_profile_nodata
    h = np.array([np.nan, 20., 30.])
    profile = TerrainProfile(np.array([0., 1., 2.]), np.array([1., 1., 1.]),
        np.array([2., 2., 2.]), h, np.isfinite(h), {})
    with pytest.raises(ValueError, match="does not extrapolate"):
        resolve_terrain_profile_nodata(profile, policy="linear", max_gap_samples=2)
