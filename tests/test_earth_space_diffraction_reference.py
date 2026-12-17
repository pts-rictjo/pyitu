import numpy as np
import pytest

from pyitu import p619_beam_clearance_profile, p619_slant_path_diffraction_loss


@pytest.mark.parametrize("elevation", [0.1, 1.0, 5.0])
def test_low_elevation_attachment_e_ray_and_diffraction_reference_cases(elevation):
    distance = np.linspace(0.0, 25.0, 251)
    ray = p619_beam_clearance_profile(
        0.12, elevation, distance, max_ray_altitude_km=10.0
    ).diagnostics["ray_height_km_amsl"]
    terrain = ray*1000.0 - 35.0
    terrain[(distance >= 7.0) & (distance <= 8.0)] += 90.0
    result = p619_slant_path_diffraction_loss(
        distance, terrain, ray, 30.0, elevation, 1200.0
    )
    assert np.all(np.isfinite(ray))
    assert np.all(np.diff(ray) >= 0.0)
    assert np.isfinite(float(result.attenuation_db))
    assert float(result.attenuation_db) > 0.0
    assert result.validity["negative_elevation_opt_in"] is False
    assert result.provenance["section"] == "P.526-16 §4.6"


def test_negative_apparent_elevation_reference_case_requires_explicit_opt_in():
    distance = np.linspace(0.0, 12.0, 121)
    # Caller-validated refracted ray: shallow downward apparent path. Heights
    # remain above sea level over the supplied lower-terminal terrain region.
    ray = 0.20 - 0.00055*distance + 0.000015*distance**2
    terrain = ray*1000.0 - 20.0
    terrain[(distance >= 4.0) & (distance <= 5.0)] += 75.0
    with pytest.raises(ValueError, match="allow_negative_elevation=True"):
        p619_slant_path_diffraction_loss(distance, terrain, ray, 20.0, -0.5, 1500.0)
    result = p619_slant_path_diffraction_loss(
        distance, terrain, ray, 20.0, -0.5, 1500.0,
        allow_negative_elevation=True)
    assert np.isfinite(float(result.attenuation_db))
    assert result.validity["negative_elevation_opt_in"] is True
    assert result.validity["apparent_elevation_deg"] == -0.5
    assert any("under-estimated" in warning for warning in result.warnings)


def test_low_elevation_clear_profile_has_zero_diffraction():
    distance = np.linspace(0.0, 15.0, 61)
    ray = p619_beam_clearance_profile(0.1, 1.0, distance).diagnostics["ray_height_km_amsl"]
    terrain = ray*1000.0 - 500.0
    result = p619_slant_path_diffraction_loss(distance, terrain, ray, 12.0, 1.0, 1000.0)
    assert float(result.attenuation_db) == pytest.approx(0.0, abs=1e-12)
