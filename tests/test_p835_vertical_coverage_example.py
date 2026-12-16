import importlib.util
from pathlib import Path
import numpy as np

from pyitu.atmosphere.fields import AtmosphericField, AtmosphereMetadata

SCRIPT = Path(__file__).parents[1] / "examples" / "validation" / "p835_vertical_coverage" / "study.py"
spec = importlib.util.spec_from_file_location("p835_vertical_coverage_study", SCRIPT)
study = importlib.util.module_from_spec(spec)
spec.loader.exec_module(study)


def test_joint_common_top_uses_all_four_profile_quantities():
    lat = np.array([59.0, 60.0])
    lon = np.array([18.0, 19.0])
    z = np.broadcast_to(np.array([0.0, 1.0, 2.0]), (2, 2, 3)).copy()
    p = np.full_like(z, 1000.0)
    t = np.full_like(z, 280.0)
    rho = np.full_like(z, 5.0)
    p[:, :, 2] = np.nan
    field = AtmosphericField(lat, lon, z, p, t, rho,
        AtmosphereMetadata("test", "synthetic", None, None))
    assert study.joint_common_top(field, 59.5, 18.5) == 1.0


def test_ray_geometry_reaches_requested_top():
    lat, lon, altitude, ds = study.ray_samples(59.33, 18.07, 30.0, 90.0, 1000)
    assert len(lat) == len(lon) == len(altitude) == len(ds) == 1000
    assert np.all(ds > 0)
    assert altitude[0] < altitude[-1]
    assert np.isclose(altitude[-1], study.PATH_TOP_KM, atol=0.1)


def test_reduced_study_case_runs_on_synthetic_tile():
    lat = np.array([55.0, 60.0, 65.0])
    lon = np.array([10.0, 20.0, 30.0])
    levels = np.array([0.0, 5.0, 10.0, 20.0, 30.0])
    z = np.broadcast_to(levels, (3, 3, levels.size)).copy()
    p_profile = np.array([1013.0, 540.0, 265.0, 55.0, 12.0])
    t_profile = np.array([288.0, 255.0, 225.0, 220.0, 230.0])
    rho_profile = np.array([7.5, 0.6, 0.03, 0.0, 0.0])
    p = np.broadcast_to(p_profile, z.shape).copy()
    t = np.broadcast_to(t_profile, z.shape).copy()
    rho = np.broadcast_to(rho_profile, z.shape).copy()
    field = AtmosphericField(lat, lon, z, p, t, rho,
        AtmosphereMetadata("test", "synthetic", None, None))
    result = study.run_case(field, latitude_deg=60.0, longitude_deg=20.0,
        elevation_deg=90.0, azimuth_deg=0.0, frequency_ghz=22.235,
        n_segments=256)
    assert result["transition_altitude_km"] == 30.0
    assert np.isfinite(result["annex1_reference_attenuation_db"])
    assert np.isfinite(result["annex3_truncated_lower_path_attenuation_db"])
    assert np.isfinite(result["annex3_plus_annex1_hybrid_attenuation_db"])
    assert np.isclose(result["annex1_lower_path_contribution_db"] +
                      result["annex1_upper_path_contribution_db"],
                      result["annex1_reference_attenuation_db"], rtol=1e-10, atol=1e-10)
