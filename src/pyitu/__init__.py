"""Python ITU-R propagation and antenna models."""

__version__ = "0.12.23"

from .precision import PrecisionPolicy, resolve_precision, configure_jax_precision
__all__ = ["PrecisionPolicy", "resolve_precision", "configure_jax_precision"]

from .atmosphere import PathBatchResult, integrate_path_batch, sample_and_integrate_path_batch
__all__ += ["PathBatchResult", "integrate_path_batch", "sample_and_integrate_path_batch"]

from .results import ExceedanceCurve, PropagationResult, TerrainDiffractionResult
__all__ += ["ExceedanceCurve", "PropagationResult", "TerrainDiffractionResult"]

from .diffraction import (p526_single_rounded_obstacle_diffraction_loss,
    p526_double_isolated_edges_diffraction_loss, p526_multiple_cylinder_diffraction_loss,
    p526_subpath_diffraction_loss, p526_profile_cylinder_diffraction_loss,
    p526_double_isolated_edges_predominant_diffraction_loss,
    as_terrain_diffraction_result, p526_spherical_earth_diffraction_loss,
    p526_delta_bullington_diffraction_loss)
__all__ += ["p526_single_rounded_obstacle_diffraction_loss",
    "p526_double_isolated_edges_diffraction_loss", "p526_multiple_cylinder_diffraction_loss",
    "p526_subpath_diffraction_loss", "p526_profile_cylinder_diffraction_loss",
    "p526_double_isolated_edges_predominant_diffraction_loss",
    "as_terrain_diffraction_result", "p526_spherical_earth_diffraction_loss",
    "p526_delta_bullington_diffraction_loss"]

from .capabilities import ModelCapability, get_capability, list_capabilities, validate_model_request, require_implemented
__all__ += ["ModelCapability", "get_capability", "list_capabilities", "validate_model_request", "require_implemented"]

from .p619 import (P619GasPath, p619_gaseous_attenuation,
                   p619_clear_air_basic_transmission_loss,
                   p619_tropospheric_scintillation,
                   p619_beam_spreading_loss,
                   p619_single_entry_clear_air_basic_transmission_loss,
                   p619_cross_polar_discrimination_attenuation,
                   p619_hydrometeor_depolarization_loss,
                   p619_faraday_rotation_depolarization,
                   p619_beam_clearance_profile,
                   p619_terrain_diffraction_loss,
                   p619_slant_path_diffraction_loss,
                   p526_finite_width_screen_diffraction_loss,
                   p619_ducting_enhanced_diffraction_loss)
__all__ += ["P619GasPath", "p619_gaseous_attenuation",
            "p619_clear_air_basic_transmission_loss",
            "p619_tropospheric_scintillation",
            "p619_beam_spreading_loss",
            "p619_single_entry_clear_air_basic_transmission_loss",
            "p619_cross_polar_discrimination_attenuation",
            "p619_hydrometeor_depolarization_loss",
            "p619_faraday_rotation_depolarization",
            "p619_beam_clearance_profile",
            "p619_terrain_diffraction_loss",
            "p619_slant_path_diffraction_loss",
            "p526_finite_width_screen_diffraction_loss",
            "p619_ducting_enhanced_diffraction_loss"]

from .terrain import (TerrainProfile, great_circle_profile_coordinates, prepare_terrain_profile,
                      p452_horizon_geometry, p452_smooth_earth_profile_analysis)
__all__ += ["TerrainProfile", "great_circle_profile_coordinates", "prepare_terrain_profile",
            "p452_horizon_geometry", "p452_smooth_earth_profile_analysis"]

from .terrain_sources import (RasterioTerrainSource, TerrainProfileQuality, StationSurroundings,
    recommended_profile_sample_count, prepare_raster_terrain_profile,
    assess_terrain_profile_quality, resolve_terrain_profile_nodata,
    sample_station_surroundings)
__all__ += ["RasterioTerrainSource", "TerrainProfileQuality", "StationSurroundings",
    "recommended_profile_sample_count", "prepare_raster_terrain_profile",
    "assess_terrain_profile_quality", "resolve_terrain_profile_nodata",
    "sample_station_surroundings"]
