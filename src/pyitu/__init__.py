"""Python ITU-R propagation and antenna models."""

__version__ = "0.12.16"

from .precision import PrecisionPolicy, resolve_precision, configure_jax_precision
__all__ = ["PrecisionPolicy", "resolve_precision", "configure_jax_precision"]

from .atmosphere import PathBatchResult, integrate_path_batch, sample_and_integrate_path_batch
__all__ += ["PathBatchResult", "integrate_path_batch", "sample_and_integrate_path_batch"]

from .results import ExceedanceCurve, PropagationResult
__all__ += ["ExceedanceCurve", "PropagationResult"]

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
            "p619_ducting_enhanced_diffraction_loss"]
