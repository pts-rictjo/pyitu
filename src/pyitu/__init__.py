"""Python ITU-R propagation and antenna models."""

__version__ = "0.12.10"

from .precision import PrecisionPolicy, resolve_precision, configure_jax_precision
__all__ = ["PrecisionPolicy", "resolve_precision", "configure_jax_precision"]

from .atmosphere import PathBatchResult, integrate_path_batch, sample_and_integrate_path_batch
__all__ += ["PathBatchResult", "integrate_path_batch", "sample_and_integrate_path_batch"]

from .results import ExceedanceCurve, PropagationResult
__all__ += ["ExceedanceCurve", "PropagationResult"]

from .capabilities import ModelCapability, get_capability, list_capabilities, validate_model_request, require_implemented
__all__ += ["ModelCapability", "get_capability", "list_capabilities", "validate_model_request", "require_implemented"]
