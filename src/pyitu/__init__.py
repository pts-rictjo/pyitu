"""Python ITU-R propagation and antenna models."""

__version__ = "0.12.5"

from .precision import PrecisionPolicy, resolve_precision, configure_jax_precision
__all__ = ["PrecisionPolicy", "resolve_precision", "configure_jax_precision"]

from .atmosphere import PathBatchResult, integrate_path_batch, sample_and_integrate_path_batch
__all__ += ["PathBatchResult", "integrate_path_batch", "sample_and_integrate_path_batch"]
