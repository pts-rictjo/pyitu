"""Explicit numerical precision policy shared by NumPy and optional JAX paths.

The policy is selected once at the boundary of a propagation execution.  JAX
x64 is process-wide: configure it before creating device arrays or compiling
kernels, then pass arrays already cast to the selected dtype.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Literal
import numpy as np

Precision = Literal["auto", "float32", "float64"]

@dataclass(frozen=True)
class PrecisionPolicy:
    """Resolved precision for one execution (never ``auto``)."""
    name: Literal["float32", "float64"]

    @property
    def numpy_dtype(self):
        return np.dtype(self.name)

    @property
    def itemsize(self) -> int:
        return self.numpy_dtype.itemsize

    def numpy(self, value):
        """Convert a value to this execution's NumPy precision."""
        return np.asarray(value, dtype=self.numpy_dtype)


def resolve_precision(precision: Precision = "auto", *values) -> PrecisionPolicy:
    """Resolve once from an explicit choice or the widest floating input.

    ``auto`` chooses float64 if any supplied floating array is wider than
    float32; otherwise it chooses float32. Integer inputs do not force x64.
    With no floating inputs, auto defaults to float64 for NumPy's historical
    numerical behaviour.
    """
    if precision not in ("auto", "float32", "float64"):
        raise ValueError("precision must be 'auto', 'float32', or 'float64'")
    if precision == "auto":
        dtypes = [np.asarray(v).dtype for v in values if np.asarray(v).dtype.kind == "f"]
        name = "float64" if any(d.itemsize > 4 for d in dtypes) or not dtypes else "float32"
    else:
        name = precision
    return PrecisionPolicy(name)


def configure_jax_precision(policy: PrecisionPolicy | Precision = "float64") -> PrecisionPolicy:
    """Enable JAX x64 if needed and return a resolved policy.

    This is deliberately explicit and never runs at package import. JAX's
    x64 setting is process-wide; applications should call this once, before
    constructing JAX arrays or compiling any pyitu kernels.
    """
    try:
        import jax
    except ImportError as exc:  # pragma: no cover
        raise ImportError("JAX precision configuration requires pyitu[jax]") from exc
    resolved = policy if isinstance(policy, PrecisionPolicy) else resolve_precision(policy)
    if resolved.name == "float64":
        jax.config.update("jax_enable_x64", True)
    if resolved.name == "float64" and not jax.config.read("jax_enable_x64"):
        raise RuntimeError("JAX x64 is disabled; refusing to run a float64 execution")
    return resolved


def jax_array(value, policy: PrecisionPolicy):
    """Create a JAX array with the resolved execution dtype."""
    try:
        import jax.numpy as jnp
    except ImportError as exc:  # pragma: no cover
        raise ImportError("JAX arrays require pyitu[jax]") from exc
    if policy.name == "float64":
        # Catch configuration mistakes before a silent JAX float32 cast.
        import jax
        if not jax.config.read("jax_enable_x64"):
            raise RuntimeError("float64 requested but JAX x64 is disabled; call configure_jax_precision first")
    return jnp.asarray(value, dtype=policy.numpy_dtype)
