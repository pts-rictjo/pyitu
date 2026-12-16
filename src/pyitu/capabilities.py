"""Versioned propagation-model capability and applicability checks.

This module intentionally distinguishes a model's published scope from the
implementation status in pyitu. A capability record is not evidence that the
underlying recommendation equations have been implemented.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any
import math


@dataclass(frozen=True)
class ModelCapability:
    model_id: str
    recommendation: str
    edition: str
    frequency_min_ghz: float
    frequency_max_ghz: float
    implementation_status: str
    path_type: str
    time_percent_min: float | None = None
    time_percent_max: float | None = None
    max_path_distance_km: float | None = None
    notes: tuple[str, ...] = ()


# Current editions verified against the ITU-R recommendation catalogue.
# P.452 and P.619 recommendation scopes are not equivalent to implementation
# coverage; P.619 remains partial until the full mechanism set is implemented.
_CAPABILITIES = {
    "itu-r-p.452-18": ModelCapability(
        "itu-r-p.452-18", "ITU-R P.452", "18", 0.1, 50.0,
        "not_implemented", "terrestrial_to_terrestrial", 0.1, 50.0, 2000.0,
        ("Recommendation scope is approximately 0.1-50 GHz.",
         "Time percentage range is 0.1-50%.",
         "Do not extrapolate to 71-86 GHz.")),
    "itu-r-p.619-6": ModelCapability(
        "itu-r-p.619-6", "ITU-R P.619", "6", 0.1, 100.0,
        "partial", "space_to_earth_or_earth_to_space", 0.001, 50.0,
        None,
        ("Overall recommendation scope is 0.1-100 GHz.",
         "Attachment C gaseous attenuation is implemented for non-negative and negative Earth-space elevations and descending space-Earth paths.",
         "Attachment D short-term tropospheric scintillation statistics are implemented as a separate single-path mechanism.",
         "P.834-9 beam-spreading loss and a caller-driven P.619-6 equation (14) single-entry composer are implemented; the composer does not generate all mechanism inputs.",
         "Individual mechanisms can have narrower validity ranges.",
         "P.618-derived rain-fade components must enforce their own frequency limits.")),
}


def list_capabilities() -> tuple[ModelCapability, ...]:
    """Return the known P.452/P.619 applicability records."""
    return tuple(_CAPABILITIES.values())


def get_capability(model_id: str) -> ModelCapability:
    """Return capability metadata for a supported model identifier."""
    try:
        return _CAPABILITIES[str(model_id).casefold()]
    except KeyError as exc:
        raise KeyError(f"Unknown propagation capability {model_id!r}") from exc


def validate_model_request(model_id: str, *, frequency_ghz: Any,
                           time_percent: float | None = None,
                           path_distance_km: float | None = None,
                           mechanism: str | None = None) -> dict[str, Any]:
    """Validate requested conditions against published model-level scope.

    This is an applicability guard, not a propagation calculation. A caller
    must still use a validated implementation and mechanism-specific checks.
    """
    cap = get_capability(model_id)
    import numpy as np
    f = np.asarray(frequency_ghz, dtype=np.float64)
    if f.size == 0 or np.any(~np.isfinite(f)):
        raise ValueError("frequency_ghz must contain finite values")
    if np.any((f < cap.frequency_min_ghz) | (f > cap.frequency_max_ghz)):
        raise ValueError(
            f"{cap.recommendation}-{cap.edition} frequency scope is "
            f"{cap.frequency_min_ghz:g}-{cap.frequency_max_ghz:g} GHz; "
            f"requested range is {float(np.min(f)):g}-{float(np.max(f)):g} GHz"
        )
    if time_percent is not None:
        p = float(time_percent)
        if not math.isfinite(p) or cap.time_percent_min is None or cap.time_percent_max is None or not cap.time_percent_min <= p <= cap.time_percent_max:
            raise ValueError(f"time_percent must be within {cap.time_percent_min:g}-{cap.time_percent_max:g}% for {cap.recommendation}-{cap.edition}")
    if path_distance_km is not None:
        d = float(path_distance_km)
        if not math.isfinite(d) or d <= 0 or (cap.max_path_distance_km is not None and d > cap.max_path_distance_km):
            limit = "unbounded" if cap.max_path_distance_km is None else f"<= {cap.max_path_distance_km:g} km"
            raise ValueError(f"path_distance_km must be positive and {limit}")
    if mechanism is not None and not str(mechanism).strip():
        raise ValueError("mechanism must be a non-empty name when supplied")
    return {
        "model_id": cap.model_id, "recommendation": cap.recommendation,
        "edition": cap.edition, "implementation_status": cap.implementation_status,
        "frequency_valid": True, "time_percent": time_percent,
        "path_distance_km": path_distance_km, "mechanism": mechanism,
        "mechanism_specific_validation_required": cap.model_id == "itu-r-p.619-6",
    }


def require_implemented(model_id: str) -> None:
    """Fail closed until the recommendation algorithm is implemented/tested."""
    cap = get_capability(model_id)
    if cap.implementation_status != "implemented":
        raise NotImplementedError(
            f"{cap.recommendation}-{cap.edition} applicability metadata is available, "
            "but its propagation algorithm is not yet implemented and validated in pyitu."
        )
