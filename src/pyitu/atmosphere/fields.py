"""Common atmospheric field types used by source adapters and propagation models."""
from __future__ import annotations
from dataclasses import dataclass, field as dataclass_field
from typing import Any
import numpy as np

@dataclass(frozen=True)
class AtmosphereMetadata:
    source_id: str
    description: str
    period: str | None
    reference: str | None
    latitude_resolution_deg: float | None = None
    longitude_resolution_deg: float | None = None
    vertical_levels: int | None = None
    temporal_kind: str = "static"
    units: tuple[tuple[str, str], ...] = (("pressure_total", "hPa"), ("temperature", "K"), ("water_vapour_density", "g/m3"), ("altitude", "km AMSL"))
    provenance: dict[str, Any] = dataclass_field(default_factory=dict)

@dataclass(frozen=True)
class AtmosphericState:
    """Atmospheric state at one or more positions; arrays follow NumPy broadcasting."""
    pressure_total_hpa: Any
    temperature_k: Any
    water_vapour_density_g_m3: Any
    altitude_km_amsl: Any
    water_vapour_pressure_hpa: Any
    pressure_dry_hpa: Any
    valid: Any = True
    lower_boundary_extension_used: Any = None

@dataclass(frozen=True)
class AtmosphericField:
    """Prepared rectangular tile; arrays have shape (latitude, longitude, level)."""
    latitudes_deg: np.ndarray
    longitudes_deg: np.ndarray
    altitude_km_amsl: np.ndarray
    pressure_total_hpa: np.ndarray
    temperature_k: np.ndarray
    water_vapour_density_g_m3: np.ndarray
    metadata: AtmosphereMetadata
    lower_boundary_extension_mask: np.ndarray | None = None

    def __post_init__(self):
        lat = np.asarray(self.latitudes_deg)
        lon = np.asarray(self.longitudes_deg)
        expected = (lat.size, lon.size)
        for name in ("altitude_km_amsl", "pressure_total_hpa", "temperature_k", "water_vapour_density_g_m3"):
            a = np.asarray(getattr(self, name))
            if a.ndim != 3 or a.shape[:2] != expected:
                raise ValueError(f"{name} must have shape (n_latitude, n_longitude, n_level)")
            if a.shape[2] < 2:
                raise ValueError("at least two vertical levels are required")
        if self.lower_boundary_extension_mask is not None:
            mask = np.asarray(self.lower_boundary_extension_mask, dtype=bool)
            if mask.shape != np.asarray(self.altitude_km_amsl).shape:
                raise ValueError("lower_boundary_extension_mask must match the atmospheric field shape")
        if lat.ndim != 1 or lon.ndim != 1 or lat.size < 2 or lon.size < 2:
            raise ValueError("latitude and longitude axes must be 1-D with at least two points")

    @property
    def shape(self):
        return self.pressure_total_hpa.shape
