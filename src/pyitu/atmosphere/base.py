"""Backend-neutral atmospheric source contract."""
from __future__ import annotations
from typing import Protocol, runtime_checkable
from .fields import AtmosphereMetadata, AtmosphericField, AtmosphericState

@runtime_checkable
class AtmosphereSource(Protocol):
    """A source capable of preparing a spatial atmospheric field."""
    def metadata(self) -> AtmosphereMetadata: ...
    def load_region(self, latitude_bounds: tuple[float, float], longitude_bounds: tuple[float, float], *, margin_deg: float = 0.25) -> AtmosphericField: ...
    def sample(self, latitude_deg, longitude_deg, altitude_km_amsl, *, method: str = "bilinear") -> AtmosphericState: ...
