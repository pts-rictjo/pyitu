"""Atmospheric source abstraction and field sampling."""
from .base import AtmosphereSource
from .fields import AtmosphereMetadata, AtmosphericField, AtmosphericState
from .interpolation import sample_field, extend_field_lower_boundary
from .diagnostics import diagnose_field_coverage
from .sources import ERA5Annex3Source
__all__ = ["AtmosphereSource", "AtmosphereMetadata", "AtmosphericField", "AtmosphericState", "sample_field", "extend_field_lower_boundary", "diagnose_field_coverage", "ERA5Annex3Source"]
from ..p676_path import (SlantPathResult, GridInterpolatedSlantPathResult, p676_layer_grid, radio_refractive_index,
                         slant_path_attenuation, slant_path_from_source,
                         slant_path_grid_interpolated, integrate_path_samples,
                         PathBatchResult, integrate_path_batch, sample_and_integrate_path_batch,
                         compare_slant_path_with_itur)
__all__ += ["SlantPathResult", "GridInterpolatedSlantPathResult", "p676_layer_grid", "radio_refractive_index",
            "slant_path_attenuation", "slant_path_from_source", "slant_path_grid_interpolated",
            "integrate_path_samples", "PathBatchResult", "integrate_path_batch",
            "sample_and_integrate_path_batch",
            "compare_slant_path_with_itur"]
