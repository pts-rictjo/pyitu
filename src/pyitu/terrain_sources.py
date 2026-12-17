"""Optional raster-backed terrain sampling and profile quality diagnostics.

Raster I/O and CRS transforms are orchestration-layer operations. They are
intentionally kept outside the NumPy/JAX propagation kernels.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any
import numpy as np

from .terrain import TerrainProfile, great_circle_profile_coordinates, prepare_terrain_profile


@dataclass(frozen=True)
class TerrainProfileQuality:
    """Non-destructive QC findings; no terrain values are altered."""
    sample_count: int
    nodata_fraction: float
    longest_nodata_run: int
    median_spacing_m: float
    min_spacing_m: float
    max_spacing_m: float
    max_abs_step_m: float
    abrupt_step_indices: tuple[int, ...]
    endpoint_coverage: bool
    warnings: tuple[str, ...]


@dataclass(frozen=True)
class StationSurroundings:
    """Radial terrain samples around a station, separate from path centreline."""
    latitude_deg: np.ndarray
    longitude_deg: np.ndarray
    terrain_height_m_amsl: np.ndarray
    radius_m: np.ndarray
    azimuth_deg: np.ndarray
    valid: np.ndarray
    diagnostics: dict[str, Any]


class RasterioTerrainSource:
    """Sample a single-band raster DEM at WGS84 coordinates.

    ``vertical_datum`` must be explicitly supplied and must identify an AMSL
    datum (for example ``EGM2008`` or ``EVRF2019``). The adapter does not
    perform geoid/ellipsoid conversions. Raster band scale/offset and declared
    vertical units are applied; output is metres in the declared datum.

    Rasterio and pyproj are optional dependencies, imported only on use.
    The object owns an open raster dataset and should be used as a context
    manager or explicitly closed.
    """
    def __init__(self, path: str | Path, *, band: int = 1,
                 vertical_datum: str, vertical_units: str = "m"):
        if not vertical_datum or not str(vertical_datum).strip():
            raise ValueError("vertical_datum must be explicitly declared")
        if "ellipsoid" in vertical_datum.lower() or "ellipsoidal" in vertical_datum.lower():
            raise ValueError("ellipsoidal heights are not AMSL; convert datum explicitly before sampling")
        units = str(vertical_units).lower()
        if units not in {"m", "metre", "meter", "ft", "foot", "feet"}:
            raise ValueError("vertical_units must be metres or feet")
        try:
            import rasterio
            from pyproj import CRS, Transformer
        except ImportError as exc:
            raise ImportError("RasterioTerrainSource requires optional dependencies rasterio and pyproj") from exc
        self._dataset = rasterio.open(path)
        if self._dataset.count < band or band < 1:
            self._dataset.close()
            raise ValueError("requested raster band does not exist")
        if self._dataset.crs is None:
            self._dataset.close()
            raise ValueError("DEM raster must declare a CRS")
        self.band = int(band)
        self.vertical_datum = str(vertical_datum)
        self.vertical_units = units
        self._crs = CRS.from_user_input(self._dataset.crs)
        self._transformer = Transformer.from_crs("EPSG:4326", self._crs, always_xy=True)
        self._scale = float(self._dataset.scales[self.band-1] or 1.0)
        self._offset = float(self._dataset.offsets[self.band-1] or 0.0)
        self._unit_factor = 0.3048 if units in {"ft", "foot", "feet"} else 1.0

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()

    def close(self):
        if self._dataset is not None:
            self._dataset.close()
            self._dataset = None

    @property
    def crs(self) -> str:
        return self._crs.to_string()

    @property
    def resolution_m(self) -> float | None:
        """Approximate smaller pixel-axis spacing in metres at raster centre."""
        if self._dataset is None:
            raise RuntimeError("terrain source is closed")
        t = self._dataset.transform
        dx = np.hypot(t.a, t.d)
        dy = np.hypot(t.b, t.e)
        if self._crs.is_projected:
            factor = self._crs.axis_info[0].unit_conversion_factor or 1.0
            return float(min(dx, dy)*factor)
        from pyproj import Geod
        row, col = self._dataset.height//2, self._dataset.width//2
        x0, y0 = self._dataset.xy(row, col)
        x1, y1 = self._dataset.xy(row, col+1)
        x2, y2 = self._dataset.xy(row+1, col)
        lon0, lat0 = self._transformer_back(x0, y0)
        lon1, lat1 = self._transformer_back(x1, y1)
        lon2, lat2 = self._transformer_back(x2, y2)
        geod = Geod(ellps="WGS84")
        _, _, a = geod.inv(lon0, lat0, lon1, lat1)
        _, _, b = geod.inv(lon0, lat0, lon2, lat2)
        return float(min(a, b))

    def _transformer_back(self, x, y):
        from pyproj import Transformer
        return Transformer.from_crs(self._crs, "EPSG:4326", always_xy=True).transform(x, y)

    def sample(self, latitude_deg, longitude_deg) -> np.ndarray:
        if self._dataset is None:
            raise RuntimeError("terrain source is closed")
        lat, lon = np.broadcast_arrays(np.asarray(latitude_deg, float), np.asarray(longitude_deg, float))
        if np.any(~np.isfinite(lat+lon)) or np.any(np.abs(lat) > 90):
            raise ValueError("sample coordinates must be finite WGS84 latitude/longitude")
        x, y = self._transformer.transform(lon.ravel().tolist(), lat.ravel().tolist())
        samples = np.ma.vstack(list(self._dataset.sample(
            zip(x, y), indexes=self.band, masked=True)))[:, 0]
        raw = np.ma.filled(samples, np.nan).astype(float)
        nodata = self._dataset.nodata
        if nodata is not None:
            raw = np.where(raw == nodata, np.nan, raw)
        heights = (raw*self._scale + self._offset)*self._unit_factor
        return heights.reshape(lat.shape)

    def __call__(self, latitude_deg, longitude_deg):
        return self.sample(latitude_deg, longitude_deg)


def recommended_profile_sample_count(path_length_km: float, dem_resolution_m: float,
                                     *, max_samples: int | None = None) -> int:
    """Choose endpoint-inclusive spacing no finer than the DEM pixel scale.

    The target interval is the DEM resolution; no arbitrary oversampling is
    introduced. ``max_samples`` may coarsen the profile for bounded batches.
    """
    if not np.isfinite(path_length_km) or path_length_km <= 0:
        raise ValueError("path_length_km must be finite and positive")
    if not np.isfinite(dem_resolution_m) or dem_resolution_m <= 0:
        raise ValueError("dem_resolution_m must be finite and positive")
    count = max(3, int(np.ceil(path_length_km*1000.0/dem_resolution_m))+1)
    if max_samples is not None:
        if not isinstance(max_samples, (int, np.integer)) or max_samples < 3:
            raise ValueError("max_samples must be an integer >=3")
        count = min(count, int(max_samples))
    return count


def prepare_raster_terrain_profile(source: RasterioTerrainSource,
                                   start_latitude_deg: float, start_longitude_deg: float,
                                   end_latitude_deg: float, end_longitude_deg: float,
                                   *, max_samples: int | None = None,
                                   max_nodata_fraction: float = 0.0) -> TerrainProfile:
    """Sample a DEM along the WGS84 great-circle centreline.

    The centreline remains the canonical P.452 profile. Surrounding terrain
    is sampled separately by :func:`sample_station_surroundings`.
    """
    d, _, _ = great_circle_profile_coordinates(start_latitude_deg, start_longitude_deg,
                                                end_latitude_deg, end_longitude_deg, 3)
    resolution = source.resolution_m
    if resolution is None:
        raise ValueError("could not determine DEM ground resolution")
    n = recommended_profile_sample_count(float(d[-1]), resolution, max_samples=max_samples)
    profile = prepare_terrain_profile(start_latitude_deg, start_longitude_deg,
        end_latitude_deg, end_longitude_deg, n, source.sample,
        max_nodata_fraction=max_nodata_fraction)
    diag = dict(profile.diagnostics)
    diag.update({"source": "rasterio", "source_crs": source.crs,
                 "dem_resolution_m": resolution, "vertical_datum": source.vertical_datum,
                 "vertical_units_output": "m", "sampling_policy": "great-circle centreline; endpoint-inclusive; no finer than DEM resolution"})
    return TerrainProfile(profile.distance_km, profile.latitude_deg, profile.longitude_deg,
                          profile.terrain_height_m_amsl, profile.valid, diag)


def assess_terrain_profile_quality(profile: TerrainProfile, *, dem_resolution_m: float | None = None,
                                   abrupt_step_threshold_m: float = 100.0) -> TerrainProfileQuality:
    """Compute QC metrics without filtering, filling, or changing the profile."""
    if not np.isfinite(abrupt_step_threshold_m) or abrupt_step_threshold_m <= 0:
        raise ValueError("abrupt_step_threshold_m must be positive and finite")
    d = np.asarray(profile.distance_km, float)
    h = np.asarray(profile.terrain_height_m_amsl, float)
    valid = np.asarray(profile.valid, bool)
    if d.ndim != 1 or h.shape != d.shape or valid.shape != d.shape or len(d) < 2:
        raise ValueError("quality assessment expects matching one-dimensional profile arrays")
    if np.any(~np.isfinite(d)) or np.any(np.diff(d) <= 0):
        raise ValueError("profile distances must be finite and strictly increasing")
    nodata_fraction = float(np.mean(~valid))
    runs = np.diff(np.r_[False, ~valid, False].astype(int))
    starts, ends = np.where(runs == 1)[0], np.where(runs == -1)[0]
    longest = int(np.max(ends-starts)) if len(starts) else 0
    pair_valid = valid[:-1] & valid[1:]
    spacing = np.diff(d)[pair_valid]*1000.0
    steps = np.abs(np.diff(h))[pair_valid]
    abrupt = tuple((np.where(pair_valid & (np.abs(np.diff(h)) > abrupt_step_threshold_m))[0]+1).tolist())
    warnings = []
    if nodata_fraction > 0: warnings.append("profile contains nodata; no gap filling was performed")
    if not (valid[0] and valid[-1]): warnings.append("one or both path endpoints lack terrain coverage")
    if len(spacing) and dem_resolution_m is not None and np.median(spacing) < 0.75*dem_resolution_m:
        warnings.append("profile spacing is materially finer than the stated DEM resolution")
    if abrupt: warnings.append("large adjacent terrain steps require source/vertical-datum inspection")
    return TerrainProfileQuality(len(d), nodata_fraction, longest,
        float(np.median(spacing)) if len(spacing) else float("nan"),
        float(np.min(spacing)) if len(spacing) else float("nan"),
        float(np.max(spacing)) if len(spacing) else float("nan"),
        float(np.max(steps)) if len(steps) else float("nan"), abrupt,
        bool(valid[0] and valid[-1]), tuple(warnings))


def resolve_terrain_profile_nodata(
    profile: TerrainProfile, *, policy: str = "reject",
    max_gap_samples: int | None = None,
) -> TerrainProfile:
    """Apply an explicit nodata policy before passing a profile to path kernels.

    ``reject`` (default) refuses any missing samples. ``linear`` fills only
    bounded internal gaps by distance-linear interpolation and requires an
    explicit ``max_gap_samples`` limit. Endpoints are never extrapolated.
    The returned profile records the original validity mask and every filled
    sample index in diagnostics; the input profile is never mutated.
    """
    d = np.asarray(profile.distance_km, dtype=np.float64)
    h = np.asarray(profile.terrain_height_m_amsl, dtype=np.float64)
    valid = np.asarray(profile.valid, dtype=bool)
    if d.ndim != 1 or h.shape != d.shape or valid.shape != d.shape or d.size < 2:
        raise ValueError("nodata resolution expects matching one-dimensional profile arrays")
    if np.any(~np.isfinite(d)) or np.any(np.diff(d) <= 0.0):
        raise ValueError("profile distances must be finite and strictly increasing")
    if np.any(~np.isfinite(h[valid])):
        raise ValueError("samples marked valid must have finite terrain heights")
    if policy not in {"reject", "linear"}:
        raise ValueError("policy must be 'reject' or 'linear'")
    missing = ~valid
    if not np.any(missing):
        return TerrainProfile(d.copy(), np.asarray(profile.latitude_deg).copy(),
            np.asarray(profile.longitude_deg).copy(), h.copy(), valid.copy(),
            {**profile.diagnostics, "nodata_policy": policy, "filled_sample_indices": []})
    if policy == "reject":
        raise ValueError("profile contains nodata; choose an explicit bounded policy or provide complete terrain data")
    if max_gap_samples is None or not isinstance(max_gap_samples, (int, np.integer)) or max_gap_samples < 1:
        raise ValueError("linear policy requires max_gap_samples as a positive integer")
    if not (valid[0] and valid[-1]):
        raise ValueError("linear policy does not extrapolate missing endpoint terrain")
    edges = np.diff(np.r_[False, missing, False].astype(int))
    starts, ends = np.where(edges == 1)[0], np.where(edges == -1)[0]
    lengths = ends - starts
    if np.any(lengths > int(max_gap_samples)):
        raise ValueError("an internal nodata gap exceeds max_gap_samples; no interpolation was performed")
    filled = h.copy()
    filled[missing] = np.interp(d[missing], d[valid], h[valid])
    diagnostics = dict(profile.diagnostics)
    diagnostics.update({"nodata_policy": "linear", "max_gap_samples": int(max_gap_samples),
        "filled_sample_indices": np.where(missing)[0].tolist(),
        "original_valid_mask": valid.tolist(),
        "interpolation": "linear in path distance between nearest valid bracketing samples"})
    return TerrainProfile(d.copy(), np.asarray(profile.latitude_deg).copy(),
        np.asarray(profile.longitude_deg).copy(), filled, np.ones_like(valid), diagnostics)


def sample_station_surroundings(source: RasterioTerrainSource, latitude_deg: float,
                                longitude_deg: float, *, radii_m=(100., 250., 500., 1000.),
                                azimuth_count: int = 16) -> StationSurroundings:
    """Sample radial surroundings; never merge these samples into a path profile."""
    if not np.isfinite(latitude_deg+longitude_deg) or abs(latitude_deg) > 90:
        raise ValueError("station coordinates must be finite WGS84 coordinates")
    radii = np.asarray(radii_m, dtype=float)
    if radii.ndim != 1 or not len(radii) or np.any(~np.isfinite(radii)) or np.any(radii <= 0):
        raise ValueError("radii_m must be a non-empty sequence of positive finite distances")
    if not isinstance(azimuth_count, (int, np.integer)) or azimuth_count < 4:
        raise ValueError("azimuth_count must be an integer >=4")
    from pyproj import Geod
    az = np.arange(azimuth_count, dtype=float)*360.0/azimuth_count
    aa, rr = np.meshgrid(az, radii)
    lon, lat, _ = Geod(ellps="WGS84").fwd(np.full(aa.size, longitude_deg),
        np.full(aa.size, latitude_deg), aa.ravel(), rr.ravel())
    heights = source.sample(np.asarray(lat), np.asarray(lon)).reshape(rr.shape)
    valid = np.isfinite(heights)
    return StationSurroundings(np.asarray(lat).reshape(rr.shape), np.asarray(lon).reshape(rr.shape),
        heights, rr, aa, valid, {"sampling": "radial rings", "vertical_datum": source.vertical_datum,
        "azimuth_count": int(azimuth_count), "radii_m": radii.tolist(),
        "nodata_fraction": float(np.mean(~valid)),
        "relationship_to_path_profile": "independent diagnostics; not inserted into P.452 centreline profile"})
