"""Tabulated antenna patterns and interpolation utilities.

Patterns are represented on a rectangular grid of angular offsets from the
antenna boresight. Azimuth is the first angular coordinate and elevation the
second. Gains are dBi. The final stored gain axis is (elevation, azimuth).

The NumPy implementation is the reference. The optional JAX evaluator uses
exactly the same prepared grids and interpolation convention.
"""
from __future__ import annotations

from dataclasses import dataclass
from types import MappingProxyType
import numpy as np


def _axis(values, name):
    a = np.asarray(values, dtype=float)
    if a.ndim != 1 or a.size < 2 or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be a finite 1-D array with at least two points")
    if np.any(np.diff(a) <= 0):
        raise ValueError(f"{name} must be strictly increasing")
    return a


@dataclass(frozen=True)
class AntennaPattern:
    """Prepared rectangular tabulated antenna pattern.

    Parameters
    ----------
    azimuth_deg, elevation_deg:
        Strictly increasing boresight-relative angular offset axes, degrees.
        For a periodic azimuth grid, samples must cover one full revolution
        without repeating the endpoint (e.g. -180 ... 179).
    co_polar_db, cross_polar_db:
        Gain arrays shaped ``(n_elevation, n_azimuth)`` in dBi. Cross-polar
        data is optional.
    periodic_azimuth:
        Wrap the azimuth coordinate through 360 degrees. Non-periodic grids
        clamp at their endpoints.
    metadata:
        Optional descriptive metadata; not used by numerical kernels.

    Elevation and non-periodic azimuth queries clamp to the tabulated range.
    This is deliberate and makes boundary behaviour deterministic in JIT
    kernels. Applications should ensure their grids cover the angles of
    interest rather than relying on extrapolation.
    """
    azimuth_deg: np.ndarray
    elevation_deg: np.ndarray
    co_polar_db: np.ndarray
    cross_polar_db: np.ndarray | None = None
    periodic_azimuth: bool = True
    metadata: dict | None = None

    def __post_init__(self):
        az = _axis(self.azimuth_deg, "azimuth_deg")
        el = _axis(self.elevation_deg, "elevation_deg")
        co = np.asarray(self.co_polar_db, dtype=float)
        if co.shape != (el.size, az.size) or not np.all(np.isfinite(co)):
            raise ValueError("co_polar_db must be finite with shape (n_elevation, n_azimuth)")
        cross = None if self.cross_polar_db is None else np.asarray(self.cross_polar_db, dtype=float)
        if cross is not None and (cross.shape != co.shape or not np.all(np.isfinite(cross))):
            raise ValueError("cross_polar_db must match co_polar_db and contain finite values")
        if self.periodic_azimuth:
            span = az[-1] - az[0]
            # Permit regular or irregular grids, but require the final wrap gap
            # to be positive and reasonably comparable to the sampled span.
            if span >= 360.0 or span <= 0.0:
                raise ValueError("periodic azimuth axis must not duplicate the 360-degree endpoint")
            wrap_gap = 360.0 - span
            if wrap_gap <= 0.0:
                raise ValueError("periodic azimuth axis must span less than 360 degrees")
        # Defensive copies are read-only: frozen dataclasses alone do not make
        # NumPy buffers immutable, and mutation would invalidate prepared JAX
        # constants or silently change an in-flight study.
        az = az.copy(); el = el.copy(); co = co.copy()
        az.setflags(write=False); el.setflags(write=False); co.setflags(write=False)
        if cross is not None:
            cross = cross.copy()
            cross.setflags(write=False)
        object.__setattr__(self, "azimuth_deg", az)
        object.__setattr__(self, "elevation_deg", el)
        object.__setattr__(self, "co_polar_db", co)
        object.__setattr__(self, "cross_polar_db", cross)
        object.__setattr__(self, "metadata", MappingProxyType(dict(self.metadata or {})))

    def _values(self, polarization):
        key = polarization.lower().replace("-", "_")
        if key in ("co", "copolar", "co_polar"):
            return self.co_polar_db
        if key in ("cross", "crosspolar", "cross_polar"):
            if self.cross_polar_db is None:
                raise ValueError("cross-polar pattern was not supplied")
            return self.cross_polar_db
        raise ValueError("polarization must be 'co' or 'cross'")

    def evaluate(self, azimuth_offset_deg, elevation_offset_deg=0.0, *, polarization="co"):
        """Evaluate gain with NumPy broadcasting and bilinear interpolation."""
        values = self._values(polarization)
        azq, elq = np.broadcast_arrays(np.asarray(azimuth_offset_deg, float),
                                        np.asarray(elevation_offset_deg, float))
        if not np.all(np.isfinite(azq)) or not np.all(np.isfinite(elq)):
            raise ValueError("query angles must be finite")
        if self.periodic_azimuth:
            aq = (azq - self.azimuth_deg[0]) % 360.0 + self.azimuth_deg[0]
            ax = np.concatenate((self.azimuth_deg, [self.azimuth_deg[0] + 360.0]))
            vv = np.concatenate((values, values[:, :1]), axis=1)
        else:
            aq = np.clip(azq, self.azimuth_deg[0], self.azimuth_deg[-1])
            ax, vv = self.azimuth_deg, values
        eq = np.clip(elq, self.elevation_deg[0], self.elevation_deg[-1])
        ia = np.clip(np.searchsorted(ax, aq, side="right") - 1, 0, ax.size - 2)
        ie = np.clip(np.searchsorted(self.elevation_deg, eq, side="right") - 1, 0, self.elevation_deg.size - 2)
        a0, a1 = ax[ia], ax[ia + 1]
        e0, e1 = self.elevation_deg[ie], self.elevation_deg[ie + 1]
        ta = (aq - a0) / (a1 - a0)
        te = (eq - e0) / (e1 - e0)
        v00, v01 = vv[ie, ia], vv[ie, ia + 1]
        v10, v11 = vv[ie + 1, ia], vv[ie + 1, ia + 1]
        return ((1-ta)*(1-te)*v00 + ta*(1-te)*v01 + (1-ta)*te*v10 + ta*te*v11)

    def evaluate_jax(self, azimuth_offset_deg, elevation_offset_deg=0.0, *, polarization="co"):
        """Evaluate using the optional JAX backend; JIT/vmap compatible."""
        try:
            from .jax_backend import tabulated_pattern_gain
        except ImportError as exc:
            raise ImportError("JAX pattern evaluation requires pyitu[jax]") from exc
        values = self._values(polarization)
        az = self.azimuth_deg
        if self.periodic_azimuth:
            az = np.concatenate((az, [az[0] + 360.0]))
            values = np.concatenate((values, values[:, :1]), axis=1)
        return tabulated_pattern_gain(azimuth_offset_deg, elevation_offset_deg,
                                      az, self.elevation_deg, values,
                                      periodic_azimuth=self.periodic_azimuth,
                                      azimuth_origin=float(self.azimuth_deg[0]))

    def to_npz(self, path):
        """Save axes, gains and metadata in a portable compressed NPZ file."""
        import json
        np.savez_compressed(path, azimuth_deg=self.azimuth_deg,
                            elevation_deg=self.elevation_deg,
                            co_polar_db=self.co_polar_db,
                            cross_polar_db=(np.array([]) if self.cross_polar_db is None else self.cross_polar_db),
                            periodic_azimuth=np.asarray(self.periodic_azimuth),
                            metadata_json=np.asarray(json.dumps(dict(self.metadata))))

    @classmethod
    def from_npz(cls, path):
        """Load a pattern saved with :meth:`to_npz` (without pickle)."""
        import json
        with np.load(path, allow_pickle=False) as data:
            cross = data["cross_polar_db"]
            return cls(data["azimuth_deg"], data["elevation_deg"], data["co_polar_db"],
                       None if cross.size == 0 else cross,
                       bool(data["periodic_azimuth"]), json.loads(str(data["metadata_json"])))


def tabulated_pattern_gain_numpy(azimuth_offset_deg, elevation_offset_deg,
                                 azimuth_grid_deg, elevation_grid_deg, gain_db,
                                 *, periodic_azimuth=True):
    """Functional NumPy wrapper for the same bilinear interpolation rule."""
    pattern = AntennaPattern(azimuth_grid_deg, elevation_grid_deg, gain_db,
                             periodic_azimuth=periodic_azimuth)
    return pattern.evaluate(azimuth_offset_deg, elevation_offset_deg)
