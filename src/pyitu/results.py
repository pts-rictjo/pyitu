"""Stable result contracts for deterministic and statistical propagation models.

The contract deliberately describes outputs, not propagation algorithms.  It
can be consumed structurally by applications without importing pyitu.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Literal, Mapping

import numpy as np

PropagationMode = Literal["deterministic", "statistical", "stochastic"]
ResultStatus = Literal["ok", "partial", "unsupported", "invalid", "failed"]


def _finite_array(value: Any, name: str, *, ndim: int | None = None) -> np.ndarray:
    array = np.asarray(value, dtype=np.float64)
    if ndim is not None and array.ndim != ndim:
        raise ValueError(f"{name} must be {ndim}-dimensional; got shape {array.shape}")
    if array.size == 0 or np.any(~np.isfinite(array)):
        raise ValueError(f"{name} must contain finite values")
    return array.copy()


@dataclass(frozen=True)
class ExceedanceCurve:
    """Attenuation exceeded for each probability, expressed in percent.

    Probabilities are strictly increasing (rare to common exceedance); the
    corresponding attenuation must be non-increasing within numerical noise.
    The final axis is the probability axis when used in batched results.
    """
    probability_percent: Any
    attenuation_db: Any
    statistic: str = "average_year"
    component: str = "total"

    def __post_init__(self) -> None:
        p = _finite_array(self.probability_percent, "probability_percent", ndim=1)
        a = _finite_array(self.attenuation_db, "attenuation_db")
        if p.size < 2 or np.any(p <= 0.0) or np.any(p > 100.0):
            raise ValueError("exceedance probabilities must contain at least two values in (0, 100]")
        if np.any(np.diff(p) <= 0):
            raise ValueError("exceedance probabilities must be strictly increasing")
        if a.shape[-1] != p.size:
            raise ValueError("attenuation_db final axis must match probability_percent")
        if np.any(a < 0):
            raise ValueError("attenuation values cannot be negative")
        if np.any(np.diff(a, axis=-1) > 1e-8):
            raise ValueError("attenuation must be non-increasing as exceedance probability increases")
        if not self.statistic.strip() or not self.component.strip():
            raise ValueError("statistic and component must be non-empty")
        object.__setattr__(self, "probability_percent", p)
        object.__setattr__(self, "attenuation_db", a)


@dataclass(frozen=True)
class PropagationResult:
    """Common propagation result envelope.

    ``attenuation_db`` is a deterministic value or a stochastic realization.
    Statistical models should populate ``exceedance_curves`` instead.  All
    attenuation quantities are positive path losses in dB (never signed gain).
    """
    model: str
    mode: PropagationMode
    edition: str | None = None
    attenuation_db: Any | None = None
    components_db: Mapping[str, Any] = field(default_factory=dict)
    exceedance_curves: Mapping[str, ExceedanceCurve] = field(default_factory=dict)
    status: ResultStatus = "ok"
    validity: Mapping[str, Any] = field(default_factory=dict)
    provenance: Mapping[str, Any] = field(default_factory=dict)
    diagnostics: Mapping[str, Any] = field(default_factory=dict)
    warnings: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not self.model.strip():
            raise ValueError("model must be a non-empty identifier")
        if self.mode not in ("deterministic", "statistical", "stochastic"):
            raise ValueError("mode must be deterministic, statistical or stochastic")
        if self.status not in ("ok", "partial", "unsupported", "invalid", "failed"):
            raise ValueError("invalid propagation result status")
        if self.mode in ("deterministic", "stochastic") and self.attenuation_db is None and self.status == "ok":
            raise ValueError(f"{self.mode} results with status='ok' require attenuation_db")
        if self.mode == "statistical" and not self.exceedance_curves and self.status == "ok":
            raise ValueError("statistical results with status='ok' require at least one exceedance curve")
        if self.attenuation_db is not None:
            a = _finite_array(self.attenuation_db, "attenuation_db")
            if np.any(a < 0):
                raise ValueError("attenuation_db cannot contain negative path loss")
            object.__setattr__(self, "attenuation_db", a)
        components = {}
        for name, value in self.components_db.items():
            if not str(name).strip():
                raise ValueError("component names must be non-empty")
            a = _finite_array(value, f"components_db[{name!r}]")
            if np.any(a < 0):
                raise ValueError(f"components_db[{name!r}] cannot contain negative attenuation")
            components[str(name)] = a
        curves = dict(self.exceedance_curves)
        if any(not isinstance(v, ExceedanceCurve) for v in curves.values()):
            raise TypeError("exceedance_curves values must be ExceedanceCurve instances")
        object.__setattr__(self, "components_db", components)
        object.__setattr__(self, "exceedance_curves", curves)
        object.__setattr__(self, "warnings", tuple(str(x) for x in self.warnings))

    def to_dict(self) -> dict[str, Any]:
        """Return JSON-friendly metadata and numeric arrays."""
        def plain(value):
            if isinstance(value, np.ndarray):
                return value.tolist()
            if isinstance(value, np.generic):
                return value.item()
            if isinstance(value, Mapping):
                return {str(k): plain(v) for k, v in value.items()}
            if isinstance(value, (tuple, list)):
                return [plain(v) for v in value]
            return value
        return {
            "model": self.model, "mode": self.mode, "edition": self.edition,
            "attenuation_db": plain(self.attenuation_db),
            "components_db": plain(self.components_db),
            "exceedance_curves": {k: {"probability_percent": v.probability_percent.tolist(),
                                      "attenuation_db": v.attenuation_db.tolist(),
                                      "statistic": v.statistic, "component": v.component}
                                  for k, v in self.exceedance_curves.items()},
            "status": self.status, "validity": plain(self.validity),
            "provenance": plain(self.provenance), "diagnostics": plain(self.diagnostics),
            "warnings": list(self.warnings),
        }


@dataclass(frozen=True)
class TerrainDiffractionResult(PropagationResult):
    """Versioned, application-facing terrain/obstacle diffraction contract.

    It remains a PropagationResult, so existing consumers can use the common
    loss envelope. The added fields remove the need for callers to inspect
    recommendation-specific diagnostics to discover the mechanism or geometry.
    """
    mechanism: str = "unspecified"
    frequency_ghz: Any = None
    geometry: Mapping[str, Any] = field(default_factory=dict)
    data_quality: Mapping[str, Any] = field(default_factory=dict)
    applicability: Mapping[str, Any] = field(default_factory=dict)
    contract_version: str = "1.0"

    def __post_init__(self) -> None:
        super().__post_init__()
        if self.contract_version != "1.0":
            raise ValueError("unsupported terrain-diffraction contract version")
        if not self.mechanism.strip():
            raise ValueError("mechanism must be a non-empty identifier")
        if self.frequency_ghz is None:
            raise ValueError("frequency_ghz is required by the terrain-diffraction contract")
        f = _finite_array(self.frequency_ghz, "frequency_ghz")
        if np.any(f <= 0):
            raise ValueError("frequency_ghz must be positive")
        object.__setattr__(self, "frequency_ghz", f)
        object.__setattr__(self, "geometry", dict(self.geometry))
        object.__setattr__(self, "data_quality", dict(self.data_quality))
        object.__setattr__(self, "applicability", dict(self.applicability))

    def to_dict(self) -> dict[str, Any]:
        payload = super().to_dict()
        def plain(value):
            if isinstance(value, np.ndarray):
                return value.tolist()
            if isinstance(value, np.generic):
                return value.item()
            if isinstance(value, Mapping):
                return {str(k): plain(v) for k, v in value.items()}
            if isinstance(value, (tuple, list)):
                return [plain(v) for v in value]
            return value
        payload["terrain_diffraction"] = {
            "contract_version": self.contract_version,
            "mechanism": self.mechanism,
            "frequency_ghz": plain(self.frequency_ghz),
            "geometry": plain(self.geometry),
            "data_quality": plain(self.data_quality),
            "applicability": plain(self.applicability),
        }
        return payload
