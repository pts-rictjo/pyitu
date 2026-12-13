"""Machine-readable traceability from implemented models to ITU-R sources.

The registry records implementation coverage, validation references and known
limitations. It is not a live statement of ITU recommendation status; source
URLs and approval dates are the pinned provenance used for this release.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import json
from importlib.resources import files
from typing import Any


@dataclass(frozen=True)
class ModelReference:
    id: str
    recommendation: str | None
    revision: str | None
    approval: str | None
    scope: str
    status: str
    module: str
    functions: tuple[str, ...]
    source_url: str | None
    validation: tuple[str, ...]
    limitations: tuple[str, ...]

    @classmethod
    def from_dict(cls, item: dict[str, Any]) -> "ModelReference":
        data = dict(item)
        for key in ("functions", "validation", "limitations"):
            data[key] = tuple(data.get(key, ()))
        return cls(**data)


@lru_cache(maxsize=1)
def _registry() -> tuple[ModelReference, ...]:
    data = json.loads(files("pyitu").joinpath("recommendations.json").read_text(encoding="utf-8"))
    if data.get("schema_version") != 1:
        raise RuntimeError("Unsupported pyitu recommendation registry schema")
    return tuple(ModelReference.from_dict(x) for x in data["models"])


def list_models(*, status: str | None = None) -> tuple[ModelReference, ...]:
    """List registered models, optionally filtering by coverage status."""
    models = _registry()
    return tuple(m for m in models if status is None or m.status == status)


def get_model(model_id: str) -> ModelReference:
    """Get a model by stable registry id; raise KeyError if unknown."""
    for model in _registry():
        if model.id == model_id:
            return model
    raise KeyError(f"Unknown pyitu model id: {model_id!r}")


def models_for_function(function_name: str) -> tuple[ModelReference, ...]:
    """Return all registered recommendation records referencing a function."""
    return tuple(m for m in _registry() if function_name in m.functions)


def model_info(model_id: str) -> dict[str, Any]:
    """Return a JSON-serialisable provenance record for reports and metadata."""
    m = get_model(model_id)
    return {**m.__dict__, "functions": list(m.functions),
            "validation": list(m.validation), "limitations": list(m.limitations)}
