"""Small atomic disk cache for prepared regional atmospheric tiles."""
from __future__ import annotations
import hashlib, json, os, shutil, tempfile
from pathlib import Path
import numpy as np
from .fields import AtmosphericField, AtmosphereMetadata

def tile_cache_key(source_fingerprint: str, lat_bounds, lon_bounds, margin_deg: float) -> str:
    payload = json.dumps([source_fingerprint, list(lat_bounds), list(lon_bounds), float(margin_deg)], separators=(",",":"))
    return hashlib.sha256(payload.encode()).hexdigest()

def save_tile(field: AtmosphericField, cache_dir, key: str) -> Path:
    root = Path(cache_dir); root.mkdir(parents=True, exist_ok=True)
    target = root / key
    if target.exists(): return target
    temp = Path(tempfile.mkdtemp(prefix=key+".", dir=root))
    try:
        for name in ("latitudes_deg", "longitudes_deg", "altitude_km_amsl", "pressure_total_hpa", "temperature_k", "water_vapour_density_g_m3"):
            np.save(temp / f"{name}.npy", getattr(field,name), allow_pickle=False)
        if field.lower_boundary_extension_mask is not None:
            np.save(temp / "lower_boundary_extension_mask.npy",
                    np.asarray(field.lower_boundary_extension_mask, dtype=bool), allow_pickle=False)
        meta = field.metadata.__dict__
        (temp/"metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
        try: os.replace(temp, target)
        except FileExistsError: shutil.rmtree(temp, ignore_errors=True)
    except Exception:
        shutil.rmtree(temp, ignore_errors=True); raise
    return target

def load_tile(path) -> AtmosphericField:
    p=Path(path); meta=json.loads((p/"metadata.json").read_text(encoding="utf-8"))
    meta["units"] = tuple(tuple(x) for x in meta.get("units", ()))
    provenance = dict(meta.get("provenance") or {})
    manifest_path = p / "extraction.json"
    if manifest_path.is_file():
        provenance["regional_tile_manifest"] = json.loads(manifest_path.read_text(encoding="utf-8"))
    meta["provenance"] = provenance
    arrays={name:np.load(p/f"{name}.npy", mmap_mode="r", allow_pickle=False) for name in ("latitudes_deg","longitudes_deg","altitude_km_amsl","pressure_total_hpa","temperature_k","water_vapour_density_g_m3")}
    mask_path = p / "lower_boundary_extension_mask.npy"
    extension_mask = (np.load(mask_path, mmap_mode="r", allow_pickle=False)
                      if mask_path.is_file() else None)
    return AtmosphericField(**arrays, metadata=AtmosphereMetadata(**meta),
                             lower_boundary_extension_mask=extension_mask)
