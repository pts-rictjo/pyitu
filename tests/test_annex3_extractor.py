"""Tests for the P.835 Annex 3 regional tile extraction CLI."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

from pyitu.atmosphere.cache import load_tile
from pyitu.atmosphere.fields import AtmosphereMetadata, AtmosphericField


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "tools" / "extract_p835_annex3_region.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("pyitu_annex3_extractor", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _field():
    lat = np.array([49.0, 49.25, 49.5], dtype=np.float32)
    lon = np.array([4.0, 4.25, 4.5], dtype=np.float32)
    z = np.broadcast_to(np.array([0.0, 5.0, 10.0], dtype=np.float32), (3, 3, 3)).copy()
    p = np.broadcast_to(np.array([1000.0, 500.0, 200.0], dtype=np.float32), (3, 3, 3)).copy()
    t = np.broadcast_to(np.array([290.0, 260.0, 220.0], dtype=np.float32), (3, 3, 3)).copy()
    rho = np.broadcast_to(np.array([8.0, 2.0, 0.1], dtype=np.float32), (3, 3, 3)).copy()
    meta = AtmosphereMetadata("test-annex3", "synthetic extractor test", "annual", "test", 0.25, 0.25, 3)
    return AtmosphericField(lat, lon, z, p, t, rho, meta)


def test_extractor_writes_loadable_tile_and_manifest(tmp_path, monkeypatch):
    module = _load_script()
    field = _field()

    class FakeSource:
        def __init__(self, source_dir, *, period, verify_size):
            assert Path(source_dir).name == "source"
            assert period == "annual"
            assert verify_size is True
            self.source_fingerprint = "a" * 64

        def metadata(self):
            return field.metadata

        def load_region(self, lat, lon, *, margin_deg):
            assert lat == (49.0, 49.5)
            assert lon == (4.0, 4.5)
            assert margin_deg == 0.5
            return field

    monkeypatch.setattr(module, "ERA5Annex3Source", FakeSource)
    # A stale sibling cache key must not be mistaken for this fresh export.
    stale_key = module._key("a" * 64, (49.0, 49.5), (4.0, 4.5), 0.5)
    stale = tmp_path / stale_key
    stale.mkdir()
    (stale / "stale.txt").write_text("not the requested tile")
    output = tmp_path / "tile"
    archive = tmp_path / "tile.zip"
    rc = module.main([
        "--source-dir", str(tmp_path / "source"),
        "--output-dir", str(output),
        "--latitude", "49", "49.5",
        "--longitude", "4", "4.5",
        "--margin", "0.5",
        "--period", "annual",
        "--zip-output", str(archive),
    ])

    assert rc == 0
    assert (output / "extraction.json").is_file()
    assert archive.is_file()
    manifest = json.loads((output / "extraction.json").read_text())
    assert manifest["source_fingerprint"] == "a" * 64
    assert manifest["vertical_levels"] == 3
    loaded = load_tile(output)
    np.testing.assert_array_equal(loaded.temperature_k, field.temperature_k)
    assert loaded.metadata.provenance["regional_tile_manifest"]["source_fingerprint"] == "a" * 64


def test_extractor_key_changes_with_region_and_margin():
    module = _load_script()
    base = module._key("source", (49.0, 50.0), (4.0, 5.0), 0.5)
    assert base == module._key("source", (49.0, 50.0), (4.0, 5.0), 0.5)
    assert base != module._key("source", (49.0, 51.0), (4.0, 5.0), 0.5)
    assert base != module._key("source", (49.0, 50.0), (4.0, 5.0), 1.0)
