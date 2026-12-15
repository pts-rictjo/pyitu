#!/usr/bin/env python3
"""Extract a compact, portable P.835-7 Annex 3 regional tile.

The input must be an extracted official Part directory containing P.bin,
T.bin, WV.bin and Z.bin. The output is a pyitu ``save_tile`` directory
containing six .npy arrays plus metadata.json; it is NOT a cropped set of
ITU-format .bin maps and must be opened with ``pyitu.atmosphere.cache.load_tile``.

Example:
  python tools/extract_p835_annex3_region.py \
      --source-dir /data/itu/P835Part13 \
      --output-dir /data/stockholm-annex3-tile \
      --latitude 50 70 --longitude 0 35 --margin 1.0
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import zipfile

# Permit running directly from a source checkout without installing pyitu.
ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if SRC.is_dir():
    sys.path.insert(0, str(SRC))

from pyitu.atmosphere import ERA5Annex3Source
from pyitu.atmosphere.cache import save_tile


def _key(source_fingerprint: str, lat: tuple[float, float],
         lon: tuple[float, float], margin: float) -> str:
    payload = json.dumps(
        ["p835-annex3-region-v1", source_fingerprint, list(lat), list(lon), margin],
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", required=True,
                        help="Extracted official Part directory containing P.bin/T.bin/WV.bin/Z.bin")
    parser.add_argument("--output-dir", required=True,
                        help="Output directory; created as a pyitu portable field tile")
    parser.add_argument("--latitude", nargs=2, type=float, default=(50.0, 70.0),
                        metavar=("MIN", "MAX"), help="Latitude bounds; default: 50 70")
    parser.add_argument("--longitude", nargs=2, type=float, default=(0.0, 35.0),
                        metavar=("MIN", "MAX"), help="Longitude bounds; default: 0 35")
    parser.add_argument("--margin", type=float, default=1.0,
                        help="Additional margin in degrees; default: 1.0")
    parser.add_argument("--zip-output", default=None,
                        help="Optional ZIP path for convenient upload of the regional tile")
    parser.add_argument("--period", default="annual",
                        help="Descriptive period label, e.g. annual or 01..12")
    args = parser.parse_args(argv)

    lat = tuple(map(float, args.latitude))
    lon = tuple(map(float, args.longitude))
    if lat[0] >= lat[1] or lon[0] >= lon[1]:
        parser.error("latitude and longitude bounds must be increasing; antimeridian regions must be split")
    if args.margin < 0:
        parser.error("--margin must be non-negative")

    source_dir = Path(args.source_dir).expanduser().resolve()
    output_dir = Path(args.output_dir).expanduser().resolve()
    zip_output = Path(args.zip_output).expanduser().resolve() if args.zip_output else None
    if output_dir.exists():
        parser.error(f"output directory already exists: {output_dir}")
    if zip_output is not None and (zip_output == output_dir or output_dir in zip_output.parents):
        parser.error("--zip-output must be outside --output-dir")
    source = ERA5Annex3Source(source_dir, period=args.period, verify_size=True)
    field = source.load_region(lat, lon, margin_deg=args.margin)
    key = _key(source.source_fingerprint, lat, lon, args.margin)
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    # Use a private temporary cache root: save_tile() intentionally reuses an
    # existing cache key, which is correct for a cache but unsafe for a fresh
    # export path if a stale key directory happens to exist beside the output.
    with tempfile.TemporaryDirectory(prefix=f".{output_dir.name}.", dir=output_dir.parent) as temp_root:
        tile_path = save_tile(field, temp_root, key)
        if output_dir.exists():
            parser.error(f"output directory appeared during extraction: {output_dir}")
        tile_path.rename(output_dir)

    report = {
        "format": "pyitu.atmosphere.field-tile.v1",
        "source": "ITU-R P.835-7 Annex 3 ERA5 1991-2020 climatology",
        "source_period": args.period,
        "source_recommendation": source.metadata().reference,
        "source_fingerprint": source.source_fingerprint,
        "requested_latitude_bounds_deg": list(lat),
        "requested_longitude_bounds_deg": list(lon),
        "margin_deg": args.margin,
        "actual_latitude_bounds_deg": [float(field.latitudes_deg[0]), float(field.latitudes_deg[-1])],
        "actual_longitude_bounds_deg": [float(field.longitudes_deg[0]), float(field.longitudes_deg[-1])],
        "grid_shape_lat_lon_level": list(field.shape),
        "vertical_levels": int(field.shape[-1]),
        "storage": "NumPy .npy arrays; latitude, longitude, level; source float32 preserved",
        "files": ["latitudes_deg.npy", "longitudes_deg.npy", "altitude_km_amsl.npy",
                  "pressure_total_hpa.npy", "temperature_k.npy",
                  "water_vapour_density_g_m3.npy", "metadata.json", "extraction.json"],
    }
    (output_dir / "extraction.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    zip_path = None
    if zip_output is not None:
        zip_path = zip_output
        zip_path.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            for item in sorted(output_dir.iterdir()):
                if item.is_file():
                    archive.write(item, arcname=f"{output_dir.name}/{item.name}")
    total = sum(p.stat().st_size for p in output_dir.iterdir() if p.is_file())
    print(f"Tile: {output_dir}")
    print(f"Shape (lat, lon, level): {field.shape}")
    print(f"Latitude: {field.latitudes_deg[0]:.2f} .. {field.latitudes_deg[-1]:.2f} deg")
    print(f"Longitude: {field.longitudes_deg[0]:.2f} .. {field.longitudes_deg[-1]:.2f} deg")
    print(f"Files total: {total:,} bytes ({total / 1024**2:.2f} MiB)")
    if zip_path is not None:
        print(f"Upload archive: {zip_path} ({zip_path.stat().st_size:,} bytes)")
    print("Load with: from pyitu.atmosphere.cache import load_tile; field = load_tile(path)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
