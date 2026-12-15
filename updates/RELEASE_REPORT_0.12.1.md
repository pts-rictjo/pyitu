# pyitu 0.12.1 — P.835-7 Annex 3 regional extraction utility

## Added

- `tools/extract_p835_annex3_region.py` extracts a rectangular regional subset
  from the official four global Annex 3 binary maps.
- Output uses the existing portable `pyitu.atmosphere.cache.save_tile` format,
  retaining all 138 vertical levels and the original float32 values.
- Extraction manifest records source identity, requested and actual grid bounds,
  dimensions, period label and storage format.
- Optional ZIP output supports transferring a small regional tile without
  uploading the multi-gigabyte global source archive.

## Important format distinction

The output is a pyitu field tile (`.npy` arrays + metadata), not a cropped set
of ITU-format `.bin` files. Load it using `pyitu.atmosphere.cache.load_tile`.
The original `ERA5Annex3Source` continues to require the official global maps.
