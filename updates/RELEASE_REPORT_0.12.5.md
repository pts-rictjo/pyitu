# pyitu 0.12.5 — near-surface lower-boundary bridge

## Scope

Adds an explicit opt-in field preparation helper for short vertical coverage
gaps below the lowest jointly valid ERA5 Annex 3 level. The normal sampler
remains strict and unchanged.

## Method

For each latitude/longitude column, the helper finds the lowest level at which
altitude, total pressure, temperature and water-vapour density are all finite
and physically admissible. If the requested target altitude is below that
level and within the caller's maximum extension distance, it inserts one
synthetic point at the target. Temperature and water-vapour density are held
constant; total pressure is continued hydrostatically using moist virtual
temperature. Columns already covering the target remain unchanged, and gaps
above the limit are rejected. The helper returns a JSON-serialisable report.

This is an engineering approximation for a short bridge. It is not prescribed
by ITU-R P.835 and does not recreate ERA5 surface meteorology. Surface pressure,
2 m temperature/dew point, terrain elevation or station measurements should
be preferred when available.

## Verification

- Atmospheric tests: 17 passed.
- Full non-JAX test selection: 85 passed, 2 skipped because optional `itur`
  is not installed, 37 JAX-named tests deselected.
- One dedicated NumPy/JAX JIT parity test for the new extended field passed.
- A full run of the entire pyitu suite exceeded the available 300 s execution
  window after 62 tests had reported progress; no full-suite pass is claimed.
