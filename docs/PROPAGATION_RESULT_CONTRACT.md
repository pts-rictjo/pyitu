# Propagation result contract

`pyitu.results` defines a stable result envelope independent of any particular
ITU-R recommendation. `PropagationResult` describes the model, mode, edition,
status, validity, provenance, diagnostics, warnings and component outputs.

- `deterministic`: `attenuation_db` contains path loss for the supplied state
  and geometry.
- `statistical`: `exceedance_curves` contains one or more `ExceedanceCurve`
  instances. Probability is percent exceeded, strictly increasing along the
  final axis; attenuation is non-increasing along that axis.
- `stochastic`: `attenuation_db` contains a realization/time series. The
  realization metadata and random seed belong in `diagnostics`/`provenance`.

All attenuation values are non-negative path loss in dB. Component values are
not automatically summed by the contract: the producing model is responsible
for documenting whether they are additive, correlated, or otherwise combined.
`status` is one of `ok`, `partial`, `unsupported`, `invalid`, or `failed`.
A non-`ok` result must not be silently treated as a valid complete prediction.
`validity` should carry frequency, elevation, probability and geographic/model
validity bounds as applicable. `provenance` should identify recommendation
revision, source datasets, editions and implementation version. `to_dict()`
provides JSON-friendly serialization.

The contract is intentionally data-only. It does not interpolate between
probabilities, combine propagation distributions, or decide fallback physics.
Those operations require recommendation-specific algorithms and explicit
assumptions.
