# pyitu 0.12.14 — P.619 single-entry composition increment

## Scope

This is a `pyitu`-only release. No `satellitic` source or adapter contract is
changed.

## Added

`p619_single_entry_clear_air_basic_transmission_loss` composes the P.619-6
Annex 1 equation (14) single-entry clear-air basic transmission loss:

- free-space basic transmission loss (equation 1);
- caller-supplied depolarization attenuation;
- caller-supplied gaseous attenuation quantile;
- P.834-9 §5 beam-spreading loss below 10° free-space elevation;
- caller-supplied signed scintillation quantile;
- caller-supplied ducting-enhanced diffraction loss.

The API is a composition layer, not a claim that every physical mechanism is
independently predicted. Gas, depolarization and diffraction values must be
computed with applicable models. The separate P.619 Attachment D API supplies
signed tropospheric scintillation statistics. Clutter and building entry are
not part of single-entry equation (14).

The total includes signed scintillation. Because the common result contract
requires non-negative path-loss components, that signed term is preserved in
`diagnostics['scintillation_signed_db']` and is not placed in
`components_db`.

## Validation

- P.619 module tests include equation (14) component-sum and signed-scintillation
  checks, scalar/batched input and applicability validation.
- The P.619 Attachment C Figure 3/4 tests remain reproducibility regressions,
  not pixel-digitized official plot comparisons or independent reference data.
- Full suite and compile checks are recorded in the release handoff.

## Status

P.619 remains `partial`. Equation (14) is composable, but several mechanisms
remain caller-provided or not implemented, including depolarization models,
ionospheric scintillation, terrain diffraction/ducting, clutter, building entry,
precipitation scatter, differential rain attenuation, and multiple-entry
correlation/aggregation methods.
