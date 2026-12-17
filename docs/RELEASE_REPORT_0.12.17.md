# pyitu 0.12.17 release report

## Scope

Adds the P.526-16 §4.6 Earth-space slant-path diffraction method on top of P.619-6 Attachment-E ray heights. The implementation evaluates the Bullington knife-edge loss, effective plane-Earth loss and blend in equations (69)-(70). Inputs are caller-provided terrain samples, their P.619 refracted ray heights, apparent elevation, frequency and full slant-path length.

The input profile must include the Earth-station origin at 0 km, and the projected terrain samples must remain before the space terminal. A vertical 90-degree path is rejected because the horizontal terrain-profile projection becomes singular. The path profile is projected into the local direct-ray frame. This assumes the supplied P.619 Attachment-E ray profile adequately represents refraction across the near-terminal terrain region. The model is limited to apparent elevations 0–90 degrees, frequencies 0.1–100 GHz, and terrain profiles ending before the space terminal.

## Explicit limitations

- Negative-elevation slant-path diffraction is not implemented.
- Finite-width screens/buildings and diffraction by rounded or isolated complex obstacles are not implemented by this function.
- Terrain acquisition, azimuth selection, and profile quality control remain caller responsibilities.
- Ducting correction remains a separate P.619 equation (13) operation with caller-supplied horizon geometry.
- P.619 as a whole remains partial.

## Validation

Tests exercise the Bullington threshold, the equation (69)-(70) blend identity, clear-path behaviour, and invalid path domains. These are numerical and structural checks; no official digitized terrain reference case is claimed.
