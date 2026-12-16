# pyitu 0.12.16 — P.619 terrain and ducting increment

## Implemented

- P.619-6 Attachment E ray-height clearance profile (equations 51-59). The
  low-angle branch follows the specified 1 km integration and is bounded to
  the 10 km ray-altitude domain; the high-angle branch uses equation (59).
- P.619-6 §2.6 local terrain diffraction for a single dominant, wide-terrain
  obstruction, using P.619 equations (11)-(12) and P.526-16 §4.1 equation
  (31). The practical Earth-space approximation uses obstruction height and
  distance from the Earth terminal.
- P.619-6 §2.6 ducting-enhanced diffraction equation (13), including beta,
  gamma, A(p), A_ds and theta-double-prime. Horizon elevation and distance
  are explicit caller inputs; P.619 cites P.452-18 equations (137) and (141).
- Public exports, recommendation registry, validation documentation and
  equation/reference tests.

## Explicit limitations

- Terrain diffraction is not the complete P.526-16 §4.6 slant-path model.
  Multi-edge/rolling terrain, rounded obstacles, multiple cylinders and
  finite-width building screens are not implemented.
- The Attachment E ray profile does not load terrain, select azimuth, or
  perform geodesic calculations. Terrain samples must be supplied by caller.
- P.452-18 horizon geometry is not implemented, and no P.452 propagation
  loss is applied or extrapolated to E-band.
- Clutter, building entry, precipitation scatter, differential rain
  attenuation, ionospheric refraction/scintillation, full rain/ice XPD
  prediction and multiple-entry procedures remain incomplete.
- P.619 capability remains `partial`; the increment does not claim complete
  P.619 or P.526 compliance.

## Validation

- Attachment E Figure 10 geometry check: ray height at 24 km for a 50 m
  station and -0.1 degree apparent elevation is approximately 39.7 m.
- Equation (59) high-angle branch checked directly.
- P.619 diffraction parameter and P.526-16 knife-edge approximation tested.
- P.619 equation (13) tested for both p >= beta and ducting-reduction cases.
- Full suite: 170 passed, 3 skipped (optional `itur` dependency unavailable
  for two tests; uploaded Stockholm profile extract unavailable for one).
