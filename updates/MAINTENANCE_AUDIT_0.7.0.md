# pyitu 0.7.0 — P.838 and P.835 maintenance audit

## P.838-3 findings and changes

The previous `rain_gamma` implementation used cubic splines through Table 5
rather than evaluating the recommendation's fitted equations. It also
calculated separate H/V attenuation values and returned their arithmetic mean
when `pol=None`. That is not equivalent to P.838-3 equations (4) and (5) for
arbitrary path elevation and polarization tilt. It exited the interpreter for
out-of-range frequencies and did not provide robust validation for rain rate
or polarization.

The implementation now evaluates equations (2) and (3) from Tables 1–4,
combines the coefficients with equations (4) and (5), and then applies equation
(1). The coefficient API supports broadcastable frequency, elevation and
polarization-tilt arrays. `rain_gamma` now validates its inputs and raises
`ValueError` rather than terminating the process. The optional `itu_df`
argument is retained for call compatibility but no longer controls the
calculation; the analytic fit is the normative interpolation method.

Compatibility change: `pol=None` means circular polarization (45° tilt). A
caller needing horizontal or vertical linear polarization should use
`pol="H"` or `pol="V"`; arbitrary tilt uses `polarization_tilt_deg`.

## P.835-7 Annex 2

Implemented the Annex 2 low-latitude annual, mid-latitude summer/winter and
high-latitude summer/winter equations, including piecewise temperature,
pressure and water-vapour density profiles. The pressure profile uses the
published surface quadratic and exponential continuation, with P10 and P72
computed from the equations. Profiles between the published latitude anchors
are linearly interpolated in P, T and rho. Water-vapour partial pressure is
then computed from rho and T, and theta from 300/T.

For southern latitudes, the corresponding seasonal label is reversed. This
follows the Annex note that northern hemisphere profiles may also be applicable
to corresponding southern hemisphere latitudes; it is an explicit modelling
assumption, not a local climatology.

Annex 3 ERA5 gridded profile files are not included. They are large external
ITU data products and require a separate loader, format validation, spatial
interpolation, terrain/surface handling and provenance design.

## Validation

- P.838 Table 5 regression checks at 1, 10, 20, 50, 100 and 1000 GHz.
- P.838 H/V, circular, rain-rate, invalid-input and broadcasting tests.
- P.835 Annex 2 anchor values, latitude interpolation, southern-season mapping,
  array handling and physical-range tests.
- Full suite: 63 passed, 1 skipped (optional ITU-Rpy test; `itur` unavailable).

## Remaining limitations

- No P.838 JAX kernel yet.
- P.835 Annex 2 seasonal atmosphere is NumPy-only; JAX parity is not yet added.
- P.835 Annex 3 monthly/annual ERA5 maps remain unimplemented.
- Rain-path attenuation integration/statistics remain outside P.838 and need
  the relevant P.618 model work.
- Existing P.676, antenna and tabulated-pattern audit limitations remain as
  recorded in the 0.6.0 maintenance report.
