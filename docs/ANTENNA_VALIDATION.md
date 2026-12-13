# Antenna model status and validation (0.3.0)

## Newly implemented current recommendations

### ITU-R F.699-9 (02/2026)

`pyitu.antennas.f699_9(freq, phi, D, Gmax=None)` implements recommends
2.1, 2.2 and 2.4 for 1 to 174.8 GHz. It supports both D/lambda branches and
the 70/86/120-degree transition changes. `Gmax` defaults to the recommendation's
approximation `20 log10(D/lambda) + 7.7 dBi`.

The 100 MHz to below 1 GHz branch in recommends 2.3 is not yet implemented.
The model is rotationally symmetric and one-polarization only, as specified
in Note 5 / Note 4 of the Recommendation. It is a reference side-lobe-peak
mask, not a measured antenna pattern and not a maximum radiation limit.
The Recommendation cautions about 5 to 70 degrees for some practical FWS
antennas and requires actual patterns whenever available.

The older `f699` name and `f699_8` alias remain bound to the historic F.699-8
implementation for backward compatibility. New work should call `f699_9`
explicitly.

### ITU-R S.1528-1 (08/2026)

` s1528_1(freq, phi, Gmax, psi_b, LN=..., beam_axis_ratio=..., ...) `
implements recommends 1.2 for circular or elliptical multiple beams. `psi_b`
is the half-power beamwidth (half the 3 dB beamwidth), and `LN` is one of
-15, -20, -25 or -30 dB. The far-out and back-lobe levels are explicit inputs
with recommendation defaults (0 dBi far sidelobe and calculated backlobe).

`s1528_1_orbit_class(...)` implements the simplified recommends 1.3 LEO and
MEO masks for D/lambda < 35. These are separate from recommends 1.2 and must
not be confused with each other. The legacy `s1528` / `s1528_0` functions
remain unchanged and explicitly represent S.1528-0.

The Bessel/Taylor model in recommends 1.4 is not implemented in this pass;
it requires additional physical antenna geometry inputs and a decision about
handling the null bounds, which the Recommendation says need further study.

## ITU Antenna Pattern Library cross-checks

The official ITU Antenna Pattern Library identifies AP8 as APERR_001V01,
AP30B A=29 as APERR_002V01, and separate S.465-6 receive/transmit patterns.
The downloaded public descriptions give the defining equations and parameter
constraints. These are useful independent references for the existing
implementations, but the plotted pattern files are not a complete automated
numerical validation data set.

- AP8: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APERR_001V01.pdf
- AP30B A=29: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APERR_002V01.pdf
- S.465-6 transmit pattern: https://www.itu.int/en/ITU-R/software/Documents/ant-pattern/APL_DOC_BY_PATTERN_NAME/APEREC025V01.pdf
- ITU pattern catalogue: https://www.itu.int/en/ITU-R/software/pages/ant-pattern.aspx

The catalogue lists AP8 only for Gmax > 9.3 dBi, and notes that actual
antenna patterns should be used whenever available. AP30B A=29 is an optional
improved near-sidelobe Appendix 30B pattern; the catalogue description notes
that its historical applicability is D/lambda > 100, with extensions for
smaller apertures.

## Validation performed

- Equation-region regression tests for F.699-9 against the published
  piecewise expressions.
- S.1528-1 Annex 1 numerical examples: LEO (Gm=35 dBi, psi_b=1.6 degrees,
  Ls=-6.75 dB, LF=5 dBi) and MEO (Ls=-12 dB, LF=3 dBi).
- Scalar and array-valued off-axis inputs and invalid-domain tests.
- Existing AP8, AP30B, S.465-6, S.672-4 and legacy pattern tests retained.

An optional `itur` comparison is still present in the suite for atmospheric
P.676 validation. It remains skipped if ITU-Rpy is not installed. No claim is
made that the whole legacy antenna catalogue has been independently digitized
and numerically compared to every ITU APL plot. In particular, AP8 and AP30B
still need dense automated curve comparisons; this pass establishes the
current F.699-9 and S.1528-1 models and documents the remaining validation gap.
