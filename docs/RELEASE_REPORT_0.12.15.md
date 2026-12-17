# pyitu 0.12.15 — P.619 depolarization increment

## Scope

This is a pyitu-only release. No satellitic code or adapter interface changed.

## Added

- `p619_cross_polar_discrimination_attenuation`: P.619-6 equations (2a,b),
  converting caller-supplied XPD into cross- and co-polar attenuation.
- `p619_faraday_rotation_depolarization`: P.619-6 equations (3,4), with
  caller-supplied total electron content and path-average geomagnetic field.
- `p619_hydrometeor_depolarization_loss`: P.619-6 equation (6), converting
  caller-supplied hydrometeor XPD to attenuation.

These functions do not predict XPD, TEC, or geomagnetic-field values. The
P.618 rain/ice XPD prediction procedure is not included. The Faraday API does
not model field orientation or full antenna polarization-vector geometry.

## Validation

Equation-level unit tests cover the published formulae, broadcasting,
frequency bounds, singularities and invalid inputs. Attachment C is additionally
cross-checked using dense direct trapezoidal integration of P.619 equation (29)
against the spherical-layer summation. This independently checks the numerical
integration discretization while sharing the P.676 absorption and P.453
refractivity kernels. Figure 3/4 tests remain scenario-reproduction regressions,
not digitized official curve comparisons. P.619 capability remains `partial`.
