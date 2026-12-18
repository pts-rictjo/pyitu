# P.619 Attachment C fused JAX integration audit

## Scope

This iteration composes the existing non-negative-elevation Attachment C
ascending/descending geometry kernels with the existing JAX P.676 gas
specific-attenuation kernel. It does not change the underlying ray equations,
refractivity model, P.676 line strengths, or NumPy reference implementation.

## Implementation

- Added `p619_attachment_c_ascending_gas_jax` and its JIT alias.
- Added `p619_attachment_c_descending_gas_jax` and its JIT alias.
- Added a shared composition helper which combines geometry validity with the
  padded layer mask before gas integration. Invalid ray sentinels therefore
  cannot poison valid rays in the same batch.
- Returns gas attenuation, integrated path length, opposite-terminal
  elevation, ray invariant, validity and active-layer count.
- Fixed scalar-frequency/single-ray output handling in the layer gas kernel.
- Updated the API guide and added tests for composed-kernel parity, JIT parity,
  ascending/descending reciprocity and invalid-ray batch isolation.

## Validation

The focused P.619 JAX test group contains 13 passing tests in this iteration.
The fused ascending result agrees with the separately composed geometry and
P.676 layer calculation. Reciprocal ascending/descending paths produce
matching gas attenuation within float32 tolerance for the synthetic test
profile. JIT execution is tested.

## Boundaries and limitations

- Atmospheric profile sampling, interpolation, layer thermodynamic state
  preparation and refractive-index preparation remain outside the fused ray
  kernel. They should be performed once per atmospheric state and reused.
- The kernel implements the non-negative apparent-elevation branch only.
  Negative-elevation virtual-terminal iteration remains unimplemented here.
- The current geometry approximates each prepared atmospheric layer using its
  supplied representative refractive index. Layer-grid convergence and
  independent Attachment C reference-case validation remain necessary before
  treating this as a validated replacement for the NumPy reference.
- No ROCm hardware benchmark was run. No speedup claim is made.
- Float64 is recommended for final propagation; float32 tolerances in the
  regression tests are not a substitute for a study-specific error budget.
