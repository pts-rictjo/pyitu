# P.619-6 Attachment C JAX ray-geometry implementation audit

## Scope

This increment adds JAX-native refracted layer path geometry for the two
ordinary, non-negative apparent-elevation branches in Attachment C:

- Earth-to-space, using the Earth-terminal apparent elevation and local
  refractive index to form the ray invariant.
- Space-to-Earth, using the space-terminal descending-ray convention and
  vacuum refractive index at the space terminal.

It deliberately does not port the negative-elevation virtual-terminal
construction (Attachment C equations 44-47), profile interpolation, layer
construction, thermodynamic refractivity calculation, or result-object
assembly.

## Added API

`pyitu.p619_jax` now provides:

- `p619_attachment_c_ascending_geometry_jax`
- `p619_attachment_c_ascending_geometry_jit`
- `p619_attachment_c_descending_geometry_jax`
- `p619_attachment_c_descending_geometry_jit`

The functions accept prepared layer lower/upper altitudes, layer refractive
indices, Earth-terminal refractive index, terminal altitudes and Earth radius.
They return layer path lengths, opposite-terminal incident elevation, the
spherical ray invariant and a boolean validity flag. A fixed final layer axis
and optional boolean mask permit padded batches without host callbacks.

The ascending kernel returns the positive space-terminal incident elevation;
P.619's descending convention is negative, so the reciprocal input is its
negative. The reciprocal test confirms equal layer path lengths and recovery
of the original Earth-terminal elevation for a shared ray invariant.

## Numerical and execution design

- Geometry is expressed as pure `jax.numpy` operations and is JIT composable.
- No NumPy conversion, Python scalar extraction, host callback or dynamic
  per-ray Python loop occurs in the kernels.
- Layer masks zero padded path entries and exclude them from layer validity
  and ducting reductions.
- Domain failures are returned through `valid=False`; traced functions do not
  raise Python exceptions.
- Existing NumPy `p619_gaseous_attenuation` remains the reference path and
  retains its profile validation and `PropagationResult` diagnostics.
- Existing JAX gas integration consumes the generated path-length arrays.

## Precision finding

The path equation subtracts square roots of Earth-radius-scale squared terms.
The implementation therefore inherits float32 cancellation, even when the
nominal layer thickness is only a few kilometres. Tests use a tolerance
appropriate to the default float32 configuration. For precision-sensitive
radio propagation, enable JAX x64 before creating arrays and compiling kernels.
No claim is made that float32 geometry is suitable for every link-budget
accuracy target.

## Validation

Four focused tests cover:

1. Independent spherical-layer equation parity and JIT execution.
2. Ascending/descending reciprocity for a common ray invariant.
3. Batched rays with padded layer masks and fixed output shapes.
4. Invalid negative apparent elevation rejected by the ascending branch's
   validity flag.

These tests are equation-level regression checks against independently
written test expressions and the reciprocal formulation. They are not an
independent external implementation comparison or a complete P.619
conformance suite. GPU/ROCm performance has not been measured.

## Remaining work

- Port Attachment C negative-elevation virtual-terminal solving using a
  safeguarded fixed-iteration method with explicit profile coverage handling.
- Add independent reference vectors from the recommendation figures/tables or
  a separately maintained implementation.
- Benchmark float32 and float64 on the target ROCm device, including compile
  time, steady-state throughput and batch-size/memory scaling.
- Add a high-level prepared-profile object that builds the layer grid and
  refractivity once, then feeds many per-frame ray geometries without repeated
  host preparation.
