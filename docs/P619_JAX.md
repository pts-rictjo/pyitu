# P.619-6 JAX kernels

`pyitu.p619` remains the validated NumPy/reference API. The optional module
`pyitu.p619_jax` provides pure JAX kernels for device-side numerical work.
Import it explicitly; it is not imported from the package root, so installing
or importing base `pyitu` does not require JAX.

## Available kernels

- `p619_gaseous_attenuation_from_layers_jax`: P.619 Attachment C gas loss over
  caller-prepared atmospheric layer states and ray path lengths, using the
  existing JAX P.676 line-by-line kernel. Returns attenuation, path length,
  and valid-layer count. Supports padded ray batches and frequency vectors.
- `p619_beam_spreading_loss_jax`: P.834-9 §5 beam-spreading factor and loss.
- `p619_xpd_attenuation_jax`: P.619 equations (2a,b), cross- and co-polar
  attenuation from supplied XPD.
- `p619_hydrometeor_depolarization_jax`: P.619 equation (6), from supplied
  hydrometeor XPD.
- `p619_faraday_depolarization_jax`: P.619 equations (3)-(4), returning
  rotation angle and the two polarization attenuation components.

Each kernel has a corresponding pre-wrapped `*_jit` alias. Callers may also
compose the pure functions under their own `jax.jit`, `jax.vmap` or `lax.scan`.

## Deliberate host/device boundary

The P.619 NumPy entry point still owns profile validation, atmospheric profile
interpolation, P.676 layer-grid construction, negative-elevation virtual
terminal iteration, ducting checks, provenance and `PropagationResult`
assembly. These are preparation/control tasks, not per-ray spectral kernels.
The JAX gas kernel accepts the resulting per-layer dry pressure, vapour
pressure, temperature and path lengths. A caller with changing ray geometry
must currently prepare/update those path lengths; this release does **not**
claim a fully JAX-native P.619 refracted-ray geometry solver.

The JAX functions are numerical kernels and intentionally do not perform
host-side domain validation while traced. Validate physical domains before
calling them, using the corresponding NumPy API as the reference. In
particular, Faraday inputs near a polarization singularity can produce
infinite attenuation, and beam spreading is only applicable for 0 <= theta
< 10 degrees and 0 <= station altitude <= 5 km.

## Precision and performance

JAX defaults to float32 unless the application enables x64 before creating
arrays. For strict parity with the float64 NumPy reference, configure JAX
precision at application startup with `pyitu.configure_jax_precision("float64")`.
Keep prepared atmospheric arrays resident on the device and batch rays with a
fixed layer dimension; use a boolean mask for padded layers. Avoid converting
per-ray values to NumPy or constructing `PropagationResult` objects inside a
compiled loop.

## Validation

`tests/test_p619_jax.py` checks JIT execution and numerical parity against the
NumPy P.619 functions and P.676 gas attenuation. Float32 tolerances account
for expected precision differences; enable x64 for tighter parity.

## Attachment C refracted layer geometry (non-negative elevation)

The JAX module also exposes fixed-shape ray geometry kernels:

- `p619_attachment_c_ascending_geometry_jax` / `..._jit`: Earth-to-space,
  with apparent Earth-terminal elevation in `[0, 90]` degrees.
- `p619_attachment_c_descending_geometry_jax` / `..._jit`: space-to-Earth,
  with P.619's descending convention `[-90, 0]` degrees (nadir to horizontal).

Both accept prepared layer boundaries (km AMSL), layer-centre refractive
indices, Earth-terminal refractive index, terminal altitudes and Earth radius.
The final array axis is the fixed layer axis; preceding axes batch rays. An
optional boolean `valid_layer_mask` supports padded ray batches. The return
value is `(layer_path_length_km, opposite_terminal_incident_elevation_deg,
ray_invariant_km, valid)`. For reciprocal use, negate the ascending kernel's
returned space incident elevation and pass it as `space_elevation_deg` to the
descending kernel. The two paths should then agree layer by layer when the
same atmosphere and layer grid are used.

These are pure geometry kernels: they do not interpolate atmospheric profiles,
construct the P.676 layer grid, calculate refractivity from thermodynamic
states, or calculate gaseous attenuation. Compose the returned path lengths
with `p619_gaseous_attenuation_from_layers_jax`. A false `valid` flag indicates
an invalid angle/terminal arrangement, a non-real layer ray, a non-intersecting
endpoint, or a detected layer-boundary ducting condition; traced kernels do
not raise host exceptions.

**Precision note:** layer path lengths are obtained by subtracting square roots
of quantities on the scale of the square of the Earth radius. This is
susceptible to cancellation in float32, especially at low elevation. Enable
JAX x64 at application startup for high-accuracy geometry and strict parity
with the NumPy reference. Float32 is useful for throughput-oriented screening,
but should be benchmarked against the study's required path-loss tolerance.

Negative apparent Earth elevation and the Attachment C virtual-terminal
Newton iteration remain host-side and are intentionally not approximated by
these kernels. They need a separate fixed-iteration, safeguarded solver and
profile-coverage/terrain validation. These kernels cover the ordinary
non-negative elevation branch only.

## Fused Attachment C geometry + gaseous attenuation

For repeated satellite/time calculations, the module now provides fused pure
functions and JIT aliases:

- `p619_attachment_c_ascending_gas_jax` / `..._jit`
- `p619_attachment_c_descending_gas_jax` / `..._jit`

They compose the corresponding Attachment C ray geometry with the existing
P.676 line-by-line gaseous attenuation kernel in one trace. Inputs include the
prepared layer thermodynamic states (`pressure_dry_hpa`,
`vapour_pressure_hpa`, `temperature_k`) and refractive-index profile. The
final axis is the fixed layer dimension; preceding axes batch rays. The return
value is `(gas_loss_db, path_length_km, opposite_terminal_elevation_deg,
ray_invariant_km, valid, layer_count)`. Invalid rays produce NaN attenuation
and path length, while their layer count is zero; invalid rays do not
contaminate other members of a batch.

This fused interface removes the need for Python to call geometry and gas
attenuation separately for each ray. JAX can compile the combined calculation
and execute it over fixed-shape ray batches. The atmospheric profile still
needs to be sampled/prepared before the repeated kernel call. Keep the
prepared arrays on the device, and use the JIT aliases or wrap the pure
functions in a larger `jax.jit`/`jax.vmap`/`jax.lax.scan` pipeline.

The P.619 gas-layer kernel was also hardened for the scalar-frequency,
single-ray case: it no longer assumes a leading singleton result dimension
when the reduced output is already scalar.
