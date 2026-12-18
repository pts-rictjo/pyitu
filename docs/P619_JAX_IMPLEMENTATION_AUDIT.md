# P.619-6 JAX implementation audit

## Scope and correction to the preceding audit

The package supplied for this iteration already contained a substantial
NumPy implementation of selected P.619-6 mechanisms in `pyitu.p619`, as well
as a P.676 JAX line-by-line absorption kernel and JAX atmospheric path
integration. The earlier summary that P.619 itself was absent was too broad:
P.619 NumPy functionality was present. The actual gap was the lack of a
P.619-specific, public, device-side composition layer. This iteration adds
that layer without replacing the existing NumPy reference implementation.

## Added

- `src/pyitu/p619_jax.py`: pure JAX kernels for Attachment C gaseous loss over
  precomputed layers, P.834 beam spreading, P.619 XPD conversion,
  hydrometeor depolarization from supplied XPD, and Faraday depolarization.
- JIT aliases for each kernel.
- `tests/test_p619_jax.py`: six tests covering JIT use, NumPy/reference parity,
  vector frequencies, ray batches, padded NaN layers and the P.619 below-1-GHz
  gas rule.
- `docs/P619_JAX.md`: user-facing API, precision and host/device boundary.

## Deliberate scope limits

This is not a full JAX port of P.619. Profile file I/O, profile interpolation,
layer-grid construction, negative-elevation virtual-terminal Newton iteration,
ray/ducting validation, statistical scintillation result construction and
`PropagationResult` assembly remain host-side. The JAX gas kernel consumes
prepared layer thermodynamic states and ray path lengths. A caller whose ray
geometry changes must update those path lengths; a JAX-native refracted-ray
geometry solver is still future work.

The hydrometeor kernel accepts supplied XPD; it does not predict rain/ice XPD.
The Faraday kernel evaluates the equations but does not model geomagnetic
field orientation or complete polarization geometry. The beam-spreading
kernel returns the equation's factor and loss without traced runtime domain
exceptions; callers must enforce the documented P.834 domain.

## Performance design

- No JAX import was added to `pyitu.__init__`; base package import remains
  independent of the optional JAX extra.
- Kernels accept arrays and are composable with caller `jit`, `vmap` and
  `lax.scan`; fixed layer dimensions and boolean masks support padded batches.
- The gas kernel calls the existing JAX P.676 line-by-line implementation;
  it does not convert ray data to NumPy or invoke the NumPy result contract.
- JAX x64 remains an application-level choice. Float32 parity tolerances are
  looser for small Faraday/beam-spreading losses; x64 should be enabled before
  array creation for float64 reference comparisons.

## Verification

- Focused P.619 JAX tests: **6 passed**.
- Full package suite: **237 passed, 3 skipped**.
- Skips: external `itur` dependency absent (2 tests); uploaded Stockholm
  profile extract unavailable (1 test).

The tests establish numerical parity for the implemented kernels, not full
recommendation conformance of every P.619 mechanism or performance on a
specific accelerator. No GPU/TPU benchmark was run.

## Recommended next increment

Implement and validate JAX-native P.619 Attachment C refracted layer-path
geometry for non-negative elevation first, then reciprocal descending paths.
Keep negative-elevation virtual-terminal iteration separate until it has a
robust fixed-shape interpolation/iteration design and dedicated regression
fixtures. Statistical scintillation should be a separate vectorized quantile
kernel, not folded into deterministic per-frame loss.
