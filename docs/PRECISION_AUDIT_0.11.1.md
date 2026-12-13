# Precision audit — pyitu 0.11.1

## Scope
Audited the 0.11.0 source archive for dtype handling in the NumPy reference
routines, JAX P.676/P.838 kernels, atmospheric tile preparation, and P.676
layered propagation. This is a focused precision maintenance release, not a
change to the ITU-R equations.

## Findings and changes

- NumPy reference routines use `dtype=float`, which is float64 on supported
  platforms. They accept float32 source arrays and promote them for the
  reference calculation. ERA5 Annex 3 remains stored as published float32.
- Added `PrecisionPolicy`, `resolve_precision`, and
  `configure_jax_precision`. `auto` selects float64 if any floating input is
  float64, otherwise float32; an explicit selection is also supported.
- Added precision-aware `prepare_jax_field`. It resolves precision once,
  configures JAX x64 when needed, and transfers all atmospheric tile arrays
  consistently.
- JAX x64 is process-wide. Applications must configure it before creating
  arrays/tracing kernels and must not toggle it between concurrent studies.
- Found and fixed a real mixed-precision bug: P.676 and P.838 coefficient
  tables are stored as float64 host constants and were promoting float32
  execution after x64 had been enabled. Coefficients are now cast to the
  execution input dtype inside the kernels.
- Added regression tests for policy resolution, float32/float64 atmospheric
  preparation, P.676 path output dtype, and P.838 coefficient output dtype.

## Validation

`PYTHONPATH=src pytest -q`: **101 passed, 2 skipped**.

Both skips are optional external ITU-Rpy comparison tests because `itur` is
not installed in this offline environment. The internal NumPy/JAX and dtype
regression tests ran. `compileall` and package import/version smoke checks
passed. No ROCm/AMD GPU validation was performed; tests ran on the available
CPU JAX backend. No wheel was built in this environment.

## Interpretation and limitations

- Float64 promotion of float32 source values improves subsequent arithmetic
  precision but cannot recover information lost in the original float32 data.
- `auto` is a preparation-boundary policy, not automatic dtype negotiation
  inside arbitrary user JAX expressions. Keep all arrays in one execution at
  the resolved dtype.
- JAX x64 is process-global. A process running concurrent studies that need
  different dtypes should enable x64 once and explicitly cast each study's
  arrays, rather than toggling the global setting.
- The NumPy reference remains float64-oriented; float32 is chiefly a JAX
  execution option for throughput.
