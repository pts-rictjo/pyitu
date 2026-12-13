# Optional JAX backend

## Design contract

`pyitu` keeps NumPy as its reference implementation and makes JAX an optional
backend for the numerical kernels that are likely to be evaluated repeatedly
inside large link simulations. The base package must remain importable without
JAX installed. `pyitu.jax_backend` is the explicit opt-in module.

The JAX functions are pure array operations and can be composed into a larger
`jax.jit` function or vectorised with `jax.vmap`. The library does not globally
change `jax_enable_x64`, select a device, or move arrays back to the host.

## Kernels in 0.4.0

| Function | Model | Units |
|---|---|---|
| `p676_nd` | P.676-13 dry continuum | GHz, hPa, K; returns N'' |
| `p676_gasattenuation` | P.676-13 line-by-line attenuation | GHz, hPa, K; dB/km |
| `p835_geometric_to_geopotential` | P.835-7 Annex 1 height conversion | km to km' |
| `p835_atmosphere_environment` | P.835-7 Annex 1 global profile | km, hPa, K |
| `interpolate_atmosphere_profile` | Precomputed profile interpolation | profile units preserved |
| `f699_9` | F.699-9 implemented recommends 2.1/2.2/2.4 | GHz, degrees, metres, dBi |
| `s1528_1` | S.1528-1 recommends 1.2 | GHz, degrees, dBi |

P.835 seasonal/location profiles, layered slant-path propagation, P.618
statistics, P.838 rain attenuation, S.1528 recommends 1.3 and 1.4, and the
remaining historical antenna models are not yet ported.

## Validation and execution

The JAX kernels are compared against the NumPy reference implementation in
`tests/test_jax_backend.py`. Tests cover representative P.676 frequencies,
P.835 layer boundaries and upper-atmosphere heights, antenna pattern values,
JIT execution and vectorisation.

The JAX kernels do not raise Python validation exceptions for traced values.
Validate frequency ranges, atmospheric physical constraints, antenna domains,
and profile ordering during scenario preparation. This separation is
intentional: validation belongs outside the compiled inner loop.

JAX's default floating-point mode is generally float32. `pyitu` does not enable
64-bit mode globally; applications that need float64 must configure JAX before
creating arrays and should run the parity suite under that policy. Hardware
support depends on the installed JAX/JAXLIB build. The optional dependency
extra installs JAX but does not promise a particular GPU backend.

## Intended satellitic integration

Prepare atmospheric profiles, antenna tables and frequency grids once on the
host. Transfer those prepared arrays to the chosen JAX device once, then keep
geometry, antenna evaluation, propagation and interference calculations in a
JAX computation for as much of the inner loop as practical. Batch and chunk
satellite/station/frequency axes to control memory. Avoid converting JAX arrays
to NumPy and back during each frame.


## Float32 and float64 execution

The JAX backend does not silently guarantee float64 merely because a NumPy
input is float64. JAX x64 must be enabled before device-array creation and JIT
tracing. Select an execution policy once with `resolve_precision`, call
`configure_jax_precision`, and prepare source fields with
`prepare_jax_field(field, policy)`. JAX x64 is process-wide. The library does
not toggle it back and forth for concurrent executions. Float32 inputs remain
valid; `auto` selects float64 if any floating atmospheric input is float64,
otherwise float32.
