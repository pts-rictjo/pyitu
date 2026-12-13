# ITU-R P.838-3 implementation and validation

Normative source: [Recommendation ITU-R P.838-3 (03/2005)](https://www.itu.int/rec/R-REC-P.838-3-200503-I/en), in force.

## Equations implemented

- Equation (1): `gamma_R = k * R**alpha`.
- Equations (2) and (3): log-frequency Gaussian regression fits for `k_H`, `k_V`, `alpha_H`, and `alpha_V` using Tables 1–4.
- Equations (4) and (5): effective coefficients for arbitrary path elevation `theta` and polarization tilt `tau`.

The coefficients are evaluated from the recommendation's regression equations. Table 5 is used as a regression check, not as the interpolation basis. This avoids cubic-spline interpolation through tabulated samples and reproduces the specified analytic fit.

## API

```python
from pyitu.p838 import rain_coefficients, rain_gamma

k, alpha = rain_coefficients(
    freqs_GHz=[12, 20, 30],
    elevation_deg=25,
    polarization_tilt_deg=45,  # circular polarization
)
gamma = rain_gamma([12, 20, 30], 25, elevation_deg=25)

# Explicit linear polarization
horizontal = rain_gamma(20, 25, pol="H", elevation_deg=25)
vertical = rain_gamma(20, 25, pol="V", elevation_deg=25)
```

`pol="H"` and `pol="V"` select horizontal and vertical linear polarization. `pol="C"` or `pol=None` selects circular polarization (45° tilt). An arbitrary linear tilt can be passed as `polarization_tilt_deg`.

**Compatibility note:** the historic `rain_gamma(..., pol=None)` returned the arithmetic mean of separately calculated H/V attenuation. That is not the P.838 effective-coefficient procedure for a general path geometry. In this release `None` means circular polarization. Existing users who depended on the old numerical convention should explicitly calculate H and V and combine them according to their study's polarization assumptions.

## Validation

`tests/test_p838.py` checks the regression outputs against Table 5 at 1, 10, 20, 50, 100 and 1 000 GHz; H/V and circular-polarization limits; rain-rate scaling; vector inputs; and invalid-domain behaviour.

The Recommendation's 1–1 000 GHz frequency range is enforced. Rain rate must be finite and non-negative; elevation must be in [0°, 90°].

## Not included

P.838 supplies specific attenuation only. Rain-path integration, effective path length, rain height, temporal statistics and long-term exceedance calculations belong to the relevant path/statistical recommendations (for example P.618), not this function.

## Optional JAX backend (0.8.0)

The optional `pyitu.jax_backend` module exposes native JAX forms of the same
regression equations:

```python
import jax
import jax.numpy as jnp
from pyitu.jax_backend import p838_rain_coefficients, p838_rain_gamma

k, alpha = jax.jit(p838_rain_coefficients)(
    jnp.array([10., 20., 30.]), elevation_deg=35.,
    polarization_tilt_deg=45.,
)
gamma = jax.jit(p838_rain_gamma, static_argnames=("pol",))(
    jnp.array([10., 20., 30.]), 25., elevation_deg=35., pol="C",
)
```

Frequency dimensions precede geometry dimensions: a frequency vector of
length `nf` and a broadcast geometry array of shape `ng` produce coefficient
arrays with shape `(nf, *ng)`. Both functions are compatible with `jax.jit` and
`jax.vmap`. When `pol` is supplied as a string to `p838_rain_gamma`, it is a
Python/static choice and must be marked static in a surrounding `jax.jit`.
The JAX kernels deliberately omit host-side physical-range validation; validate
inputs with the NumPy API during scenario preparation. JAX's normal precision
policy is respected: default float32 results have small differences from the
NumPy float64 reference. The package does not enable x64 globally.

`tests/test_jax_backend.py` checks NumPy/JAX parity over the supported frequency
range, H/V/circular and arbitrary tilt, frequency/geometry broadcasting, JIT,
and vmap.
