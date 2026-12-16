# P.452 and P.619 implementation status

This increment adds machine-readable applicability metadata and fail-closed
validation, not the numerical recommendation algorithms.

| Recommendation | Current edition | Published overall scope | pyitu status |
|---|---:|---:|---|
| ITU-R P.452 | -18 (2023) | 0.1–50 GHz; time percentage 0.1–50%; practical path range up to 2,000 km | Not implemented |
| ITU-R P.619 | -6 (2025) | 0.1–100 GHz; statistical prediction 0.001–50% of time | Partial; selected mechanisms implemented |

P.619 has mechanism-specific validity limits. Each component is represented
separately and the overall 100 GHz scope is not inferred for every sub-method.
The current implementation includes Attachment C gas, Attachment D
scintillation, Attachment E ray clearance, selected §2.2 depolarization
conversions, P.834 beam spreading, P.619 §2.6 single-dominant knife-edge
terrain diffraction and equation (13) ducting adjustment. It does not yet
implement the complete P.526-16 §4.6 slant-path model or all P.619 mechanisms.
P.452 is terrestrial-to-terrestrial and is not used as an E-band propagation
model for the AI 1.10 space-to-Earth case; only its cited horizon geometry
inputs for P.619 equation (13) are expected from the caller for now.

The `validate_model_request` function checks only the limits encoded here.
It does not calculate attenuation, validate terrain/climate inputs, or
certify the full set of model assumptions. The recommendation algorithms
remain blocked behind `require_implemented` until reference vectors and
independent numerical tests are added.
