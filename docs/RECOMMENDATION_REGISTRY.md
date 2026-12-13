# Recommendation traceability registry

`src/pyitu/recommendations.json` is the canonical, release-pinned manifest of
model provenance and implementation coverage. Each entry has:

- `id`: stable identifier for a recommendation revision and annex/mask scope;
- `recommendation`, `revision`, `approval`: normative source identity;
- `scope`: the portion of the recommendation represented by the implementation;
- `status`: local implementation coverage (`implemented`, `partial`,
  `implemented-with-caveats`, `legacy`, or `needs-audit`);
- `module` and `functions`: exact public implementation symbols;
- `source_url`: pinned ITU landing/source URL;
- `validation`: relevant regression or independent validation tests;
- `limitations`: known omissions and assumptions.

Use the public query API rather than parsing the JSON directly:

```python
from pyitu.registry import get_model, list_models, models_for_function

model = get_model("itu-r-p.676-13-annex-1")
print(model.recommendation, model.approval, model.status)
print(model.limitations)

for entry in models_for_function("f699_9"):
    print(entry.id, entry.scope)

for entry in list_models(status="needs-audit"):
    print("Audit required:", entry.id)
```

The status field is deliberately not called `in_force`: it records the degree
of implementation coverage in this package, not the current administrative
status of an ITU recommendation. ITU source status must be checked separately
when preparing a regulatory study. A function listed in the registry only
implements the scope described by its record; it does not imply full coverage
of every annex, option, frequency range or applicability condition.

When a recommendation is revised, add a new stable record rather than
silently changing the meaning of an existing model ID. Keep old records and
functions available when practical for reproducibility, marking superseded
implementations `legacy`. Update equation-level tests and source links before
changing a record's coverage status.


## Current propagation coverage after 0.7.0

- P.835-7 Annex 1: implemented global reference profile.
- P.835-7 Annex 2: implemented seasonal anchor profiles and prescribed
  latitude interpolation; Annex 3 ERA5 monthly/annual grids remain outstanding.
- P.838-3: implemented coefficient fits and effective polarization/elevation
  equations; the JAX kernel remains outstanding.

See `P838_VALIDATION.md` and `VALIDATION.md` for detailed equation mapping,
input domains, test coverage and compatibility notes.
