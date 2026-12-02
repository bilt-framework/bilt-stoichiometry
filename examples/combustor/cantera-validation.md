# Independent Cantera validation

This validation compares Bilt against Cantera 3.2.0 with the same physical
assumptions: ideal gas, complete combustion, dry 21/79 molar oxygen/nitrogen
air and fixed exhaust composition. Fuel and air may enter at different
temperatures. All enthalpies include formation contributions.

Cantera reads the seven species directly from its original
`nDodecane_Reitz.yaml` dataset, uses its own thermodynamic property
implementation and HP state solver. The reference products are derived
independently from Cantera's elemental composition, not from Bilt's reaction
matrix or exported exhaust. Cantera does not call `equilibrate`: dissociation,
kinetics and real-gas effects would change the physical model, so an
equilibrium flame temperature would not be a like-for-like reference.

The cases include pure methane, hydrogen and dodecane, a mixed blend with
heat loss, stoichiometric methane, preheated hydrogen, a tenfold flow
scaling and an air-only case. The separate property grid covers all seven
species at six temperatures spanning every NASA7 band. Exact midpoint
comparisons are excluded because polynomial branch conventions can differ.

## Running

Bilt needs Python 3.15. Cantera 3.2.0 publishes wheels through Python
3.14, so the validation uses a separate Python 3.12 environment and a
JSON exchange file. Cantera is not added to the Bilt runtime environment.

```sh
uv run python -m examples.combustor.validation_bilt /tmp/bilt-combustor.json
uv run --no-project --python 3.12 --with cantera==3.2.0 python -m examples.combustor.validation_cantera /tmp/bilt-combustor.json /tmp/cantera-report.json
```

The CI validation job fails if any comparison exceeds its tolerance. It
uploads the JSON report and Bilt output for inspection. Tolerances are:

| Quantity | Absolute tolerance |
| --- | ---: |
| Species molar cp | 1e-6 J/(mol K) |
| Species molar enthalpy | 1e-5 J/mol |
| Outlet temperature | 1e-5 K |
| Outlet species flows | 1e-9 mol/s |
| Inverse fuel flow | 1e-8 mol/s |
| Cantera forward/inverse energy residual | 1e-3 W |
| Bilt energy residual | 1e-5 W |

The comparison validates numerical implementation and conservation, not
the validity of the shared thermochemical source data or the physical
accuracy of complete combustion in a real engine. Molar quantities
are compared because the Bilt demonstration uses rounded atomic masses;
Cantera's molecular weights are not identical.
