# Species thermodynamic properties

The reusable Bilt system in `bilt_stoichiometry.thermodynamics` evaluates
ideal-gas standard-state molar heat capacity and enthalpy for the species
axis. The chemistry library itself still does not contain a chemical database.

For numerical absolute temperature T in kelvin, the NASA7 equations are:

- cp = R (a0 + a1 T + a2 T² + a3 T³ + a4 T⁴)
- h = R (a5 + a0 T + a1 T²/2 + a2 T³/3 + a3 T⁴/4 + a4 T⁵/5)

Here R = 8.31446261815324 J/(mol K); the second equation uses the
numerical temperature in kelvin and gives J/mol. Enthalpy includes the
formation/reference contribution; do not add a separate heating value to
a balance using these enthalpies. The seventh coefficient is stored
but not used (entropy is not yet implemented).

## Example

```python
from bilt.units import absolute_kelvin, joule, mole
from bilt_stoichiometry.thermodynamics import (
    SpeciesThermodynamics,
    select_nasa7_band,
    species_thermodynamics,
)
from examples.combustor.chemistry import SPECIES_ORDER
from examples.combustor.thermodynamics import THERMO_DATA

band = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, 1800)
with species_thermodynamics:
    gas = SpeciesThermodynamics(
        temperature=1800 * absolute_kelvin,
        **band.coefficients,
    )
    print(gas.enthalpy.convert_to(joule / mole).values)
```

The helper selects one coefficient segment per species in the exact
supplied order and returns their common temperature interval. It is
ordinary input preparation, not an evaluation or solver. All actual
temperatures (including scenario tensors) must lie within that interval;
the Bilt equations do not enforce it. At a midpoint the low polynomial
is selected. The interval can be checked using `band.contains(T)`.
For the example dataset the common bands are [300, 1000], (1000, 1391]
and (1391, 5000] K.

Explicit band selection keeps the polynomial equations free of conditional
branches, since the pinned Bilt release does not support inversion through
a conditional equation. An inverse temperature solver must choose a band
and check its result; inversion is not implemented or validated here.

The dataset in `examples/combustor/thermodynamics.py` comes from the
[Cantera v3.2.0 nDodecane_Reitz.yaml](https://github.com/Cantera/cantera/blob/v3.2.0/data/nDodecane_Reitz.yaml)
mechanism (Wang, Ra, Jia and Reitz, Fuel 136 (2014), 25–36,
[doi:10.1016/j.fuel.2014.07.028](https://doi.org/10.1016/j.fuel.2014.07.028)).
See the [NASA7 formulation](https://cantera.org/stable/reference/thermo/species-thermo.html).
Only the ideal-gas standard-state coefficients are used, not the kinetic
mechanism or real-gas equation of state. Dodecane is treated as gas-phase
fuel; liquid vaporisation and real-fuel properties are out of scope.
The data are limited to 300–5000 K. This PR does not introduce a Cantera
runtime dependency. The reference tests use independently calculated
polynomial values, not a Cantera execution; independent package comparison
is deferred to the validation stage.
