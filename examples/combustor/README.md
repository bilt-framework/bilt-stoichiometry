# Gas turbine combustor: material balance

This is the first stage of a zero-dimensional combustor for gas turbine
cycle modelling. It uses the existing Bilt reaction network rather than
implementing a separate chemistry solver.

## Assumptions

- Steady flow, complete combustion of methane, hydrogen and dodecane
  (a single-component kerosene surrogate, not a model of real SAF).
- Dry idealised air: 21 mol% oxygen and 79 mol% nitrogen; nitrogen is inert.
- Fuel molar flows are nonnegative. The air ratio lambda is actual divided
  by stoichiometric air, and must be at least one (equivalence ratio <= 1).
  The equations are signed algebraic balances; they do not enforce those
  physical bounds. Rich or negative inputs are outside the model's domain.
- No heat balance, temperature, pressure loss, dissociation, kinetics,
  combustion efficiency or pollutant formation is modelled here.

## Equations

The balanced reactions are CH4 + 2 O2 -> CO2 + 2 H2O,
2 H2 + O2 -> 2 H2O, and 2 C12H26 + 37 O2 -> 24 CO2 + 26 H2O.
Integer coefficients are required by the existing declaration API.
Fuel consumption determines each extent, accounting for the coefficient
of the fuel. The network computes the species changes S times extent.
The oxygen requirement is the negative oxygen change, and the fuel
stream is the negative change of the fuel species. Air flow follows
from the oxygen demand, oxygen mole fraction and air ratio. The network
then determines exhaust composition and species mass flows.

The air ratio can also be inferred from prescribed air and fuel flows
when the oxygen demand is nonzero. No generic inverse tensor solve is
required. Operating-point axes can broadcast through the same equations.

## Worked example

Supply 1 mol/s methane, 2 mol/s hydrogen, 2 mol/s dodecane and an
air ratio of 1.5. The extents are 1, 1 and 1 mol/s, respectively.
Oxygen demand is 40 mol/s and air supplies 60 mol/s oxygen.

| Species | Inlet (mol/s) | Exhaust (mol/s) |
| --- | ---: | ---: |
| CH4 | 1 | 0 |
| H2 | 2 | 0 |
| C12H26 | 2 | 0 |
| O2 | 60 | 20 |
| N2 | 225.714 | 225.714 |
| CO2 | 0 | 25 |
| H2O | 0 | 30 |

With rounded atomic masses (C=12, H=1, O=16, N=14), fuel is
0.360 kg/s, air is approximately 8.240 kg/s and exhaust is
approximately 8.600 kg/s. All elements and mass are conserved.

Run `uv run python -m examples.combustor.demo`.
The tests cover pure fuels, blends, stoichiometric and excess air,
zero flow, operating-point axes, elemental and mass conservation, and
inverse air ratio. A future stage can couple these flows to species
enthalpies and an energy balance without changing the reaction network.

## Thermodynamic extension

See the [energy balance example](energy-balance.md) for outlet temperature
and inverse fuel-flow calculations using the NASA7 species properties.

See [independent Cantera validation](cantera-validation.md) for the
cross-package comparison of material and energy balances.

The [two-shaft cycle](two-shaft-cycle.md) uses the combustor in a simplified
compressor/turbine shaft-power calculation.
