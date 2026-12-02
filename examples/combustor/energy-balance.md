# Combustor energy balance

The energy example builds on the existing material balance and species
thermodynamics. It uses total molar enthalpies, including formation
contributions, at separately specified fuel, air and exhaust temperatures.
No additional heating-value term is added.

## Decomposition

For one mole of a prescribed fuel blend, let **f** be its species
composition and **d** the net reaction changes obtained from the existing
reaction network. Let **a** be the air composition. With total fuel and
air molar flow rates F and A, the exhaust species flow vector is

    n_out = F (f + d) + A a

If h_f, h_a and h_o are species molar enthalpy vectors evaluated at the
respective stream temperatures, the outward heat loss Q is

    Q = F [f · (h_f - h_o) - d · h_o] + A [a · (h_a - h_o)]

The two bracketed quantities are molar energy contributions. This is
exactly the steady-flow first law with no shaft work and negligible
kinetic/potential energy changes. It is linear in the two flow rates
when temperatures and blend composition are known.

The Bilt `CombustorEnergy` equations retain these relationships.
`prepare_combustor` obtains f and d from the existing material model at
unit fuel flow and evaluates inlet properties with the NASA7 system.
There is no independent duplicate reaction model.

## Two calculation directions

```python
from bilt.units import watt
from examples.combustor.energy import (
    FLOW_UNIT,
    combustor_energy,
    prepare_combustor,
    solve_outlet_temperature,
)

prepared = prepare_combustor((0.4, 0.5, 0.1), fuel_temperature=300, air_temperature=700)
temperature = solve_outlet_temperature(prepared, fuel_rate=1, air_rate=60, heat_loss=10000)
with combustor_energy:
    inverse = prepared.balance_at(temperature, air_rate=60 * FLOW_UNIT, heat_loss=10000 * watt)
    fuel_rate = float(inverse.fuel_rate.convert_to(FLOW_UNIT).value)
prepared.validate_rates(fuel_rate, 60)
```

The outlet temperature is about 1260.55 K and the inverse fuel rate is
1 mol/s. Fractions are molar (methane, hydrogen, dodecane); temperatures
are K, rates mol/s and heat losses W in the scalar preparation/search API.
The underlying Bilt balance accepts dimensioned quantities.

**Solver boundary:** Bilt 0.5.0rc2 supports coupled linear blocks, not
general nonlinear solves. Temperature is therefore found by an explicitly
named scalar bisection driver that evaluates the Bilt enthalpy and balance
equations at each trial point. It searches each valid NASA7 band separately,
requires a small energy residual and never extrapolates. This is not a
native acausal temperature solve. The known-temperature inverse fuel
calculation is an ordinary Bilt equation solve. The scalar driver is
not vectorised; batch drivers and native nonlinear solving are future work.

The rate check rejects oxygen-deficient combustion and nonphysical input
rates. Call it after inverse solves too; the signed Bilt equation system
itself does not impose physical inequalities. Inverse flow is not unique
if the corresponding molar energy contribution vanishes.

The model assumes complete gas-phase combustion with frozen exhaust
composition and ideal-gas enthalpies. It does not model dissociation,
liquid fuel vaporisation, pressure losses, kinetics or NOx. Numerical
reference cases use independent direct evaluation of the same source
polynomials. A separate [Cantera validation](cantera-validation.md)
compares against an independent thermochemical implementation.

Run `uv run python -m examples.combustor.energy_demo`.
