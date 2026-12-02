# Two-shaft gas turbine with combustion

This example adapts the
[Bilt two-shaft worked example (0.5.0rc2)](https://github.com/bilt-framework/bilt/blob/0.5.0rc2/docs/worked_examples/two-shaft-gas-turbine.md).
It replaces prescribed heat addition with the complete-combustion
material and NASA7 enthalpy balances validated against Cantera.

```mermaid
flowchart LR
    air --> LPC --> HPC --> combustor --> HPT --> LPT --> exhaust
    fuel --> combustor
    HPT -. drives .-> HPC
    LPT -. drives .-> LPC
    LPT -. useful shaft power .-> load
```

The compressor equations retain constant air cp and gamma, with
specified pressure ratios and isentropic efficiencies. The turbines
use constant gas cp and an imposed final exhaust temperature, as in the
original Bilt example. This extension distinguishes the mass flows:
compressors process air, while turbines process air plus fuel.

The shaft equations use power (not common specific work):

    P_HP_compressor = eta_HP * P_HP_turbine
    P_net = eta_LP * P_LP_turbine - P_LP_compressor

For each turbine, power is gas mass flow times cp times temperature
drop. Bilt solves the HP turbine exit temperature from these relations.
Thermal efficiency is useful shaft power divided by chemical power,
using the gas-phase heat of combustion at 300 K with water as vapour
(the LHV convention). This is obtained from the same NASA7 enthalpy
balance, not an additional source of energy in the combustor.

## Two operating directions

Run `uv run python -m examples.combustor.cycle_demo`.

```python
from examples.combustor.cycle import run_cycle

inverse = run_cycle((1.0, 0.0, 0.0), 700.0, turbine_inlet_temperature=1450.0)
forward = run_cycle((1.0, 0.0, 0.0), 700.0, fuel_rate=inverse.fuel_rate)
```

The inputs are molar fuel fractions (methane, hydrogen, dodecane),
air mol/s and either fuel mol/s or turbine inlet K. The default design
uses 288 K ambient air, 300 K fuel, compressor ratios 2 and 6, compressor
efficiencies 0.88 and 0.86, shaft efficiencies 0.99, constant air/gas
cp of 1005/1150 J/(kg K), air gamma 1.4 and 800 K exhaust temperature.

The baseline methane calculation targets approximately 0.4134 kg/s
fuel, 8.119 MW useful shaft power and 39.16% LHV efficiency. These are
idealised demonstration values, not engine performance predictions.

## Model boundary

The scalar driver orchestrates Bilt compressor equations, the existing
combustor, and Bilt shaft equations. It does not claim that the complete
cycle is one native acausal solve. Known-temperature fuel inversion is
native to the combustor balance; forward temperature uses its explicit
bracketed search. The driver checks physical feasibility and does not
silently switch solvers.

The earlier Cantera comparison validates only the combustor, not the
entire cycle. The tests independently evaluate the simplified
component equations and check shaft balances, mass conservation, fuel
inversion, scaling and heat loss. The turbine cp is not derived from
the exhaust composition, and the compressor and turbine approximations
are not thermodynamically consistent with NASA7 throughout. The turbine
exit pressure and pressure matching are not solved. Consequently, even
positive shaft power does not demonstrate a feasible real expansion or
engine design. The efficiency estimate is illustrative. CO2 is direct
exhaust only, not lifecycle emissions; dodecane is a single gas-phase
kerosene surrogate, not a full SAF representation.

A subsequent stage can replace constant cp with species enthalpy
differences and add entropy-based pressure/efficiency relationships.
