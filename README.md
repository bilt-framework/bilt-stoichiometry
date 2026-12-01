# bilt-stoichiometry

An experimental domain library for steady-state reacting material flows,
using [Bilt](https://github.com/bilt-framework/bilt) for equation solving.
The aim is reusable, composable material balances rather than a chemical simulator.

## Example: water electrolysis

```python
from bilt.units import mole, second

from bilt_stoichiometry import Reaction, ReactionFlow, Species, reaction_flow, reaction_inputs

water = Species("H2O", H=2, O=1)
hydrogen = Species("H2", H=2)
oxygen = Species("O2", O=2)
reaction = Reaction({water: -2, hydrogen: 2, oxygen: 1})

species, coefficients = reaction_inputs(reaction, reference=hydrogen)

with reaction_flow:
    result = ReactionFlow(coefficients=coefficients, reference_change=10 * mole / second)
    extent = result.extent_rate
    changes = result.changes.convert_to(mole / second).values
```

Expected extent: 5 mol/s. Net species changes: H2 +10, H2O -10, O2 +5 mol/s,
in the returned species order.

Species and reactions are immutable declarations; atom balance is checked
with exact integer arithmetic. `ReactionFlow` is an ordinary Bilt system
with a named species tensor and one shared extent. It can also be evaluated
by supplying `extent_rate` instead of `reference_change`, or composed as
a subsystem using `reaction_flow`.

The reference is the first species in the coefficient tensor.
`reaction_inputs` establishes that order from a validated reaction.
Keep the returned species order with the tensor; Bilt currently aligns
this axis by position, not by chemical identity. Use validated coefficients,
not arbitrary unbalanced vectors. The raw system represents signed algebraic
flows (including negative extent); the scalar convenience functions enforce
a non-negative extent in the declared direction.

## Development

Requires Python 3.15, uv and Rust. Bilt is pinned to its 0.5.0rc1 revision.

```sh
uv sync
uv run pytest
uv run python examples/electrolysis.py
```

## Scope

This is one reaction, not a coupled reaction network. Inlet availability,
conversion, limiting reactants, kinetics, equilibrium and molar masses
remain caller responsibilities. No chemistry database, formula parser or
dynamic equation generation is required. Next: extend to inlet/outlet
balances and evaluate multiple reactions in a textbook RWGS example.
