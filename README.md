# bilt-stoichiometry

An experimental domain library for steady-state reacting material flows,
using [Bilt](https://github.com/bilt-framework/bilt) for equation solving.

The experiment asks whether explicit, reusable stoichiometric relationships
can simplify engineering process models. It is not a chemical simulator.

## Example: water electrolysis

```python
from bilt.units import mole, second

from bilt_stoichiometry import Reaction, Species, extent_from_change, molar_changes

water = Species("H2O", H=2, O=1)
hydrogen = Species("H2", H=2)
oxygen = Species("O2", O=2)
reaction = Reaction({water: -2, hydrogen: 2, oxygen: 1})

extent = extent_from_change(reaction, hydrogen, 10 * mole / second)
changes = molar_changes(reaction, extent)
```

Expected net changes: water -10 mol/s, hydrogen +10 mol/s, oxygen +5 mol/s.
Reaction definitions are checked for elemental balance using exact integer
arithmetic. Bilt solves the same equation in either direction:
`change = coefficient * extent_rate`. The extent is a rate in mol/s.

The prototype applies this scalar equation to each participating species,
sharing a specified reaction extent. It does not yet construct a coupled
reaction-network implementation or infer conversion, limiting reactants,
inlet availability or physical feasibility.

## Development

Requires Python 3.15, uv and Rust. Bilt is pinned to the 0.5.0rc1 release
commit.

```sh
uv sync
uv run pytest
uv run python examples/electrolysis.py
```

## Scope

Species compositions and reaction coefficients are supplied explicitly.
No formula parser, property database, automatic reaction balancing,
kinetics or thermodynamic equilibrium is included. Molar masses are
supplied by callers when converting to mass flow.

Next, test the same abstraction on reverse water-gas shift with a competing
methanation reaction, then assess whether a coupled Bilt model is needed.
The examples are textbook reactions and synthetic inputs.
