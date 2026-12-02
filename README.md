# bilt-stoichiometry

Experimental steady-state material balances using
[Bilt](https://github.com/bilt-framework/bilt). Chemistry declarations
describe species and balanced reactions; Bilt models calculate flows.

## Example: electrolysis

```python
from bilt import tensor
from bilt.units import mole, second

from bilt_stoichiometry import REACTIONS, Reaction, ReactionNetwork, Species, network_inputs, reaction_network

water = Species("H2O", H=2, O=1)
hydrogen = Species("H2", H=2)
oxygen = Species("O2", O=2)
reaction = Reaction({water: -2, hydrogen: 2, oxygen: 1})
species, names, coefficients = network_inputs({"electrolysis": reaction})

with reaction_network:
    result = ReactionNetwork(
        coefficients=coefficients,
        extent_rates=tensor([5.0], over=REACTIONS, unit=mole / second),
    )
    changes = result.changes.convert_to(mole / second).values
```

Net changes: H2 +10, H2O -10, O2 +5 mol/s in canonical species order.
The same system handles one or many reactions, and additional operating-point
axes broadcast through Bilt. Species are sorted by name; reaction columns
retain declaration order. Preserve these orders with the associated tensors.

The four equations describe changes, inlet/outlet and mass/mole conversions.
Supply molar masses (positive and consistent with the declared chemistry)
when using mass flows; they are not inferred. See the executable
[electrolysis](examples/electrolysis.py) and
[RWGS](examples/reverse_water_gas_shift.py) examples.

## Process example: RWGS

The [RWGS process](examples/rwgs/README.md) composes the generic network with
single-pass conversion, CO selectivity, ideal CO2/H2 recycle and a target dry
syngas ratio. Run `uv run python -m examples.rwgs.demo`.
Process assumptions are kept outside the core library.

## Inverse calculations

Bilt can calculate inlet from outlet and supplied extents, in either mass or
molar units. Direct inverse extent solving is being investigated using
`examples/probe_inverse_extents.py`. The probe reports Bilt analysis/solve
failures explicitly rather than falling back to another solver. Incorrect
numerical results or unexpected exceptions fail CI.

Until direct tensor inversion is established, `ReactionFlow` retains the
single-reaction scalar inverse route. `reaction_inputs` returns canonical
species, coefficients and a one-hot reference weight tensor; no species
reordering is necessary. Use ordinary Bilt system fields, not procedural
solve wrappers.

## Development

Requires Python 3.15, uv and Rust. Bilt is pinned to validated main commit [`e696e102`](https://github.com/bilt-framework/bilt/commit/e696e102486b9210bff89b9d91b0497b4fa1efde) for downstream RWGS validation (package metadata remains 0.5.0rc1). This revision includes the integrated planner improvements and subsequent refactoring.

```sh
uv sync
uv run prek install
uv run prek run --all-files
uv run pytest
uv run python examples/probe_inverse_extents.py
```

## Scope

Atom balance is checked exactly at reaction declaration. Raw Bilt fields
accept signed algebraic flows and supplied coefficient tensors; there is
no guarantee of physical feasibility, nonnegative outlet, conversion,
kinetics or equilibrium. No chemical database, automatic balancing,
dynamic source generation or private Bilt APIs are used.
