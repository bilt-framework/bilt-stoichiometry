# bilt-stoichiometry

Experimental steady-state material balances using
[Bilt](https://github.com/bilt-framework/bilt). Chemistry declarations
describe species and balanced reactions; Bilt models calculate flows.

For a discussion without programming prerequisites, start with the
[chemical engineering review](docs/chemical-engineering-review.md) and the
[worked RWGS example](examples/rwgs/README.md). This is a companion to
[Bilt Fuels](https://github.com/aviation-impact-accelerator/bilt-fuels),
not an integrated fuel production model.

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

## Process example: gas turbine combustor

The [combustor example](examples/combustor/README.md) composes the reaction
network with complete combustion of methane, hydrogen and dodecane, including
excess air and exhaust mass flows. Run `uv run python -m examples.combustor.demo`.
The [two-shaft cycle](examples/combustor/two-shaft-cycle.md) extends this
with the validated NASA7 combustor energy balance and simplified turbomachinery.
Run `uv run python -m examples.combustor.cycle_demo`.

## Species thermodynamics

The reusable [NASA7 property system](docs/species-thermodynamics.md) evaluates
molar heat capacity and enthalpy on the species axis using explicitly selected
polynomial segments. Combustor example data are supplied separately.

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

Requires Python 3.15 and uv. Bilt is pinned to the published [0.5.0rc2 release](https://github.com/bilt-framework/bilt/releases/tag/0.5.0rc2), installed from the Bilt package index. A Rust toolchain is not required on platforms with a published wheel.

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
