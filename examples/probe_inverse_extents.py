"""Probe direct network inversion; report unsupported analysis without a substitute solver."""

from bilt import tensor
from bilt.errors import BiltAnalysisError, BiltIsolationError, BiltLinearSolveError
from bilt.units import mole, second

from bilt_stoichiometry import SPECIES, Reaction, ReactionNetwork, Species, network_inputs, reaction_network

water = Species("H2O", H=2, O=1)
hydrogen = Species("H2", H=2)
oxygen = Species("O2", O=2)
carbon_dioxide = Species("CO2", C=1, O=2)
carbon_monoxide = Species("CO", C=1, O=1)
methane = Species("CH4", C=1, H=4)

cases = (
    (
        {"electrolysis": Reaction({water: -2, hydrogen: 2, oxygen: 1})},
        {water: -10.0, hydrogen: 10.0, oxygen: 5.0},
        [5.0],
    ),
    (
        {
            "rwgs": Reaction({carbon_dioxide: -1, hydrogen: -1, carbon_monoxide: 1, water: 1}),
            "methanation": Reaction({carbon_dioxide: -1, hydrogen: -4, methane: 1, water: 2}),
        },
        {carbon_dioxide: -10.0, hydrogen: -16.0, carbon_monoxide: 8.0, water: 12.0, methane: 2.0},
        [8.0, 2.0],
    ),
)

for reactions, changes, expected in cases:
    species, names, coefficients = network_inputs(reactions)
    try:
        with reaction_network:
            result = ReactionNetwork(
                coefficients=coefficients,
                changes=tensor([changes[item] for item in species], over=SPECIES, unit=mole / second),
            ).extent_rates
    except (BiltAnalysisError, BiltIsolationError, BiltLinearSolveError) as error:
        print(f"{names}: inverse not supported: {type(error).__name__}: {error}")
        continue
    values = result.convert_to(mole / second).values.tolist()
    assert len(values) == len(expected)
    assert all(abs(actual - target) < 1e-8 for actual, target in zip(values, expected, strict=True))
    print(f"{names}: inverse supported: {values}")
