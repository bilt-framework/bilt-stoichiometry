"""Idealised electrolysis using a single composable Bilt reaction system."""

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

print(f"Extent rate: {extent.convert_to(mole / second).value} mol/s")
for item, change in zip(species, changes, strict=True):
    print(f"{item.name}: {change} mol/s")
