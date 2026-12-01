"""Idealised electrolysis at a specified hydrogen production rate."""

from bilt.units import mole, second

from bilt_stoichiometry import Reaction, Species, extent_from_change, molar_changes

water = Species("H2O", H=2, O=1)
hydrogen = Species("H2", H=2)
oxygen = Species("O2", O=2)

reaction = Reaction({water: -2, hydrogen: 2, oxygen: 1})
extent = extent_from_change(reaction, hydrogen, 10 * mole / second)

for species, change in molar_changes(reaction, extent).items():
    print(f"{species.name}: {change.convert_to(mole / second).value} mol/s")
