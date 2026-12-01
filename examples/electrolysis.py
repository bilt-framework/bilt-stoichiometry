"""Idealised electrolysis using the generic material-balance network."""

from bilt import tensor
from bilt.units import gram, kilogram, mole, second

from bilt_stoichiometry import REACTIONS, SPECIES, Reaction, ReactionNetwork, Species, network_inputs, reaction_network

water = Species("H2O", H=2, O=1)
hydrogen = Species("H2", H=2)
oxygen = Species("O2", O=2)
reaction = Reaction({water: -2, hydrogen: 2, oxygen: 1})
species, _, coefficients = network_inputs({"electrolysis": reaction})

# Rounded molar masses for a textbook material balance.
masses = {water: 18.0, hydrogen: 2.0, oxygen: 32.0}
feed = {water: 9.0}

with reaction_network:
    result = ReactionNetwork(
        coefficients=coefficients,
        extent_rates=tensor([250.0], over=REACTIONS, unit=mole / second),
        molar_masses=tensor([masses[item] for item in species], over=SPECIES, unit=gram / mole),
        inlet_mass_flow=tensor([feed.get(item, 0.0) for item in species], over=SPECIES, unit=kilogram / second),
    )
    outlet = result.outlet_mass_flow.convert_to(kilogram / second).values

for item, flow in zip(species, outlet, strict=True):
    print(f"{item.name}: {flow} kg/s")
