"""Idealised RWGS and competing methanation, with synthetic feed and conversion."""

from bilt import tensor
from bilt.units import mole, second

from bilt_stoichiometry import REACTIONS, SPECIES, Reaction, ReactionNetwork, Species, network_inputs, reaction_network

carbon_dioxide = Species("CO2", C=1, O=2)
hydrogen = Species("H2", H=2)
carbon_monoxide = Species("CO", C=1, O=1)
water = Species("H2O", H=2, O=1)
methane = Species("CH4", C=1, H=4)
nitrogen = Species("N2", N=2)

reactions = {
    "rwgs": Reaction({carbon_dioxide: -1, hydrogen: -1, carbon_monoxide: 1, water: 1}),
    "methanation": Reaction({carbon_dioxide: -1, hydrogen: -4, methane: 1, water: 2}),
}
species, names, coefficients = network_inputs(reactions, inert_species=(nitrogen,))
feed = {carbon_dioxide: 20.0, hydrogen: 30.0, nitrogen: 3.0}

# Both reactions consume one mole of CO2 per mole of extent.
# Assume 10 mol/s CO2 conversion and 80% selectivity to CO.
rates = {"rwgs": 8.0, "methanation": 2.0}
with reaction_network:
    result = ReactionNetwork(
        coefficients=coefficients,
        extent_rates=tensor([rates[name] for name in names], over=REACTIONS, unit=mole / second),
        inlet=tensor([feed.get(item, 0.0) for item in species], over=SPECIES, unit=mole / second),
    )
    outlet = result.outlet.convert_to(mole / second).values

for item, flow in zip(species, outlet, strict=True):
    print(f"{item.name}: {flow} mol/s")
