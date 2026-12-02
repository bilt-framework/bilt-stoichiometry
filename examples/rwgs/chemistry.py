"""Public textbook chemistry and canonical input ordering."""

from bilt import tensor
from bilt.units import UNITLESS, gram, mole

from bilt_stoichiometry import REACTIONS, SPECIES, Species, named_reactions, network_inputs

CO2 = Species("CO2", C=1, O=2)
H2 = Species("H2", H=2)
CO = Species("CO", C=1, O=1)
H2O = Species("H2O", H=2, O=1)
CH4 = Species("CH4", C=1, H=4)

SPECIES_BY_NAME = {item.name: item for item in (CO2, H2, CO, H2O, CH4)}
STOICHIOMETRY = {
    "rwgs": {"CO2": -1, "H2": -1, "CO": +1, "H2O": +1},
    "methanation": {"CO2": -1, "H2": -4, "CH4": +1, "H2O": +2},
}
REACTION_SET = named_reactions(SPECIES_BY_NAME, STOICHIOMETRY)
SPECIES_ORDER, REACTION_ORDER, COEFFICIENTS = network_inputs(REACTION_SET)

# Rounded atomic masses (C=12, H=1, O=16) for exact textbook mass balances.
MASSES = {CO2: 44.0, H2: 2.0, CO: 28.0, H2O: 18.0, CH4: 16.0}
MOLAR_MASSES = tensor([MASSES[item] for item in SPECIES_ORDER], over=SPECIES, unit=gram / mole)
CO2_MASK = tensor([int(item == CO2) for item in SPECIES_ORDER], over=SPECIES, unit=UNITLESS)
H2_MASK = tensor([int(item == H2) for item in SPECIES_ORDER], over=SPECIES, unit=UNITLESS)
SYNGAS_MASK = tensor([int(item in (CO, H2)) for item in SPECIES_ORDER], over=SPECIES, unit=UNITLESS)
RWGS_MASK = tensor([int(name == "rwgs") for name in REACTION_ORDER], over=REACTIONS, unit=UNITLESS)
METHANATION_MASK = tensor([int(name == "methanation") for name in REACTION_ORDER], over=REACTIONS, unit=UNITLESS)

CHEMISTRY_INPUTS = {
    "coefficients": COEFFICIENTS,
    "molar_masses": MOLAR_MASSES,
    "co2_mask": CO2_MASK,
    "h2_mask": H2_MASK,
    "syngas_mask": SYNGAS_MASK,
    "rwgs_mask": RWGS_MASK,
    "methanation_mask": METHANATION_MASK,
}
