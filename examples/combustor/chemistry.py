"""Balanced combustion chemistry and canonical tensor inputs."""

from bilt import QuantityTensor, tensor
from bilt.units import UNITLESS, gram, mole

from bilt_stoichiometry import REACTIONS, SPECIES, Species, named_reactions, network_inputs

CH4 = Species("CH4", C=1, H=4)
H2 = Species("H2", H=2)
C12H26 = Species("C12H26", C=12, H=26)
O2 = Species("O2", O=2)
N2 = Species("N2", N=2)
CO2 = Species("CO2", C=1, O=2)
H2O = Species("H2O", H=2, O=1)

SPECIES_BY_NAME = {item.name: item for item in (CH4, H2, C12H26, O2, N2, CO2, H2O)}
STOICHIOMETRY = {
    "methane": {"CH4": -1, "O2": -2, "CO2": +1, "H2O": +2},
    "hydrogen": {"H2": -2, "O2": -1, "H2O": +2},
    "dodecane": {"C12H26": -2, "O2": -37, "CO2": +24, "H2O": +26},
}
REACTION_SET = named_reactions(SPECIES_BY_NAME, STOICHIOMETRY)
SPECIES_ORDER, REACTION_ORDER, COEFFICIENTS = network_inputs(REACTION_SET, inert_species=(N2,))

# Rounded textbook atomic masses, consistent with all declared species.
MASSES = {CH4: 16.0, H2: 2.0, C12H26: 170.0, O2: 32.0, N2: 28.0, CO2: 44.0, H2O: 18.0}
MOLAR_MASSES = tensor([MASSES[item] for item in SPECIES_ORDER], over=SPECIES, unit=gram / mole)
FUEL_MASK = tensor([int(item in (CH4, H2, C12H26)) for item in SPECIES_ORDER], over=SPECIES, unit=UNITLESS)
OXYGEN_MASK = tensor([int(item == O2) for item in SPECIES_ORDER], over=SPECIES, unit=UNITLESS)
AIR_COMPOSITION = tensor(
    [0.21 if item == O2 else 0.79 if item == N2 else 0.0 for item in SPECIES_ORDER],
    over=SPECIES,
    unit=UNITLESS,
)


def extent_weights(name: str, fuel: Species) -> QuantityTensor:
    """Convert a named fuel's molar consumption to its reaction extent."""
    return tensor(
        [1 / -REACTION_SET[name].coefficient(fuel) if item == name else 0.0 for item in REACTION_ORDER],
        over=REACTIONS,
        unit=UNITLESS,
    )


CHEMISTRY_INPUTS = {
    "coefficients": COEFFICIENTS,
    "molar_masses": MOLAR_MASSES,
    "fuel_mask": FUEL_MASK,
    "oxygen_mask": OXYGEN_MASK,
    "air_composition": AIR_COMPOSITION,
    "methane_weights": extent_weights("methane", CH4),
    "hydrogen_weights": extent_weights("hydrogen", H2),
    "dodecane_weights": extent_weights("dodecane", C12H26),
}
