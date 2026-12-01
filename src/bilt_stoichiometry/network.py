"""Composable Bilt material balances for several reactions sharing species."""

from collections.abc import Mapping
from typing import Annotated

from bilt import Domain, Implementation, Interface, QuantityTensor, dim, equation, field, system, tensor
from bilt.units import UNITLESS
from bilt.units.dimensions import AMOUNT, DIMENSIONLESS, TIME

from bilt_stoichiometry.models import SPECIES, SpeciesFlows
from bilt_stoichiometry.reaction import Reaction, Species

REACTIONS = dim("reaction")
StoichiometricMatrix = Annotated[QuantityTensor, DIMENSIONLESS, Domain((SPECIES, REACTIONS))]
ExtentRates = Annotated[QuantityTensor, AMOUNT / TIME, Domain((REACTIONS,))]


@system
class ReactionNetwork(metaclass=Interface):
    """Steady-state species balances with externally specified reaction extents."""

    coefficients: StoichiometricMatrix = field()
    extent_rates: ExtentRates = field()
    inlet: SpeciesFlows = field()
    changes: SpeciesFlows = field()
    outlet: SpeciesFlows = field()


@equation
def network_changes(changes: SpeciesFlows, coefficients: StoichiometricMatrix, extent_rates: ExtentRates) -> bool:
    return changes == (coefficients * extent_rates).sum(REACTIONS)


@equation
def material_balance(inlet: SpeciesFlows, outlet: SpeciesFlows, changes: SpeciesFlows) -> bool:
    return outlet == inlet + changes


reaction_network = Implementation(ReactionNetwork, [network_changes, material_balance])


def network_inputs(
    reactions: Mapping[str, Reaction],
    *,
    inert_species: tuple[Species, ...] = (),
) -> tuple[tuple[Species, ...], tuple[str, ...], QuantityTensor]:
    """Build a shared species-by-reaction coefficient matrix.

    Species are sorted by name; reaction columns retain mapping insertion order.
    Explicit inert species are permitted and have zero coefficients. A repeated
    name must refer to the same chemical declaration throughout the network.
    Keep both returned orders with the tensor and all associated inputs.
    """
    if not reactions or any(not name.strip() for name in reactions):
        raise ValueError("Declare at least one named reaction")

    by_name: dict[str, Species] = {}
    columns = [dict(reaction.coefficients) for reaction in reactions.values()]
    for item in (*inert_species, *(species for column in columns for species in column)):
        if by_name.setdefault(item.name, item) != item:
            raise ValueError(f"Conflicting composition for species {item.name!r}")

    species = tuple(by_name[name] for name in sorted(by_name))
    matrix = [[column.get(item, 0) for column in columns] for item in species]
    return species, tuple(reactions), tensor(matrix, over=(SPECIES, REACTIONS), unit=UNITLESS)
