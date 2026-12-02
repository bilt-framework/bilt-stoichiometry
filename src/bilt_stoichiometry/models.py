"""Scalar inverse route retained pending generic tensor contraction inversion."""

from typing import Annotated

from bilt import Domain, Implementation, Interface, Quantity, QuantityTensor, axis, equation, field, system, tensor
from bilt.units import UNITLESS
from bilt.units.dimensions import AMOUNT, DIMENSIONLESS, TIME

from bilt_stoichiometry.reaction import Reaction, Species

SPECIES = axis("species")
MolarFlow = Annotated[Quantity, AMOUNT / TIME]
SpeciesFlows = Annotated[QuantityTensor, AMOUNT / TIME, Domain((SPECIES,))]
Coefficients = Annotated[QuantityTensor, DIMENSIONLESS, Domain((SPECIES,))]


@system
class ReactionFlow(metaclass=Interface):
    """Single-reaction scalar extent route; use ReactionNetwork for material balances."""

    coefficients: Coefficients = field()
    extent_rate: MolarFlow = field()
    changes: SpeciesFlows = field()
    reference_weights: Coefficients = field()
    reference_change: MolarFlow = field()


@equation
def stoichiometric_changes(changes: SpeciesFlows, coefficients: Coefficients, extent_rate: MolarFlow) -> bool:
    return changes == coefficients * extent_rate


@equation
def reference_balance(
    reference_change: MolarFlow, coefficients: Coefficients, reference_weights: Coefficients, extent_rate: MolarFlow
) -> bool:
    return reference_change == (coefficients * reference_weights).sum(SPECIES) * extent_rate


reaction_flow = Implementation(ReactionFlow, [stoichiometric_changes, reference_balance])


def reaction_inputs(
    reaction: Reaction, *, reference: Species
) -> tuple[tuple[Species, ...], QuantityTensor, QuantityTensor]:
    """Prepare coefficients and a one-hot reference selector in canonical species order."""
    entries = dict(reaction.coefficients)
    if reference not in entries:
        raise ValueError("Reference must participate in the reaction")
    species = tuple(entries)
    coefficients = tensor(list(entries.values()), over=SPECIES, unit=UNITLESS)
    weights = tensor([int(item == reference) for item in species], over=SPECIES, unit=UNITLESS)
    return species, coefficients, weights
