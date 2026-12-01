"""A composable Bilt system for all net species flows in one reaction."""

from math import isfinite
from typing import Annotated

from bilt import Domain, Implementation, Interface, Quantity, QuantityTensor, dim, equation, field, system, tensor
from bilt.units import UNITLESS, mole, second
from bilt.units.dimensions import AMOUNT, DIMENSIONLESS, TIME

from bilt_stoichiometry.reaction import Reaction, Species

SPECIES = dim("species")
MolarFlow = Annotated[Quantity, AMOUNT / TIME]
SpeciesFlows = Annotated[QuantityTensor, AMOUNT / TIME, Domain((SPECIES,))]
Coefficients = Annotated[QuantityTensor, DIMENSIONLESS, Domain((SPECIES,))]


@system
class ReactionFlow(metaclass=Interface):
    """Net species flows for one reaction, sharing one reaction extent rate."""

    coefficients: Coefficients = field()
    extent_rate: MolarFlow = field()
    changes: SpeciesFlows = field()
    reference_change: MolarFlow = field()


@equation
def stoichiometric_changes(changes: SpeciesFlows, coefficients: Coefficients, extent_rate: MolarFlow) -> bool:
    return changes == coefficients * extent_rate


@equation
def reference_balance(reference_change: MolarFlow, coefficients: Coefficients, extent_rate: MolarFlow) -> bool:
    return reference_change == coefficients.isel(SPECIES, 0) * extent_rate


reaction_flow = Implementation(ReactionFlow, [stoichiometric_changes, reference_balance])


def reaction_inputs(
    reaction: Reaction, *, reference: Species | None = None
) -> tuple[tuple[Species, ...], QuantityTensor]:
    """Return the species order and corresponding dimensioned coefficient tensor.

    The reference species occupies the first position, allowing its signed
    net change to determine the common extent. Without a reference, the
    reaction's canonical order is retained.
    """
    entries = dict(reaction.coefficients)
    if reference is not None:
        coefficient = entries.pop(reference)
        entries = {reference: coefficient, **entries}
    return tuple(entries), tensor(list(entries.values()), over=SPECIES, unit=UNITLESS)


def _validate_rate(rate: Quantity, *, nonnegative: bool) -> None:
    magnitude = float(rate.convert_to(mole / second).value)
    if not isfinite(magnitude) or (nonnegative and magnitude < 0):
        raise ValueError("Expected a finite scalar flow with the declared reaction direction")


def molar_changes(reaction: Reaction, extent_rate: MolarFlow) -> dict[Species, Quantity]:
    """Convenience adapter for scalar, non-negative extent rates."""
    _validate_rate(extent_rate, nonnegative=True)
    species, coefficients = reaction_inputs(reaction)
    with reaction_flow:
        changes = ReactionFlow(coefficients=coefficients, extent_rate=extent_rate).changes
    values = changes.convert_to(mole / second).values
    return {item: float(value) * mole / second for item, value in zip(species, values, strict=True)}


def extent_from_change(reaction: Reaction, species: Species, change: MolarFlow) -> Quantity:
    """Convenience adapter for a single signed scalar species flow."""
    _validate_rate(change, nonnegative=False)
    _, coefficients = reaction_inputs(reaction, reference=species)
    with reaction_flow:
        extent = ReactionFlow(coefficients=coefficients, reference_change=change).extent_rate
    _validate_rate(extent, nonnegative=True)
    return extent
