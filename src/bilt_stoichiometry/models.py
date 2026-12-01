"""Solve scalar net molar flow changes with a reusable Bilt equation."""

from math import isfinite
from typing import Annotated

from bilt import Implementation, Interface, Quantity, equation, field, system
from bilt.units import UNITLESS, mole, second
from bilt.units.dimensions import AMOUNT, DIMENSIONLESS, TIME

from bilt_stoichiometry.reaction import Reaction, Species

MolarFlow = Annotated[Quantity, AMOUNT / TIME]
Coefficient = Annotated[Quantity, DIMENSIONLESS]


@system
class SpeciesChange(metaclass=Interface):
    extent_rate: MolarFlow = field()
    coefficient: Coefficient = field()
    change: MolarFlow = field()


@equation
def stoichiometric_change(change: MolarFlow, coefficient: Coefficient, extent_rate: MolarFlow) -> bool:
    return change == coefficient * extent_rate


species_change = Implementation(SpeciesChange, [stoichiometric_change])


def _validate_rate(rate: Quantity, *, nonnegative: bool) -> None:
    magnitude = float(rate.convert_to(mole / second).value)
    if not isfinite(magnitude) or (nonnegative and magnitude < 0):
        raise ValueError("Expected a finite scalar flow with the declared reaction direction")


def molar_changes(reaction: Reaction, extent_rate: MolarFlow) -> dict[Species, Quantity]:
    """Calculate net production and consumption rates for a specified extent.

    The extent is non-negative and the reaction direction is fixed.
    Negative species changes denote consumption. No inlet availability,
    conversion, kinetic or thermodynamic constraints are inferred.
    """
    _validate_rate(extent_rate, nonnegative=True)
    with species_change:
        return {
            species: SpeciesChange(extent_rate=extent_rate, coefficient=coefficient * UNITLESS).change
            for species, coefficient in reaction.coefficients
        }


def extent_from_change(reaction: Reaction, species: Species, change: MolarFlow) -> Quantity:
    """Invert the same Bilt equation given one signed participating-species flow."""
    _validate_rate(change, nonnegative=False)
    coefficient = reaction.coefficient(species)
    with species_change:
        extent = SpeciesChange(change=change, coefficient=coefficient * UNITLESS).extent_rate
    _validate_rate(extent, nonnegative=True)
    return extent
