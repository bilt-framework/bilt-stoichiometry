"""Explicit species compositions and atom-balanced reaction definitions."""

from collections.abc import Mapping
from dataclasses import dataclass


@dataclass(frozen=True, init=False)
class Species:
    """A named neutral species with explicitly supplied elemental atom counts.

    The name is an identifier, not a formula parsed by this library.
    Element symbols and composition are the caller's responsibility.
    """

    name: str
    atoms: tuple[tuple[str, int], ...]

    def __init__(self, name: str, **atoms: int) -> None:
        if not name.strip() or not atoms:
            raise ValueError("A species needs a name and elemental composition")
        if any(not element.strip() or type(count) is not int or count <= 0 for element, count in atoms.items()):
            raise ValueError("Element counts must be positive integers")
        object.__setattr__(self, "name", name)
        object.__setattr__(self, "atoms", tuple(sorted(atoms.items())))


@dataclass(frozen=True, init=False)
class Reaction:
    """A single balanced reaction with signed integer coefficients.

    Negative coefficients denote consumption, positive coefficients production.
    Coefficients describe net changes, not inlet or outlet compositions.
    """

    coefficients: tuple[tuple[Species, int], ...]

    def __init__(self, coefficients: Mapping[Species, int]) -> None:
        if any(type(value) is not int or value == 0 for value in coefficients.values()):
            raise ValueError("Stoichiometric coefficients must be nonzero integers")
        has_reactants = any(value < 0 for value in coefficients.values())
        has_products = any(value > 0 for value in coefficients.values())
        if not has_reactants or not has_products:
            raise ValueError("Declare both reactants and products")
        if len({species.name for species in coefficients}) != len(coefficients):
            raise ValueError("Species names must be unique within a reaction")

        residuals: dict[str, int] = {}
        for species, coefficient in coefficients.items():
            for element, count in species.atoms:
                residuals[element] = residuals.get(element, 0) + coefficient * count
        if unbalanced := {element: count for element, count in residuals.items() if count}:
            raise ValueError(f"Reaction is not elementally balanced: {unbalanced}")

        object.__setattr__(self, "coefficients", tuple(sorted(coefficients.items(), key=lambda item: item[0].name)))

    def coefficient(self, species: Species) -> int:
        """Return the coefficient of a participating species."""
        return dict(self.coefficients)[species]
