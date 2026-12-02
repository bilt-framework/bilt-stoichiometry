"""Ideal-gas NASA7 molar heat capacities and enthalpies on the species axis.

Each Bilt model uses one explicitly selected polynomial segment per species.
No property database, temperature iteration or chemical equilibrium is implied.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from math import isfinite
from typing import Annotated

from bilt import Domain, Implementation, Interface, Quantity, QuantityTensor, equation, field, system, tensor
from bilt.units import UNITLESS, absolute_kelvin, joule, kelvin, mole
from bilt.units.dimensions import ABSOLUTE, AMOUNT, ENERGY, TEMPERATURE

from bilt_stoichiometry.models import SPECIES, Coefficients
from bilt_stoichiometry.reaction import Species

AbsoluteTemperature = Annotated[Quantity, TEMPERATURE, ABSOLUTE]
MolarHeatCapacities = Annotated[QuantityTensor, ENERGY / AMOUNT / TEMPERATURE, Domain((SPECIES,))]
MolarEnthalpies = Annotated[QuantityTensor, ENERGY / AMOUNT, Domain((SPECIES,))]
NASA7Coefficients = tuple[float, float, float, float, float, float, float]

R = 8.31446261815324 * joule / mole / kelvin
ZERO_K = 0.0 * absolute_kelvin
ONE_K = 1.0 * kelvin


@system
class SpeciesThermodynamics(metaclass=Interface):
    """Molar properties for one fixed NASA7 segment per species."""

    temperature: AbsoluteTemperature = field()
    a0: Coefficients = field()
    a1: Coefficients = field()
    a2: Coefficients = field()
    a3: Coefficients = field()
    a4: Coefficients = field()
    a5: Coefficients = field()
    cp: MolarHeatCapacities = field()
    enthalpy: MolarEnthalpies = field()


@equation
def heat_capacity(
    cp: MolarHeatCapacities,
    temperature: AbsoluteTemperature,
    a0: Coefficients,
    a1: Coefficients,
    a2: Coefficients,
    a3: Coefficients,
    a4: Coefficients,
) -> bool:
    t = (temperature - ZERO_K) / ONE_K
    return cp == R * (a0 + t * (a1 + t * (a2 + t * (a3 + t * a4))))


@equation
def molar_enthalpy(
    enthalpy: MolarEnthalpies,
    temperature: AbsoluteTemperature,
    a0: Coefficients,
    a1: Coefficients,
    a2: Coefficients,
    a3: Coefficients,
    a4: Coefficients,
    a5: Coefficients,
) -> bool:
    t = (temperature - ZERO_K) / ONE_K
    return enthalpy == R * ONE_K * (a5 + t * (a0 + t * (a1 / 2 + t * (a2 / 3 + t * (a3 / 4 + t * a4 / 5)))))


species_thermodynamics = Implementation(SpeciesThermodynamics, [heat_capacity, molar_enthalpy])


@dataclass(frozen=True)
class Nasa7Data:
    """Two NASA7 segments and their source temperature ranges in kelvin."""

    minimum: float
    midpoint: float
    maximum: float
    low: NASA7Coefficients
    high: NASA7Coefficients

    def __post_init__(self) -> None:
        if not (0 < self.minimum < self.midpoint < self.maximum < float("inf")):
            raise ValueError("NASA7 temperature bounds must be positive, finite and increasing")
        if any(len(row) != 7 or not all(isfinite(value) for value in row) for row in (self.low, self.high)):
            raise ValueError("Each NASA7 segment requires seven finite coefficients")


@dataclass(frozen=True)
class Nasa7Band:
    """Selected coefficient tensors and their common valid temperature interval."""

    minimum: float
    maximum: float
    lower_inclusive: bool
    coefficients: dict[str, QuantityTensor]

    def contains(self, temperature_kelvin: float) -> bool:
        lower_ok = temperature_kelvin >= self.minimum if self.lower_inclusive else temperature_kelvin > self.minimum
        return lower_ok and temperature_kelvin <= self.maximum


def select_nasa7_band(
    species: Sequence[Species], data: Mapping[Species, Nasa7Data], temperature_hint_kelvin: float
) -> Nasa7Band:
    """Select coefficients in supplied species order, using the low segment at its midpoint.

    This is input preparation, not a property evaluation or inverse solve.
    Every actual temperature must remain within the selected common interval.
    """
    if not species or len(set(species)) != len(species):
        raise ValueError("Supply a nonempty, unique species order")
    rows = []
    lower = 0.0
    upper = float("inf")
    lower_inclusive = True
    for item in species:
        if item not in data:
            raise ValueError(f"Missing NASA7 data for {item.name}")
        entry = data[item]
        if not entry.minimum <= temperature_hint_kelvin <= entry.maximum:
            raise ValueError(f"Temperature hint outside NASA7 range for {item.name}")
        use_low = temperature_hint_kelvin <= entry.midpoint
        rows.append(entry.low if use_low else entry.high)
        start = entry.minimum if use_low else entry.midpoint
        end = entry.midpoint if use_low else entry.maximum
        if start > lower:
            lower, lower_inclusive = start, use_low
        elif start == lower:
            lower_inclusive = lower_inclusive and use_low
        upper = min(upper, end)

    # NASA7's seventh coefficient is for entropy, not cp or enthalpy.
    coefficients = {f"a{i}": tensor([row[i] for row in rows], over=SPECIES, unit=UNITLESS) for i in range(6)}
    return Nasa7Band(lower, upper, lower_inclusive, coefficients)
