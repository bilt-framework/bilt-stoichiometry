"""Ideal-gas complete-combustion energy balance and explicit temperature search."""

from dataclasses import dataclass
from math import isclose, isfinite, nextafter
from typing import Annotated

from bilt import Implementation, Interface, Quantity, QuantityTensor, equation, field, system, tensor
from bilt.units import UNITLESS, absolute_kelvin, joule, mole, second, watt
from bilt.units.dimensions import AMOUNT, ENERGY, POWER

from bilt_stoichiometry import SPECIES
from bilt_stoichiometry.models import Coefficients, MolarFlow
from bilt_stoichiometry.thermodynamics import (
    MolarEnthalpies,
    SpeciesThermodynamics,
    select_nasa7_band,
    species_thermodynamics,
)
from examples.combustor.chemistry import AIR_COMPOSITION, SPECIES_ORDER
from examples.combustor.model import combustor, combustor_process
from examples.combustor.thermodynamics import THERMO_DATA

MolarEnergy = Annotated[Quantity, ENERGY / AMOUNT]
Power = Annotated[Quantity, POWER]
FLOW_UNIT = mole / second
H_UNIT = joule / mole


@system
class CombustorEnergy(metaclass=Interface):
    """Energy balance linear in air and fuel rates at prescribed temperatures."""

    fuel_basis: Coefficients = field()
    changes_basis: Coefficients = field()
    air_composition: Coefficients = field()
    fuel_enthalpy: MolarEnthalpies = field()
    air_enthalpy: MolarEnthalpies = field()
    exhaust_enthalpy: MolarEnthalpies = field()
    fuel_energy: MolarEnergy = field()
    air_energy: MolarEnergy = field()
    fuel_rate: MolarFlow = field()
    air_rate: MolarFlow = field()
    heat_loss: Power = field()


@equation
def fuel_contribution(
    fuel_energy: MolarEnergy,
    fuel_basis: Coefficients,
    changes_basis: Coefficients,
    fuel_enthalpy: MolarEnthalpies,
    exhaust_enthalpy: MolarEnthalpies,
) -> bool:
    return fuel_energy == (fuel_basis * (fuel_enthalpy - exhaust_enthalpy) - changes_basis * exhaust_enthalpy).sum(
        SPECIES
    )


@equation
def air_contribution(
    air_energy: MolarEnergy,
    air_composition: Coefficients,
    air_enthalpy: MolarEnthalpies,
    exhaust_enthalpy: MolarEnthalpies,
) -> bool:
    return air_energy == (air_composition * (air_enthalpy - exhaust_enthalpy)).sum(SPECIES)


@equation
def energy_balance(
    heat_loss: Power, fuel_rate: MolarFlow, air_rate: MolarFlow, fuel_energy: MolarEnergy, air_energy: MolarEnergy
) -> bool:
    return heat_loss == fuel_rate * fuel_energy + air_rate * air_energy


combustor_energy = Implementation(CombustorEnergy, [fuel_contribution, air_contribution, energy_balance])


def species_enthalpy(temperature_kelvin: float) -> QuantityTensor:
    """Evaluate the existing Bilt property model in its valid temperature band."""
    band = select_nasa7_band(SPECIES_ORDER, THERMO_DATA, temperature_kelvin)
    with species_thermodynamics:
        return SpeciesThermodynamics(temperature=temperature_kelvin * absolute_kelvin, **band.coefficients).enthalpy


@dataclass(frozen=True)
class PreparedCombustor:
    """Fixed blend and inlet-temperature data; rates remain Bilt unknowns."""

    fuel_basis: QuantityTensor
    changes_basis: QuantityTensor
    fuel_enthalpy: QuantityTensor
    air_enthalpy: QuantityTensor
    oxygen_per_mole: float

    def balance_at(self, exhaust_temperature: float, **conditions: Quantity) -> CombustorEnergy:
        """Construct the equation model at a specified exhaust temperature."""
        return CombustorEnergy(
            fuel_basis=self.fuel_basis,
            changes_basis=self.changes_basis,
            air_composition=AIR_COMPOSITION,
            fuel_enthalpy=self.fuel_enthalpy,
            air_enthalpy=self.air_enthalpy,
            exhaust_enthalpy=species_enthalpy(exhaust_temperature),
            **conditions,
        )

    def validate_rates(self, fuel_rate: float, air_rate: float) -> None:
        """Reject nonphysical rates before using the complete-combustion model."""
        if not (isfinite(fuel_rate) and isfinite(air_rate) and fuel_rate >= 0 and air_rate > 0):
            raise ValueError("Require finite nonnegative fuel flow and positive air flow")
        required = fuel_rate * self.oxygen_per_mole
        supplied = 0.21 * air_rate
        if supplied < required and not isclose(supplied, required, rel_tol=1e-12):
            raise ValueError("Insufficient oxygen for complete combustion")


def prepare_combustor(
    fractions: tuple[float, float, float], fuel_temperature: float, air_temperature: float
) -> PreparedCombustor:
    """Prepare a methane/hydrogen/dodecane molar blend and inlet properties."""
    if not all(isfinite(x) and x >= 0 for x in fractions) or not isclose(sum(fractions), 1.0, abs_tol=1e-12):
        raise ValueError("Fuel mole fractions must be nonnegative and sum to one")
    methane, hydrogen, dodecane = fractions
    # A unit-molar-flow reference case supplies composition and reaction changes.
    # No combustion coefficients are duplicated in the energy model.
    reference = 1.0 * FLOW_UNIT
    with combustor_process:
        model = combustor(
            methane=methane * reference,
            hydrogen=hydrogen * reference,
            dodecane=dodecane * reference,
            air_ratio=1.0 * UNITLESS,
        )
        # The reference is exactly 1 mol/s. Convert the evaluated flows to that
        # unit and attach dimensionless units to the per-mole coefficients.
        # Runtime tensors do not support general arithmetic outside equations.
        fuel_basis = tensor(model.fuel.convert_to(FLOW_UNIT).values, over=SPECIES, unit=UNITLESS)
        changes_basis = tensor(model.changes.convert_to(FLOW_UNIT).values, over=SPECIES, unit=UNITLESS)
        oxygen_per_mole = float(model.oxygen_required.convert_to(FLOW_UNIT).value)
    return PreparedCombustor(
        fuel_basis,
        changes_basis,
        species_enthalpy(fuel_temperature),
        species_enthalpy(air_temperature),
        oxygen_per_mole,
    )


def solve_outlet_temperature(
    prepared: PreparedCombustor, fuel_rate: float, air_rate: float, heat_loss: float = 0.0
) -> float:
    """Explicit scalar bisection over valid NASA7 bands; returns kelvin.

    Rates are mol/s, heat loss is W (positive outward). Bilt evaluates the
    energy balance at each trial temperature; this is not a native Bilt
    nonlinear solve. No extrapolation or solver fallback is permitted.
    """
    prepared.validate_rates(fuel_rate, air_rate)
    if not isfinite(heat_loss) or heat_loss < 0:
        raise ValueError("Heat loss must be finite and nonnegative")

    def residual(temperature: float) -> float:
        with combustor_energy:
            model = prepared.balance_at(temperature, fuel_rate=fuel_rate * FLOW_UNIT, air_rate=air_rate * FLOW_UNIT)
            return float(model.heat_loss.convert_to(watt).value) - heat_loss

    # Intersect source ranges and split at all species midpoints. Each band
    # has its own polynomial; do not bracket a possible jump as a root.
    lower = max(item.minimum for item in THERMO_DATA.values())
    upper = min(item.maximum for item in THERMO_DATA.values())
    midpoints = sorted({item.midpoint for item in THERMO_DATA.values() if lower < item.midpoint < upper})
    boundaries = [lower, *midpoints, upper]
    for i, (left, right) in enumerate(zip(boundaries, boundaries[1:])):
        lo = left if i == 0 else nextafter(left, right)
        hi = right
        f_lo, f_hi = residual(lo), residual(hi)
        if abs(f_lo) <= 1e-5:
            return lo
        if abs(f_hi) <= 1e-5:
            return hi
        if f_lo * f_hi > 0:
            continue
        for _ in range(80):
            mid = (lo + hi) / 2
            f_mid = residual(mid)
            if abs(f_mid) <= 1e-5:
                return mid
            if f_lo * f_mid > 0:
                lo, f_lo = mid, f_mid
            else:
                hi = mid
        raise ValueError("Bracketed temperature search did not meet energy residual tolerance")
    raise ValueError("No energy-balance root in the valid NASA7 temperature bands")
