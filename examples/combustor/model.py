"""Steady-state complete combustion with prescribed fuel flows and excess air."""

from typing import Annotated

from bilt import Domain, Implementation, Interface, Quantity, QuantityTensor, equation, field, system
from bilt.units.dimensions import DIMENSIONLESS, MASS, TIME

from bilt_stoichiometry import REACTIONS, SPECIES, ReactionNetwork, reaction_network
from bilt_stoichiometry.models import Coefficients, MolarFlow, SpeciesFlows
from bilt_stoichiometry.network import ExtentRates, MolarMasses, SpeciesMassFlows, StoichiometricMatrix
from examples.combustor.chemistry import CHEMISTRY_INPUTS

Ratio = Annotated[Quantity, DIMENSIONLESS]
MassFlow = Annotated[Quantity, MASS / TIME]
ReactionWeights = Annotated[QuantityTensor, DIMENSIONLESS, Domain((REACTIONS,))]


@system
class Combustor(metaclass=Interface):
    """Material balance only; valid for nonnegative fuel flows and air ratio >= 1."""

    coefficients: StoichiometricMatrix = field()
    molar_masses: MolarMasses = field()
    fuel_mask: Coefficients = field()
    oxygen_mask: Coefficients = field()
    air_composition: Coefficients = field()
    methane_weights: ReactionWeights = field()
    hydrogen_weights: ReactionWeights = field()
    dodecane_weights: ReactionWeights = field()

    methane: MolarFlow = field()
    hydrogen: MolarFlow = field()
    dodecane: MolarFlow = field()
    air_ratio: Ratio = field()

    extent_rates: ExtentRates = field()
    changes: SpeciesFlows = field()
    oxygen_required: MolarFlow = field()
    air_molar_flow: MolarFlow = field()
    fuel: SpeciesFlows = field()
    air: SpeciesFlows = field()
    inlet: SpeciesFlows = field()
    outlet: SpeciesFlows = field()
    outlet_mass: SpeciesMassFlows = field()
    fuel_mass_flow: MassFlow = field()
    air_mass_flow: MassFlow = field()
    exhaust_mass_flow: MassFlow = field()


@equation
def pack_extents(
    extent_rates: ExtentRates,
    methane: MolarFlow,
    hydrogen: MolarFlow,
    dodecane: MolarFlow,
    methane_weights: ReactionWeights,
    hydrogen_weights: ReactionWeights,
    dodecane_weights: ReactionWeights,
) -> bool:
    return extent_rates == methane_weights * methane + hydrogen_weights * hydrogen + dodecane_weights * dodecane


@equation
def oxygen_demand(oxygen_required: MolarFlow, changes: SpeciesFlows, oxygen_mask: Coefficients) -> bool:
    return oxygen_required == -(changes * oxygen_mask).sum(SPECIES)


@equation
def air_requirement(
    air_molar_flow: MolarFlow,
    oxygen_required: MolarFlow,
    air_ratio: Ratio,
    air_composition: Coefficients,
    oxygen_mask: Coefficients,
) -> bool:
    return air_molar_flow * (air_composition * oxygen_mask).sum(SPECIES) == oxygen_required * air_ratio


@equation
def fuel_stream(fuel: SpeciesFlows, changes: SpeciesFlows, fuel_mask: Coefficients) -> bool:
    return fuel == -changes * fuel_mask


@equation
def air_stream(air: SpeciesFlows, air_composition: Coefficients, air_molar_flow: MolarFlow) -> bool:
    return air == air_composition * air_molar_flow


@equation
def combine_streams(inlet: SpeciesFlows, fuel: SpeciesFlows, air: SpeciesFlows) -> bool:
    return inlet == fuel + air


@equation
def connect_coefficients(coefficients: StoichiometricMatrix, network: ReactionNetwork) -> bool:
    return coefficients == network.coefficients


@equation
def connect_molar_masses(molar_masses: MolarMasses, network: ReactionNetwork) -> bool:
    return molar_masses == network.molar_masses


@equation
def connect_extents(extent_rates: ExtentRates, network: ReactionNetwork) -> bool:
    return extent_rates == network.extent_rates


@equation
def connect_changes(changes: SpeciesFlows, network: ReactionNetwork) -> bool:
    return changes == network.changes


@equation
def connect_inlet(inlet: SpeciesFlows, network: ReactionNetwork) -> bool:
    return inlet == network.inlet


@equation
def connect_outlet(outlet: SpeciesFlows, network: ReactionNetwork) -> bool:
    return outlet == network.outlet


@equation
def connect_outlet_mass(outlet_mass: SpeciesMassFlows, network: ReactionNetwork) -> bool:
    return outlet_mass == network.outlet_mass_flow


@equation
def fuel_mass(fuel_mass_flow: MassFlow, fuel: SpeciesFlows, molar_masses: MolarMasses) -> bool:
    return fuel_mass_flow == (fuel * molar_masses).sum(SPECIES)


@equation
def air_mass(air_mass_flow: MassFlow, air: SpeciesFlows, molar_masses: MolarMasses) -> bool:
    return air_mass_flow == (air * molar_masses).sum(SPECIES)


@equation
def exhaust_mass(exhaust_mass_flow: MassFlow, outlet_mass: SpeciesMassFlows) -> bool:
    return exhaust_mass_flow == outlet_mass.sum(SPECIES)


combustor_process = Implementation(
    Combustor,
    [
        pack_extents,
        oxygen_demand,
        air_requirement,
        fuel_stream,
        air_stream,
        combine_streams,
        connect_coefficients,
        connect_molar_masses,
        connect_extents,
        connect_changes,
        connect_inlet,
        connect_outlet,
        connect_outlet_mass,
        fuel_mass,
        air_mass,
        exhaust_mass,
    ],
    internal_implementations={"network": reaction_network},
)


def combustor(**operating_conditions: Quantity) -> Combustor:
    """Attach fixed chemistry; use the normal Bilt implementation context."""
    return Combustor(**CHEMISTRY_INPUTS, **operating_conditions)
