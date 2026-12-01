"""Process-specific equations around the generic Bilt reaction network."""

from typing import Annotated

from bilt import Domain, Implementation, Interface, Quantity, QuantityTensor, equation, field, system
from bilt.units import UNITLESS
from bilt.units.dimensions import DIMENSIONLESS

from bilt_stoichiometry import REACTIONS, SPECIES, ReactionNetwork, reaction_network
from bilt_stoichiometry.models import Coefficients, MolarFlow, SpeciesFlows
from bilt_stoichiometry.network import ExtentRates, MolarMasses, SpeciesMassFlows, StoichiometricMatrix
from examples.rwgs.chemistry import CHEMISTRY_INPUTS

Ratio = Annotated[Quantity, DIMENSIONLESS]
ReactionWeights = Annotated[QuantityTensor, DIMENSIONLESS, Domain((REACTIONS,))]
ONE = 1.0 * UNITLESS


@system
class RWGSProcess(metaclass=Interface):
    """Ideal separation and recycle with a prescribed dry H2/CO product ratio."""

    coefficients: StoichiometricMatrix = field()
    molar_masses: MolarMasses = field()
    co2_mask: Coefficients = field()
    h2_mask: Coefficients = field()
    syngas_mask: Coefficients = field()
    rwgs_mask: ReactionWeights = field()
    methanation_mask: ReactionWeights = field()

    conversion: Ratio = field()
    selectivity: Ratio = field()
    co2_recycle_fraction: Ratio = field()
    h2_recycle_fraction: Ratio = field()
    syngas_ratio: Ratio = field()

    fresh_co2: MolarFlow = field()
    reactor_co2: MolarFlow = field()
    recycled_co2: MolarFlow = field()
    unreacted_co2: MolarFlow = field()
    converted_co2: MolarFlow = field()
    rwgs_extent: MolarFlow = field()
    methanation_extent: MolarFlow = field()
    extent_rates: ExtentRates = field()
    target_h2: MolarFlow = field()
    reactor_h2: MolarFlow = field()
    unreacted_h2: MolarFlow = field()
    recycled_h2: MolarFlow = field()
    changes: SpeciesFlows = field()

    inlet: SpeciesFlows = field()
    outlet: SpeciesFlows = field()
    recycle: SpeciesFlows = field()
    fresh: SpeciesFlows = field()
    product: SpeciesFlows = field()
    waste: SpeciesFlows = field()
    fresh_mass: SpeciesMassFlows = field()
    product_mass: SpeciesMassFlows = field()
    waste_mass: SpeciesMassFlows = field()


@equation
def carbon_feed(fresh_co2: MolarFlow, recycled_co2: MolarFlow, reactor_co2: MolarFlow) -> bool:
    return reactor_co2 == fresh_co2 + recycled_co2


@equation
def carbon_remaining(unreacted_co2: MolarFlow, reactor_co2: MolarFlow, converted_co2: MolarFlow) -> bool:
    return unreacted_co2 == reactor_co2 - converted_co2


@equation
def carbon_recycle(recycled_co2: MolarFlow, unreacted_co2: MolarFlow, co2_recycle_fraction: Ratio) -> bool:
    return recycled_co2 == unreacted_co2 * co2_recycle_fraction


@equation
def carbon_conversion(converted_co2: MolarFlow, reactor_co2: MolarFlow, conversion: Ratio) -> bool:
    return converted_co2 == reactor_co2 * conversion


@equation
def co_selectivity(rwgs_extent: MolarFlow, converted_co2: MolarFlow, selectivity: Ratio) -> bool:
    # Each reaction consumes one CO2 molecule per extent.
    return rwgs_extent == converted_co2 * selectivity


@equation
def methane_selectivity(methanation_extent: MolarFlow, converted_co2: MolarFlow, selectivity: Ratio) -> bool:
    return methanation_extent == converted_co2 * (ONE - selectivity)


@equation
def pack_extents(
    extent_rates: ExtentRates,
    rwgs_mask: ReactionWeights,
    methanation_mask: ReactionWeights,
    rwgs_extent: MolarFlow,
    methanation_extent: MolarFlow,
) -> bool:
    return extent_rates == rwgs_mask * rwgs_extent + methanation_mask * methanation_extent


@equation
def product_ratio(target_h2: MolarFlow, rwgs_extent: MolarFlow, syngas_ratio: Ratio) -> bool:
    # CO is produced only by RWGS, one mole per extent; all CO goes to product.
    return target_h2 == syngas_ratio * rwgs_extent


@equation
def hydrogen_remaining(
    unreacted_h2: MolarFlow, reactor_h2: MolarFlow, changes: SpeciesFlows, h2_mask: Coefficients
) -> bool:
    # The generic network determines the net H2 consumption.
    return unreacted_h2 == reactor_h2 + (changes * h2_mask).sum(SPECIES)


@equation
def hydrogen_recycle(recycled_h2: MolarFlow, unreacted_h2: MolarFlow, h2_recycle_fraction: Ratio) -> bool:
    return recycled_h2 == unreacted_h2 * h2_recycle_fraction


@equation
def hydrogen_product(target_h2: MolarFlow, unreacted_h2: MolarFlow, recycled_h2: MolarFlow) -> bool:
    return target_h2 == unreacted_h2 - recycled_h2


@equation
def reactor_feed(
    inlet: SpeciesFlows, co2_mask: Coefficients, h2_mask: Coefficients, reactor_co2: MolarFlow, reactor_h2: MolarFlow
) -> bool:
    return inlet == co2_mask * reactor_co2 + h2_mask * reactor_h2


@equation
def connect_coefficients(coefficients: StoichiometricMatrix, network: ReactionNetwork) -> bool:
    return coefficients == network.coefficients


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
def recycle_stream(
    recycle: SpeciesFlows,
    co2_mask: Coefficients,
    h2_mask: Coefficients,
    recycled_co2: MolarFlow,
    recycled_h2: MolarFlow,
) -> bool:
    return recycle == co2_mask * recycled_co2 + h2_mask * recycled_h2


@equation
def fresh_feed(fresh: SpeciesFlows, inlet: SpeciesFlows, recycle: SpeciesFlows) -> bool:
    return fresh == inlet - recycle


@equation
def syngas_product(
    product: SpeciesFlows, outlet: SpeciesFlows, recycle: SpeciesFlows, syngas_mask: Coefficients
) -> bool:
    return product == (outlet - recycle) * syngas_mask


@equation
def waste_stream(waste: SpeciesFlows, outlet: SpeciesFlows, recycle: SpeciesFlows, product: SpeciesFlows) -> bool:
    return waste == outlet - recycle - product


@equation
def fresh_mass_flow(fresh_mass: SpeciesMassFlows, fresh: SpeciesFlows, molar_masses: MolarMasses) -> bool:
    return fresh_mass == fresh * molar_masses


@equation
def product_mass_flow(product_mass: SpeciesMassFlows, product: SpeciesFlows, molar_masses: MolarMasses) -> bool:
    return product_mass == product * molar_masses


@equation
def waste_mass_flow(waste_mass: SpeciesMassFlows, waste: SpeciesFlows, molar_masses: MolarMasses) -> bool:
    return waste_mass == waste * molar_masses


rwgs_process = Implementation(
    RWGSProcess,
    [
        carbon_feed,
        carbon_remaining,
        carbon_recycle,
        carbon_conversion,
        co_selectivity,
        methane_selectivity,
        pack_extents,
        product_ratio,
        hydrogen_remaining,
        hydrogen_recycle,
        hydrogen_product,
        reactor_feed,
        connect_coefficients,
        connect_extents,
        connect_changes,
        connect_inlet,
        connect_outlet,
        recycle_stream,
        fresh_feed,
        syngas_product,
        waste_stream,
        fresh_mass_flow,
        product_mass_flow,
        waste_mass_flow,
    ],
    internal_implementations={"network": reaction_network},
)


def rwgs(**operating_conditions: Quantity) -> RWGSProcess:
    """Construct a Bilt system with fixed chemistry and user-supplied process conditions.

    No calculation or evaluation context is hidden here. The caller selects
    the implementation and reads any desired fields using ordinary Bilt.
    """
    return RWGSProcess(**CHEMISTRY_INPUTS, **operating_conditions)
